@testitem "kpoint chunks cover the mesh once, in order" begin
    for n in (0, 1, 2, 5, 7, 64, 1000), n_chunks in (1, 3, 4, 48, 128)
        chunks = Wannier._even_chunks(n, n_chunks)
        @test length(chunks) == min(n, n_chunks)
        @test reduce(vcat, collect.(chunks); init = Int[]) == 1:n
        lengths = length.(chunks)
        isempty(lengths) || @test maximum(lengths) - minimum(lengths) <= 1
        @test issorted(lengths; rev = true)
    end
    @test length(Wannier._kpoint_chunks(10^4)) == Threads.nthreads(:default)
    @test Wannier._kpoint_chunks(1) == [1:1]
end

@testitem "_foreach_chunk visits every chunk and restores BLAS" begin
    using LinearAlgebra
    chunks = Wannier._even_chunks(103, 7)
    seen = zeros(Int, 103)
    blas_threads = BLAS.get_num_threads()
    Wannier._foreach_chunk(chunks) do ic, ks
        @test ks == chunks[ic]
        seen[ks] .+= ic
    end
    @test seen == reduce(vcat, [fill(ic, length(ks)) for (ic, ks) in enumerate(chunks)])
    @test BLAS.get_num_threads() == blas_threads

    # BLAS runs on one thread inside the chunks when there are several threads
    inside = zeros(Int, length(chunks))
    Wannier._foreach_chunk((ic, _) -> inside[ic] = BLAS.get_num_threads(), chunks)
    @test all(==(Threads.nthreads(:default) == 1 ? blas_threads : 1), inside)

    # an exception reaches the caller as itself, and BLAS is restored
    err = try
        Wannier._foreach_chunk(chunks) do ic, _
            ic == 3 && throw(DomainError(ic, "chunk failed"))
        end
        nothing
    catch e
        e
    end
    @test err isa DomainError
    @test err.val == 3
    @test BLAS.get_num_threads() == blas_threads
end

@testitem "_foreach_chunk inside a threaded loop" begin
    # `@threads :static` cannot nest: inside another threaded loop the chunks
    # are spawned instead, with the same result (this also guards the internal
    # `jl_in_threaded_region` check)
    chunks = Wannier._even_chunks(40, 5)
    results = [zeros(Int, 40) for _ in 1:3]
    Threads.@threads for i in 1:3
        Wannier._foreach_chunk(chunks) do ic, ks
            results[i][ks] .= ic
        end
    end
    expected = zeros(Int, 40)
    Wannier._foreach_chunk((ic, ks) -> expected[ks] .= ic, chunks)
    @test all(==(expected), results)

    flags = zeros(Bool, 2)
    Threads.@threads for i in 1:2
        flags[i] = Wannier._in_threaded_loop()
    end
    @test all(flags)
    @test !Wannier._in_threaded_loop()
end

@testitem "_with_single_threaded_blas" begin
    using LinearAlgebra
    blas_threads = BLAS.get_num_threads()
    several = Threads.nthreads(:default) > 1
    @test Wannier._with_single_threaded_blas(BLAS.get_num_threads) == (several ? 1 : blas_threads)
    @test BLAS.get_num_threads() == blas_threads

    # nested loops find BLAS on one thread and leave it there
    inside = Wannier._with_single_threaded_blas() do
        Wannier._foreach_chunk((_, _) -> nothing, Wannier._even_chunks(10, 3))
        BLAS.get_num_threads()
    end
    @test inside == (several ? 1 : blas_threads)
    @test BLAS.get_num_threads() == blas_threads

    @test_throws DomainError Wannier._with_single_threaded_blas(() -> throw(DomainError(0)))
    @test BLAS.get_num_threads() == blas_threads
end

@testitem "even chunks are lazy" begin
    chunks = Wannier._even_chunks(103, 7)
    @test chunks == [1:15, 16:30, 31:45, 46:60, 61:75, 76:89, 90:103]
    @test isbits(chunks)
    @test (@allocated Wannier._kpoint_chunks(1000)) == 0
    @test_throws BoundsError chunks[8]
end

@testitem "links cover the mesh once, b-vectors fastest" begin
    n_kpts, n_bvecs = 5, 3
    links = [Wannier._link(l, n_bvecs) for l in 1:(n_kpts * n_bvecs)]
    @test links == [(ik, ib) for ik in 1:n_kpts for ib in 1:n_bvecs]
    chunks = Wannier._link_chunks(n_kpts, n_bvecs)
    @test reduce(vcat, collect.(chunks)) == 1:(n_kpts * n_bvecs)
end

@testitem "blocked products match mul!" begin
    using LinearAlgebra
    block = Wannier._BLOCK_COLUMNS[]
    Wannier._BLOCK_COLUMNS[] = 8   # several blocks, including uneven ones
    try
        for T in (Float64, ComplexF64)
            A = randn(T, 13, 11)
            B = randn(T, 11, 30)
            C0 = randn(T, 13, 30)
            @test Wannier._blocked_mul!(zeros(T, 13, 30), A, B) ≈ A * B
            α, β = T(0.5), T(-2)
            @test Wannier._blocked_mul!(copy(C0), A, B, α, β) ≈ α * A * B + β * C0
            X = randn(T, 13, 30)
            @test Wannier._blocked_mul!(zeros(T, 30, 30), X', X) ≈ X' * X
            @test Wannier._blocked_mul!(zeros(T, 13, 13), X, X') ≈ X * X'

            S = Wannier._blocked_gram!(zeros(T, 30, 30), X)
            @test S ≈ X' * X
            @test S == S'   # the lower triangle mirrors the upper one exactly
        end
        # a single block falls back to mul!
        X = randn(ComplexF64, 6, 5)
        @test Wannier._blocked_gram!(zeros(ComplexF64, 5, 5), X) ≈ X' * X
    finally
        Wannier._BLOCK_COLUMNS[] = block
    end
end

@testitem "spread arrays equal their plain counterparts" begin
    A = randn(ComplexF64, 4, 3, 2, 5)
    B = Wannier._spread_copy(ComplexF64, A)
    @test B == A && B isa Array{ComplexF64, 4} && B !== A
    @test Wannier._spread_copy(ComplexF32, view(A, :, 1, 1, :)) == ComplexF32.(A[:, 1, 1, :])
    Z = Wannier._spread_zeros(Float64, 7, 3)
    @test Z == zeros(7, 3)
    @test size(Wannier._spread_zeros(Float64, 0, 3)) == (0, 3)
    # inside a threaded loop, as when models are built in parallel
    copies = Vector{Array{ComplexF64, 4}}(undef, 4)
    Threads.@threads for i in 1:4
        copies[i] = Wannier._spread_copy(ComplexF64, A)
    end
    @test all(==(A), copies)
end
