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
