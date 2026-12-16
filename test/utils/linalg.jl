@testitem "projectability of dense gauges" begin
    U = rand_gauge(ComplexF64, 4, 3, 5)

    P = Wannier.projectability(U)
    @test size(P) == (4, 3, 5)
    @test P ≈ abs2.(U)

    P_grouped = Wannier.projectability(U, [[1], [2, 3]])
    @test size(P_grouped) == (4, 2, 5)
    @test P_grouped[:, 1, :] ≈ P[:, 1, :]
    @test P_grouped[:, 2, :] ≈ P[:, 2, :] + P[:, 3, :]
    @test_throws ErrorException Wannier.projectability(U, [[1, 4]])

    P_total = Wannier.total_projectability(U)
    @test size(P_total) == (4, 5)
    @test P_total ≈ dropdims(sum(P; dims = 2); dims = 2)
    @test Wannier.sum_projectability(P) ≈ P_total

    P_summed, labels = Wannier.sum_projectability(P, ["s", "p", "p"])
    @test labels == ["s", "p"]
    @test P_summed ≈ P_grouped
end

@testitem "polar retraction" begin
    using LinearAlgebra, Random
    rng = Xoshiro(17)
    for (m, n) in ((6, 6), (9, 4), (40, 40))
        scratch = Wannier._StiefelScratch{ComplexF64}(m, n)
        Q = Matrix(qr(randn(rng, ComplexF64, m, n)).Q)
        # near the manifold: Newton–Schulz, the SVD polar factor to round-off
        for δ in (1.0e-12, 1.0e-3, 0.05)
            X = Q .+ δ .* randn(rng, ComplexF64, m, n)
            P = Wannier._polar!(copy(X), scratch)
            @test P ≈ lowdin_orthonormalize(X) atol = 1.0e-13
            @test P' * P ≈ I atol = 1.0e-13
        end
        # far from it (‖X'X − I‖ ≥ 1/2): the SVD fallback
        for X in (randn(rng, ComplexF64, m, n), 2 .* Q)
            P = Wannier._polar!(copy(X), scratch)
            @test P ≈ lowdin_orthonormalize(X) atol = 1.0e-12
        end
        # a point of the manifold stays there
        @test Wannier._polar!(copy(Q), scratch) ≈ Q atol = 1.0e-14
    end
    # a scratch larger than the matrix, as the manifolds share one per chunk
    scratch = Wannier._StiefelScratch{ComplexF64}(12, 8)
    X = randn(rng, ComplexF64, 7, 3)
    @test Wannier._polar!(copy(X), scratch) ≈ lowdin_orthonormalize(X)
    # single precision converges at its own round-off
    X32 = ComplexF32.(Matrix(qr(randn(rng, ComplexF64, 5, 5)).Q)) .+ 1.0f-3 .* randn(rng, ComplexF32, 5, 5)
    P32 = Wannier._polar!(copy(X32), Wannier._StiefelScratch{ComplexF32}(5, 5))
    @test P32' * P32 ≈ I atol = 1.0f-5
end

@testitem "Stiefel tangent projection" begin
    using LinearAlgebra, Random
    const Optim = Wannier.Optim
    rng = Xoshiro(5)
    X = Matrix(qr(randn(rng, ComplexF64, 9, 4)).Q)
    G = randn(rng, ComplexF64, 9, 4)
    scratch = Wannier._StiefelScratch{ComplexF64}(9, 4)
    P = Wannier._project_stiefel_tangent!(copy(G), X, scratch)
    @test P ≈ Optim.project_tangent!(Optim.Stiefel_SVD(), copy(G), X)
    # tangent: X'P is skew-Hermitian
    @test X' * P ≈ -(X' * P)' atol = 1.0e-13
end

@testitem "subspace_projectability measures the span of the columns" begin
    using LinearAlgebra, Random
    rng = MersenneTwister(1)
    n_bands, n_columns, n_kpts = 7, 3, 2
    Q = stack([Matrix(qr(randn(rng, ComplexF64, n_bands, n_columns)).Q) for _ in 1:n_kpts])
    # orthonormal columns: the total projectability
    @test subspace_projectability(Q) ≈ Wannier.total_projectability(Q)
    # invariant under a recombination of the columns, which the total is not
    mix = randn(rng, ComplexF64, n_columns, n_columns)
    A = stack([Q[:, :, ik] * mix for ik in 1:n_kpts])
    @test subspace_projectability(A) ≈ subspace_projectability(Q)
    @test !(Wannier.total_projectability(A) ≈ Wannier.total_projectability(Q))
    # the weights of a kpoint sum to the dimension of the span
    @test all(≈(n_columns), sum(subspace_projectability(A); dims = 1))
    # a linearly dependent column changes nothing
    dependent = cat(A, A[:, 1:1, :] .+ A[:, 2:2, :]; dims = 2)
    @test subspace_projectability(dependent) ≈ subspace_projectability(Q)
    # a state orthogonal to every column has weight 0, one inside the span 1
    E = zeros(ComplexF64, 4, 2, 1)
    E[1, 1, 1] = 2.0
    E[2, 2, 1] = 0.5
    @test subspace_projectability(E) ≈ [1.0; 1.0; 0.0; 0.0;;]
    @test subspace_projectability(zeros(ComplexF64, 4, 2, 1)) == zeros(4, 1)
end

@testitem "atomic Löwdin from raw projections" begin
    using LinearAlgebra
    Φ = randn(ComplexF64, 10, 6, 2)
    S = stack([p' * p for p in eachslice(Φ; dims = 3)])
    C = randn(ComplexF64, 6, 4)
    for frozen in (Int[], [2, 4], collect(1:4))
        U = orthonormalize_projectors(Φ, S, C; frozen)
        @test all(u -> u' * u ≈ I, eachslice(U; dims = 3))
        if !isempty(frozen)
            @test U[:, frozen, :] ≈ orthonormalize_projectors(Φ, S, C[:, frozen])
        end
        @test orthonormalize_projectors(Φ[1:3, :, :], S, C; frozen) ≈ U[1:3, :, :]
    end
    @test orthonormalize_projectors(Φ, S) ≈ lowdin_orthonormalize(Φ)
    @test_throws DimensionMismatch orthonormalize_projectors(Φ, S[:, :, 1:1])
    @test_throws ArgumentError orthonormalize_projectors(Φ, S, C; frozen = [5])
    @test_throws ArgumentError orthonormalize_projectors(Φ, S, C[:, [1, 1]]; frozen = [1])
end

@testitem "_svd: the QR iteration gives the same polar factor" begin
    using LinearAlgebra, Random
    X = randn(MersenneTwister(1), ComplexF64, 7, 4)
    A, S, B = Wannier._svd(X)
    Aq, Sq, Bq = Wannier._svd(X, LinearAlgebra.QRIteration())
    @test S ≈ Sq
    @test A * B' ≈ Aq * Bq'
    @test A * B' ≈ lowdin_orthonormalize(X)
    # only a LAPACK failure to converge is retried
    @test_throws ArgumentError Wannier._svd(fill(NaN + 0im, 3, 3))
end
