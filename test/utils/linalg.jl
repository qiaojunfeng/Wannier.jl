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
