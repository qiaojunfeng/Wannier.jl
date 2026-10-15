# Principal angles between neighboring Wannier subspaces
# (src/localization/subspace_angles.jl): a known rotating subspace, the
# relation to the gauge-invariant spread, and gauge invariance on an isolated
# group.

@testitem "principal angles of a rotating subspace" begin
    using LinearAlgebra, Random
    N = 8
    kgrid = [N, N, N]
    kpts = Wannier.uniform_kpoints(kgrid)
    h = 2π / N
    bvecs = [Wannier.Vec3(s * h .* (j .== (1, 2, 3))...) for j in 1:3 for s in (-1, 1)]
    kstencil = Wannier.KSpaceStencil(Wannier.Mat3(2π * I), kgrid, bvecs, fill(1 / (2h^2), 6))
    kn = Wannier.KpointNeighbors(kstencil, kpts)
    nbv, nk = n_bvectors(kn), length(kpts)
    # three fixed Bloch states (M = 1); the gauge selects two of them, one of
    # which rotates in the (1, 3) plane by α = 2π k_x: the angle between the
    # subspaces of a pair with b along x is 2π/N, zero for b along y or z
    M = zeros(ComplexF64, 3, 3, nbv, nk)
    for ik in 1:nk, ib in 1:nbv
        M[:, :, ib, ik] .= I(3)
    end
    U = zeros(ComplexF64, 3, 2, nk)
    for (ik, k) in enumerate(kpts)
        α = 2π * k[1]
        U[:, :, ik] .= [cos(α) 0; 0 1; -sin(α) 0]
    end
    angles = subspace_angles(kn, M, U)
    @test size(angles.θ) == (2, nbv, nk)
    xpair = [abs(b[1]) > 1.0e-12 for b in kn.kstencil.bvectors]
    @test all(angles.θ[1, :, :] .≈ 0)
    @test all(angles.θ[2, xpair, :] .≈ h)
    @test all(abs.(angles.θ[2, .!xpair, :]) .< 1.0e-12)
    @test maximum(angles) ≈ h
    @test size(Wannier.pair_maximum(angles)) == (nbv, nk)
    # Ω_I is the stencil-weighted mean of Σ_i sin²θ_i
    wb = kn.kstencil.bweights
    ΩI = sum(wb[ib] * sum(abs2, sin.(angles.θ[:, ib, ik])) for ik in 1:nk, ib in 1:nbv) / nk
    @test spread(kn, M, U).ΩI ≈ ΩI
    # on an isolated group the angles do not depend on the gauge
    M2 = Wannier.transform_gauge(M, kn.kpb_k, U)
    U2 = zeros(ComplexF64, 2, 2, nk)
    for ik in 1:nk
        U2[:, :, ik] .= I(2)
    end
    Random.seed!(1)
    V = similar(U2)
    for ik in 1:nk
        V[:, :, ik] .= Matrix(qr(randn(ComplexF64, 2, 2)).Q)
    end
    # acos resolves angles only to ~1e-8 near σ = 1
    @test maximum(abs, subspace_angles(kn, M2, U2).θ - angles.θ) < 1.0e-6
    @test maximum(abs, subspace_angles(kn, M2, V).θ - angles.θ) < 1.0e-6
    @test sprint(show, MIME("text/plain"), angles) isa String
end
