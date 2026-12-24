# Guiding centers of the Marzari-Vanderbilt center term
# (`guiding_centers` of the objectives, `spread(...; guiding_centers)`): they
# fix the Im-log branch, so a frame far from the origin gets the spread of the
# same frame at the origin, and every evaluation path (full mesh, IBZ
# factorized, symmetric full mesh, Schur) of a guided objective agrees with
# `spread` given the same guides.

@testitem "guiding centers fix the branch of the center term" begin
    using LinearAlgebra
    N = 8
    kgrid = [N, N, N]
    kpts = Wannier.uniform_kpoints(kgrid)
    h = 2π / N
    bvecs = [Wannier.Vec3(s * h .* (j .== (1, 2, 3))...) for j in 1:3 for s in (-1, 1)]
    kstencil = Wannier.KSpaceStencil(Wannier.Mat3(2π * I), kgrid, bvecs, fill(1 / (2h^2), 6))
    kn = Wannier.KpointNeighbors(kstencil, kpts)
    nbv, nk = n_bvectors(kn), length(kpts)
    bfrac = Wannier.bvectors(kn; fractional = true)
    # a one-band frame centered at the origin and the same frame translated
    # by five lattice vectors (lattice constant 1 Å), u_k → e^{-ik·R0} u_k:
    # b·R0 = 5h > π, so the principal branch of the center term reports the
    # periodic image R0 − N a instead of R0, while the guided branch reports
    # R0. The spread is the same on both branches (a lattice translation).
    a = 0.7
    R0 = Wannier.Vec3(5.0, 0.0, 0.0)
    ϕ(k) = cis(a * sum(sin, 2π .* k))
    M0 = zeros(ComplexF64, 1, 1, nbv, nk)
    M1 = zeros(ComplexF64, 1, 1, nbv, nk)
    for ik in 1:nk, ib in 1:nbv
        M0[1, 1, ib, ik] = conj(ϕ(kpts[ik])) * ϕ(kpts[ik] + bfrac[ib])
        M1[1, 1, ib, ik] = M0[1, 1, ib, ik] * cis(-2π * (bfrac[ib] ⋅ R0))
    end
    U = ones(ComplexF64, 1, 1, nk)
    Ω0, Ω1, Ωg = spread(kn, M0, U), spread(kn, M1, U), spread(kn, M1, U; guiding_centers = [R0])
    @test Ω0.r[1] ≈ zeros(3) atol = 1.0e-12
    @test Ω1.r[1] ≈ R0 - Wannier.Vec3(N, 0, 0)
    @test Ωg.r[1] ≈ R0
    @test Ω1.Ω ≈ Ω0.Ω
    @test Ωg.Ω ≈ Ω0.Ω
    @test_throws DimensionMismatch spread(kn, M1, U; guiding_centers = [R0, R0])
    @test_throws ArgumentError MarzariVanderbilt(; guiding_centers = 1.0)
    @test guiding_centers(MarzariVanderbilt()) === nothing
    @test guiding_centers(MarzariVanderbilt(; guiding_centers = [R0])) == [R0]
    @test guiding_centers(ConstrainedCenters(MarzariVanderbilt(; guiding_centers = [R0]), [R0], 1.0)) == [R0]
    @test guiding_centers(Quartic(; guiding_centers = [R0])) == [R0]
    @test guiding_centers(Quartic()) === nothing
end

@testitem "guided objectives agree with spread on every evaluation" begin
    using Wannier.AnalyticModels
    sm = SymmetricModel(KaneMele(; sublattice_potential = 0.5), 6; target = :B, group = :p3m1, time_reversal = true)
    m = Wannier.Model(sm)
    r0 = [Wannier.Vec3(7.0, 3.0, 0.0), Wannier.Vec3(-4.0, 6.0, 0.0)]
    Ωfull = spread(m; guiding_centers = r0).Ω
    @test !(Ωfull ≈ spread(m).Ω)
    prob = Problem(m, MarzariVanderbilt(; guiding_centers = r0))
    @test objective_and_gradient!(nothing, prob, Wannier.initial_variables(prob)) ≈ Ωfull
    # the IBZ value agrees to the covariance of the analytic gauge
    Ωibz = spread(sm; guiding_centers = r0).Ω
    @test isapprox(Ωibz, Ωfull; rtol = 1.0e-6)
    @test evaluate(sm, MarzariVanderbilt(; guiding_centers = r0)).Ω ≈ Ωibz
    for layout in (Wannier.SymmetricXYLayout(), default_layout(sm, MarzariVanderbilt())),
            evaluation in (Wannier.IBZEvaluation(), Wannier.FBZEvaluation())
        p = Problem(sm, MarzariVanderbilt(; guiding_centers = r0), layout; evaluation)
        @test isapprox(objective_and_gradient!(nothing, p, Wannier.initial_variables(p)), Ωfull; rtol = 1.0e-6)
    end
    # a converged guided minimization reports the guided spread
    U = localize(Wannier.Model(m; gauges = m.gauges), MarzariVanderbilt(; guiding_centers = r0); max_iter = 50)
    @test spread(m, U; guiding_centers = r0).Ω ≤ Ωfull + 1.0e-8
end
