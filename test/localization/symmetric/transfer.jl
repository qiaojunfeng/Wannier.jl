@testitem "transfer_gauges" begin
    using LinearAlgebra
    using Wannier.AnalyticModels

    # Kane-Mele, trivial phase, under Θ alone: the Kramers pairs on sublattice
    # A and on sublattice B are two targets of the same two bands. The
    # converged B gauge serves as the reference gauge U_ref through which the
    # A gauge is transferred.
    km = KaneMele(; sublattice_potential = 0.5)
    settings = (; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)
    sm(N, target) = SymmetricModel(km, N; target, group = :p1)
    smA6, smB6 = sm(6, :A), sm(6, :B)
    UA6 = localize(smA6; settings...)
    UB6 = localize(smB6; settings...)
    UA6_fbz, Uref6 = reconstruct_gauges(UA6, smA6.constraint), reconstruct_gauges(UB6, smB6.constraint)
    kpts6 = smA6.constraint.kpoint_stars.kpoints_fbz

    # same mesh: the map is exact (no interpolation) and the reference gauge
    # spans the bands, so the transfer reproduces the gauge; the home-cell fraction is
    # below one because the two Kramers pairs sit on different sites
    U, W = transfer_gauges(UA6_fbz, Uref6, kpts6, Uref6, kpts6)
    @test U ≈ UA6_fbz
    @test sum(abs2, W[zero(Wannier.Vec3{Int})]) / 2 < 1
    @test sum(sum(abs2, w) for w in values(W)) ≈ 2 atol = 1.0e-8
    # through itself, the map is the identity at R = 0
    U, W = transfer_gauges(UA6_fbz, UA6_fbz, kpts6, UA6_fbz, kpts6)
    @test W[zero(Wannier.Vec3{Int})] ≈ I
    @test U ≈ UA6_fbz

    # across meshes: the A gauge on 6×6 seeds the A target on 12×12 through
    # the B gauges of both meshes. The start is covariant, near orthonormal
    # (a 6×6 source cell aliases the real-space map) and near the minimum,
    # and the constrained localization from it converges; the Θ-only
    # Kane-Mele landscape has several nearby minima, so the value is only
    # required to be within ten percent of the directly converged one
    smA12, smB12 = sm(12, :A), sm(12, :B)
    UB12 = localize(smB12; settings...)
    Uref12 = reconstruct_gauges(UB12, smB12.constraint)
    U0, info = transfer_gauges(smA12, UA6, smA6, Uref6, Uref12)
    @test info.covariant_move < 0.1
    @test all(0.2 .< info.singular_values .< 1.8)
    @test 0 < info.home_cell_fraction < 1
    @test covariance_residual(U0, smA12) < 1.0e-8
    Ωdirect = spread(smA12, localize(smA12; settings...)).Ω
    @test spread(smA12, U0).Ω < 1.5 * Ωdirect
    res = solve(
        Problem(SymmetricModel(smA12; gauges = U0), MarzariVanderbilt(), SchurLayout(smA12)),
        OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0)
    )
    @test res.converged
    @test spread(smA12, res.solution).Ω < 1.1 * Ωdirect

    # fine to coarse, the coarse mesh being a subset of the fine one: the map is
    # sampled exactly, so the transferred frame is orthonormal and covariant
    Uc, infoc = transfer_gauges(smA6, localize(smA12; settings...), smA12, Uref12, Uref6)
    @test all(abs.(infoc.singular_values .- 1) .< 1.0e-8)
    @test infoc.covariant_move < 1.0e-8
    @test covariance_residual(Uc, smA6) < 1.0e-8
    @test spread(smA6, Uc).Ω < 1.1 * spread(smA6, UA6).Ω

    @test_throws DimensionMismatch transfer_gauges(UA6_fbz, Uref6, kpts6, Uref12[:, :, 1:10], kpts6)
end
