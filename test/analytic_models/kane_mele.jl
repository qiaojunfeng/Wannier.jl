# Synthetic Kane–Mele dataset (src/analytic_models/kane_mele.jl): the full
# symmetry-reduced pipeline (stencil, isym, IBZ overlaps/projections,
# SymmetryConstraint) is generated analytically by the tight-binding builders,
# so every identity below is a machine-precision statement about their
# conventions versus those of the SAWF code.
@testitem "Kane-Mele reconstruction identities" begin
    using Wannier.AnalyticModels
    using LinearAlgebra

    km = KaneMele(; sublattice_potential = 0.5)
    tb = TightBindingModel(km)
    symops = Wannier.AnalyticModels.km_symops(:p3m1)
    actions = Wannier.AnalyticModels.km_orbital_actions(symops)
    data = Wannier.AnalyticModels.kane_mele_symmetry_data(km, 6, symops, :B)
    sm = SymmetricModel(tb, data)
    model, sc, isym = Wannier.Model(sm), sm.constraint, data.isym

    @test isym.spinors
    @test sc.wannier_symmetry.spinors
    @test length(isym.symops) == 12
    @test Wannier.n_kpoints(sc) == 7
    @test Wannier.n_kpoints_fbz(sc) == 36
    @test Wannier.n_bands(model) == 2 && Wannier.n_wannier(model) == 2

    # the orbital actions are symmetries of the Bloch Hamiltonian:
    # S(g,k) K_g[H(k)] S(g,k)† = H(gk)
    for k in data.kpts[1:5], (op, act) in zip(symops, actions)
        kf = Wannier.rotate_kpoint(k, op)
        S = Wannier._tb_symmetry_operator(act, kf)
        Hk = bloch_hamiltonians(tb, [k])[:, :, 1]
        Hk = op.time_reversal ? conj(Hk) : Hk
        Hkf = bloch_hamiltonians(tb, [kf])[:, :, 1]
        @test norm(S * Hk * S' - Hkf) < 1.0e-12
    end

    # the onsite projection is exactly covariant
    @test Wannier.covariance_residual(data.A_ibz, sc) < 1.0e-12

    # exact reconstruction identity: overlaps computed directly from the
    # symmetry-unfolded eigenvectors equal the table-driven reconstruction
    bvecs = Wannier.get_bvectors(model.kneighbors; fractional = true)
    for (ik, k) in enumerate(data.kpts), (ib, b) in enumerate(bvecs)
        ikpb = findfirst(Wannier.isequivalent(k + b), data.kpts)
        Mdirect = data.Csym[ik]' * Wannier._tb_shift_matrix(tb, :centers, k, b) * data.Csym[ikpb]
        @test norm(Mdirect - model.overlaps[:, :, ib, ik]) < 1.0e-10
    end

    # the direct full-mesh Model (eigensolver gauge, unrelated to the unfolded
    # gauge) has the same eigenvalues, invariant spread, and projection spread
    direct = Wannier.Model(tb, [6, 6, 1]; bands = 1:2, projections = 3:4)
    @test isapprox(direct.eigenvalues, model.eigenvalues; atol = 1.0e-10)
    spd = Wannier.spread(direct.kneighbors, direct.overlaps, direct.gauges)
    spr = Wannier.spread(model.kneighbors, model.overlaps, model.gauges)
    @test isapprox(spd.ΩI, spr.ΩI; atol = 1.0e-10)
    @test isapprox(spd.Ω, spr.Ω; atol = 1.0e-8)

    # the IBZ-factorized objective equals the full-mesh spread
    prob = Wannier.Problem(sm, Wannier.Variance(), Wannier.SchurLayout(sm))
    x = Wannier.initial_parameters(sm, prob.layout)
    Ω = Wannier._optimizer_callback(prob)(1.0, zero(x), x)
    Ufull = Wannier.reconstruct_gauges(Wannier.finalize_result(sm, prob.layout, x), sc)
    @test isapprox(Ω, Wannier.spread(model.kneighbors, model.overlaps, Ufull).Ω; atol = 1.0e-10)
end

@testitem "Kane-Mele feasibility outcomes" begin
    using Wannier.AnalyticModels

    isK(k) = all(isapprox.(mod.(k[1:2], 1), 1 / 3; atol = 1.0e-8))
    isΓ(k) = all(isapprox.(mod.(k[1:2], 1), 0; atol = 1.0e-8))
    isM(k) = any(all(isapprox.(mod.(k[1:2], 1), m; atol = 1.0e-8)) for m in ([0.5, 0.0], [0.0, 0.5], [0.5, 0.5]))
    verdict(report) = [all(c.feasible for c in rows) for rows in report]

    # trivial phase (ξ_A = +1: B-like occupied bands): B feasible everywhere,
    # A infeasible exactly at K
    kane_mele = KaneMele(; sublattice_potential = 0.5)
    data = tight_binding_symmetry_data(kane_mele, 6; target = :B)
    sm = SymmetricModel(TightBindingModel(kane_mele), data)
    model = Wannier.Model(sm)
    sc = sm.constraint
    isym = data.isym
    @test all(verdict(Wannier.feasibility_report(sm)))
    U_ibz = Wannier.localize(sm, Wannier.Variance(), Wannier.SchurLayout(sm); max_iter = 500, g_tol = 1.0e-8, show_every = 0)
    U_fbz = Wannier.reconstruct_gauges(U_ibz, sc)
    @test Wannier.covariance_residual(U_ibz, sc) < 1.0e-10
    Ω = Wannier.spread(model.kneighbors, model.overlaps, U_fbz).Ω
    @test 0 < Ω < 1

    kane_mele = KaneMele(; sublattice_potential = 0.5)
    data = tight_binding_symmetry_data(kane_mele, 6; target = :A)
    sm = SymmetricModel(TightBindingModel(kane_mele), data)
    model = Wannier.Model(sm)
    sc = sm.constraint
    isym = data.isym
    v = verdict(Wannier.feasibility_report(sm))
    @test all(v[i] == !isK(isym.kpoints_ibz[i]) for i in 1:Wannier.n_kpoints(sc))

    # topological phase: neither sublattice pair matches at K
    for target in (:A, :B)
        kane_mele = KaneMele(; sublattice_potential = 0.1)
        data = tight_binding_symmetry_data(kane_mele, 6; target)
        sm = SymmetricModel(TightBindingModel(kane_mele), data)
        model = Wannier.Model(sm)
        sc = sm.constraint
        isym = data.isym
        v = verdict(Wannier.feasibility_report(sm))
        @test all(v[i] == !isK(isym.kpoints_ibz[i]) for i in 1:Wannier.n_kpoints(sc))
    end

    # λ_v = 0, p6mm × TR: hexagon-center Kramers pair infeasible at Γ, feasible at M
    kane_mele = KaneMele(; sublattice_potential = 0.0)
    data = tight_binding_symmetry_data(kane_mele, 6; target = :center)
    sm = SymmetricModel(TightBindingModel(kane_mele), data)
    model = Wannier.Model(sm)
    sc = sm.constraint
    isym = data.isym
    @test length(isym.symops) == 24
    v = verdict(Wannier.feasibility_report(sm))
    @test all(v[i] == !isΓ(isym.kpoints_ibz[i]) for i in 1:Wannier.n_kpoints(sc))
    @test any(isM(isym.kpoints_ibz[i]) && v[i] for i in 1:Wannier.n_kpoints(sc))
    @test_throws ArgumentError SymmetricModel(KaneMele(; sublattice_potential = 0.0), 6; target = :A)
end

@testitem "Kane-Mele spread growth on K-free meshes" begin
    using Wannier.AnalyticModels

    function sawf_spread(N; λ_v, target)
        sm = SymmetricModel(KaneMele(; sublattice_potential = λ_v), N; target)
        model = Wannier.Model(sm)
        sc = sm.constraint
        @test all(c.feasible for k in Wannier.feasibility_report(sm) for c in k)
        U_fbz = Wannier.reconstruct_gauges(Wannier.localize(sm, Wannier.Variance(), Wannier.SchurLayout(sm); max_iter = 1000, g_tol = 1.0e-8, show_every = 0), sc)
        return Wannier.spread(model.kneighbors, model.overlaps, U_fbz).Ω
    end

    # meshes with 3 ∤ N do not sample K, so the pointwise test passes for the
    # topological A target; its constrained spread then keeps growing, while the
    # trivial B target converges
    Ωtopo = [sawf_spread(N; λ_v = 0.1, target = :A) for N in (4, 8)]
    Ωtriv = [sawf_spread(N; λ_v = 0.5, target = :B) for N in (4, 8)]
    @test Ωtopo[2] > 1.2 * Ωtopo[1]
    # the obstructed target must grow faster than the trivial finite-difference drift
    @test Ωtopo[2] / Ωtopo[1] > 1.1 * Ωtriv[2] / Ωtriv[1]
end

@testitem "Kane-Mele time-reversal-only obstruction" begin
    using Wannier.AnalyticModels

    sawf(N; λ_v, group) = begin
        sm = SymmetricModel(KaneMele(; sublattice_potential = λ_v), N; target = :B, group)
        model = Wannier.Model(sm)
        sc = sm.constraint
        @test all(c.feasible for k in Wannier.feasibility_report(sm) for c in k)
        U_ibz = Wannier.localize(sm, Wannier.Variance(), Wannier.SchurLayout(sm); max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)
        U_fbz = Wannier.reconstruct_gauges(U_ibz, sc)
        @test Wannier.covariance_residual(U_ibz, sc) < 1.0e-10
        Wannier.spread(model.kneighbors, model.overlaps, U_fbz).Ω
    end
    # only Kramers degeneracy is enforced: every target passes pointwise
    Ωtopo = [sawf(N; λ_v = 0.1, group = :p1) for N in (6, 12, 18)]
    Ωtriv = [sawf(N; λ_v = 0.5, group = :p1) for N in (6, 12, 18)]
    Ωmirror = sawf(12; λ_v = 0.1, group = :pm)
    # the coarse-mesh drift is common to both phases (6 -> 12); beyond that the
    # Z2 phase keeps growing under a TR-symmetric constraint while the trivial
    # one saturates (reference values 0.092 vs 0.021 for 12 -> 18)
    @test Ωtopo[3] - Ωtopo[2] > 3 * (Ωtriv[3] - Ωtriv[2])
    # the obstructed landscape has several local minima; the mirror-constrained
    # value is of the same (growing) magnitude as the TR-only one
    @test 0.8 * Ωtopo[2] < Ωmirror < 1.25 * Ωtopo[2]
    # a TR-broken smooth start localizes the Z2 phase below the constrained value
    using Random
    Random.seed!(20260916)   # parallel transport / L-BFGS may consume the global RNG
    model = Wannier.Model(SymmetricModel(KaneMele(; sublattice_potential = 0.1), 12; target = :A, group = :p1))
    U0 = Wannier.localize(model, Wannier.ParallelTransport())
    started = Wannier.Model(model, model.kneighbors, model.overlaps, U0)
    U = Wannier.localize(started; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)
    @test Wannier.spread(model.kneighbors, model.overlaps, U).Ω < 0.8 * Ωtopo[2]
end
