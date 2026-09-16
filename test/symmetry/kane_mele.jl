# Synthetic Kane–Mele dataset: the full symmetry-reduced pipeline
# (stencil, isym, IBZ overlaps/projections, SymmetryConstraint) is generated
# analytically, so every identity below is a machine-precision statement about
# the conventions of `kane_mele_ibz_data` versus those of the SAWF code.
@testitem "Kane-Mele reconstruction identities" begin
    using LinearAlgebra
    using Wannier: kane_mele_ibz_data, kane_mele_direct_overlaps, KaneMeleModel

    km = KaneMeleModel(; λ_v = 0.5)
    data = kane_mele_ibz_data(km, 6, :p3m1, :B)
    model, sm, sc, isym = Wannier._km_assemble(km, data)

    @test isym.spinors
    @test length(isym.symops) == 12
    @test sc.nk_ibz == 7
    @test sc.nk_fbz == 36
    @test Wannier.n_bands(model) == 2 && Wannier.n_wannier(model) == 2

    # the symmetry operators are symmetries of the Bloch Hamiltonian
    hops = Wannier._km_hoppings(km)
    for k in data.kpts[1:5], op in isym.symops
        kf = Wannier.rotate_kpoint(k, op)
        S = Wannier._km_symmetry_operator(op, k, kf)
        Hk = Matrix(Wannier._km_hamiltonian(hops, k))
        Hk = op.time_reversal ? conj(Hk) : Hk
        @test norm(S * Hk * S' - Matrix(Wannier._km_hamiltonian(hops, kf))) < 1.0e-12
    end

    # the onsite projection is exactly covariant
    @test Wannier.covariance_residual(data.A_ibz, sc) < 1.0e-12

    # exact reconstruction identity: overlaps and gauges computed directly from
    # the symmetry-unfolded eigenvectors equal the table-driven reconstruction
    Ms, As = kane_mele_direct_overlaps(data, model.kstencil; C = data.Csym)
    @test norm(Ms - model.overlaps) < 1.0e-10
    @test norm(Wannier.reconstruct_gauges(data.A_ibz, sc) - As) < 1.0e-10

    # against independently diagonalized eigenvectors (an unrelated gauge) the
    # invariant spread and the spread of the projection gauge must agree
    Md, Ad = kane_mele_direct_overlaps(data, model.kstencil)
    spd = Wannier.spread(model.kstencil, Md, Wannier.lowdin_orthonormalize(Ad))
    spr = Wannier.spread(model.kstencil, model.overlaps, model.gauges)
    @test isapprox(spd.ΩI, spr.ΩI; atol = 1.0e-10)
    @test isapprox(spd.Ω, spr.Ω; atol = 1.0e-8)

    # the transport (IBZ-factorized) objective equals the full-mesh spread
    prob = Wannier.Problem(Wannier.Variance(), sm, Wannier.SchurLayout())
    x = Wannier.initial_parameters(prob.layout, sm)
    Ω = Wannier._optimizer_callback(prob)(1.0, zero(x), x)
    Ufull, _ = Wannier.finalize_result(prob.layout, x, sm)
    @test isapprox(Ω, Wannier.spread(model.kstencil, model.overlaps, Ufull).Ω; atol = 1.0e-10)
end

@testitem "Kane-Mele feasibility outcomes" begin
    using Wannier: kane_mele_symmetric_model

    isK(k) = all(isapprox.(mod.(k[1:2], 1), 1 / 3; atol = 1.0e-8))
    isΓ(k) = all(isapprox.(mod.(k[1:2], 1), 0; atol = 1.0e-8))
    isM(k) = any(all(isapprox.(mod.(k[1:2], 1), m; atol = 1.0e-8)) for m in ([0.5, 0.0], [0.0, 0.5], [0.5, 0.5]))
    verdict(report) = [all(c.feasible for c in rows) for rows in report]

    # trivial phase (ξ_A = +1: B-like occupied bands): B feasible everywhere,
    # A infeasible exactly at K
    model, sm, sc, isym = kane_mele_symmetric_model(6; λ_v = 0.5, target = :B)
    @test all(verdict(Wannier.feasibility_report(sm)))
    U_fbz, U_ibz = Wannier.localize(Wannier.Variance(), sm, Wannier.SchurLayout(); max_iter = 500, g_tol = 1.0e-8)
    @test Wannier.covariance_residual(U_ibz, sc) < 1.0e-10
    Ω = Wannier.spread(model.kstencil, model.overlaps, U_fbz).Ω
    @test 0 < Ω < 1

    model, sm, sc, isym = kane_mele_symmetric_model(6; λ_v = 0.5, target = :A)
    v = verdict(Wannier.feasibility_report(sm))
    @test all(v[i] == !isK(isym.kpoints_ibz[i]) for i in 1:sc.nk_ibz)

    # topological phase: neither sublattice pair matches at K
    for target in (:A, :B)
        model, sm, sc, isym = kane_mele_symmetric_model(6; λ_v = 0.1, target)
        v = verdict(Wannier.feasibility_report(sm))
        @test all(v[i] == !isK(isym.kpoints_ibz[i]) for i in 1:sc.nk_ibz)
    end

    # λ_v = 0, p6mm × TR: hexagon-center Kramers pair infeasible at Γ, feasible at M
    model, sm, sc, isym = kane_mele_symmetric_model(6; λ_v = 0.0, target = :center)
    @test length(isym.symops) == 24
    v = verdict(Wannier.feasibility_report(sm))
    @test all(v[i] == !isΓ(isym.kpoints_ibz[i]) for i in 1:sc.nk_ibz)
    @test any(isM(isym.kpoints_ibz[i]) && v[i] for i in 1:sc.nk_ibz)
    @test_throws ArgumentError kane_mele_symmetric_model(6; λ_v = 0.0, target = :A)
end

@testitem "Kane-Mele spread growth on K-free meshes" begin
    using Wannier: kane_mele_symmetric_model

    function sawf_spread(N; λ_v, target)
        model, sm, sc, _ = kane_mele_symmetric_model(N; λ_v, target)
        @test all(c.feasible for k in Wannier.feasibility_report(sm) for c in k)
        U_fbz, _ = Wannier.localize(Wannier.Variance(), sm, Wannier.SchurLayout(); max_iter = 1000, g_tol = 1.0e-8)
        return Wannier.spread(model.kstencil, model.overlaps, U_fbz).Ω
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
    using Wannier: kane_mele_symmetric_model

    sawf(N; λ_v, group) = begin
        model, sm, sc, _ = kane_mele_symmetric_model(N; λ_v, target = :B, group)
        @test all(c.feasible for k in Wannier.feasibility_report(sm) for c in k)
        U_fbz, U_ibz = Wannier.localize(Wannier.Variance(), sm, Wannier.SchurLayout(); max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0)
        @test Wannier.covariance_residual(U_ibz, sc) < 1.0e-10
        Wannier.spread(model.kstencil, model.overlaps, U_fbz).Ω
    end
    # only Kramers degeneracy is enforced: every target passes pointwise
    Ωtopo = [sawf(N; λ_v = 0.1, group = :p1) for N in (6, 12, 18)]
    Ωtriv = [sawf(N; λ_v = 0.5, group = :p1) for N in (6, 12, 18)]
    Ωmirror = sawf(12; λ_v = 0.1, group = :pm)
    # the coarse-mesh drift is common to both phases (6 -> 12); beyond that the
    # Z2 phase keeps growing under a TR-symmetric constraint while the trivial
    # one saturates (reference values 0.092 vs 0.021 for 12 -> 18)
    @test Ωtopo[3] - Ωtopo[2] > 3 * (Ωtriv[3] - Ωtriv[2])
    @test isapprox(Ωmirror, Ωtopo[2]; rtol = 1.0e-6)
    # a TR-broken smooth start localizes the Z2 phase below the constrained value
    using Random
    Random.seed!(20260916)   # parallel transport / L-BFGS may consume the global RNG
    model, _, _, _ = kane_mele_symmetric_model(12; λ_v = 0.1, target = :A, group = :p1)
    U0 = Wannier.localize(Wannier.ParallelTransport(), model)
    started = Wannier.Model(model, model.kstencil, model.overlaps, U0)
    U = Wannier.localize(started; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0)
    @test Wannier.spread(model.kstencil, model.overlaps, U).Ω < 0.8 * Ωtopo[2]
end
