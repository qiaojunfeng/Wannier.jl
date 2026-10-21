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
    basis = Wannier.AnalyticModels.km_basis_symmetry(km, symops)
    sm = SymmetricModel(km, 6; target = :B, group = :p3m1)
    model, sc = Wannier.Model(sm), sm.constraint
    states = Wannier._tb_reconstructed_states(tb, basis, IrreducibleKpoints([6, 6, 1], symops), 1:2)

    @test isspinor(sm) && isspinor(sc)
    @test symmetry_operations(sm) == symops
    @test Wannier.n_kpoints(sc) == 7
    @test Wannier.n_kpoints_fbz(sc) == 36
    @test Wannier.n_bands(model) == 2 && Wannier.n_wannier(model) == 2

    # the basis symmetry is a symmetry of the Bloch Hamiltonian:
    # S(g,k) K_g[H(k)] S(g,k)† = H(gk)
    for k in states.kpts[1:5], (ig, op) in enumerate(symops)
        kf = Wannier.rotate_kpoint(k, op)
        S = Wannier._tb_symmetry_operator(basis, ig, kf)
        Hk = bloch_hamiltonians(tb, [k])[:, :, 1]
        Hk = op.time_reversal ? conj(Hk) : Hk
        Hkf = bloch_hamiltonians(tb, [kf])[:, :, 1]
        @test norm(S * Hk * S' - Hkf) < 1.0e-12
    end

    # the onsite projection is exactly covariant
    A_ibz = Wannier._tb_ibz_projections(tb, 3:4, states)
    @test Wannier.covariance_residual(A_ibz, sc) < 1.0e-12

    # exact reconstruction identity: overlaps computed directly from the
    # reconstructed states `Csym` equal the table-driven `reconstruct_overlaps`
    bvecs = Wannier.bvectors(model.kneighbors; fractional = true)
    for (ik, k) in enumerate(states.kpts), (ib, b) in enumerate(bvecs)
        ikpb = findfirst(Wannier.isequivalent(k + b), states.kpts)
        Mdirect = states.Csym[ik]' * Wannier._tb_shift_matrix(tb, :centers, k, b) * states.Csym[ikpb]
        @test norm(Mdirect - model.overlaps[:, :, ib, ik]) < 1.0e-10
    end

    # the direct full-mesh Model (eigensolver gauge, unrelated to the
    # reconstructed gauge) has the same eigenvalues, invariant spread, and
    # projection spread
    direct = Wannier.Model(tb, [6, 6, 1]; bands = 1:2, projections = 3:4)
    @test isapprox(direct.eigenvalues, model.eigenvalues; atol = 1.0e-10)
    spd = Wannier.spread(direct.kneighbors, direct.overlaps, direct.gauges)
    spr = Wannier.spread(model.kneighbors, model.overlaps, model.gauges)
    @test isapprox(spd.ΩI, spr.ΩI; atol = 1.0e-10)
    @test isapprox(spd.Ω, spr.Ω; atol = 1.0e-8)

    # the IBZ-factorized objective equals the full-mesh spread
    prob = Wannier.Problem(sm, Wannier.MarzariVanderbilt(), Wannier.SchurLayout(sm))
    x = Wannier.initial_variables(sm, prob.layout)
    Ω = objective_and_gradient!(zero(x), prob, x)
    Ufull = Wannier.reconstruct_gauges(Wannier.finalize_result(sm, prob.layout, x), sc)
    @test isapprox(Ω, Wannier.spread(model.kneighbors, model.overlaps, Ufull).Ω; atol = 1.0e-10)
end

# The hand-built (W, u) pairs of `km_pointgroup`: each SU(2) lift u must
# rotate the Pauli vector by the proper part of W, the lifts must close up to
# the double-group sign, and every group × {E, Θ} must be a symmetry of the
# Bloch Hamiltonian on the whole mesh.
@testitem "Kane-Mele symmetry operations" begin
    using Wannier.AnalyticModels
    using LinearAlgebra

    σ = (ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1])
    lattice = Wannier.AnalyticModels.km_lattice(KaneMele())
    orders = (p6mm = 12, p3m1 = 6, pm = 2, p1 = 1)
    for (group, order) in pairs(orders)
        pg = Wannier.AnalyticModels.km_pointgroup(group)
        @test length(pg) == order
        for (W, u) in pg
            @test u * u' ≈ I && det(u) ≈ 1
            W_cart = lattice * W / lattice
            @test W_cart' * W_cart ≈ I
            R = det(W_cart) * W_cart   # proper part; a mirror lifts as C2 about its normal
            for j in 1:3
                @test u * σ[j] * u' ≈ sum(R[i, j] * σ[i] for i in 1:3)
            end
        end
        for (Wa, ua) in pg, (Wb, ub) in pg
            _, uc = pg[findfirst(o -> o[1] == Wa * Wb, pg)]
            @test ua * ub ≈ uc || ua * ub ≈ -uc
        end
    end

    kpoints = Wannier.uniform_kpoints([6, 6, 1])
    residual(km, group) = begin
        tb = TightBindingModel(km)
        symops = Wannier.AnalyticModels.km_symops(group)
        basis = Wannier.AnalyticModels.km_basis_symmetry(km, symops)
        H = bloch_hamiltonians(tb, kpoints)
        maximum(Iterators.product(eachindex(kpoints), symops)) do (ik, op)
            kf = Wannier.rotate_kpoint(kpoints[ik], op)
            S = Wannier._tb_symmetry_operator(basis, op.ig, kf)
            Hk = op.time_reversal ? conj(H[:, :, ik]) : H[:, :, ik]
            norm(S * Hk * S' - bloch_hamiltonians(tb, [kf])[:, :, 1])
        end
    end
    @test residual(KaneMele(; sublattice_potential = 0.0), :p6mm) < 1.0e-12
    for group in (:p3m1, :pm, :p1)
        @test residual(KaneMele(; sublattice_potential = 0.5), group) < 1.0e-12
    end
    # the check has teeth: C6 swaps A and B, so λ_v ≠ 0 breaks p6mm
    @test residual(KaneMele(; sublattice_potential = 0.5), :p6mm) > 0.1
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
    sm = SymmetricModel(kane_mele, 6; target = :B)
    model = Wannier.Model(sm)
    sc = sm.constraint
    @test all(verdict(Wannier.wannier_feasibility(sm)))
    U_ibz = Wannier.localize(sm, Wannier.MarzariVanderbilt(), Wannier.SchurLayout(sm); max_iter = 500, g_tol = 1.0e-8, show_every = 0)
    U_fbz = Wannier.reconstruct_gauges(U_ibz, sc)
    @test Wannier.covariance_residual(U_ibz, sc) < 1.0e-10
    Ω = Wannier.spread(model.kneighbors, model.overlaps, U_fbz).Ω
    @test 0 < Ω < 1

    kane_mele = KaneMele(; sublattice_potential = 0.5)
    sm = SymmetricModel(kane_mele, 6; target = :A)
    model = Wannier.Model(sm)
    sc = sm.constraint
    v = verdict(Wannier.wannier_feasibility(sm))
    @test all(v[i] == !isK(Wannier.kpoints(sm)[i]) for i in 1:Wannier.n_kpoints(sc))

    # topological phase: neither sublattice pair matches at K
    for target in (:A, :B)
        kane_mele = KaneMele(; sublattice_potential = 0.1)
        sm = SymmetricModel(kane_mele, 6; target)
        model = Wannier.Model(sm)
        sc = sm.constraint
        v = verdict(Wannier.wannier_feasibility(sm))
        @test all(v[i] == !isK(Wannier.kpoints(sm)[i]) for i in 1:Wannier.n_kpoints(sc))
    end

    # λ_v = 0, p6mm × TR: hexagon-center Kramers pair infeasible at Γ, feasible at M
    kane_mele = KaneMele(; sublattice_potential = 0.0)
    sm = SymmetricModel(kane_mele, 6; target = :center)
    model = Wannier.Model(sm)
    sc = sm.constraint
    @test n_symmetry_operations(sm) == 24
    v = verdict(Wannier.wannier_feasibility(sm))
    @test all(v[i] == !isΓ(Wannier.kpoints(sm)[i]) for i in 1:Wannier.n_kpoints(sc))
    @test any(isM(Wannier.kpoints(sm)[i]) && v[i] for i in 1:Wannier.n_kpoints(sc))
    @test_throws ArgumentError SymmetricModel(KaneMele(; sublattice_potential = 0.0), 6; target = :A)
end

@testitem "Kane-Mele spread growth on K-free meshes" begin
    using Wannier.AnalyticModels

    function sawf_spread(N; λ_v, target)
        sm = SymmetricModel(KaneMele(; sublattice_potential = λ_v), N; target)
        model = Wannier.Model(sm)
        sc = sm.constraint
        @test all(c.feasible for k in Wannier.wannier_feasibility(sm) for c in k)
        U_fbz = Wannier.reconstruct_gauges(Wannier.localize(sm, Wannier.MarzariVanderbilt(), Wannier.SchurLayout(sm); max_iter = 1000, g_tol = 1.0e-8, show_every = 0), sc)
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
        @test all(c.feasible for k in Wannier.wannier_feasibility(sm) for c in k)
        U_ibz = Wannier.localize(sm, Wannier.MarzariVanderbilt(), Wannier.SchurLayout(sm); max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)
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
    started = Wannier.Model(model; gauges = U0)
    U = Wannier.localize(started; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)
    @test Wannier.spread(model.kneighbors, model.overlaps, U).Ω < 0.8 * Ωtopo[2]
end
