# Restriction of a SymmetryConstraint to a subgroup (src/symmetry/subgroup.jl):
# the derived little-group representations against a direct construction,
# covariance of the full-group gauges under the subgroup, and the control
# calculations it enables.
@testitem "subgroup constraint of the lattice Dirac model" begin
    using LinearAlgebra, Random
    using Wannier.AnalyticModels
    const AM = Wannier.AnalyticModels

    # the trivial phase: the even pair is feasible under the whole group, so
    # the group's starting gauge is a unitary one at every kpoint (in the
    # strong Z₂ phase the covariant projection vanishes at Γ)
    qhz = QiHughesZhang(; mass = -4.0)
    N = 4
    sm_G = SymmetricModel(qhz, N; group = Symbol("Pm-3m"))
    G = symmetry_operations(sm_G)
    @test length(G) == 96
    # time reversal alone: the identity with and without Θ
    theta = findall(op -> op.W == I, G)
    @test length(theta) == 2
    sc_H = SymmetryConstraint(sm_G.constraint, theta)
    @test n_symmetry_operations(sc_H) == 2
    @test all(op.ig == i for (i, op) in enumerate(symmetry_operations(sc_H)))
    @test Wannier.n_kpoints(sc_H) == 36
    @test Wannier.n_kpoints_fbz(sc_H) == N^3

    # the derived d_H(ĥ, kf) are those of the reconstructed states ψ(kf) = ĝ₀ψ(ki)
    tb = TightBindingModel(qhz)
    basis = AM.qhz_basis_symmetry(qhz, AM.qhz_symops(Symbol("Pm-3m")))
    ibz_G = IrreducibleKpoints([N, N, N], G)
    @test ibz_G.kpoints == Wannier.kpoints(sm_G)
    states = Wannier._tb_reconstructed_states(tb, basis, ibz_G, 1:2)
    bloch_H = sc_H.bloch_symmetry
    for (jki, ikf) in enumerate(sc_H.kpoint_stars.ibz2fbz)
        kf = sc_H.kpoint_stars.kpoints_fbz[ikf]
        C = states.Csym[ikf]
        for (jh, ih) in enumerate(bloch_H.littlegroup_ops[jki])
            op = G[theta[ih]]
            d_ref = C' * Wannier._tb_symmetry_operator(basis, op.ig, kf) * Wannier._kconj(C, op.time_reversal)
            @test isapprox(bloch_H.littlegroup_d[jki][jh], d_ref; atol = 1.0e-10)
        end
    end

    # a gauge covariant under the group is covariant under the subgroup
    U_fbz = reconstruct_gauges(Wannier._initial_U_ibz(sm_G), sm_G.constraint)
    U_H = extract_ibz_gauges(U_fbz, sc_H)
    @test covariance_residual(U_H, sc_H) < 1.0e-10

    # the restricted model: the band gauge of the subgroup's star members
    # differs from the group's by a little-group rotation, so the group's
    # full-mesh gauge is not the subgroup reconstruction of its IBZ slice,
    # while every quantity of the gauge agrees between the two models
    sm_H = SymmetricModel(sm_G, theta)
    @test reconstruction_residual(U_fbz, U_H, sc_H) > 0.1
    @test sm_H.gauges ≈ U_H
    model_G = Wannier.Model(sm_G)
    @test isapprox(spread(sm_H, U_H).Ω, spread(model_G, U_fbz).Ω; atol = 1.0e-10)
    @test isapprox(quartic_energy(sm_H, U_H).Q4, quartic_energy(model_G, U_fbz).Q4; atol = 1.0e-10)
    U_H_fbz = reconstruct_gauges(U_H, sc_H)
    @test isapprox(spread(Wannier.Model(sm_H), U_H_fbz).Ω, spread(model_G, U_fbz).Ω; atol = 1.0e-10)

    # it agrees with the direct Θ-only construction: same irreducible
    # kpoints, same characters, same feasibility verdict, same minimum
    sm_direct = SymmetricModel(qhz, N)
    @test Wannier.kpoints(sm_H) == Wannier.kpoints(sm_direct)
    @test Wannier.n_bands(sm_H) == 2 && Wannier.n_wannier(sm_H) == 2
    for jki in 1:Wannier.n_kpoints(sm_H)
        @test sm_H.constraint.bloch_symmetry.littlegroup_ops[jki] == sm_direct.constraint.bloch_symmetry.littlegroup_ops[jki]
        for (dH, dD) in zip(sm_H.constraint.bloch_symmetry.littlegroup_d[jki], sm_direct.constraint.bloch_symmetry.littlegroup_d[jki])
            @test isapprox(tr(dH), tr(dD); atol = 1.0e-8)
        end
    end
    verdict(sm) = [all(c.feasible for c in rows) for rows in Wannier.wannier_feasibility(sm)]
    @test verdict(sm_H) == verdict(sm_direct)
    @test all(verdict(sm_G))
    # the Kramers-paired spread of the two constructions reaches the same minimum
    Ω_H = spread(sm_H, localize(sm_H; max_iter = 500, g_tol = 1.0e-8, show_every = 0)).Ω
    Ω_D = spread(sm_direct, localize(sm_direct; max_iter = 500, g_tol = 1.0e-8, show_every = 0)).Ω
    @test isapprox(Ω_H, Ω_D; rtol = 1.0e-6)

    # the strong Z₂ phase: under Θ alone the even pair passes everywhere
    # although the group rejects it at Γ, and the subgroup {E, P} × {E, Θ}
    # reproduces the verdict of the direct inversion build
    topo = QiHughesZhang()
    sm_topo = SymmetricModel(topo, N; group = Symbol("Pm-3m"))
    @test !all(verdict(sm_topo))
    @test verdict(SymmetricModel(sm_topo, theta)) == verdict(SymmetricModel(topo, N))
    @test all(verdict(SymmetricModel(sm_topo, theta)))
    inv_theta = findall(op -> op.W == I || op.W == -I, G)
    @test length(inv_theta) == 4
    sm_PT = SymmetricModel(sm_topo, inv_theta)
    @test n_symmetry_operations(sm_PT) == 4
    @test verdict(sm_PT) == verdict(SymmetricModel(topo, N; group = Symbol("P-1")))
    unitary = findall(op -> !op.time_reversal, G)
    @test n_symmetry_operations(SymmetryConstraint(sm_G.constraint, unitary)) == 48

    # not a subgroup
    @test_throws ArgumentError SymmetryConstraint(sm_G.constraint, [theta[2]])          # no identity
    @test_throws ArgumentError SymmetryConstraint(sm_G.constraint, [theta; inv_theta[2]])  # not closed
    @test_throws ArgumentError SymmetryConstraint(sm_G.constraint, [0, 1])
end

@testitem "subgroup constraint on Si2_hse" setup = [Si2HSE] begin
    using LinearAlgebra, WannierIO
    using Wannier.Datasets
    (; kneighbors, centers, sc) = Si2HSE
    G = symmetry_operations(sc)
    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    win = read_win(dataset"Si2_hse/Si2.win")
    Ef = Wannier.reconstruct_eigenvalues(Ei, sc)
    frozen = first(Wannier.disentanglement_states(Ef; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    model = Wannier.Model(
        Crystal(win["unit_cell_cart"], win["atoms_frac"]), kneighbors,
        Wannier.reconstruct_overlaps(mmn_i.M, sc),
        Wannier.reconstruct_gauges(Wannier.project_covariant(Ai, sc), sc), Ef, frozen,
    )
    sm = SymmetricModel(model, sc)
    # the subgroup generated by inversion and time reversal of the diamond group
    sub = findall(op -> (op.W == I || op.W == -I) && all(iszero, op.v), G)
    sm_sub = SymmetricModel(sm, sub)
    @test n_symmetry_operations(sm_sub) == length(sub)
    @test Wannier.n_kpoints(sm_sub) > Wannier.n_kpoints(sm)
    @test Wannier.n_kpoints_fbz(sm_sub) == Wannier.n_kpoints_fbz(sm)
    # the full-group starting gauge is covariant under the subgroup to the data floor
    @test covariance_residual(Wannier._initial_U_ibz(sm_sub), sm_sub.constraint) < 1.0e-6
    # the starting gauge has the same spread through either model, to the
    # symmetry noise of the .isym representations (about 1e-7 relative)
    @test isapprox(spread(sm_sub).Ω, spread(sm).Ω; rtol = 1.0e-6)
    # the restricted model localizes, and its IBZ spread agrees with its own
    # full mesh as well as the group's does with its full mesh
    mismatch(sm) = begin
        U_ibz = localize(sm; max_iter = 3, show_every = 0)
        U_fbz = reconstruct_gauges(U_ibz, sm.constraint)
        Ω = spread(sm, U_ibz).Ω
        (; Ω, rel = abs(Ω - spread(Wannier.Model(sm), U_fbz).Ω) / Ω)
    end
    m_sub, m_G = mismatch(sm_sub), mismatch(sm)
    @test m_sub.Ω < spread(sm_sub).Ω
    @test m_sub.rel < 1.0e-8
    @test m_G.rel < 1.0e-8
end
