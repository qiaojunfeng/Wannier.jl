@testitem "SymmetricModel: IBZ data and full-mesh reconstruction" begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, isym, centers)

    Mi = read_mmn(dataset"Si2_hse/Si2.immn").M
    Ai = Wannier.lowdin_orthonormalize(Wannier.project_covariant(read_amn(dataset"Si2_hse/Si2.iamn").A, sc))
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    win = read_win(dataset"Si2_hse/Si2.win")
    frozen = first(Wannier.disentanglement_states(Ei; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    crystal = Crystal(win["unit_cell_cart"], win["atoms_frac"])
    sm = SymmetricModel(crystal, sc, Mi, Ai, Ei, frozen, trues(size(frozen)))
    @test sm.constraint.neighbor_stars.kstencil === kneighbors.kstencil
    @test sc.kpoint_stars.kpoints_fbz == kneighbors.kpoints

    # the full-mesh model and its restriction to the IBZ
    model = Wannier.Model(sm)
    @test Wannier.n_kpoints(model) == Wannier.n_kpoints_fbz(sc)
    @test Wannier.n_kpoints_fbz(model) == Wannier.n_kpoints_fbz(sm)
    @test model.overlaps ≈ Wannier.reconstruct_overlaps(Mi, sc)
    @test model.gauges ≈ Wannier.reconstruct_gauges(Ai, sc)
    @test all(model.frozen_states[:, ikf] == frozen[:, first(sc.kpoint_stars.fbz2ibz[ikf])] for ikf in 1:Wannier.n_kpoints_fbz(sc))
    back = SymmetricModel(model, sc)
    for f in (:overlaps, :gauges, :eigenvalues, :frozen_states, :included_states)
        @test getfield(back, f) ≈ getfield(sm, f)
    end
    @test Wannier.kpoints(back) == Wannier.kpoints(sm)
    @test_throws DimensionMismatch SymmetricModel(crystal, sc, Mi, Ai, Ei[:, 1:(end - 1)], frozen, trues(size(frozen)))
    # a model on a stencil the constraint was not built on is refused
    other = KSpaceStencil(reciprocal_lattice(kneighbors), kgrid(kneighbors), kneighbors.kstencil.bvectors[end:-1:1], kneighbors.kstencil.bweights)
    other_model = Wannier.Model(model, KpointNeighbors(other, kneighbors.kpoints), model.overlaps)
    @test_throws ArgumentError SymmetricModel(other_model, sc)

    # the IBZ spread is the full-mesh spread of the reconstructed gauge, up to
    # the representation noise of the isym data (as for the objective, cf.
    # "factorized equals fullmesh")
    U_ibz = Wannier.project_covariant(Ai, sc)
    Ω_ibz = spread(sm, U_ibz)
    Ω_fbz = spread(model, Wannier.reconstruct_gauges(U_ibz, sc))
    for f in (:Ω, :ΩI, :ΩOD, :ΩD, :Ωtilde, :ω)
        @test isapprox(getfield(Ω_ibz, f), getfield(Ω_fbz, f); rtol = 1.0e-6, atol = 1.0e-8)
    end
    @test maximum(norm, Ω_ibz.r - Ω_fbz.r) < 1.0e-6
    @test spread(sm).Ω ≈ Ω_ibz.Ω
    r0 = [c + Wannier.Vec3(0.1, 0.0, 0.0) for c in Ω_fbz.r]
    obj = CenteredVariance(r0, 2.0)
    @test isapprox(
        spread(sm, obj, U_ibz).Ωt, spread(model, obj, Wannier.reconstruct_gauges(U_ibz, sc)).Ωt;
        rtol = 1.0e-6,
    )

    # and it is what `localize` reports
    U_opt = localize(sm; max_iter = 3)
    @test size(U_opt) == (Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints(sc))
    @test isapprox(
        spread(sm, U_opt).Ω, spread(model, Wannier.reconstruct_gauges(U_opt, sc)).Ω; rtol = 1.0e-6
    )

    # disentanglement states selected on the IBZ
    sm2 = SymmetricModel(crystal, sc, Mi, Ai, Ei, falses(size(frozen)), trues(size(frozen)))
    Wannier.set_disentanglement_states!(sm2; dis_froz_max = get(win, "dis_froz_max", -Inf))
    @test sm2.frozen_states == frozen
end
