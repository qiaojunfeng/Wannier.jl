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
    sc = Wannier.SymmetryConstraint(kneighbors, BlochSymmetry(isym), WannierSymmetry(isym, centers))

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
    other_model = Wannier.Model(model; kneighbors = KpointNeighbors(other, kneighbors.kpoints))
    @test_throws ArgumentError SymmetricModel(other_model, sc)

    # the IBZ spread is the full-mesh spread of the reconstructed gauge, up to
    # the representation noise of the `.isym` data (as for the objective, cf.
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
        spread(sm, obj, U_ibz).Ωtotal, spread(model, obj, Wannier.reconstruct_gauges(U_ibz, sc)).Ωtotal;
        rtol = 1.0e-6,
    )

    # and it is what `localize` reports
    U_opt = localize(sm; max_iter = 3, show_every = 0)
    @test size(U_opt) == (Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints(sc))
    @test isapprox(
        spread(sm, U_opt).Ω, spread(model, Wannier.reconstruct_gauges(U_opt, sc)).Ω; rtol = 1.0e-6
    )

    # disentanglement states selected on the IBZ
    sm2 = SymmetricModel(crystal, sc, Mi, Ai, Ei, falses(size(frozen)), trues(size(frozen)))
    Wannier.set_disentanglement_states!(sm2; dis_froz_max = get(win, "dis_froz_max", -Inf))
    @test sm2.frozen_states == frozen
end

@testitem "included states on the IBZ" begin
    using Wannier.Datasets

    mktempdir() do directory
        prefix = joinpath(directory, "Si2")
        for (extension, source) in Dict(
                "nnkp" => dataset"Si2_hse/outputs/Si2.nnkp", "isym" => dataset"Si2_hse/Si2.isym",
                "ieig" => dataset"Si2_hse/Si2.ieig", "immn" => dataset"Si2_hse/Si2.immn",
                "iamn" => dataset"Si2_hse/Si2.iamn", "win" => dataset"Si2_hse/Si2.win",
            )
            symlink(source, "$prefix.$extension")
        end
        sm = read_w90_ibz(prefix)
        sm.frozen_states .= false
        sm.frozen_states[1:4, :] .= true
        model, sc = Wannier.Model(sm), sm.constraint
        E = model.eigenvalues
        nb, nw = n_bands(model), n_wannier(model)
        with_mask(included) = Wannier.Model(model; eigenvalues = E, included_states = included)

        # excluding one state of a degenerate multiplet at an IBZ kpoint is rejected
        ik = sc.kpoint_stars.ibz2fbz[1]
        ib = findfirst(i -> i > 4 && abs(E[i, ik] - E[i + 1, ik]) < 1.0e-4, 1:(nb - 1))
        included = trues(nb, n_kpoints(model))
        included[ib + 1, ik] = false
        @test_throws ArgumentError Wannier.SymmetricModel(with_mask(included), sc)
        # and so is the same cut edited in place, once localization allocates its workspace
        edited = deepcopy(sm)
        edited.included_states[ib + 1, 1] = false
        @test_throws ArgumentError Wannier.Problem(
            edited, Wannier.Variance(), Wannier.SymmetricXYLayout()
        )

        # excluding whole multiplets is accepted, and the gauge keeps them empty
        included = trues(nb, n_kpoints(model))
        for k in axes(E, 2)
            # the highest gap above the Wannier count: exclude every state above it
            top = findlast(i -> i >= nw && E[i + 1, k] - E[i, k] > 1.0e-3, 1:(nb - 1))
            isnothing(top) || (included[(top + 1):nb, k] .= false)
        end
        @test !all(included)
        sm2 = Wannier.SymmetricModel(with_mask(included), sc)
        layout = Wannier.SymmetricXYLayout()
        U_ibz = Wannier.finalize_result(sm2, layout, Wannier.initial_variables(sm2, layout))
        inc_ibz = sm2.included_states
        @test all(k -> all(iszero, U_ibz[.!inc_ibz[:, k], :, k]), axes(U_ibz, 3))
    end
end

@testitem "SymmetricModel display matches Model's" begin
    using Wannier.Datasets
    sm = read_w90_ibz(dataset"graphene_sawf/graphene_sawf")
    sm.frozen_states[1:4, :] .= true
    shown = sprint(show, MIME"text/plain"(), sm)
    model_shown = sprint(show, MIME"text/plain"(), Wannier.Model(sm))
    @test startswith(shown, "SymmetricModel{Float64}: C2, 20 bands → 5 WFs, 8 IBZ kpoints (7 × 7 × 1), 8 b-vectors\n")
    @test startswith(model_shown, "Model{Float64}: C2, 20 bands → 5 WFs, 49 kpoints (7 × 7 × 1), 8 b-vectors\n")
    # the same nested crystal as the reconstructed Model; the full-mesh stencil
    # comes with the constraint
    sections(text) = split(text, '\n'; limit = 2)[2]
    crystal_shown = sprint(Wannier.show_nested, sm.crystal) * "\n"
    @test startswith(sections(shown), crystal_shown)
    @test startswith(sections(model_shown), crystal_shown)
    # then the sections of the constraint's display below its summary line
    sc_shown = sprint(show, MIME"text/plain"(), sm.constraint)
    @test endswith(shown, "\n" * sections(sc_shown))
    @test occursin("\n  WannierSymmetry{Float64}: 48 operations, 24 with time reversal, 5 WFs on 5 sites\n", shown)
    # the one-line form, as inside a container
    @test repr(sm) == "SymmetricModel(C2, 20 bands, 5 WFs, 8/49 kpoints)"
    @test repr(Wannier.Model(sm)) == "Model(C2, 20 bands, 5 WFs, 49 kpoints)"
    @test length(repr(sm.constraint.neighbor_stars.kstencil)) < 100
end


@testitem "overlap_hermiticity_residual of a SymmetricModel" begin
    using Wannier.Datasets, Wannier.AnalyticModels

    # exact analytic data: the reconstructed overlaps satisfy the identity
    sm = SymmetricModel(KaneMele(; sublattice_potential = 0.5), 6; target = :B)
    @test overlap_hermiticity_residual(sm) < 1.0e-12

    # Si2_hse: the noise of the IBZ data, on the bands the projector keeps
    mktempdir() do directory
        prefix = joinpath(directory, "Si2")
        for extension in ("isym", "ieig", "immn", "iamn", "win")
            symlink(joinpath(dataset"Si2_hse", "Si2.$extension"), "$prefix.$extension")
        end
        symlink(dataset"Si2_hse/outputs/Si2.nnkp", "$prefix.nnkp")
        sm = read_w90_ibz(prefix; clean_representations = false)
        masked = overlap_hermiticity_residual(sm)
        @test 1.0e-6 < masked < 1.0e-1
        # the cut multiplets at the window edge break the identity legitimately
        @test overlap_hermiticity_residual(Wannier.Model(sm)) > masked
    end
end

@testitem "TightBindingModel of a SymmetricModel defaults to its starting gauge" begin
    using Wannier.AnalyticModels

    sm = SymmetricModel(KaneMele(; sublattice_potential = 0.5), 6; target = :B)
    U_ibz = project_covariant(sm.gauges, sm.constraint)
    tb = TightBindingModel(sm)
    tb_explicit = TightBindingModel(sm, U_ibz)
    @test tb.Rspace.vectors == tb_explicit.Rspace.vectors
    @test tb.operators.hamiltonian.coefficients == tb_explicit.operators.hamiltonian.coefficients
    # symmetry closure adds an R-vector only where a nonzero hopping lands:
    # for a covariant gauge the minimum-distance domain is already closed
    @test n_Rvectors(tb) == n_Rvectors(TightBindingModel(Wannier.Model(sm), reconstruct_gauges(U_ibz, sm.constraint)))
    @test all(any(!iszero, block) for block in eachslice(tb.operators.hamiltonian.coefficients; dims = 3))
end
