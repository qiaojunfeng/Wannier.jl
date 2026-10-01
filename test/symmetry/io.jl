@testitem "read_w90_ibz constructs a localization-ready model" begin
    using Wannier.Datasets
    using LinearAlgebra

    mktempdir() do directory
        prefix = joinpath(directory, "Si2")
        sources = Dict(
            "nnkp" => dataset"Si2_hse/outputs/Si2.nnkp",
            "isym" => dataset"Si2_hse/Si2.isym",
            "ieig" => dataset"Si2_hse/Si2.ieig",
            "immn" => dataset"Si2_hse/Si2.immn",
            "iamn" => dataset"Si2_hse/Si2.iamn",
            "win" => dataset"Si2_hse/Si2.win",
        )
        for (extension, source) in sources
            symlink(source, "$prefix.$extension")
        end

        symmetric_model = read_w90_ibz(prefix)
        # replace the dis_froz_max = 10 eV window of the .win by the valence bands
        symmetric_model.frozen_states .= false
        symmetric_model.frozen_states[1:4, :] .= true
        constraint = symmetric_model.constraint
        @test n_kpoints(symmetric_model) == Wannier.n_kpoints(constraint)
        @test n_kpoints(Wannier.Model(symmetric_model)) == Wannier.n_kpoints_fbz(constraint)
        @test Wannier.n_kpoints_fbz(symmetric_model) == Wannier.n_kpoints_fbz(constraint)
        @test all(symmetric_model.frozen_states[1:4, :])
        @test !any(symmetric_model.frozen_states[5:end, :])
        @test size(symmetric_model.overlaps, 4) == Wannier.n_kpoints(constraint)
        gauge_ibz = symmetric_model.gauges
        @test maximum(
            opnorm(gauge_ibz[:, :, k]' * gauge_ibz[:, :, k] - I)
                for k in axes(gauge_ibz, 3)
        ) < 1.0e-12
        @test Wannier.covariance_residual(gauge_ibz, constraint) < 1.0e-7

        # a missing Bloch-only file is reported
        mv("$prefix.immn", "$prefix.immn.bak")
        @test_throws ErrorException read_w90_ibz(prefix)
        mv("$prefix.immn.bak", "$prefix.immn")
    end
end

@testitem "projection_centers prefers the spinor block" begin
    using WannierIO
    using Wannier.Datasets
    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    scalar = Wannier.projection_centers(nnkp)
    @test scalar == [p.center for p in nnkp.projections]
    spinor = [
        WannierIO.SpinorHydrogenOrbital(;
            center = p.center .+ 0.25, n = p.n, l = p.l, m = p.m, α = p.α,
            zaxis = p.zaxis, xaxis = p.xaxis, spin = 1, spin_qaxis = p.zaxis,
        ) for p in nnkp.projections
    ]
    blocks = NamedTuple(f => getfield(nnkp, f) for f in fieldnames(WannierIO.Nnkp))
    with_spinor = WannierIO.Nnkp(; merge(blocks, (; spinor_projections = spinor))...)
    @test Wannier.projection_centers(with_spinor) == [p.center .+ 0.25 for p in nnkp.projections]
end

@testitem "Model rejects more frozen bands than Wannier functions" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence_coarse/Si2")
    frozen = falses(size(model.eigenvalues))
    frozen[1:min(n_wannier(model) + 1, n_bands(model)), 1] .= true
    if n_bands(model) > n_wannier(model)
        @test_throws ArgumentError Wannier.Model(
            model.crystal, model.kneighbors, model.overlaps, model.gauges, model.eigenvalues, frozen
        )
    end
    ok = falses(size(model.eigenvalues))
    ok[1:n_wannier(model), :] .= true
    @test Wannier.Model(
        model.crystal, model.kneighbors, model.overlaps, model.gauges, model.eigenvalues, ok
    ) isa Wannier.Model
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
        with_mask(included) = Wannier.Model(
            model, model.kneighbors, model.overlaps, model.gauges, E, model.frozen_states, included,
        )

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
        U_ibz = Wannier.finalize_result(sm2, layout, Wannier.initial_parameters(sm2, layout))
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
    @test startswith(shown, "SymmetricModel{Float64}: C2, 20 bands → 5 WFs, 8 of 49 kpoints in the IBZ (7 × 7 × 1), 8 b-vectors\n")
    @test startswith(model_shown, "Model{Float64}: C2, 20 bands → 5 WFs, 49 kpoints (7 × 7 × 1), 8 b-vectors\n")
    # the same nested crystal and full-mesh stencil sections as the reconstructed Model
    sections(text) = split(text, '\n'; limit = 2)[2]
    @test startswith(sections(shown), sections(model_shown))
    @test endswith(shown, "\n  symmetry: 48 operations, 24 with time reversal")
    # the one-line form, as inside a container
    @test repr(sm) == "SymmetricModel(C2, 20 bands, 5 WFs, 8/49 kpoints)"
    @test repr(Wannier.Model(sm)) == "Model(C2, 20 bands, 5 WFs, 49 kpoints)"
    @test length(repr(sm.constraint.neighbor_stars.kstencil)) < 100
end
