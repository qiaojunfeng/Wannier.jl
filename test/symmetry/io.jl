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

        symmetric_model = read_w90_ibz(prefix; frozen_state_indices = 1:4)
        model = symmetric_model.model
        constraint = symmetric_model.constraint
        @test n_kpoints(model) == constraint.nk_fbz
        @test Wannier.n_kpoints_ibz(symmetric_model) == constraint.nk_ibz
        @test all(model.frozen_states[1:4, :])
        @test !any(model.frozen_states[5:end, :])
        @test size(Wannier.overlaps_ibz(symmetric_model), 4) == constraint.nk_ibz
        gauge_ibz = Wannier.extract_ibz_gauges(model.gauges, constraint)
        @test maximum(
            opnorm(gauge_ibz[:, :, k]' * gauge_ibz[:, :, k] - I)
                for k in axes(gauge_ibz, 3)
        ) < 1.0e-12
        @test Wannier.covariance_residual(gauge_ibz, constraint) < 1.0e-7

        @test_throws ArgumentError read_w90_ibz(
            prefix;
            frozen_state_indices = 1:4,
            frozen_states = model.frozen_states,
        )

        # Bloch-only files may live under another prefix
        bloch = joinpath(directory, "shared", "Si2")
        mkpath(dirname(bloch))
        for extension in ("ieig", "immn")
            mv("$prefix.$extension", "$bloch.$extension")
        end
        @test_throws ErrorException read_w90_ibz(prefix; frozen_state_indices = 1:4)
        split_model = read_w90_ibz(prefix; bloch_prefix = bloch, frozen_state_indices = 1:4)
        @test split_model.model.overlaps == model.overlaps
        @test split_model.model.eigenvalues == model.eigenvalues
        for extension in ("ieig", "immn")
            mv("$bloch.$extension", "$prefix.$extension")
        end
        @test_throws DimensionMismatch read_w90_ibz(
            prefix; frozen_states = falses(1, 1)
        )
    end
end

@testitem "projection_centers prefers the spinor block" begin
    using WannierIO
    using Wannier.Datasets
    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    scalar = Wannier.projection_centers(nnkp)
    @test scalar == [p.center for p in nnkp["projections"]]
    spinor = [
        WannierIO.SpinorHydrogenOrbital(;
            center = p.center .+ 0.25, n = p.n, l = p.l, m = p.m, α = p.α,
            zaxis = p.zaxis, xaxis = p.xaxis, spin = 1, spin_qaxis = p.zaxis,
        ) for p in nnkp["projections"]
    ]
    with_spinor = merge(nnkp, Dict("spinor_projections" => spinor))
    @test Wannier.projection_centers(with_spinor) == [p.center .+ 0.25 for p in nnkp["projections"]]
end

@testitem "Model rejects more frozen bands than Wannier functions" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence_coarse/Si2")
    frozen = falses(size(model.eigenvalues))
    frozen[1:min(n_wannier(model) + 1, n_bands(model)), 1] .= true
    if n_bands(model) > n_wannier(model)
        @test_throws ArgumentError Wannier.Model(
            model.crystal, model.kstencil, model.overlaps, model.gauges, model.eigenvalues, frozen
        )
    end
    ok = falses(size(model.eigenvalues))
    ok[1:n_wannier(model), :] .= true
    @test Wannier.Model(
        model.crystal, model.kstencil, model.overlaps, model.gauges, model.eigenvalues, ok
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
        sm = read_w90_ibz(prefix; frozen_state_indices = 1:4)
        model, sc = sm.model, sm.constraint
        E = model.eigenvalues
        nb, nw = n_bands(model), n_wannier(model)
        with_mask(included) = Wannier.Model(
            model, model.kstencil, model.overlaps, model.gauges, E, model.frozen_states, included,
        )

        # excluding one state of a degenerate multiplet at an IBZ kpoint is rejected
        ik = sc.ibz2fbz[1]
        ib = findfirst(i -> i > 4 && abs(E[i, ik] - E[i + 1, ik]) < 1.0e-4, 1:(nb - 1))
        included = trues(nb, n_kpoints(model))
        included[ib + 1, ik] = false
        @test_throws ArgumentError Wannier.SymmetricModel(with_mask(included), sc)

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
        U_fbz, U_ibz = Wannier.finalize_result(layout, Wannier.initial_parameters(layout, sm2), sm2)
        inc_ibz = Wannier.included_states_ibz(sm2)
        @test all(k -> all(iszero, U_ibz[.!inc_ibz[:, k], :, k]), axes(U_ibz, 3))
    end
end
