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
        # the kpoints are the exact mesh, not the digits of the nnkp or isym
        kgrid = Wannier.kgrid(constraint.neighbor_stars.kstencil)
        @test all(k -> k .* kgrid == round.(k .* kgrid), constraint.kpoint_stars.kpoints_fbz)
        @test all(k -> k .* kgrid == round.(k .* kgrid), constraint.bloch_symmetry.kpoints_ibz)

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

@testitem "read_w90_ibz builds the analytic orbital reps on the win lattice" begin
    using Wannier.Datasets

    # graphene_sawf.win gives the hexagonal cell with 12 decimals, the nnkp with 7:
    # the rounding tilts the threefold rotations, so the exact matrices need the win cell
    prefix = dataset"graphene_sawf/graphene_sawf"
    win, nnkp, isym = read_win("$prefix.win"), read_nnkp("$prefix.nnkp"), read_isym("$prefix.isym")
    @test isapprox(nnkp.lattice, win["unit_cell_cart"]; atol = 1.0e-6)
    exact = orbital_reps(something(nnkp.spinor_projections, nnkp.projections), isym.symops, win["unit_cell_cart"])
    sm = read_w90_ibz(prefix)
    @test orbital_reps_mismatch(sm.constraint.wannier_symmetry.orbital_reps, exact) == 0
    @test orbital_reps_mismatch(orbital_reps(nnkp, isym.symops), exact) > 1.0e-9
end
