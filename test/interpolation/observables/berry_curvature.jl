@testitem "BerryCurvature observable" begin
    using LinearAlgebra
    using DelimitedFiles
    using Wannier.Datasets
    model = read_w90(dataset"Fe_soc_coarse/Fe"; chk = dataset"Fe_soc_coarse/outputs/Fe.chk")
    win = read_win(dataset"Fe_soc_coarse/Fe.win")

    ref_kpt = read_w90_band_kpt(dataset"Fe_soc_coarse/outputs/postw90/Fe-path.kpt")
    ref_dat = readdlm(dataset"Fe_soc_coarse/outputs/postw90/Fe-curv.dat")
    # w90 actually writes -Ω, so we need to negate it
    ref_Ω = map(eachrow(ref_dat[:, 2:end])) do Ω
        -Wannier.axialvector_to_antisymmetrictensor(Ω)
    end

    # if I use the kpoints in ref_kpt, the difference between eigenvalues is
    # around 1e-4, this is because the kpoints coordinates do not have enough
    # digits. Therefore, I read the win file and construct the kpoints myself.
    # kpoints = ref_kpt.kpoints
    # I use less kpoints to speedup the test
    kpath = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"]; n_points_first_segment = 5)
    kpoints = Wannier.kpoints(kpath)
    # postw90.x has a bug, it misses the `H` point
    ik_H = 22
    deleteat!(kpoints, ik_H)
    @test all(norm.(kpoints - ref_kpt.kpoints) .< 1.0e-6)

    tb = TightBindingModel(
        model;
        operators = (;
            berry_connection = BerryConnection(; imlog_diag = false),
        ),
        Rspace_scheme = MinimumDistance(),
    )
    combined = interpolate(
        tb,
        (
            BandEnergy(),
            BerryCurvature(win["fermi_energy"]; formulation = WYSV06()),
        ),
        kpoints,
    )
    @test all(
        isapprox(
            view(combined.berry_curvature, :, :, index), ref_Ω[index];
            atol = 5.0e-5,
        )
            for index in eachindex(kpoints)
    )

    band_resolved = interpolate(
        tb,
        BerryCurvature(; formulation = WYSV06BandResolved()),
        kpoints,
    )
    for index in eachindex(kpoints)
        occupation = Int.(
            view(combined.band_energy, :, index) .<= win["fermi_energy"]
        )
        occupied_sum = dropdims(
            sum(
                view(band_resolved.berry_curvature, :, :, :, index) .*
                    reshape(occupation, 1, 1, :);
                dims = 3,
            );
            dims = 3,
        )
        @test isapprox(
            occupied_sum, view(combined.berry_curvature, :, :, index); atol = 1.0e-8
        )
    end

    separate = interpolate(
        tb,
        BerryCurvature(win["fermi_energy"]; formulation = WYSV06()),
        kpoints,
    )
    @test separate.berry_curvature == combined.berry_curvature
    lvts = interpolate(
        tb,
        BerryCurvature(win["fermi_energy"]; formulation = LVTS12()),
        kpoints,
    )
    @test all(
        isapprox(
            view(lvts.berry_curvature, :, :, index), ref_Ω[index];
            atol = 5.0e-5,
        )
            for index in eachindex(kpoints)
    )
    default_formulation = interpolate(
        tb, BerryCurvature(win["fermi_energy"]), kpoints
    )
    @test default_formulation.berry_curvature == lvts.berry_curvature
    @test_throws ArgumentError BerryCurvature(
        win["fermi_energy"]; formulation = WYSV06BandResolved()
    )
    @test_throws ArgumentError BerryCurvature(; formulation = WYSV06())
end
