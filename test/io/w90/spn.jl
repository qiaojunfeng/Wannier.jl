@testitem "read_w90_tb_chk_spn" begin
    using Wannier.Datasets

    model = Wannier.read_w90_tb_chk_spn(
        dataset"Fe_soc_coarse/outputs/Fe";
        chk = dataset"Fe_soc_coarse/outputs/Fe.chk",
        spn = dataset"Fe_soc_coarse/Fe.spn",
    )

    source_model = read_w90(
        dataset"Fe_soc_coarse/Fe";
        chk = dataset"Fe_soc_coarse/outputs/Fe.chk",
    )
    reference = TightBindingModel(
        source_model;
        operators = (;
            spin = BlochOperator(read_spn(dataset"Fe_soc_coarse/Fe.spn")),
        ),
        Rspace_scheme = MinimumDistance(),
    )
    kpoints = [Vec3(0.13, 0.21, -0.07), Vec3(-0.19, 0.04, 0.31)]
    spin = interpolate(model, SpinExpectation(), kpoints).spin_expectation
    reference_spin = interpolate(
        reference, SpinExpectation(), kpoints
    ).spin_expectation
    @test maximum(abs, spin - reference_spin) < 5.0e-7
end
