@testitem "BerryConnection construction" begin
    using Wannier.Datasets
    model = read_w90(
        dataset"Si2_valence/Si2_valence"; chk = dataset"Si2_valence/outputs/Si2_valence.chk.fmt"
    )
    tb = TightBindingModel(
        model;
        operators = (;
            berry_connection = BerryConnection(; force_hermiticity = false),
        ),
        real_space = WignerSeitz(),
    )
    connection = Wannier._evaluate_real_space_operator(
        tb.operators.berry_connection,
        tb.real_space,
        model.kneighbors.kpoints,
        eachindex(model.kneighbors.kpoints),
    )
    reference_connection = Wannier._dense_berry_connection(
        Wannier.compute_berry_connection_kspace(
            model; force_hermiticity = false
        )
    )
    @test maximum(abs, connection - reference_connection) < 5.0e-7
    @test component_shape(tb.operators.berry_connection) == (3,)
end
