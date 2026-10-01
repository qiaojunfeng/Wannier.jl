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
