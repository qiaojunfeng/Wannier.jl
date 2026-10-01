@testitem "included states validation" begin
    using Wannier.Datasets

    model = read_w90(dataset"graphene_coarse/graphene")
    nb, nk, nw = n_bands(model), n_kpoints(model), n_wannier(model)
    frozen = model.frozen_states

    # frozen states must be included
    included = trues(nb, nk)
    included[findfirst(frozen[:, 1]), 1] = false
    @test_throws ArgumentError Wannier.check_included_states(included, frozen, nw)
    @test_throws ArgumentError Wannier.Model(
        model, model.kneighbors, model.overlaps, model.gauges, model.eigenvalues, frozen, included,
    )
    # at least n_wann states per kpoint
    included = trues(nb, nk)
    included[(nw):end, 2] .= false
    @test_throws ArgumentError Wannier.check_included_states(included, falses(nb, nk), nw)
    @test_throws DimensionMismatch Wannier.check_included_states(trues(nb, nk - 1), frozen, nw)

    # masks edited in place are checked when localization builds its parametrization
    edited = deepcopy(model)
    edited.included_states[findfirst(frozen[:, 1]), 1] = false
    @test_throws ArgumentError Wannier.initial_parameters(edited, Wannier.XYLayout())
    edited = deepcopy(model)
    edited.frozen_states[:, 1] .= true
    @test_throws ErrorException Wannier.initial_parameters(edited, Wannier.XYLayout())

    # an outer window below the frozen states is rejected, and leaves the model intact
    @test_throws ArgumentError Wannier.set_disentanglement_states!(
        model; dis_win_max = -10.0
    )
    @test all(model.included_states)
    # frozen states between 8.01 and 10 eV lie outside the outer window
    @test_throws ArgumentError Wannier.set_disentanglement_states!(
        model; dis_win_max = 8.0, dis_froz_min = 8.01, dis_froz_max = 10.0
    )

    # projectability selection of the included states alone
    p = Wannier.total_projectability(model.gauges)
    _, included = Wannier.disentanglement_states(model.eigenvalues, p; dis_proj_min = 0.1)
    @test included == (p .>= 0.1)
end

@testitem "every state of an isolated manifold is frozen" begin
    using Wannier.Datasets

    model = read_w90(dataset"Si2_valence/Si2_valence")
    # the constructor overrides any given mask
    partial = falses(size(model.frozen_states))
    partial[1, :] .= true
    rebuilt = Wannier.Model(
        model.crystal, model.kneighbors, model.overlaps, model.gauges, model.eigenvalues, partial
    )
    @test all(rebuilt.frozen_states)
    # and so does the setter
    Wannier.set_disentanglement_states!(rebuilt; dis_froz_max = -100.0)
    @test all(rebuilt.frozen_states)

    # an entangled model keeps its mask
    entangled = read_w90(dataset"Si2/Si2")
    @test Wannier.isentangled(entangled)
    @test !all(entangled.frozen_states)
end
