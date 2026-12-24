@testmodule CsSnI3Enumeration begin
    using Wannier, Wannier.Datasets, WannierIO
    import Crystalline, Spglib
    using QuantumEspressoIO: read_pw_xml
    export sm, projections, setting, reference, OUTER, enumerate_and_select

    root = dataset"CsSnI3"
    prefix = joinpath(root, "k4", "CsSnI3")
    sm = read_w90_ibz(prefix; orthonormalize_projections = false)
    projections = read_nnkp(prefix * ".nnkp").projections
    win = read_win(prefix * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    const OUTER = (-6.0, 9.0)
    qe = read_pw_xml(joinpath(root, "outputs", "qe_bands.xml"))
    reference = (; kpoints = qe.kpoints, E = qe.eigenvalues, bands = 13:40)
    enumerate_and_select(; target_window = (3.0, 5.6), kwargs...) = select_basis(
        sm, projections, setting, reference.kpoints, reference.E;
        target_window, outer_window = OUTER, atol_rms = 0.01, atol_max = 0.08,
        reference_bands = reference.bands, max_iter = 3000, g_tol = 1.0e-6,
        # by dimension with hard windows and no margin, not the defaults
        order = :dimension, projectability_weight = nothing, frozen_margin = 0, kwargs...,
    )
end

@testitem "basis_candidates: band representations realized inside the superset" setup = [CsSnI3Enumeration] begin
    using WannierIO
    frozen_states = Wannier._selection_states(sm.eigenvalues, (3.0, 5.6), OUTER, 0.0; atol_degeneracy = 1.0e-4).frozen
    # the gap edges: Sn 5s + 5p, the only band representation of 4 bands
    found = basis_candidates(sm, projections, setting; window = OUTER, frozen_states, dimension = 4)
    @test found.combinations == ["(1b|A₁g) + (1b|T₁ᵤ) [4 bands]"]
    @test !found.truncated && isempty(found.missing_klabels)
    orbitals = only(found.candidates)
    @test sort([o.l for o in orbitals]) == [0, 1, 1, 1] && all(o -> o.center ≈ [0.5, 0.5, 0.5], orbitals)
    # every candidate is a combination of the superset
    @test size(Wannier._projection_combination(projections, orbitals)) == (19, 4)
    # fewer functions than frozen states at a maximal kpoint
    @test_throws ArgumentError basis_candidates(sm, projections, setting; window = OUTER, frozen_states, dimension = 3)
    # several of 7 bands; max_candidates truncates
    seven = basis_candidates(sm, projections, setting; window = OUTER, frozen_states, dimension = 7)
    @test length(seven.candidates) == 3 && all(==(7), length.(seven.candidates))
    @test basis_candidates(sm, projections, setting; window = OUTER, frozen_states, dimension = 7, max_candidates = 2).truncated
    # a truncated list takes the band representations in turn
    two = basis_candidates(sm, projections, setting; window = OUTER, frozen_states, dimension = 7, max_candidates = 2)
    @test two.combinations == unique(seven.combinations)[1:2]
    # without the Sn 5s column the superset induces no (1b|A1g), and nothing of 4 functions fits
    without_sn_s = setdiff(1:19, 7)
    found = basis_candidates(sm, projections, setting; window = OUTER, frozen_states, dimension = 4, columns = without_sn_s)
    @test isempty(found.candidates)
end

@testitem "detached_groups: the valence bands of CsSnI3" setup = [CsSnI3Enumeration] begin
    # the 10 valence bands are I 5p + Sn 5s by symmetry, but hybridize with
    # Sn 5p: their projectability onto those 10 orbitals is 0.80
    @test isempty(detached_groups(sm, projections, setting; below = 4.0))
    groups = detached_groups(sm, projections, setting; below = 4.0, min_projectability = 0.75, semicore = [7])
    @test [g.bands for g in groups] == [1:1, 1:10]
    bonding, valence = groups
    @test bonding.orbitals == [7] && bonding.removed            # the Sn 5s-I 5p bonding band
    @test valence.orbitals == [7; 11:19] && !valence.removed    # I 5p is not semicore
    @test valence.irreps_match
    @test valence.gap ≈ 0.434 atol = 1.0e-3
    @test 0.79 < valence.projectability < 0.81
    # nothing below the lowest band
    @test isempty(detached_groups(sm, projections, setting; below = -10.0, min_projectability = 0.75))
    # a shell is one orbit of equivalent atoms: the three I atoms are one orbit
    symops = Wannier.symmetry_operations(sm)
    orbits = [Wannier._site_orbit(o.center, sm.crystal, symops) for o in projections]
    @test allequal(orbits[11:19]) && length(unique(orbits)) == 3
    @test Wannier._site_orbit([0.1, 0.2, 0.3], sm.crystal, symops) === nothing
    # reference bands in which the gap above the valence bands is closed leave no group there
    E_ref = copy(sm.eigenvalues)
    E_ref[11, 1] = E_ref[10, 1]
    closed = detached_groups(sm, projections, setting; below = 4.0, min_projectability = 0.75, E_ref)
    @test [g.bands for g in closed] == [1:1]
end

@testitem "select_basis enumerates the candidates by dimension" setup = [CsSnI3Enumeration] begin
    selection = enumerate_and_select()
    @test selection.outcome === :selected
    sizes = n_wannier.(selection.candidates)
    @test issorted(sizes) && first(sizes) == 4 && last(sizes) == 12
    @test selection.candidates[selection.selected].combination == "(3c|A₂ᵤ) + (3c|Eᵤ) + (1b|T₁ᵤ) [12 bands]"
    @test all(c -> c.status === :mesh_too_coarse, selection.candidates[1:(end - 1)])
    @test selection.smallest_feasible_dimension == 4 && isempty(selection.unexplored_dimensions)
    # one localization per band representation of a dimension
    localized = filter(c -> !isnothing(c.residual), selection.candidates)
    @test allunique((n_wannier(c), c.combination) for c in localized)
    # an open target takes every included state below its upper edge: 13 functions
    valence = enumerate_and_select(; target_window = (-Inf, 5.6))
    @test valence.outcome === :selected && n_wannier(only(valence.candidates)) == 13
    @test maximum(count(valence.frozen_states; dims = 1)) == 13
    # a search cut by its limits says so, and lists what it left
    cut = enumerate_and_select(; atol_rms = 1.0e-5, atol_max = 1.0e-5, max_dimension = 5, max_candidates = 1)
    @test cut.outcome === :budget_exhausted && cut.unexplored_dimensions == 6:16
    @test n_wannier.(cut.candidates) == [4, 5]
    @test_throws ArgumentError enumerate_and_select(; detach = :everything)
    # by projectability: the smallest basis that holds the frozen states first, then the others, up to the first pass
    ranking = c -> c.projectability >= 0.9 ? (0, n_wannier(c), -c.projectability, 0) : (1, 0, -round(c.projectability; digits = 3), n_wannier(c))
    ranked = enumerate_and_select(; order = :projectability)
    localized = filter(c -> !isnothing(c.residual), ranked.candidates)
    @test ranked.outcome === :selected && last(localized).status === :passed
    @test issorted(localized; by = ranking)
    @test count(c -> c.status === :passed, ranked.candidates) == 1
    @test length(localized) < count(c -> !isnothing(c.residual), selection.candidates)
    @test_throws ArgumentError enumerate_and_select(; order = :size)
    # the search by projectability stops after `max_failures` candidates that do not pass
    capped = enumerate_and_select(; order = :projectability, atol_rms = 1.0e-5, atol_max = 1.0e-5, max_failures = 2)
    @test capped.outcome === :budget_exhausted
    @test count(c -> !isnothing(c.residual), capped.candidates) == 2
    @test count(c -> c.status === :not_run, capped.candidates) > 0
    # the defaults: by projectability, soft freezing, at most 8 failures
    default = select_basis(
        sm, projections, setting, reference.kpoints, reference.E;
        target_window = (3.0, 5.6), outer_window = OUTER, atol_rms = 1.0e-5, atol_max = 1.0e-5,
        reference_bands = reference.bands, max_iter = 3000, g_tol = 1.0e-6,
    )
    localized = filter(c -> c.status in (:mesh_too_coarse, :not_converged), default.candidates)
    @test default.outcome === :budget_exhausted && length(localized) == 8
    # a gauge the noise of this mesh leaves above the covariance tolerance fails without stopping the search
    @test all(c -> isnothing(c.residual) == (c.covariance_residual > 1.0e-6), localized)
    @test issorted(localized; by = ranking)
end

@testitem "select_basis leaves a detached group and its orbitals out" setup = [CsSnI3Enumeration] begin
    # the conduction-band bottom alone: with the valence group and its 10
    # orbitals removed, the window starts in the gap and 9 orbitals remain
    selection = enumerate_and_select(; target_window = (3.9, 5.6), detach = :all, min_superset_projectability = 0.75)
    removed = only(filter(g -> g.removed, selection.detached_groups))
    @test removed.bands == 1:10
    @test !any(selection.included_states[1:10, :]) && all(selection.included_states[11, :])
    @test minimum(selection.superset_projectability[selection.frozen_states]) > 0.85
    # Sn 5p alone is now a candidate, and far closer than Sn 5s 5p in the full window
    sn_p = first(selection.candidates)
    @test n_wannier(sn_p) == 3 && sn_p.combination == "(1b|T₁ᵤ) [3 bands]"
    @test sn_p.residual.rms < 0.1
    @test all(c -> all(o -> !(o.center ≈ [0.5, 0.5, 0.5] && o.l == 0), c.orbitals), selection.candidates)
    # the states above are measured in the bands above the group: without its
    # orbitals they are as much inside the superset as with them
    kept = enumerate_and_select(; target_window = (3.9, 5.6), detach = :none, min_superset_projectability = 0.75, max_dimension = 3)
    above = selection.frozen_states
    @test minimum(selection.superset_projectability[above]) > minimum(kept.superset_projectability[above]) - 0.01
    # a group above `detach_below` stays
    low = enumerate_and_select(; target_window = (3.9, 5.6), detach = :all, min_superset_projectability = 0.75, detach_below = -100.0, max_dimension = 3)
    @test isempty(low.detached_groups) && length(low.candidates) == length(kept.candidates)
    # the same request without detaching keeps all 28 bands
    @test isempty(enumerate_and_select(; target_window = (3.9, 5.6), detach = :none, max_dimension = 3).detached_groups)
end
