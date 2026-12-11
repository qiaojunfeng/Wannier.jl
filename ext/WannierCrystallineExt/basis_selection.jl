# Enumeration of the candidate bases of `select_basis` from the band
# representations of the space group, and the detached band groups that
# shrink its window and superset. Docstrings in src/basis_selection/.

using Wannier: BasisCandidate, BasisSelection, DetachedGroup, SymmetricModel
using WannierIO: Orbital

# the angular momenta `projection_options` may use per species: those the
# superset columns hold, and none on the Wyckoff positions without an atom
function _superset_preferences(sm::SymmetricModel, projections, setting::StandardSetting, columns)
    shells = Wannier._superset_shells(projections, sm.crystal, columns)
    preferences = Dict{String, Vector{Int}}(label => Int[] for label in unique(setting.atom_labels))
    for (species, l, _) in keys(shells)
        haskey(preferences, species) && l >= 0 && push!(preferences[species], l)
    end
    foreach(unique!, values(preferences))
    for label in _wyckoff_label.(wyckoffs(setting.spacegroup_number, Val(3)))
        label in setting.atom_wyckoff || (preferences[label] = Int[])
    end
    return preferences
end

# Which band representations the candidates are drawn from. Spinless: the
# elementary ones. Spinors: site irrep ⊗ spin ½, the products that
# hydrogen-like and scalar-relativistic projections express, unless the
# superset holds |l j m_j⟩ shells, whose bases are the elementary coreps.
_candidate_basis(sm::SymmetricModel, projections) =
    !Wannier.isspinor(sm) || Wannier._is_j_resolved(projections) ? :elementary : :projections

function Wannier.basis_candidates(
        sm::SymmetricModel, projections::AbstractVector{<:Orbital}, setting::StandardSetting;
        window::Tuple{Real, Real}, frozen_states::AbstractMatrix{Bool} = sm.frozen_states,
        dimension::Integer, max_candidates::Integer = 20,
        columns::AbstractVector{<:Integer} = collect(eachindex(projections)),
    )
    irreps = Wannier.bloch_irreps(sm, setting; window)
    combinations = Wannier.decompose_band_representation(
        irreps; basis = _candidate_basis(sm, projections),
        allow_missing_kpoints = true, frozen = frozen_states, dimension,
    )
    preferences = _superset_preferences(sm, projections, setting, columns)
    outside_superset = String[]
    realizations = Tuple{String, Vector{Vector{Orbital}}}[]
    truncated = false
    for combination in combinations
        options, more = try
            _projection_options(combination, setting, preferences, max_candidates)
        catch err
            err isa ArgumentError || rethrow()
            push!(outside_superset, string(combination))
            continue
        end
        truncated |= more
        variants = Vector{Orbital}[]
        for option in options
            remaining = max_candidates - length(variants)
            remaining > 0 || (truncated = true; break)
            found = Wannier._radial_variants(
                _narrow_orbitals(option), projections, sm.crystal, columns; max_variants = remaining + 1,
            )
            length(found) > remaining && (truncated = true)
            append!(variants, first(found, remaining))
        end
        push!(realizations, (string(combination), variants))
    end
    # one candidate of each combination in turn, so that the radial variants
    # of the first combination do not use up `max_candidates`
    candidates, labels = Vector{Orbital}[], String[]
    for i in 1:maximum(r -> length(r[2]), realizations; init = 0), (label, variants) in realizations
        i <= length(variants) || continue
        if length(candidates) >= max_candidates
            truncated = true
            break
        end
        push!(candidates, variants[i])
        push!(labels, label)
    end
    return (; candidates, combinations = labels, outside_superset, truncated, irreps.missing_klabels)
end

# the irreps the orbitals induce, through their Wannier symmetry so that
# every orbital type is covered
function _induced_irreps(sm::SymmetricModel, orbitals, setting::StandardSetting)
    symops = Wannier.symmetry_operations(sm)
    reps = Wannier.orbital_reps(orbitals, symops, Wannier.real_lattice(sm))
    symmetry = Wannier.WannierSymmetry(symops, reps, [o.center for o in orbitals]; spinors = Wannier.isspinor(sm))
    return Wannier.induced_irreps(symmetry, setting)
end

# The union of shells with exactly `n` orbitals and the largest total weight,
# empty when no union has `n` orbitals.
function _carrying_shells(shells, weights, n::Integer)
    best, best_weight = Int[], -Inf
    function visit(i, chosen, size, weight)
        if size == n
            weight > best_weight && ((best, best_weight) = (copy(chosen), weight))
            return
        end
        for j in i:length(shells)
            size + length(shells[j]) <= n || continue
            push!(chosen, j)
            visit(j + 1, chosen, size + length(shells[j]), weight + weights[j])
            pop!(chosen)
        end
        return
    end
    visit(1, Int[], 0, 0.0)
    return reduce(vcat, shells[best]; init = Int[])
end

function Wannier.detached_groups(
        sm::SymmetricModel, projections::AbstractVector{<:Orbital}, setting::StandardSetting;
        below::Real, semicore::AbstractVector{<:Integer} = Int[],
        min_projectability::Real = 0.9, atol_gap::Real = 0.1,
    )
    E = sm.eigenvalues
    n_bands = size(E, 1)
    # a boundary after band n: a global gap, so that an energy separates the groups
    gap(n) = minimum(view(E, n + 1, :)) - maximum(view(E, n, :))
    boundaries = [n for n in 1:(n_bands - 1) if gap(n) >= atol_gap && maximum(view(E, n, :)) < below]
    # the shells of the superset: columns of one species, radial function and l
    shell_of = map(projections) do o
        (Wannier._site_species(o.center, sm.crystal), Wannier._radial(o), o.l)
    end
    shells = [findall(==(key), shell_of) for key in unique(shell_of)]
    groups = DetachedGroup[]
    starts = [1; boundaries .+ 1]
    for (i, top) in enumerate(boundaries), bottom in starts[1:i]
        bands = bottom:top
        # the shells that carry most of the group, with as many orbitals as bands
        weights = [sum(abs2, view(sm.gauges, bands, shell, :)) for shell in shells]
        orbitals = _carrying_shells(shells, weights, length(bands))
        length(orbitals) == length(bands) || continue
        sort!(orbitals)
        projectability = minimum(view(Wannier.subspace_projectability(sm.gauges[:, orbitals, :]), bands, :))
        projectability >= min_projectability || continue
        irreps_match = try
            isempty(
                Wannier.irreps_mismatch(
                    Wannier.bloch_irreps(sm, setting; bands), _induced_irreps(sm, projections[orbitals], setting),
                )
            )
        catch err
            err isa ArgumentError || rethrow()
            false
        end
        push!(groups, DetachedGroup(bands, gap(top), orbitals, projectability, irreps_match, issubset(orbitals, semicore)))
    end
    return groups
end

function Wannier.select_basis(
        sm::SymmetricModel{T}, projections::AbstractVector{<:Orbital}, setting::StandardSetting,
        kpoints::AbstractVector, E_ref::AbstractMatrix{<:Real};
        target_window::Tuple{Real, Real}, outer_window::Tuple{Real, Real},
        atol_rms::Real, atol_max::Real,
        frozen_margin::Real = 0,
        reference_bands::AbstractUnitRange{<:Integer} = axes(E_ref, 1),
        min_superset_projectability::Real = 0.9,
        stop_at_first_pass::Bool = false,
        n_restarts::Integer = 0,
        objective::Wannier.Objective = Wannier.Frechet(),
        dis_proj_min::Union{Nothing, Real} = nothing,
        dis_proj_max::Union{Nothing, Real} = nothing,
        freeze_by_projectability::Bool = false,
        projectability_weight::Union{Nothing, Real} = 100,
        order::Symbol = :projectability,
        max_failures::Integer = 4,
        max_iter::Integer = 1000,
        g_tol::Real = 1.0e-5,
        atol_degeneracy::Real = 1.0e-4,
        show_progress::Bool = false,
        max_candidates::Integer = 20, max_screened::Integer = 20 * max_candidates,
        max_dimension::Union{Nothing, Integer} = nothing,
        semicore::AbstractVector{<:Integer} = Int[],
        detach::Symbol = :semicore,
        atol_gap::Real = 0.1,
    ) where {T}
    order in (:dimension, :projectability) ||
        throw(ArgumentError("order must be :dimension or :projectability, got $(repr(order))"))
    detach in (:none, :semicore, :all) ||
        throw(ArgumentError("detach must be :none, :semicore or :all, got $(repr(detach))"))
    # the groups below the target that leave the search with their orbitals
    groups = detach === :none ? DetachedGroup[] : Wannier.detached_groups(
            sm, projections, setting; semicore, min_projectability = min_superset_projectability, atol_gap,
            below = isfinite(target_window[1]) ? target_window[1] : target_window[2],
        )
    removable = filter(g -> first(g.bands) == 1 && g.irreps_match && (detach === :all || g.removed), groups)
    columns = collect(eachindex(projections))
    removed = nothing
    if !isempty(removable)
        removed = argmax(g -> last(g.bands), removable)
        columns = setdiff(columns, removed.orbitals)
        top = last(removed.bands)
        edge = (maximum(view(sm.eigenvalues, top, :)) + minimum(view(sm.eigenvalues, top + 1, :))) / 2
        outer_window = (max(outer_window[1], edge), outer_window[2])
        isfinite(target_window[1]) && target_window[1] < edge && (target_window = (edge, target_window[2]))
    end
    groups = [DetachedGroup(g.bands, g.gap, g.orbitals, g.projectability, g.irreps_match, g === removed) for g in groups]

    setup = Wannier._selection_setup(
        sm, projections, kpoints, E_ref; target_window, outer_window, frozen_margin,
        reference_bands, min_superset_projectability, atol_degeneracy, columns,
    )
    setup isa BasisSelection && return Wannier._with_detached(setup, groups)

    largest = isnothing(max_dimension) ? last(setup.dimensions) : min(last(setup.dimensions), max_dimension)
    tested, screened = BasisCandidate{T}[], BasisCandidate{T}[]
    outside_superset, missing_klabels, unexplored = String[], String[], Int[]
    passed = false
    for dimension in first(setup.dimensions):largest
        found = Wannier.basis_candidates(
            sm, projections, setting; window = outer_window, frozen_states = setup.frozen,
            dimension, max_candidates = max_screened, columns,
        )
        append!(outside_superset, found.outside_superset)
        union!(missing_klabels, found.missing_klabels)
        pending = [
            Wannier._screen_candidate(sm, projections, orbitals, label, setup)
                for (orbitals, label) in zip(found.candidates, found.combinations)
        ]
        # One localization per band representation: of the candidates that
        # realize it with different orbitals of the superset, the one of
        # highest projectability, which gives the lowest residual of them.
        # Of these, localize the `max_candidates` of highest projectability.
        runnable = findall(c -> c.status === :not_run, pending)
        sort!(runnable; by = i -> -pending[i].projectability)
        representatives = unique(i -> pending[i].combination, runnable)
        kept = representatives[1:min(max_candidates, end)]
        deleteat!(pending, sort!(setdiff(runnable, kept)))
        (found.truncated || length(representatives) > length(kept)) && push!(unexplored, dimension)
        if order === :projectability
            append!(screened, pending)
            continue
        end
        passed = Wannier._test_candidates!(
            tested, sm, projections, pending, setup;
            atol_rms, atol_max, stop_at_first_pass, order, n_restarts, objective, dis_proj_min, dis_proj_max,
            freeze_by_projectability, projectability_weight, max_failures, max_iter, g_tol, show_progress,
        )
        passed && break
    end
    # by projectability: the candidates of every dimension in one order
    order === :projectability && (
        passed = Wannier._test_candidates!(
            tested, sm, projections, screened, setup;
            atol_rms, atol_max, stop_at_first_pass, order, n_restarts, objective, dis_proj_min, dis_proj_max,
            freeze_by_projectability, projectability_weight, max_failures, max_iter, g_tol, show_progress,
        )
    )
    passed || append!(unexplored, (largest + 1):last(setup.dimensions))
    note = isempty(missing_klabels) ? "" :
        "; the mesh misses the maximal kpoints $(join(missing_klabels, ", ")), so the band representations are under-determined"
    return Wannier._selection(tested, setup; unexplored_dimensions = unexplored, outside_superset, detached = groups, note)
end
