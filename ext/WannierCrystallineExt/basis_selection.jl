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

# The band representations a superset induces, as the columns of the
# decomposition of a window. A column is one site irrep on one orbit of atoms
# (maximal Wyckoff position or not); its `pieces` are the orbital sets of the
# superset that carry it, one per shell of the species with that irrep (and
# per copy of the irrep in the shell), so that a basis takes at most
# `length(pieces)` copies of it. Wyckoff positions without an atom have no
# column. `B`, `target` and `row_labels` are as in `_decomposition_system`.
function _superset_system(
        sm::SymmetricModel, projections::AbstractVector{<:Orbital}, setting::StandardSetting, irreps,
        columns::AbstractVector{<:Integer},
    )
    lattice = M3(setting.lattice)
    ops = [(M3(op.W), V3(op.v)) for op in Wannier.symmetry_operations(sm) if !op.time_reversal]
    same(x, y) = _isint(x - y; atol = 1.0e-5)
    positions = [V3(x) for x in setting.atom_positions]
    shells = Wannier._superset_shells(projections, sm.crystal, columns)
    # the orbits of the atoms: first atom of each, with the operations that reach its sites
    representatives = Int[]
    for (i, x) in enumerate(positions)
        any(r -> setting.atom_labels[r] == setting.atom_labels[i] && any(g -> same(g[1] * positions[r] + g[2], x), ops), representatives) ||
            push!(representatives, i)
    end
    shared(i) = count(r -> setting.atom_wyckoff[r] == setting.atom_wyckoff[i], representatives) > 1
    function wyckoff_label(i)
        shared(i) || return setting.atom_wyckoff[i]
        twins = [r for r in representatives if setting.atom_wyckoff[r] == setting.atom_wyckoff[i] && setting.atom_labels[r] == setting.atom_labels[i]]
        suffix = length(twins) > 1 ? ",$(findfirst(==(i), twins))" : ""
        return "$(setting.atom_wyckoff[i])($(setting.atom_labels[i])$suffix)"
    end
    found = NamedTuple[]
    for i in representatives
        species = setting.atom_labels[i]
        sites = Tuple{V3, M3}[]
        for (W, v) in ops
            center = W * positions[i] + v
            any(site -> same(site[1], center), sites) || push!(sites, (center, Wannier._cartesian_rotation(W, lattice)))
        end
        ls = sort!(unique(l for (key, l, j) in keys(shells) if key == species && isnothing(j) && 0 <= l <= _MAX_L_HARMONICS))
        for l in ls
            decomposition = Wannier.decompose_site_orbitals(setting, i, l)
            for term in decomposition.terms, (copy, block) in enumerate(term.orbitals)
                # the block at every site of the orbit, in the rotated local axes
                orbit = [
                    HydrogenOrbital(; center, n = 1, o.l, o.m, α = 1.0, zaxis = R * V3(o.zaxis), xaxis = R * V3(o.xaxis))
                        for (center, R) in sites for o in block
                ]
                for (ir, radial) in enumerate(shells[(species, l, nothing)])
                    piece = Orbital[]
                    for o in orbit
                        c = findfirst(columns) do c
                            q = projections[c]
                            q.l == o.l && Wannier._radial(q) == radial && same(V3(q.center), V3(o.center))
                        end
                        isnothing(c) && break
                        push!(piece, Wannier._with_radial(o, projections[columns[c]]))
                    end
                    length(piece) == length(orbit) || continue
                    push!(
                        found, (;
                            key = (i, term.site_irrep), wyckoff = wyckoff_label(i), decomposition.site_symmetry,
                            term.site_irrep, orbit, piece, rank = (l, copy, ir),
                        ),
                    )
                end
            end
        end
    end
    # columns in the order of `calc_bandreps`, then those of the other positions
    brs = calc_bandreps(setting.spacegroup_number, Val(3); timereversal = irreps.time_reversal)
    tabulated = collect(
        zip(
            [_wyckoff_label(Crystalline.position(group(b.siteir))) for b in brs],
            _site_irrep_labels(setting.spacegroup_number, brs, irreps.time_reversal),
        )
    )
    keys_found = unique(f.key for f in found)
    order = Dict(
        key => something(findfirst(==((setting.atom_wyckoff[key[1]], key[2])), tabulated), length(tabulated) + n)
            for (n, key) in enumerate(keys_found)
    )
    sort!(keys_found; by = key -> (order[key], key[1]))
    members = [sort!(filter(f -> f.key == key, found); by = f -> f.rank) for key in keys_found]
    contents = map(members) do m
        induced = Wannier.induced_irreps(first(m).orbit, setting; irreps.time_reversal)
        Dict(klabel => Dict(content) for (klabel, content) in zip(induced.klabels, induced.irreps))
    end
    row_labels, target = Tuple{Int, String}[], Int[]
    for (i, klabel) in enumerate(irreps.klabels)
        window = Dict(irreps.irreps[i])
        labels = sort!(collect(union(keys(window), (keys(get(c, klabel, Dict{String, Int}())) for c in contents)...)))
        append!(row_labels, [(i, label) for label in labels])
        append!(target, [get(window, label, 0) for label in labels])
    end
    B = Int[
        get(get(c, irreps.klabels[i], Dict{String, Int}()), label, 0) for (i, label) in row_labels, c in contents
    ]
    return (;
        B, target, row_labels, dims = [length(first(m).piece) for m in members],
        upper = length.(members), pieces = [[f.piece for f in m] for m in members],
        wyckoffs = [first(m).wyckoff for m in members], site_symmetries = [first(m).site_symmetry for m in members],
        site_irreps = [first(m).site_irrep for m in members],
    )
end

# The candidates of `dimension` functions of a `_superset_system`: every
# combination of its columns between the frozen content and that of the
# window, each realized by the choices of pieces of its columns.
function _superset_candidates(system, irreps, frozen_states, dimension::Integer, max_candidates::Integer, max_solutions::Integer)
    (; B, target, row_labels, dims, upper, pieces) = system
    lower, n_frozen = _frozen_content(irreps, frozen_states, row_labels)
    dimension >= maximum(n_frozen) || throw(
        ArgumentError("dimension $dimension is below the $(maximum(n_frozen)) frozen bands at a maximal kpoint"),
    )
    dimension <= irreps.dimension || throw(
        ArgumentError("dimension $dimension exceeds the $(irreps.dimension) bands of the window"),
    )
    solutions = _bounded_solutions(B, lower, target, dims, dimension, max_solutions; upper)
    truncated = length(solutions) >= max_solutions
    sort!(solutions; by = c -> (count(>(0), c), sum(c), findall(>(0), c)))
    realizations = map(solutions) do c
        terms = [
            BandRepresentationTerm(system.wyckoffs[j], system.site_symmetries[j], system.site_irreps[j], c[j], dims[j], j)
                for j in eachindex(c) if c[j] > 0
        ]
        label = string(
            BandRepresentationCombination(
                irreps.setting.spacegroup_number, irreps.time_reversal, irreps.spinful, :elementary, dimension, terms,
            ),
        )
        used = findall(>(0), c)
        choices = Iterators.product((_subsets(length(pieces[j]), c[j]) for j in used)...)
        variants = [
            reduce(vcat, [pieces[j][i] for (j, subset) in zip(used, choice) for i in subset]; init = Orbital[])
                for choice in Iterators.take(choices, max_candidates)
        ]
        truncated |= length(choices) > max_candidates
        (label, variants)
    end
    return realizations, truncated
end

# one candidate of each combination in turn, so that the variants of the
# first combination do not use up `max_candidates`
function _interleave(realizations, max_candidates::Integer)
    candidates, labels = Vector{Orbital}[], String[]
    truncated = false
    for i in 1:maximum(r -> length(r[2]), realizations; init = 0), (label, variants) in realizations
        i <= length(variants) || continue
        if length(candidates) >= max_candidates
            truncated = true
            break
        end
        push!(candidates, variants[i])
        push!(labels, label)
    end
    return candidates, labels, truncated
end

# whether the candidates come from the superset's own band representations
# (`_superset_system`): spinless bands with time reversal. Spinors go through
# the band representations of the maximal Wyckoff positions.
_induces_from_superset(sm::SymmetricModel, irreps) = !Wannier.isspinor(sm) && irreps.time_reversal

function Wannier.basis_candidates(
        sm::SymmetricModel, projections::AbstractVector{<:Orbital}, setting::StandardSetting;
        window::Tuple{Real, Real}, frozen_states::AbstractMatrix{Bool} = sm.frozen_states,
        dimension::Integer, max_candidates::Integer = 20, max_solutions::Integer = 1000,
        columns::AbstractVector{<:Integer} = collect(eachindex(projections)),
    )
    irreps = Wannier.bloch_irreps(sm, setting; window)
    _induces_from_superset(sm, irreps) ||
        return _maximal_position_candidates(sm, projections, setting, irreps, frozen_states, dimension, max_candidates, columns)
    system = _superset_system(sm, projections, setting, irreps, columns)
    return _basis_candidates(system, irreps, frozen_states, dimension, max_candidates, max_solutions)
end

function _basis_candidates(system, irreps, frozen_states, dimension, max_candidates, max_solutions)
    realizations, truncated = _superset_candidates(system, irreps, frozen_states, dimension, max_candidates, max_solutions)
    candidates, labels, more = _interleave(realizations, max_candidates)
    return (; candidates, combinations = labels, outside_superset = String[], truncated = truncated | more, irreps.missing_klabels)
end

# Spinors: every band representation of the maximal Wyckoff positions that
# fits, realized by orbitals of the superset where it can be.
function _maximal_position_candidates(sm, projections, setting, irreps, frozen_states, dimension, max_candidates, columns)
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
    candidates, labels, more = _interleave(realizations, max_candidates)
    return (; candidates, combinations = labels, outside_superset, truncated = truncated | more, irreps.missing_klabels)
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
    # the irreps of the window and the band representations of the superset, once
    irreps = Wannier.bloch_irreps(sm, setting; window = outer_window)
    system = _induces_from_superset(sm, irreps) ? _superset_system(sm, projections, setting, irreps, columns) : nothing
    for dimension in first(setup.dimensions):largest
        found = isnothing(system) ?
            _maximal_position_candidates(sm, projections, setting, irreps, setup.frozen, dimension, max_screened, columns) :
            _basis_candidates(system, irreps, setup.frozen, dimension, max_screened, 1000)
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
