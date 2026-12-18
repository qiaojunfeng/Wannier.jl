# Enumeration of the candidate bases of `select_basis` from the band
# representations of the space group, and the detached band groups that
# shrink its window and superset. Docstrings in src/basis_selection/.

using Wannier: BasisCandidate, BasisSelection, DetachedGroup, SymmetricModel
using WannierIO: Orbital

# The site irreps of the shells `ls` of atom `i`, each copy as the orbitals
# that carry it on every site of the orbit of the atom (rotated local axes),
# with its rank `(l, copy)` among the pieces of one site irrep.
function _site_blocks(setting::StandardSetting, ops, i::Integer, ls)
    lattice = M3(setting.lattice)
    x0 = V3(setting.atom_positions[i])
    sites = Tuple{V3, M3}[]
    for (W, v) in ops
        center = W * x0 + v
        any(site -> _isint(site[1] - center; atol = 1.0e-5), sites) ||
            push!(sites, (center, Wannier._cartesian_rotation(W, lattice)))
    end
    blocks = NamedTuple[]
    for l in ls
        for term in Wannier.decompose_site_orbitals(setting, i, l).terms, (copy, block) in enumerate(term.orbitals)
            orbit = [
                HydrogenOrbital(; center, n = 1, o.l, o.m, α = 1.0, zaxis = R * V3(o.zaxis), xaxis = R * V3(o.xaxis))
                    for (center, R) in sites for o in block
            ]
            push!(blocks, (; term.site_irrep, orbit, rank = (l, copy)))
        end
    end
    return blocks
end

# The same for spinor shells: the site coreps of the site group of `x0`, in
# the provisional labels of `_corep_labels`, each carried by the spinor
# projections of a shell (a superset of l ⊗ ½ shells) or by its relativistic
# |l j m_j⟩ orbitals (a superset of such shells).
function _spinor_site_blocks(setting::StandardSetting, irreps, projections, x0, ls)
    ops = _operations(_setting_symops(setting), setting.lattice)
    sites, cosets, stabilizer = _orbit(ops, x0)
    identity = findfirst(i -> ops[i].W == I && _isint(ops[i].v), stabilizer)
    coreps = _site_representations(ops, "", x0, true, irreps.time_reversal)
    j_resolved = Wannier._is_j_resolved(projections)
    blocks = NamedTuple[]
    for (e, label) in zip(coreps, _corep_labels(coreps))
        χ = e.site_character
        corep = (; χ, dimension = round(Int, real(χ[identity])), ν = sum(abs2, χ) / length(stabilizer))
        for (copy, option) in enumerate(_spinor_site_options(ops, stabilizer, corep, ls))
            # an s shell is s ⊗ ½ and s½ at once
            (option.family isa Val{:coupled}) == j_resolved || option.l == 0 || continue
            orbit = Union{SpinorHydrogenOrbital, RelativisticHydrogenOrbital}[
                _spinor_orbital(option.family, option.l, spec, sites[j], ops[c].R * option.z, ops[c].R * option.x)
                    for (j, c) in enumerate(cosets) for spec in option.specs
            ]
            push!(blocks, (; site_irrep = label, orbit = _narrow_orbitals(orbit), rank = (option.l, copy)))
        end
    end
    return blocks
end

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
        ls = sort!(unique(l for (key, l, _) in keys(shells) if key == species && 0 <= l <= _MAX_L_HARMONICS))
        blocks = Wannier.isspinor(sm) ? _spinor_site_blocks(setting, irreps, projections, positions[i], ls) :
            _site_blocks(setting, ops, i, ls)
        site_symmetry = Wannier.decompose_site_orbitals(setting, i, 0).site_symmetry
        for block in blocks
            # one piece per radial function the superset holds for the shell
            variants = Wannier._radial_variants(block.orbit, projections, sm.crystal, columns)
            for (ir, piece) in enumerate(variants)
                try
                    Wannier._projection_combination(view(projections, columns), piece)
                catch err
                    err isa ArgumentError || rethrow()
                    continue
                end
                push!(
                    found, (;
                        key = (i, block.site_irrep), wyckoff = wyckoff_label(i), site_symmetry, block.site_irrep,
                        block.orbit, piece, rank = (block.rank..., ir),
                    ),
                )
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
        key => (
            something(findfirst(t -> t[1] == setting.atom_wyckoff[key[1]], tabulated), length(tabulated) + 1),
            key[1],
            something(findfirst(==((setting.atom_wyckoff[key[1]], key[2])), tabulated), length(tabulated) + n),
        ) for (n, key) in enumerate(keys_found)
    )
    sort!(keys_found; by = key -> order[key])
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

function Wannier.basis_candidates(
        sm::SymmetricModel, projections::AbstractVector{<:Orbital}, setting::StandardSetting;
        window::Tuple{Real, Real}, frozen_states::AbstractMatrix{Bool} = sm.frozen_states,
        dimension::Integer, max_candidates::Integer = 20, max_solutions::Integer = 1000,
        columns::AbstractVector{<:Integer} = collect(eachindex(projections)),
    )
    irreps = Wannier.bloch_irreps(sm, setting; window)
    system = _superset_system(sm, projections, setting, irreps, columns)
    return _basis_candidates(system, irreps, frozen_states, dimension, max_candidates, max_solutions)
end

function _basis_candidates(system, irreps, frozen_states, dimension, max_candidates, max_solutions)
    realizations, truncated = _superset_candidates(system, irreps, frozen_states, dimension, max_candidates, max_solutions)
    candidates, labels, more = _interleave(realizations, max_candidates)
    return (; candidates, combinations = labels, truncated = truncated | more, irreps.missing_klabels)
end

# the irreps the orbitals induce, through their Wannier symmetry so that
# every orbital type is covered
function _induced_irreps(sm::SymmetricModel, orbitals, setting::StandardSetting)
    symops = Wannier.symmetry_operations(sm)
    reps = Wannier.orbital_reps(orbitals, symops, Wannier.real_lattice(sm))
    symmetry = Wannier.WannierSymmetry(symops, reps, [o.center for o in orbitals]; spinors = Wannier.isspinor(sm))
    return Wannier.induced_irreps(symmetry, setting)
end

function Wannier.detached_groups(
        sm::SymmetricModel, projections::AbstractVector{<:Orbital}, setting::StandardSetting;
        below::Real, semicore::AbstractVector{<:Integer} = Int[],
        min_projectability::Real = 0.9, atol_gap::Real = 0.1, projector_overlaps = nothing,
        E_ref::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
    )
    E = sm.eigenvalues
    n_bands, n_kpts = size(E)
    # the gap above band n, on the mesh and on the reference kpoints: a mesh
    # alone can miss a crossing between its points
    separation(X, n) = minimum(view(X, n + 1, :)) - maximum(view(X, n, :))
    gap(n) = isnothing(E_ref) || n >= size(E_ref, 1) ? separation(E, n) : min(separation(E, n), separation(E_ref, n))
    # a boundary after band n: a global gap, so that an energy separates the groups
    boundaries = [n for n in 1:(n_bands - 1) if gap(n) >= atol_gap && maximum(view(E, n, :)) < below]
    # the shells of the superset: columns of one orbit of equivalent atoms,
    # radial function and l
    symops = Wannier.symmetry_operations(sm)
    shell_of = map(projections) do o
        (Wannier._site_orbit(o.center, sm.crystal, symops), Wannier._radial(o), o.l)
    end
    shells = [findall(==(key), shell_of) for key in unique(shell_of)]
    # per shell, the projectability of every state onto it
    shell_weights = [Wannier._column_weights(sm.gauges, projector_overlaps, shell) for shell in shells]
    groups = DetachedGroup[]
    starts = [1; boundaries .+ 1]
    for (i, top) in enumerate(boundaries), bottom in starts[1:i]
        bands = bottom:top
        # The shells of the group: those with the largest part of their weight
        # in its bands, taken in that order until they have as many orbitals
        # as the group has bands. A shell spans as many states per kpoint as
        # it has orbitals, so that this part is close to 1 for a shell of the
        # group. It is not close to 0 for the others: a diffuse orbital
        # overlaps the shells of its neighbours.
        part = [sum(view(shell_weights[j], bands, :)) / (length(shell) * n_kpts) for (j, shell) in enumerate(shells)]
        orbitals = Int[]
        for j in sortperm(part; rev = true)
            length(orbitals) < length(bands) || break
            append!(orbitals, shells[j])
        end
        sort!(orbitals)
        length(orbitals) == length(bands) || continue
        projectability = minimum(view(Wannier._column_weights(sm.gauges, projector_overlaps, orbitals), bands, :))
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
        frozen_margin::Real = 0.5,
        reference_bands::AbstractUnitRange{<:Integer} = axes(E_ref, 1),
        projector_overlaps = nothing,
        min_superset_projectability::Real = 0.9,
        stop_at_first_pass::Bool = false,
        n_restarts::Integer = 0,
        objective::Wannier.Objective = Wannier.Frechet(),
        dis_proj_min::Union{Nothing, Real} = nothing,
        dis_proj_max::Union{Nothing, Real} = nothing,
        freeze_by_projectability::Bool = false,
        projectability_weight::Union{Nothing, Real} = 100,
        order::Symbol = :projectability,
        max_failures::Integer = 8,
        max_iter::Integer = 1000,
        g_tol::Real = 1.0e-5,
        atol_degeneracy::Real = 1.0e-4,
        show_progress::Bool = false,
        max_candidates::Integer = 20, max_screened::Integer = 20 * max_candidates,
        max_dimension::Union{Nothing, Integer} = nothing,
        semicore::AbstractVector{<:Integer} = Int[],
        detach::Symbol = :semicore,
        detach_below::Real = isfinite(target_window[1]) ? target_window[1] : target_window[2],
        atol_gap::Real = 0.1,
    ) where {T}
    order in (:dimension, :projectability) ||
        throw(ArgumentError("order must be :dimension or :projectability, got $(repr(order))"))
    detach in (:none, :semicore, :all) ||
        throw(ArgumentError("detach must be :none, :semicore or :all, got $(repr(detach))"))
    # the groups below `detach_below` that can leave the search with their orbitals
    groups = detach === :none ? DetachedGroup[] : Wannier.detached_groups(
            sm, projections, setting; semicore, projector_overlaps, min_projectability = min_superset_projectability, atol_gap,
            below = detach_below, E_ref = view(E_ref, reference_bands, :),
        )
    removable = filter(g -> first(g.bands) == 1 && g.irreps_match && (detach === :all || g.removed), groups)
    sort!(removable; by = g -> last(g.bands), rev = true)
    # Remove the largest group that leaves the states above it inside the span
    # of the remaining orbitals, which is measured in the bands above the
    # group (`_without_bands`).
    requested = (target_window, outer_window)
    superset = (sm, projector_overlaps)
    removed, setup, columns = nothing, nothing, Int[]
    for group in [removable; nothing]
        columns = collect(eachindex(projections))
        target_window, outer_window = requested
        sm, projector_overlaps = superset
        if !isnothing(group)
            columns = setdiff(columns, group.orbitals)
            top = last(group.bands)
            edge = (maximum(view(sm.eigenvalues, top, :)) + minimum(view(sm.eigenvalues, top + 1, :))) / 2
            outer_window = (max(outer_window[1], edge), outer_window[2])
            isfinite(target_window[1]) && target_window[1] < edge && (target_window = (edge, target_window[2]))
            gauges, projector_overlaps = Wannier._without_bands(sm.gauges, projector_overlaps, group.bands)
            sm = SymmetricModel(
                sm.crystal, sm.constraint, sm.overlaps, gauges, sm.eigenvalues, sm.frozen_states, sm.included_states,
            )
        end
        setup = Wannier._selection_setup(
            sm, projections, kpoints, E_ref; target_window, outer_window, frozen_margin,
            reference_bands, min_superset_projectability, atol_degeneracy, columns, projector_overlaps,
        )
        removed = group
        setup isa BasisSelection && setup.outcome === :projector_outside_superset && !isnothing(group) || break
    end
    groups = [DetachedGroup(g.bands, g.gap, g.orbitals, g.projectability, g.irreps_match, g === removed) for g in groups]
    setup isa BasisSelection && return Wannier._with_detached(setup, groups)

    largest = isnothing(max_dimension) ? last(setup.dimensions) : min(last(setup.dimensions), max_dimension)
    tested, screened = BasisCandidate{T}[], BasisCandidate{T}[]
    missing_klabels, unexplored = String[], Int[]
    passed = false
    # the irreps of the window and the band representations of the superset, once
    irreps = Wannier.bloch_irreps(sm, setting; window = outer_window)
    system = _superset_system(sm, projections, setting, irreps, columns)
    for dimension in first(setup.dimensions):largest
        found = _basis_candidates(system, irreps, setup.frozen, dimension, max_screened, 1000)
        union!(missing_klabels, found.missing_klabels)
        pending = [
            Wannier._screen_candidate(
                sm, projections, orbitals, label, setup; check_feasibility = order !== :projectability,
            )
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
            min_projectability = min_superset_projectability,
        )
        passed && break
    end
    # by projectability: the candidates of every dimension in one order
    order === :projectability && (
        passed = Wannier._test_candidates!(
            tested, sm, projections, screened, setup;
            atol_rms, atol_max, stop_at_first_pass, order, n_restarts, objective, dis_proj_min, dis_proj_max,
            freeze_by_projectability, projectability_weight, max_failures, max_iter, g_tol, show_progress,
            min_projectability = min_superset_projectability,
        )
    )
    passed || append!(unexplored, (largest + 1):last(setup.dimensions))
    note = isempty(missing_klabels) ? "" :
        "; the mesh misses the maximal kpoints $(join(missing_klabels, ", ")), so the band representations are under-determined"
    return Wannier._selection(tested, setup; unexplored_dimensions = unexplored, detached = groups, note)
end
