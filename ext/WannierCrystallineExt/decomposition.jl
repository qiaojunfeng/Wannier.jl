# Non-negative integer decomposition of a maximal-kpoint irrep content into
# the band representations of the maximal Wyckoff positions.

"""
All non-negative integer `c` with `lower ≤ B c ≤ upper_rows` row by row and
`dims ⋅ c = total`, by depth-first search over the columns with the
multiplicity of each column bounded by the remaining room of its rows (and
by `upper`); at most `max_solutions`. The exact decomposition is
`lower == upper_rows`.
"""
function _bounded_solutions(
        B, lower, upper_rows, dims, total, max_solutions; upper = fill(typemax(Int), size(B, 2)),
    )
    nrow, ncol = size(B)
    # last column that can still supply row i
    last_supply = [something(findlast(>(0), view(B, i, :)), 0) for i in 1:nrow]
    solutions = Vector{Int}[]
    c = zeros(Int, ncol)
    function search(j, filled, remaining_dim)
        length(solutions) >= max_solutions && return
        if remaining_dim == 0
            all(i -> filled[i] >= lower[i], 1:nrow) && push!(solutions, copy(c))
            return
        end
        j > ncol && return
        any(i -> filled[i] < lower[i] && last_supply[i] < j, 1:nrow) && return
        column = view(B, :, j)
        cmax = min(remaining_dim ÷ dims[j], upper[j])
        for i in 1:nrow
            column[i] > 0 && (cmax = min(cmax, (upper_rows[i] - filled[i]) ÷ column[i]))
        end
        for cj in cmax:-1:0
            c[j] = cj
            search(j + 1, filled .+ cj .* column, remaining_dim - cj * dims[j])
        end
        c[j] = 0
        return
    end
    search(1, zeros(Int, nrow), total)
    return solutions
end

_nonnegative_solutions(B, target, dims, total, max_solutions; kwargs...) =
    _bounded_solutions(B, collect(target), collect(target), dims, total, max_solutions; kwargs...)

# Site-irrep labels of `calc_bandreps` in the BCS convention: Crystalline
# names some site irreps differently from the BCS tables (B₂g ↔ B₃g at the
# 3f/3g sites of P6/mmm, `E` for the `¹E²E` pair of C₃, ...). A band
# representation whose irrep content equals exactly one BCS elementary band
# representation at the same Wyckoff position takes its label. Site irreps
# whose band representations coincide at the maximal kpoints (B₂ and B₃ of
# 222 at 8b of I4₁/acd) match several: each keeps Crystalline's label when it
# is one of them, else takes one left over, so the labels at a position stay
# distinct. The others (composite ones, absent from the BCS tables) keep
# Crystalline's.
function _site_irrep_labels(sgnum, brs, time_reversal)
    table = Crystalline.bandreps(sgnum, 3; timereversal = time_reversal, spinful = false, allpaths = false)
    labels = vcat([Crystalline.label.(lgirs) for lgirs in Crystalline.irreps(first(brs).n)]...)
    content(pairs) = Dict(p for p in pairs if p[2] != 0)
    hits = map(brs) do b
        wyckoff = _wyckoff_label(Crystalline.position(group(b.siteir)))
        mine = content(zip(labels, vcat(multiplicities(b.n)...)))
        [replace(r.label, "↑G" => "") for r in table if r.wyckpos == wyckoff && content(zip(table.irlabs, r.irvec)) == mine]
    end
    names = [length(h) == 1 ? only(h) : Crystalline.label(b.siteir) for (b, h) in zip(brs, hits)]
    wyckoffs = [_wyckoff_label(Crystalline.position(group(b.siteir))) for b in brs]
    for w in unique(wyckoffs)
        ambiguous = [j for j in eachindex(brs) if wyckoffs[j] == w && length(hits[j]) > 1]
        taken = Set(names[j] for j in eachindex(brs) if wyckoffs[j] == w && length(hits[j]) == 1)
        keep = [j for j in ambiguous if names[j] in hits[j] && !(names[j] in taken)]
        union!(taken, names[keep])
        for j in setdiff(ambiguous, keep)
            names[j] = first(h for h in hits[j] if !(h in taken))
            push!(taken, names[j])
        end
    end
    return names
end

function _band_representation_term(b::NewBandRep, site_irrep, multiplicity, index)
    wp = Crystalline.position(group(b.siteir))
    return BandRepresentationTerm(
        _wyckoff_label(wp), b.siteir.pglabel, site_irrep, multiplicity, occupation(b.n), index,
    )
end

function _check_missing_kpoints(irreps::MaximalKpointIrreps, allow_missing_kpoints::Bool)
    isempty(irreps.missing_klabels) && return nothing
    allow_missing_kpoints || throw(
        ArgumentError(
            "the mesh misses the maximal kpoints $(join(irreps.missing_klabels, ", ")); the " *
                "decomposition is under-determined. Use a mesh that contains them, or pass " *
                "`allow_missing_kpoints = true`",
        ),
    )
    @warn "decomposing without the maximal kpoints $(join(irreps.missing_klabels, ", "))"
    return nothing
end

"""
The linear system `B c = target` of the decomposition: one row per irrep at
the maximal kpoints on the mesh, one column per candidate band
representation, with the candidate dimensions `dims` and the capacities
`upper` (copies the candidate can carry; unbounded except for spinful
`:projections`), and a `term(j, c)` builder of the `BandRepresentationTerm`
of `c` copies of column `j`.
"""
function _decomposition_system(irreps::MaximalKpointIrreps, basis::Symbol)
    irreps.spinful && return _spinful_system(irreps, basis)
    sgnum = irreps.setting.spacegroup_number
    brs = calc_bandreps(sgnum, Val(3); timereversal = irreps.time_reversal)
    rows, row_labels, target = Tuple{Int, Int}[], Tuple{Int, String}[], Int[]
    for (ik, lgirs) in enumerate(Crystalline.irreps(first(brs).n))
        i = findfirst(==(klabel(first(lgirs))), irreps.klabels)
        isnothing(i) && continue
        content = Dict(irreps.irreps[i])
        labels = Crystalline.label.(lgirs)
        issubset(keys(content), labels) || throw(ArgumentError("irrep labels $(collect(keys(content))) at $(irreps.klabels[i]) are not those of space group $sgnum"))
        for (a, l) in enumerate(labels)
            push!(rows, (ik, a))
            push!(row_labels, (i, l))
            push!(target, get(content, l, 0))
        end
    end
    B = [multiplicities(b.n)[ik][a] for (ik, a) in rows, b in brs]
    dims = [occupation(b.n) for b in brs]
    site_irreps = _site_irrep_labels(sgnum, brs, irreps.time_reversal)
    term(j, c) = _band_representation_term(brs[j], site_irreps[j], c, j)
    return (; B, target, row_labels, dims, upper = fill(typemax(Int), length(brs)), term)
end

# The irrep content of the frozen multiplets of `irreps` on the rows
# `row_labels` of the decomposition system: `frozen` is an energy window
# `(min, max)` in eV or a `n_bands × nk_ibz` mask on the IBZ kpoints of the
# `.isym` (`kpoint_indices`); a multiplet is frozen when its energy lies in
# the window, or when all its states are masked (a partly masked multiplet is
# an error, as the frozen states must carry whole irreps).
function _frozen_content(irreps::MaximalKpointIrreps, frozen, row_labels)
    isempty(irreps.multiplets) && throw(ArgumentError("`frozen` needs Bloch bands with their multiplets, not trial orbitals"))
    content = [Dict{String, Int}() for _ in irreps.multiplets]
    n_frozen = zeros(Int, length(irreps.multiplets))
    for (i, multiplets) in enumerate(irreps.multiplets), m in multiplets
        _isfrozen_multiplet(m, frozen, irreps, i) || continue
        n_frozen[i] += length(m.bands)
        for (label, mult) in m.irreps
            content[i][label] = get(content[i], label, 0) + mult
        end
    end
    return [get(content[i], l, 0) for (i, l) in row_labels], n_frozen
end

function _isfrozen_multiplet(m, frozen::AbstractMatrix{Bool}, irreps, i)
    states = view(frozen, m.bands, irreps.kpoint_indices[i])
    any(states) && !all(states) && throw(
        ArgumentError(
            "the frozen mask cuts the multiplet of bands $(m.bands) at $(irreps.klabels[i]) " *
                "(IBZ kpoint $(irreps.kpoint_indices[i])); frozen states must carry whole irreps",
        ),
    )
    return all(states)
end
_isfrozen_multiplet(m, frozen, irreps, i) = first(frozen) <= m.energy <= last(frozen)

function Wannier.decompose_band_representation(
        irreps::MaximalKpointIrreps; basis::Symbol = :elementary, max_solutions::Integer = 1000,
        allow_missing_kpoints::Bool = false, frozen = nothing, dimension = nothing,
    )
    basis in (:elementary, :projections) || throw(ArgumentError("basis must be :elementary or :projections, got $(repr(basis))"))
    _check_missing_kpoints(irreps, allow_missing_kpoints)
    (; B, target, row_labels, dims, upper, term) = _decomposition_system(irreps, basis)
    solutions = if isnothing(frozen) && isnothing(dimension)
        _nonnegative_solutions(B, target, dims, irreps.dimension, max_solutions; upper)
    else
        # bands inside the window: frozen ≤ target ≤ window, any dimension
        # from the largest frozen count up to the window
        lower, n_frozen = isnothing(frozen) ? (zero(target), [0]) : _frozen_content(irreps, frozen, row_labels)
        dimensions = isnothing(dimension) ? (maximum(n_frozen):irreps.dimension) : dimension
        dimensions = isa(dimensions, Integer) ? (dimensions:dimensions) : dimensions
        first(dimensions) >= maximum(n_frozen) || throw(
            ArgumentError("dimension $dimensions is below the $(maximum(n_frozen)) frozen bands at a maximal kpoint"),
        )
        last(dimensions) <= irreps.dimension || throw(
            ArgumentError("dimension $dimensions exceeds the $(irreps.dimension) bands of the window"),
        )
        found = Vector{Int}[]
        for n in dimensions
            append!(found, _bounded_solutions(B, lower, target, dims, n, max_solutions - length(found); upper))
            # the default stops at the smallest dimension that has solutions
            isnothing(dimension) && !isempty(found) && break
            length(found) >= max_solutions && break
        end
        found
    end
    length(solutions) >= max_solutions && @warn "stopped at max_solutions = $max_solutions decompositions"
    sort!(solutions; by = c -> (dot(dims, c), count(>(0), c), sum(c), findall(>(0), c)))
    # the spinless `:projections` basis is the elementary one: every spinless
    # band representation of a maximal position is a candidate
    reported = irreps.spinful ? basis : :elementary
    return map(solutions) do c
        terms = [term(j, c[j]) for j in eachindex(c) if c[j] > 0]
        BandRepresentationCombination(
            irreps.setting.spacegroup_number, irreps.time_reversal, irreps.spinful, reported,
            dot(dims, c), terms,
        )
    end
end

"""
Topology class of the symmetry-data vector `n` in the lattice spanned by the
columns of `B` (Smith normal form `B = S Λ T`, `y = S⁻¹ n`): `:incompatible`
when `n` is not even a rational combination (`y_j ≠ 0` beyond the rank),
`:stable` when it is rational but not integral (`y_j ≢ 0 mod λ_j`), and
otherwise `:fragile` or `:band_representation` depending on whether a
non-negative integer solution exists. Also the nontrivial invariant factors
`λ_j > 1` (the indicator group) and the indicators `y_j mod λ_j`.
"""
function _classify(B, n, dims, total, upper)
    F = Crystalline.smith(Matrix{Int}(B))
    y = F.Sinv * n
    λ = abs.(F.SNF)
    rank = count(!iszero, λ)
    nontrivial = findall(>(1), view(λ, 1:rank))
    group = λ[nontrivial]
    any(!iszero, view(y, (rank + 1):length(y))) && return (:incompatible, group, Int[])
    indicators = [mod(y[i], λ[i]) for i in nontrivial]
    any(i -> mod(y[i], λ[i]) != 0, 1:rank) && return (:stable, group, indicators)
    B0, n0 = B[1:(end - 1), :], n[1:(end - 1)]
    kind = isempty(_nonnegative_solutions(B0, n0, dims, total, 1; upper)) ? :fragile : :band_representation
    return (kind, group, indicators)
end

function Wannier.classify_band_topology(irreps::MaximalKpointIrreps; allow_missing_kpoints::Bool = false)
    _check_missing_kpoints(irreps, allow_missing_kpoints)
    (; B, target, dims, upper) = _decomposition_system(irreps, :elementary)
    # the dimension row (band connectivity) closes the lattice at every kpoint set
    kind, group, indicators = _classify(vcat(B, transpose(dims)), vcat(target, irreps.dimension), dims, irreps.dimension, upper)
    return BandTopology(kind, group, indicators, copy(irreps.missing_klabels))
end

# ---------------------------------------------------------------- spinful

"""
Band representations whose site representation is a spinless site irrep
⊗ spin ½, realized by the lowest s, p or d option of that irrep (the targets
w90 spinor projections can express), with their `calc_bandreps` index and
BCS site-irrep label, the site symmetry, and the capacity: the number of
copies the orbitals can carry (independent s, p, d options times the atom
orbits of a position with free parameters); irreps without an s, p or d
option are skipped.
"""
function _projection_representations(setting, ops, time_reversal)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    sgnum = setting.spacegroup_number
    brs = calc_bandreps(sgnum, Val(3); timereversal = time_reversal)
    names = _site_irrep_labels(sgnum, brs, time_reversal)
    positions = Dict(label => τ0 for (label, τ0, _) in _maximal_positions(setting))
    out = Tuple{_InducedRep, Int, String, String, Int}[]
    sg = _spacegroup(sgnum)
    for (j, b) in enumerate(brs)
        siteg = group(b.siteir)
        Rs = [Wannier._cartesian_rotation(_to_user(P, p, _seitz(g))[1], setting.lattice) for g in operations(siteg)]
        options = _site_orbitals(Rs, [tr(m) for m in b.siteir.matrices])
        isempty(options) && continue
        l, mrs, z, x = first(options)
        V = Wannier._local_axes(z, x)
        C = reduce(hcat, [Wannier._orbital_coefficients(l, mr, V)[l] for mr in mrs])
        V0 = kron(Matrix{ComplexF64}(C), Matrix{ComplexF64}(I, 2, 2))
        wyckoff = _wyckoff_label(Crystalline.position(siteg))
        n_orbits = iszero(parent(Crystalline.position(siteg)).free) ? 1 :
            max(1, length(_atom_orbit_representatives(sg, Crystalline.position(siteg), setting, wyckoff)))
        push!(out, (_induce(ops, wyckoff, positions[wyckoff], l, V0, true), j, names[j] * "⊗½", b.siteir.pglabel, length(options) * n_orbits))
    end
    return out
end

# labels and site-symmetry labels of the elementary site coreps
function _elementary_labels(setting, ebrs)
    brs = calc_bandreps(setting.spacegroup_number, Val(3); timereversal = true)
    pglabel = Dict(_wyckoff_label(Crystalline.position(group(b.siteir))) => b.siteir.pglabel for b in brs)
    return [(label, pglabel[e.wyckoff]) for (e, label) in zip(ebrs, _corep_labels(ebrs))]
end

# provisional labels of site coreps, `"2c(d½)"`: the dimension, a letter per
# Wyckoff position and dimension in order of appearance, and the lowest
# spinor shell containing the corep
function _corep_labels(reps)
    counts = Dict{Tuple{String, Int}, Int}()
    return map(reps) do e
        d = length(e.site_character) > 0 ? round(Int, real(e.site_character[1])) : 0
        key = (e.wyckoff, d)
        counts[key] = get(counts, key, 0) + 1
        "$(d)$('a' + counts[key] - 1)($("spdf"[e.l + 1])½)"
    end
end

function _spinful_system(irreps::MaximalKpointIrreps, basis::Symbol)
    setting = irreps.setting
    ops = _operations(irreps.symops, setting.lattice)
    ebrs = _elementary_representations(setting, ops, true, irreps.time_reversal)
    candidates = if basis === :elementary
        [(e, j, name, pg, typemax(Int)) for (j, (e, (name, pg))) in enumerate(zip(ebrs, _elementary_labels(setting, ebrs)))]
    else
        _projection_representations(setting, ops, irreps.time_reversal)
    end
    columns = [Int[] for _ in candidates]
    target, row_labels = Int[], Tuple{Int, String}[]
    # the labels are defined at the canonical star members k0 = Pᵀ kv
    P = M3(setting.transformation)
    brs = calc_bandreps(setting.spacegroup_number, Val(3); timereversal = irreps.time_reversal)
    canonical = Dict(
        klabel(first(lgirs)) => transpose(P) * V3(Crystalline.position(group(first(lgirs)))())
            for lgirs in Crystalline.irreps(first(brs).n)
    )
    for (i, klabel) in enumerate(irreps.klabels)
        k = canonical[klabel]
        hs = _littlegroup(ops, k)
        irreducible, labels = _irreducible_basis(ebrs, ops, hs, true, k, klabel; irreps.time_reversal)
        content = Dict(irreps.irreps[i])
        issubset(keys(content), labels) || throw(ArgumentError("irrep labels $(collect(keys(content))) at $klabel do not match the induced basis"))
        append!(target, [get(content, l, 0) for l in labels])
        append!(row_labels, [(i, l) for l in labels])
        for (c, (e, _, _, _, _)) in enumerate(candidates)
            m = Dict(_basis_multiplicities(irreducible, labels, _induced_characters(e, ops, hs, true, k), "band representation at $klabel"))
            append!(columns[c], [get(m, l, 0) for l in labels])
        end
    end
    B = reduce(hcat, columns)
    dims = [size(c[1]) for c in candidates]
    # the :projections basis keeps only what s, p, d orbitals can carry
    upper = [c[5] for c in candidates]
    term(j, c) = BandRepresentationTerm(candidates[j][1].wyckoff, candidates[j][4], candidates[j][3], c, dims[j], candidates[j][2])
    return (; B, target, row_labels, dims, upper, term)
end
