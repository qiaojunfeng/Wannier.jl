# Trial orbitals carrying site irreps: real harmonics (w90 `(l, mr)`) that
# span one copy of a site irrep in symmetry-adapted local axes, the
# crystal-field splitting of an l shell at a site (`decompose_site_orbitals`),
# and the orbital sets inducing a band representation (`projection_options`,
# `suggest_projections`), rotated to every site of the Wyckoff orbit
# (ĝ w(r) = w(ĝ⁻¹ r) has its local axes rotated by the Cartesian R of ĝ; for
# improper ĝ the right-handed w90 local axes differ by the sign of the y-odd
# harmonics, which spans the same space).
#
# Site-irrep characters are those of Crystalline's (realified) site irreps,
# compared directly with the physical action of the harmonics; the induced
# band representation of every suggested set is checked at the maximal
# kpoints, which fixes the convention.

const _MAX_L = 2            # default angular momenta of suggested projections: s, p, d
const _MAX_L_HARMONICS = 3  # real harmonics of `orbital_reps`: up to f

# candidate local axes (zaxis, xaxis): the Cartesian axes first, then the
# rotation axes of the site operations (mirror normals included)
function _candidate_local_axes(Rs)
    axes = V3[]
    push_unique!(list, v) = begin
        n = norm(v)
        n < 1.0e-8 && return list
        u = v / n
        any(w -> abs(abs(dot(w, u)) - 1) < 1.0e-6, list) || push!(list, u)
        list
    end
    for R in Rs
        proper = det(R) * R
        isapprox(proper, I; atol = 1.0e-8) && continue
        F = eigen(Matrix(proper))
        i = findmin(abs.(F.values .- 1))[2]
        push_unique!(axes, V3(real.(F.vectors[:, i])))
    end
    cartesian = [V3(0, 0, 1), V3(1, 0, 0), V3(0, 1, 0)]
    zs = V3[]
    for z in vcat([cartesian[1]], axes, cartesian[2:3])
        push_unique!(zs, z)
    end
    candidates = Tuple{V3, V3}[]
    for z in zs
        xs = V3[]
        for a in vcat(cartesian[[2, 3, 1]], axes, [cross(z, a) for a in axes])
            push_unique!(xs, a - dot(a, z) * z)
        end
        append!(candidates, [(z, x) for x in xs])
    end
    return candidates
end

# connected components of the mr indices `S` under the operations `Ds`
function _invariant_blocks(Ds, S)
    parent = Dict(i => i for i in S)
    root(i) = parent[i] == i ? i : (parent[i] = root(parent[i]))
    for D in Ds, i in S, j in S
        abs(D[i, j]) > 1.0e-6 && (parent[root(i)] = root(j))
    end
    blocks = Dict{Int, Vector{Int}}()
    for i in S
        push!(get!(blocks, root(i), Int[]), i)
    end
    return sort!(collect(values(blocks)); by = first)
end

"""
One site irrep: its characters `χ` on the site operations, dimension, and
the norm `ν = ⟨χ, χ⟩` (1, or 2 (4) for a paired (doubled) corep).
"""
function _site_irrep(χ, Rs)
    identity = findfirst(R -> isapprox(R, I; atol = 1.0e-8), Rs)
    return (; χ, dimension = round(Int, real(χ[identity])), ν = sum(abs2, χ) / length(Rs))
end

"""Number of copies of the site irrep `irrep` in the `l` shell, from the block rotations `Δs`."""
_shell_multiplicity(Δs, irrep) = _character_multiplicity(tr.(Δs), irrep)

"""Number of copies of the site irrep `irrep` in a representation with characters `χs`."""
function _character_multiplicity(χs, irrep)
    m = sum(conj.(irrep.χ) .* χs) / (length(χs) * irrep.ν)
    abs(m - round(real(m))) < 1.0e-6 || error("non-integer multiplicity $m of a site irrep in a harmonic shell")
    return round(Int, real(m))
end

"""The site operations `Δs` of the `l` shell in the real harmonics `(l, mr)` of the local axes `(z, x)`."""
function _shell_matrices(Δs, l, (z, x))
    V = Wannier._local_axes(z, x)
    C = reduce(hcat, [Wannier._orbital_coefficients(l, mr, V)[l] for mr in 1:(2l + 1)])
    return [C' * Δ * C for Δ in Δs]
end

"""
The mr sets of the copies of `irrep` that are pure mr subsets of the shell
with operations `Ds` (one choice of local axes): the invariant blocks of the
dimension of the irrep inside its isotypic component, when that component is
itself spanned by harmonics; otherwise none.
"""
function _isolated_copies(Ds, irrep)
    (; χ, dimension, ν) = irrep
    projector = (dimension / (length(Ds) * ν)) * sum(conj(χ[g]) * Ds[g] for g in eachindex(Ds))
    weights = real(diag(projector))
    norm(projector - Diagonal(weights)) < 1.0e-6 || return Vector{Int}[]
    all(w -> abs(w) < 1.0e-6 || abs(w - 1) < 1.0e-6, weights) || return Vector{Int}[]
    blocks = _invariant_blocks(Ds, findall(w -> abs(w - 1) < 1.0e-6, weights))
    return filter(b -> length(b) == dimension, blocks)
end

"""
For each of `irreps` (with `multiplicities` in the `l` shell), the local
axes and the mr sets of its copies isolated in them. One choice of local
axes for all irreps when it isolates every copy; otherwise, per irrep, the
first candidate isolating all its copies, else the first isolating the most
(possibly none).
"""
function _shell_copies(Rs, l, irreps, multiplicities; candidates = _candidate_local_axes(Rs))
    Δs = [Wannier._block_rotation(l, R) for R in Rs]
    wanted = findall(>(0), multiplicities)
    best = [(0, Vector{Int}[], first(candidates)) for _ in irreps]
    for axes in candidates
        Ds = _shell_matrices(Δs, l, axes)
        copies = Dict(a => _isolated_copies(Ds, irreps[a]) for a in wanted)
        all(a -> length(copies[a]) == multiplicities[a], wanted) &&
            return [(a in wanted ? copies[a] : Vector{Int}[], axes) for a in eachindex(irreps)]
        for a in wanted
            n = length(copies[a])
            best[a][1] < multiplicities[a] && n > best[a][1] && (best[a] = (n, copies[a], axes))
        end
    end
    return [(blocks, axes) for (_, blocks, axes) in best]
end

"""
Orbital options `(l, mrs, zaxis, xaxis)` carrying the site irrep with
characters `χ` on the Cartesian site operations `Rs`, for the angular
momenta `ls` in increasing order; the options are linearly independent
(different `l`, or disjoint `mrs` of one choice of local axes).
"""
function _site_orbitals(Rs, χ; ls = 0:_MAX_L)
    irrep = _site_irrep(χ, Rs)
    candidates = _candidate_local_axes(Rs)
    options = Tuple{Int, Vector{Int}, V3, V3}[]
    for l in sort!(collect(ls))
        m = _shell_multiplicity([Wannier._block_rotation(l, R) for R in Rs], irrep)
        m == 0 && continue
        blocks, (z, x) = only(_shell_copies(Rs, l, [irrep], [m]; candidates))
        append!(options, [(l, b, z, x) for b in blocks])
    end
    return options
end

"""
An operation `g` of `sg` and the point `r0 = c + F α` of the parametrized
representative `r` of a Wyckoff position with `g x ≡ r0` (mod lattice), for
a point `x` (standard setting) of that position; `nothing` if there is none.
"""
function _onto_representative(sg, r, x)
    c, F = V3(parent(r).cnst), M3(parent(r).free)
    pinvF = M3(pinv(Matrix(F)))
    for g in sg, n in Iterators.product(-2:2, -2:2, -2:2)
        δ = M3(rotation(g)) * x + V3(translation(g)) - c - V3(n)
        α = pinvF * δ
        norm(δ - F * α) < 1.0e-5 && return c + F * α, g
    end
    return nothing
end

"""
Representatives, on the parametrized representative `r` of a Wyckoff
position with free parameters, of the distinct orbits of the atoms that
occupy it (standard setting), with the index of the first atom of each
orbit, in atom order.
"""
function _atom_orbit_representatives(sg, r, setting::StandardSetting, wyckoff)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    representatives = Tuple{V3, Int}[]
    for (i, (x, w)) in enumerate(zip(setting.atom_positions, setting.atom_wyckoff))
        w == wyckoff || continue
        xs = P * V3(x) + p
        any(y -> any(g -> _isint(M3(rotation(g)) * y[1] + V3(translation(g)) - xs), sg), representatives) && continue
        found = _onto_representative(sg, r, xs)
        isnothing(found) || push!(representatives, (found[1], i))
    end
    return representatives
end

# -----------------------------------------------------------------------------
# decompose_site_orbitals

"""
The Wyckoff position of a `site` of `setting`, its standard-setting point
and its point in the user's fractional coordinates. A site is an atom index,
a Wyckoff label (its first atom, or a generic point of an empty position)
or fractional coordinates in the user's cell.
"""
function _find_site(setting::StandardSetting, site::Integer, wps)
    checkbounds(Bool, setting.atom_positions, site) ||
        throw(ArgumentError("atom index $site outside 1:$(length(setting.atom_positions))"))
    return _find_site(setting, V3(setting.atom_positions[site]), wps)
end
function _find_site(setting::StandardSetting, site::AbstractString, wps)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    labels = _wyckoff_label.(wps)
    site in labels || throw(
        ArgumentError("space group $(setting.spacegroup_number) has no Wyckoff position $site; it has $(join(reverse(labels), ", "))")
    )
    atom = findfirst(==(site), setting.atom_wyckoff)
    isnothing(atom) || return _find_site(setting, atom, wps)
    wp = wps[findfirst(==(site), labels)]
    x = V3(parent(wp).cnst) + M3(parent(wp).free) * _GENERIC_PARAMETERS
    return wp, x, V3(mod.(P \ (x - p) .+ 1.0e-10, 1) .- 1.0e-10)
end
function _find_site(setting::StandardSetting, site::AbstractVector{<:Real}, wps)
    length(site) == 3 || throw(ArgumentError("a site is three fractional coordinates, got $site"))
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    sg = _spacegroup(setting.spacegroup_number)
    x_user = V3(float.(site))
    x = P * x_user + p
    atol = _position_atol(setting.symprec)
    wp = _wyckoff_position(sg, wps, [orbit(sg, w) for w in wps], V3(mod.(x, 1)); atol)
    return wp, x, x_user
end
_find_site(::StandardSetting, site, wps) = throw(
    ArgumentError("a site is an atom index, a Wyckoff label or fractional coordinates, got $(repr(site))")
)

"""
The realified site irreps of the Wyckoff position `wp` of `sg` and their
labels: those of `calc_bandreps` with BCS names at a maximal position,
Crystalline's Mulliken labels otherwise.
"""
function _site_irreps(sg, wp)
    sgnum, wyckoff = Crystalline.num(sg), _wyckoff_label(wp)
    brs = calc_bandreps(sgnum, Val(3); timereversal = true)
    at = [j for (j, b) in enumerate(brs) if _wyckoff_label(Crystalline.position(group(b.siteir))) == wyckoff]
    isempty(at) || return [brs[j].siteir for j in at], _site_irrep_labels(sgnum, brs, true)[at]
    siteirs = realify(Crystalline.siteirreps(Crystalline.sitegroup(sg, wp); mulliken = true))
    return collect(siteirs), Crystalline.label.(siteirs)
end

function Wannier.decompose_site_orbitals(setting::StandardSetting, site, l::Integer)
    0 <= l <= _MAX_L_HARMONICS || throw(ArgumentError("l = $l: real harmonics are supported for 0 ≤ l ≤ $_MAX_L_HARMONICS"))
    sgnum = setting.spacegroup_number
    P, p, A = M3(setting.transformation), V3(setting.origin_shift), M3(setting.lattice)
    sg = _spacegroup(sgnum)
    wps = wyckoffs(sgnum, Val(3))
    wp, x, center = _find_site(setting, site, wps)
    wyckoff = _wyckoff_label(wp)
    siteirs, labels = _site_irreps(sg, wp)
    ops = operations(group(first(siteirs)))
    # the site operations at x: g⁻¹ h g for the site operations h at g x
    _, g = _onto_representative(sg, wp, x)
    Rg = Wannier._cartesian_rotation(_to_user(P, p, _seitz(g))[1], A)
    Rs = [Rg' * Wannier._cartesian_rotation(_to_user(P, p, _seitz(h))[1], A) * Rg for h in ops]
    irreps = map(siteirs) do ir
        operations(group(ir)) == ops || error("site irreps of $wyckoff on different operations")
        _site_irrep([tr(m) for m in ir.matrices], Rs)
    end
    Δs = [Wannier._block_rotation(l, R) for R in Rs]
    multiplicities = [_shell_multiplicity(Δs, ir) for ir in irreps]
    sum(multiplicities .* getfield.(irreps, :dimension)) == 2l + 1 ||
        error("the site irreps of $wyckoff do not add up to the $(2l + 1) harmonics of l = $l")
    terms = Wannier.SiteIrrepTerm[]
    for (a, (blocks, (zaxis, xaxis))) in enumerate(_shell_copies(Rs, l, irreps, multiplicities))
        multiplicities[a] > 0 || continue
        orbitals = [[HydrogenOrbital(; center, n = 1, l, m = mr, α = 1.0, zaxis, xaxis) for mr in mrs] for mrs in blocks]
        push!(terms, Wannier.SiteIrrepTerm(labels[a], irreps[a].dimension, multiplicities[a], orbitals))
    end
    return Wannier.SiteOrbitalDecomposition(sgnum, wyckoff, first(siteirs).pglabel, center, l, terms)
end

# -----------------------------------------------------------------------------
# site_irreps

"""
Character of the `2l + 1` real harmonics of angular momentum `l` under the
point operation with rotation `W`, in any basis: a proper rotation by θ has
sin((2l + 1)θ/2) / sin(θ/2), and the inversion in an improper one adds (-1)^l.
"""
function _shell_character(l::Integer, W)
    d = round(Int, det(W))
    θ = acos(clamp((d * tr(W) - 1) / 2, -1, 1))
    χ = θ < 1.0e-8 ? 2l + 1 : round(Int, sin((2l + 1) * θ / 2) / sin(θ / 2))
    return d < 0 && isodd(l) ? -χ : χ
end

# every irrep of a crystallographic point group is in an l shell below this
const _MAX_L_SITE_IRREP = 24

function Wannier.site_irreps(setting::StandardSetting, site; spinful::Bool = false)
    sgnum = setting.spacegroup_number
    wps = wyckoffs(sgnum, Val(3))
    wp, _, center = _find_site(setting, site, wps)
    siteirs, labels = _site_irreps(_spacegroup(sgnum), wp)
    if spinful
        ops = _operations(_setting_symops(setting), setting.lattice)
        reps = _site_representations(ops, _wyckoff_label(wp), center, true, true)
        return Wannier.SiteIrreps(
            sgnum, _wyckoff_label(wp), first(siteirs).pglabel, true, center, _corep_labels(reps),
            [size(e.V, 2) ÷ length(e.sites) for e in reps], [e.l for e in reps],
        )
    end
    Ws = [rotation(h) for h in operations(group(first(siteirs)))]
    irreps = [_site_irrep([tr(m) for m in ir.matrices], Ws) for ir in siteirs]
    lowest_l = map(irreps) do irrep
        for l in 0:_MAX_L_SITE_IRREP
            _character_multiplicity([_shell_character(l, W) for W in Ws], irrep) > 0 && return l
        end
        error("a site irrep of $(_wyckoff_label(wp)) is in no l shell up to $_MAX_L_SITE_IRREP")
    end
    return Wannier.SiteIrreps(
        sgnum, _wyckoff_label(wp), first(siteirs).pglabel, false, center, labels,
        getfield.(irreps, :dimension), lowest_l,
    )
end

# -----------------------------------------------------------------------------
# projection_options, suggest_projections

"""
The keys of the `orbitals` preferences are atom species or Wyckoff labels of
positions no atom occupies; the values are angular momenta `0 ≤ l ≤ 3`.
"""
function _orbital_preferences(orbitals::AbstractDict, setting::StandardSetting)
    wyckoffs_sg = _wyckoff_label.(wyckoffs(setting.spacegroup_number, Val(3)))
    preferences = Dict{String, Vector{Int}}()
    for (key, ls) in orbitals
        key = string(key)
        if !(key in setting.atom_labels)
            key in wyckoffs_sg || throw(
                ArgumentError("orbitals: $key is neither an atom species ($(join(unique(setting.atom_labels), ", "))) nor a Wyckoff position of space group $(setting.spacegroup_number)")
            )
            occupants = unique(setting.atom_labels[setting.atom_wyckoff .== key])
            isempty(occupants) || throw(
                ArgumentError("orbitals: Wyckoff position $key is occupied by $(join(occupants, ", ")); key its orbitals by species")
            )
        end
        ls = Int[l for l in ls]
        all(l -> 0 <= l <= _MAX_L_HARMONICS, ls) ||
            throw(ArgumentError("orbitals: $key => $ls, angular momenta must be in 0:$_MAX_L_HARMONICS"))
        preferences[key] = sort!(unique(ls))
    end
    return preferences
end

"""
The sites of a term, one per orbit of its Wyckoff position: the orbit
representative (standard setting) and the key of the orbital preferences
that applies to it (the species of the atoms on it, else the Wyckoff label).
"""
function _term_sites(sg, wp, setting::StandardSetting, wyckoff)
    if iszero(parent(wp).free)
        i = findfirst(==(wyckoff), setting.atom_wyckoff)
        return [(V3(parent(wp).cnst), isnothing(i) ? wyckoff : setting.atom_labels[i])]
    end
    # with free parameters, the orbits of the atoms on this Wyckoff position
    atoms = _atom_orbit_representatives(sg, wp, setting, wyckoff)
    isempty(atoms) || return [(r, setting.atom_labels[i]) for (r, i) in atoms]
    @warn "Wyckoff position $wyckoff has free parameters and no atoms; they are set to zero, move the centers to the physical sites"
    return [(V3(parent(wp).cnst), wyckoff)]
end

"""The orbitals `mrs` of angular momentum `l` in local axes `(z, x)` at the representative `x0`, rotated to every site of its orbit."""
function _orbit_orbitals(siteg, wp, x0, (l, mrs, z, x), setting::StandardSetting, wyckoff)
    P, p, A = M3(setting.transformation), V3(setting.origin_shift), M3(setting.lattice)
    x_user = P \ (x0 - p)
    sites = Tuple{V3, M3}[]
    for g in cosets(siteg)
        W, w = _to_user(P, p, _seitz(g))
        center = V3(mod.(W * x_user + w .+ 1.0e-10, 1) .- 1.0e-10)
        any(s -> _isint(s[1] - center), sites) || push!(sites, (center, Wannier._cartesian_rotation(W, A)))
    end
    n_sites = round(Int, multiplicity(wp) * abs(det(P)))
    length(sites) == n_sites || error("found $(length(sites)) sites of $wyckoff, expected $n_sites")
    return [HydrogenOrbital(; center, n = 1, l, m = mr, α = 1.0, zaxis = R * z, xaxis = R * x) for (center, R) in sites for mr in mrs]
end

# all k-element subsets of 1:n, in lexicographic order
function _subsets(n, k)
    out = Vector{Int}[]
    chosen = Int[]
    function extend(start)
        length(chosen) == k && return push!(out, copy(chosen))
        for i in start:(n - (k - length(chosen)) + 1)
            push!(chosen, i)
            extend(i + 1)
            pop!(chosen)
        end
        return
    end
    extend(1)
    return out
end

"""
The ways to realize the `multiplicity` copies of a term: `pieces`, the
orbitals of one site-irrep option on one orbit, and `choices`, the subsets
of `multiplicity` distinct pieces sorted by their total angular momentum
(then by `(l, option, orbit)`, lowest first, which spreads copies over the
orbits before raising l).
"""
function _term_choices(b::NewBandRep, term::BandRepresentationTerm, setting::StandardSetting, sg, preferences)
    P, p, A = M3(setting.transformation), V3(setting.origin_shift), M3(setting.lattice)
    siteg = group(b.siteir)
    wp = Crystalline.position(siteg)
    sites = _term_sites(sg, wp, setting, term.wyckoff)
    allowed(key) = get(preferences, key, collect(0:_MAX_L))
    Rs = [Wannier._cartesian_rotation(_to_user(P, p, _seitz(g))[1], A) for g in operations(siteg)]
    options = _site_orbitals(Rs, [tr(m) for m in b.siteir.matrices]; ls = union((allowed(key) for (_, key) in sites)...))
    pieces = [
        (; l = option[1], rank = (option[1], io, is), orbitals = _orbit_orbitals(siteg, wp, x0, option, setting, term.wyckoff))
            for (io, option) in enumerate(options) for (is, (x0, key)) in enumerate(sites) if option[1] in allowed(key)
    ]
    if length(pieces) < term.multiplicity
        restricted = [key for (_, key) in sites if haskey(preferences, key)]
        reason = isempty(restricted) ? " by s, p or d orbitals in symmetry-adapted local axes (hybrids or f orbitals would be needed)" :
            " by the orbitals allowed on its sites (" *
            join(["$key: l ∈ $(allowed(key))" for key in unique(last.(sites))], "; ") *
            ") in symmetry-adapted local axes, which give $(length(pieces)) independent option(s)"
        throw(
            ArgumentError(
                "the site irrep $(term.site_irrep) of site symmetry $(term.site_symmetry) at $(term.wyckoff) " *
                    "cannot be expressed" * (term.multiplicity > 1 ? " $(term.multiplicity) times" : "") * reason,
            ),
        )
    end
    choices = map(_subsets(length(pieces), term.multiplicity)) do s
        (; l_total = sum(pieces[i].l * length(pieces[i].orbitals) for i in s), pieces = s)
    end
    sort!(choices; by = c -> (c.l_total, sort([pieces[i].rank for i in c.pieces])))
    return (; pieces, choices)
end

# the orbitals must induce exactly the combination at every maximal kpoint
function _check_induced(projections, setting, combination, expected)
    induced = Wannier.induced_irreps(projections, setting; time_reversal = combination.time_reversal)
    for m in Wannier.irreps_mismatch(induced, expected)
        error(
            "the suggested orbitals induce $(Wannier.irrep_string(m.irreps_a, m.irrep_dimensions)) at $(m.klabel), " *
                "the combination $combination has $(Wannier.irrep_string(m.irreps_b, m.irrep_dimensions))",
        )
    end
    return nothing
end

"""
The first `max_options` orbital sets inducing `combination`, in increasing
total angular momentum (ties: the better choices of the earlier terms
first), by best-first search over the choices of the terms; and whether more
exist.
"""
function _projection_options(combination::BandRepresentationCombination, setting::StandardSetting, orbitals, max_options)
    sgnum = setting.spacegroup_number
    combination.spacegroup_number == sgnum ||
        throw(ArgumentError("the combination is for space group $(combination.spacegroup_number), the setting for $sgnum"))
    max_options >= 1 || throw(ArgumentError("max_options = $max_options must be positive"))
    preferences = _orbital_preferences(orbitals, setting)
    sg = _spacegroup(sgnum)
    brs = calc_bandreps(sgnum, Val(3); timereversal = combination.time_reversal)
    elementary = combination.spinful && combination.basis === :elementary
    if elementary
        # a spinful term of the :elementary basis is a site corep, realized
        # by pure subsets of a spinor basis (`_spinor_term_choices`)
        ops = _operations(_setting_symops(setting), setting.lattice)
        ebrs = _elementary_representations(setting, ops, true, combination.time_reversal)
        terms = [_spinor_term_choices(ebrs[t.index], t, setting, ops, sg, preferences) for t in combination.terms]
        check = _spinor_induction_check(combination, setting, Dict(j => e for (j, e) in enumerate(ebrs)))
    elseif combination.spinful
        # a spinful term (site irrep ⊗ ½) is realized by the orbitals of the
        # spinless site irrep, each as a Kramers pair of spinors
        terms = [_term_choices(brs[t.index], t, setting, sg, preferences) for t in _spinless_terms(combination)]
        ops = _operations(_setting_symops(setting), setting.lattice)
        candidates = Dict(j => e for (e, j, _, _, _) in _projection_representations(setting, ops, combination.time_reversal))
        check = _spinor_induction_check(combination, setting, candidates)
    else
        terms = [_term_choices(brs[t.index], t, setting, sg, preferences) for t in combination.terms]
        expected = Wannier.induced_irreps(combination, setting)
        check = projections -> _check_induced(projections, setting, combination, expected)
    end
    # the key only grows along each index, so the frontier pops in key order
    key(index) = (sum(terms[t].choices[index[t]].l_total for t in eachindex(terms)), index)
    start = ones(Int, length(terms))
    frontier, seen = [key(start)], Set([start])
    eltype = elementary ? Union{SpinorHydrogenOrbital, RelativisticHydrogenOrbital} :
        combination.spinful ? SpinorHydrogenOrbital : HydrogenOrbital
    options = Vector{eltype}[]
    while !isempty(frontier) && length(options) < max_options
        _, index = popfirst!(frontier)
        projections = reduce(
            vcat, [
                terms[t].pieces[i].orbitals for t in eachindex(terms) for i in terms[t].choices[index[t]].pieces
            ]
        )
        combination.spinful && !elementary && (projections = [_with_spin(o, spin) for o in projections for spin in (1, -1)])
        check(projections)
        push!(options, projections)
        for t in eachindex(terms)
            index[t] < length(terms[t].choices) || continue
            next = copy(index)
            next[t] += 1
            next in seen && continue
            push!(seen, next)
            k = key(next)
            insert!(frontier, searchsortedfirst(frontier, k), k)
        end
    end
    return options, !isempty(frontier)
end

function Wannier.projection_options(
        combination::BandRepresentationCombination, setting::StandardSetting;
        orbitals::AbstractDict = Dict{String, Vector{Int}}(), max_options::Integer = 100,
    )
    options, more = _projection_options(combination, setting, orbitals, max_options)
    more && @warn "stopped at max_options = $max_options orbital sets"
    return _narrow_orbitals.(options)
end

function Wannier.suggest_projections(
        combination::BandRepresentationCombination, setting::StandardSetting;
        orbitals::AbstractDict = Dict{String, Vector{Int}}(),
    )
    return _narrow_orbitals(first(first(_projection_options(combination, setting, orbitals, 1))))
end

# a set of spinor orbitals that are all w90 spinor projections as such
_narrow_orbitals(orbitals::Vector{Union{SpinorHydrogenOrbital, RelativisticHydrogenOrbital}}) =
    all(o -> o isa SpinorHydrogenOrbital, orbitals) ? Vector{SpinorHydrogenOrbital}(orbitals) : orbitals
_narrow_orbitals(orbitals::Vector) = orbitals

# -----------------------------------------------------------------------------
# spinful combinations (basis :projections): site irrep ⊗ spin ½

"""A spinless orbital as the spin-up or spin-down spinor quantized along z."""
_with_spin(o::HydrogenOrbital, spin) = SpinorHydrogenOrbital(;
    o.center, o.n, o.l, o.m, o.α, o.zaxis, o.xaxis, spin, spin_qaxis = Wannier.Vec3{Float64}(0, 0, 1),
)

"""The spinless terms (site irrep, half the dimension) of a spinful `:projections` combination."""
function _spinless_terms(combination::BandRepresentationCombination)
    combination.basis === :projections ||
        throw(ArgumentError("the spinful combination $combination is not drawn from the :projections basis"))
    return [
        BandRepresentationTerm(t.wyckoff, t.site_symmetry, replace(t.site_irrep, "⊗½" => ""), t.multiplicity, t.dimension ÷ 2, t.index)
            for t in combination.terms
    ]
end

"""
A check that spinor orbitals induce `combination` at every maximal kpoint:
their characters against those of its terms (`candidates[index]`, the
`_InducedRep` of each term index of the combination's basis), induced
numerically with the SU(2) sign choice pw2wannier90 makes (the setting's
operations).
"""
function _spinor_induction_check(combination::BandRepresentationCombination, setting::StandardSetting, candidates::AbstractDict)
    ops = _operations(_setting_symops(setting), setting.lattice)
    P = M3(setting.transformation)
    brs = calc_bandreps(setting.spacegroup_number, Val(3); timereversal = combination.time_reversal)
    kpoints = map(Crystalline.irreps(first(brs).n)) do lgirs
        lg = group(first(lgirs))
        k = transpose(P) * V3(Crystalline.position(lg)())
        hs = _littlegroup(ops, k)
        expected = sum(t.multiplicity .* _induced_characters(candidates[t.index], ops, hs, true, k) for t in combination.terms)
        (; klabel = klabel(lg), k, hs, expected)
    end
    return function (projections)
        for (; klabel, k, hs, expected) in kpoints
            induced = [_orbital_list_character(projections, ops[h], k) for h in hs]
            norm(induced - expected) < 1.0e-6 * max(1, norm(expected)) ||
                error("the spinor orbitals do not induce the combination $combination at $klabel")
        end
        return nothing
    end
end

# -----------------------------------------------------------------------------
# spinful combinations (basis :elementary): site coreps as pure subsets of a
# spinor basis
#
# A double-valued site corep need not be (site irrep) ⊗ ½. Its copies in the
# spinor shell (l, mr, σ) are looked for as pure index subsets of two bases
# in candidate local axes, as `_isolated_copies` does with the real
# harmonics: the product basis Y_{l,mr} χ_σ (w90 spinor projections, spin
# along the local z) and the coupled basis Ω_{j l m_j} of
# `RelativisticHydrogenOrbital` (j = l ± ½, quantized along the local z),
# e.g. p₁/₂ and p₃/₂ at a cubic site, or the m_j = ±5/2 pair of d₅/₂ along a
# sixfold axis. Time reversal pairs the indices of a block (Kramers partners
# m_j ↔ −m_j), so a block of the dimension of the corep is a corep.

_spinor_specs(::Val{:product}, l) = [(mr, spin) for mr in 1:(2l + 1) for spin in (1, -1)]
_spinor_specs(::Val{:coupled}, l) = [(j, mj) for j in (l - 1 // 2, l + 1 // 2) if j > 0 for mj in j:-1:(-j)]

"""The orbital of the spinor basis `family` with quantum numbers `spec` at `center`, local axes `(z, x)`."""
_spinor_orbital(::Val{:product}, l, (mr, spin), center, z, x) = SpinorHydrogenOrbital(;
    center, n = 1, l, m = mr, α = 1.0, zaxis = z, xaxis = x, spin, spin_qaxis = z,
)
_spinor_orbital(::Val{:coupled}, l, (j, mj), center, z, x) = RelativisticHydrogenOrbital(;
    center, n = 1, l, j, mj, α = 1.0, zaxis = z, xaxis = x,
)

"""Columns of the spinor basis `family` of the `l` shell in local axes `(z, x)`, in the Cartesian `(mr, σ)` coefficients of `_shell_block`."""
function _spinor_basis(family::Val, l, (z, x))
    columns = map(_spinor_specs(family, l)) do spec
        o = _spinor_orbital(family, l, spec, zero(V3), z, x)
        vec(transpose(Wannier._spinor_coefficients(o)[l]))
    end
    return Matrix{ComplexF64}(reduce(hcat, columns))
end

"""
Pure index subsets of a spinor basis spanning copies of `corep`, given the
site operations `Ms` and the time-reversal matrix `MΘ` in that basis: the
basis vectors lying entirely in the isotypic component of the corep and
decoupled from the rest of it (the component splits as their span plus a
remainder), grouped into invariant blocks with time reversal connecting the
indices. Unlike `_isolated_copies`, the remainder need not be spanned by
basis vectors: ``p_z ⊗ ½`` at a site of symmetry ``\\bar{3}m`` is a copy of
the doublet that ``p_x, p_y ⊗ ½`` also contain in a mixed way.
"""
function _isolated_spinor_copies(Ms, MΘ, corep)
    (; χ, dimension, ν) = corep
    projector = (dimension / (length(Ms) * ν)) * sum(conj(χ[g]) * Ms[g] for g in eachindex(Ms))
    inside = findall(w -> abs(w - 1) < 1.0e-6, real(diag(projector)))
    rest = setdiff(axes(projector, 1), inside)
    norm(projector[inside, rest]) < 1.0e-6 || return Vector{Int}[]
    blocks = _invariant_blocks(vcat(Ms, [MΘ]), inside)
    return filter(b -> length(b) == dimension, blocks)
end

"""
Orbital options `(l, family, specs, zaxis, xaxis)` carrying the site corep
`corep` (characters on `ops[stabilizer]`) for the angular momenta `ls`:
per shell, the product basis first, then the coupled one, each in the
first candidate local axes isolating the most copies; options spanning the
space of an earlier one (an s shell is the same in both bases) are dropped.
"""
function _spinor_site_options(ops, stabilizer, corep, ls)
    Rs = [ops[i].R for i in stabilizer]
    candidates = _candidate_local_axes(Rs)
    T = Matrix(Wannier._TIME_REVERSAL_SPIN)
    options = NamedTuple[]
    for l in sort!(collect(ls))
        Bs = [_shell_block(ops[i], l, true) for i in stabilizer]
        m = _character_multiplicity(tr.(Bs), corep)
        m == 0 && continue
        J = kron(Matrix{ComplexF64}(I, 2l + 1, 2l + 1), T)
        for family in (Val(:product), Val(:coupled))
            specs = _spinor_specs(family, l)
            best = (0, Vector{Int}[], zeros(ComplexF64, 0, 0), first(candidates))
            for axes in candidates
                B = _spinor_basis(family, l, axes)
                blocks = _isolated_spinor_copies([B' * Bg * B for Bg in Bs], B' * J * conj(B), corep)
                length(blocks) > best[1] && (best = (length(blocks), blocks, B, axes))
                best[1] == m && break
            end
            _, blocks, B, (z, x) = best
            for b in blocks
                projector = B[:, b] * B[:, b]'
                any(o -> o.l == l && norm(o.projector - projector) < 1.0e-6, options) && continue
                push!(options, (; l, family, specs = specs[b], z, x, projector))
            end
        end
    end
    return options
end

"""
The ways to realize the `multiplicity` copies of a spinful `:elementary`
term, the site corep `e` (see `_term_choices`): `pieces`, the spinor
orbitals of one option on one orbit, and `choices`, the subsets of
`multiplicity` distinct pieces sorted by their total angular momentum.
"""
function _spinor_term_choices(e::_InducedRep, term::BandRepresentationTerm, setting::StandardSetting, ops, sg, preferences)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    wp = only(filter(w -> _wyckoff_label(w) == term.wyckoff, wyckoffs(setting.spacegroup_number, Val(3))))
    sites = _term_sites(sg, wp, setting, term.wyckoff)
    allowed(key) = get(preferences, key, collect(0:_MAX_L))
    _, _, stabilizer = _orbit(ops, e.τ0)
    identity = findfirst(i -> ops[i].W == I && _isint(ops[i].v), stabilizer)
    χ = e.site_character
    corep = (; χ, dimension = round(Int, real(χ[identity])), ν = sum(abs2, χ) / length(stabilizer))
    options = _spinor_site_options(ops, stabilizer, corep, union((allowed(key) for (_, key) in sites)...))
    pieces = NamedTuple[]
    for (io, option) in enumerate(options), (is, (x0, key)) in enumerate(sites)
        option.l in allowed(key) || continue
        orbit_sites, cosets, stab = _orbit(ops, P \ (x0 - p))
        stab == stabilizer || error("the site $(x0) of $(term.wyckoff) has another site group than the induced band representation")
        orbitals = Union{SpinorHydrogenOrbital, RelativisticHydrogenOrbital}[
            _spinor_orbital(option.family, option.l, spec, orbit_sites[j], ops[c].R * option.z, ops[c].R * option.x)
                for (j, c) in enumerate(cosets) for spec in option.specs
        ]
        push!(pieces, (; l = option.l, rank = (option.l, io, is), orbitals))
    end
    if length(pieces) < term.multiplicity
        restricted = [key for (_, key) in sites if haskey(preferences, key)]
        reason = isempty(restricted) ?
            " by s, p or d spinor projections or relativistic (l, j, m_j) orbitals in symmetry-adapted local axes " *
            "(a general spin-orbital combination, or l = 3, would be needed)" :
            " by the orbitals allowed on its sites (" *
            join(["$key: l ∈ $(allowed(key))" for key in unique(last.(sites))], "; ") *
            ") as spinor projections or relativistic orbitals in symmetry-adapted local axes, which give " *
            "$(length(pieces)) independent option(s)"
        throw(
            ArgumentError(
                "the site corep $(term.site_irrep) of site symmetry $(term.site_symmetry) at $(term.wyckoff) " *
                    "cannot be expressed" * (term.multiplicity > 1 ? " $(term.multiplicity) times" : "") * reason,
            ),
        )
    end
    choices = map(_subsets(length(pieces), term.multiplicity)) do s
        (; l_total = sum(pieces[i].l * length(pieces[i].orbitals) for i in s), pieces = s)
    end
    sort!(choices; by = c -> (c.l_total, sort([pieces[i].rank for i in c.pieces])))
    return (; pieces, choices)
end
