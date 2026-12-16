# Candidates inside a superset. A band representation fixes the centers and
# the angular functions of a basis (`projection_options` returns hydrogen-like
# orbitals), not its radial functions: those are whatever the superset holds
# for the species and angular momentum, possibly several (two p shells of
# one atom), each of which gives its own candidate.

# what identifies the radial function of a trial orbital among those of its site
_radial(o::AtomicOrbital) = (o.species, o.radial)
_radial(o::Orbital) = (o.n, o.α)

# The total angular momentum j of each superset column, `nothing` where the
# column is not one of a |l j m_j⟩ shell. The projectors of a fully
# relativistic pseudopotential come in such shells, whose two members
# j = l ± ½ have different radial functions: a shell of one atom, radial key
# and l then has 2j + 1 columns, where a product shell l ⊗ ½ has 2(2l + 1).
function _column_j(projections::AbstractVector{<:Orbital})
    js = Vector{Union{Nothing, Rational{Int}}}(nothing, length(projections))
    spinor_atomic = findall(o -> o isa AtomicOrbital && _is_spinor(o), projections)
    shell(o) = (o.atom, o.radial, o.l)
    for key in unique(shell.(projections[spinor_atomic]))
        members = filter(i -> shell(projections[i]) == key, spinor_atomic)
        n = length(members)
        n == 2 * (2 * key[3] + 1) && continue
        js[members] .= (n - 1) // 2
    end
    # an s shell is s ⊗ ½ and s½ at once: it follows the other shells
    if any(!isnothing, js)
        for i in spinor_atomic
            projections[i].l == 0 && (js[i] = 1 // 2)
        end
    end
    return js
end

"""
Whether the superset holds `|l j m_j⟩` shells (the external projectors of a
fully relativistic pseudopotential). Its bases are then the relativistic
orbitals of each shell, not products of a real harmonic and a spin state:
`p_x ↑` is no combination of the columns of one radial function.
"""
_is_j_resolved(projections::AbstractVector{<:Orbital}) = any(!isnothing, _column_j(projections))

# the (l, j) shell a candidate orbital belongs to; j is `nothing` for an
# orbital that is not a member of one |l j m_j⟩ shell
_shell_lj(o::RelativisticHydrogenOrbital) = (o.l, o.j)
_shell_lj(o::Union{HydrogenOrbital, SpinorHydrogenOrbital}) = (o.l, nothing)

# the label of the atom at `center`, or `nothing` away from the atoms
function _site_species(center, crystal::Crystal; atol::Real = 1.0e-5)
    i = findfirst(r -> all(x -> abs(x - round(x)) < atol, r - center), crystal.atom_positions)
    return isnothing(i) ? nothing : crystal.atom_labels[i]
end

# One number per orbit of symmetry-equivalent atoms: the smallest index among
# the atoms that `symops` carry the atom at `center` to, or `nothing` away
# from the atoms.
function _site_orbit(center, crystal::Crystal, symops; atol::Real = 1.0e-5)
    at(x) = findfirst(r -> all(y -> abs(y - round(y)) < atol, r - x), crystal.atom_positions)
    i = at(center)
    isnothing(i) && return nothing
    r = crystal.atom_positions[i]
    return minimum(symops) do op
        j = at(op.W * r + op.v)
        isnothing(j) ? i : j
    end
end

# (species, l, j) => the radial functions the superset columns `columns` hold
# for that shell, in order of first appearance; j as in `_column_j`
function _superset_shells(projections::AbstractVector{<:Orbital}, crystal::Crystal, columns = eachindex(projections))
    shells = Dict{Tuple{String, Int, Union{Nothing, Rational{Int}}}, Vector{Any}}()
    js = _column_j(projections)
    for i in columns
        o = projections[i]
        species = _site_species(o.center, crystal)
        isnothing(species) && continue
        radials = get!(shells, (species, o.l, js[i]), Any[])
        _radial(o) in radials || push!(radials, _radial(o))
    end
    return shells
end

# the angular function of `o` with the radial function (and center) of the
# superset orbital `shell`
_with_radial(o::HydrogenOrbital, shell::HydrogenOrbital) =
    HydrogenOrbital(; shell.center, shell.n, o.l, o.m, shell.α, o.zaxis, o.xaxis)
_with_radial(o::SpinorHydrogenOrbital, shell::SpinorHydrogenOrbital) =
    SpinorHydrogenOrbital(; shell.center, shell.n, o.l, o.m, shell.α, o.zaxis, o.xaxis, o.spin, o.spin_qaxis)
function _with_radial(
        o::Union{HydrogenOrbital, SpinorHydrogenOrbital, RelativisticHydrogenOrbital}, shell::AtomicOrbital,
    )
    coefficients = _is_spinor(o) ? _spinor_coefficients(o)[o.l] :
        reshape(ComplexF64.(_scalar_coefficients(o)[o.l]), :, 1)
    return AtomicOrbital(;
        shell.center, shell.atom, shell.species, shell.radial, o.l, coefficients,
        label = _orbital_label(o) * (o isa SpinorHydrogenOrbital ? ", s = $(o.spin)" : ""),
    )
end

"""
The candidates that realize the orbital list `option` inside the superset:
one per choice of a radial function of the superset for each (species, l)
shell of `option` (each (species, l, j) shell when the superset is
`_is_j_resolved`), at most `max_variants`. An orbital that the superset
cannot hold (no atom at its center, no shell of its angular momentum, a
hybrid, a product spinor among `|l j m_j⟩` shells) leaves `option` as it is,
for the caller to reject.
"""
function _radial_variants(
        option::AbstractVector{<:Orbital}, projections::AbstractVector{<:Orbital}, crystal::Crystal,
        columns = eachindex(projections); max_variants::Integer = typemax(Int),
    )
    shells = _superset_shells(projections, crystal, columns)
    js = _column_j(projections)
    j_resolved = any(!isnothing, js)
    keys_of = map(option) do o
        species = _site_species(o.center, crystal)
        o isa Union{HydrogenOrbital, SpinorHydrogenOrbital, RelativisticHydrogenOrbital} && o.l >= 0 &&
            !isnothing(species) || return nothing
        l, j = _shell_lj(o)
        # among |l j m_j⟩ shells an s spinor is a member of s½; a product
        # spinor of l > 0 mixes the two radial functions and has no place
        j_resolved && isnothing(j) && (j = l == 0 && _is_spinor(o) ? 1 // 2 : j)
        # a relativistic orbital in a superset of product shells stays as it is
        !j_resolved && !isnothing(j) && return nothing
        haskey(shells, (species, l, j)) ? (species, l, j) : nothing
    end
    any(isnothing, keys_of) && return [collect(Orbital, option)]
    shell_keys = unique(keys_of)
    variants = Vector{Orbital}[]
    for choice in Iterators.product((shells[key] for key in shell_keys)...)
        length(variants) >= max_variants && break
        radial_of = Dict(zip(shell_keys, choice))
        variant = Orbital[]
        for (o, key) in zip(option, keys_of)
            i = findfirst(columns) do i
                p = projections[i]
                p.l == o.l && js[i] == key[3] && _radial(p) == radial_of[key] &&
                    all(x -> abs(x - round(x)) < 1.0e-5, p.center - o.center)
            end
            isnothing(i) && break
            push!(variant, _with_radial(o, projections[columns[i]]))
        end
        length(variant) == length(option) && push!(variants, variant)
    end
    return isempty(variants) ? [collect(Orbital, option)] : variants
end
