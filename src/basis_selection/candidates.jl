# Candidates inside a superset. A band representation fixes the centers and
# the angular functions of a basis (`projection_options` returns hydrogen-like
# orbitals), not its radial functions: those are whatever the superset holds
# for the species and angular momentum, possibly several (two p shells of
# one atom), each of which gives its own candidate.

# what identifies the radial function of a trial orbital among those of its site
_radial(o::AtomicOrbital) = (o.species, o.radial)
_radial(o::Orbital) = (o.n, o.α)

# the label of the atom at `center`, or `nothing` away from the atoms
function _site_species(center, crystal::Crystal; atol::Real = 1.0e-5)
    i = findfirst(r -> all(x -> abs(x - round(x)) < atol, r - center), crystal.atom_positions)
    return isnothing(i) ? nothing : crystal.atom_labels[i]
end

# (species, l) => the radial functions the superset columns `columns` hold
# for that shell, in order of first appearance
function _superset_shells(projections::AbstractVector{<:Orbital}, crystal::Crystal, columns = eachindex(projections))
    shells = Dict{Tuple{String, Int}, Vector{Any}}()
    for j in columns
        o = projections[j]
        species = _site_species(o.center, crystal)
        isnothing(species) && continue
        radials = get!(shells, (species, o.l), Any[])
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
function _with_radial(o::Union{HydrogenOrbital, SpinorHydrogenOrbital}, shell::AtomicOrbital)
    coefficients = _is_spinor(o) ? _spinor_coefficients(o)[o.l] :
        reshape(ComplexF64.(_scalar_coefficients(o)[o.l]), :, 1)
    return AtomicOrbital(;
        shell.center, shell.atom, shell.species, shell.radial, o.l, label = _orbital_label(o), coefficients,
    )
end

"""
The candidates that realize the orbital list `option` inside the superset:
one per choice of a radial function of the superset for each (species, l)
shell of `option`, at most `max_variants`. An orbital that the superset
cannot hold (no atom at its center, no shell of its angular momentum, a
hybrid) leaves `option` as it is, for the caller to reject.
"""
function _radial_variants(
        option::AbstractVector{<:Orbital}, projections::AbstractVector{<:Orbital}, crystal::Crystal,
        columns = eachindex(projections); max_variants::Integer = typemax(Int),
    )
    shells = _superset_shells(projections, crystal, columns)
    keys_of = map(option) do o
        species = _site_species(o.center, crystal)
        o isa Union{HydrogenOrbital, SpinorHydrogenOrbital} && o.l >= 0 && !isnothing(species) &&
            haskey(shells, (species, o.l)) ? (species, o.l) : nothing
    end
    any(isnothing, keys_of) && return [collect(Orbital, option)]
    shell_keys = unique(keys_of)
    variants = Vector{Orbital}[]
    for choice in Iterators.product((shells[key] for key in shell_keys)...)
        length(variants) >= max_variants && break
        radial_of = Dict(zip(shell_keys, choice))
        variant = Orbital[]
        for (o, key) in zip(option, keys_of)
            j = findfirst(columns) do j
                p = projections[j]
                p.l == o.l && _radial(p) == radial_of[key] &&
                    all(x -> abs(x - round(x)) < 1.0e-5, p.center - o.center)
            end
            isnothing(j) && break
            push!(variant, _with_radial(o, projections[columns[j]]))
        end
        length(variant) == length(option) && push!(variants, variant)
    end
    return isempty(variants) ? [collect(Orbital, option)] : variants
end
