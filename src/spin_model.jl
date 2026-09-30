export SpinModel

# -----------------------------------------------------------------------------
# SpinModel — product of two spin channels plus their ↑↓ coupling data.
#
# Composition rule of the model layer: `SpinModel` is a *product* (two
# independent gauges + a coupling), `SymmetricModel` is a *decorator* (one
# gauge + a constraint, with the Bloch data on the IBZ). Products sit outside
# decorators, so the channel type
# `M` may be `Model` or `SymmetricModel`; a `SpinModel{SymmetricModel}` gets
# one `SymmetryConstraint` per channel and composes the per-channel layouts
# through `ProductLayout`. Physics caveat: per-channel constraints are valid
# only when no (antiunitary) symmetry operation couples the spin channels;
# magnetic systems need a spin-space-group constraint on the composite gauge,
# which is a different object, not a different nesting.
# -----------------------------------------------------------------------------

"""
    SpinModel(up, dn, overlaps_updn)

Model for a spin-polarized system with a ↑↓ coupling constraint.

Traditionally, we run two independent Wannierizations for spin up and spin down.
Here we add a constraint to maximally overlap the spin-up and spin-down WFs,
so that they map one-by-one to each other.

`up` and `dn` are the two spin channels, of one common model type `M`
(`Model`, or `SymmetricModel` for symmetry-constrained channels). The
constructor enforces that they describe the same real-space / reciprocal-space
system (lattice, atoms, kpoint neighbors); `overlaps_updn` stores the Bloch-basis ↑↓
overlap `< u_nk^↑ | u_mk^↓ >` read from the coupling amn file,
`n_bands × n_bands × n_kpoints`.

# Fields
$(FIELDS)
"""
struct SpinModel{M, T <: Real}
    """spin-up channel, a `Model` or `SymmetricModel`"""
    up::M

    """spin-down channel, of the same model type as `up`"""
    dn::M

    """Bloch-basis ↑↓ overlap `< u_nk^↑ | u_mk^↓ >` read from the coupling amn
    file, `n_bands × n_bands × n_kpoints`"""
    overlaps_updn::Array{Complex{T}, 3}

    function SpinModel{M, T}(
            up::M, dn::M, overlaps_updn::AbstractArray{<:Complex, 3},
        ) where {M, T <: Real}
        _same_system(up, dn) || error("SpinModel: up/dn describe different systems")
        n_bands(up) == n_bands(dn) || error("SpinModel: up/dn n_bands mismatch")
        n_wannier(up) == n_wannier(dn) || error("SpinModel: up/dn n_wannier mismatch")
        size(overlaps_updn, 3) == _n_kpoints_mesh(up) ||
            error("SpinModel: overlaps_updn has wrong number of kpoints")
        size(overlaps_updn, 1) == size(overlaps_updn, 2) == n_bands(up) ||
            error("SpinModel: overlaps_updn has wrong n_bands")
        return new{M, T}(up, dn, Array{Complex{T}, 3}(overlaps_updn))
    end
end

SpinModel(up::Model{T}, dn::Model{T}, overlaps_updn::AbstractArray{<:Complex, 3}) where {T} =
    SpinModel{Model{T}, T}(up, dn, overlaps_updn)

SpinModel(up::M, dn::M, overlaps_updn::AbstractArray{<:Complex, 3}) where {M} =
    SpinModel{M, real(eltype(overlaps_updn))}(up, dn, overlaps_updn)

# the ↑↓ overlaps live on the full mesh of the channels
_n_kpoints_mesh(model::Model) = n_kpoints(model)

# `Model` channels compare the full crystal + kpoint neighbors; other channel types
# compare through the shared accessor surface.
_same_system(up::Model, dn::Model) =
    isapprox(up.crystal, dn.crystal) && isapprox(up.kneighbors, dn.kneighbors)
function _same_system(up, dn)
    return isapprox(real_lattice(up), real_lattice(dn)) &&
        n_atoms(up) == n_atoms(dn) &&
        kpoints(up) == kpoints(dn) &&
        kpb_k(up) == kpb_k(dn) && kpb_G(up) == kpb_G(dn) &&
        isapprox(bweights(up), bweights(dn))
end

"""The two spin channels `(up, dn)`."""
channels(m::SpinModel) = (m.up, m.dn)

# Accessors delegate to `up` — constructor invariants guarantee they match `dn`.
for f in MODEL_ACCESSORS
    @eval $f(m::SpinModel) = $f(m.up)
end

function Base.show(io::IO, ::MIME"text/plain", model::SpinModel{M}) where {M}
    println(io, "SpinModel{", M, "}: spin up and spin down")
    println(io, "  spin up:")
    show_nested(io, model.up; indent = "    ")
    println(io)
    println(io, "  spin down:")
    show_nested(io, model.dn; indent = "    ")
    return nothing
end

function Base.show(io::IO, model::SpinModel)
    print(io, "SpinModel(up = ")
    show(io, model.up)
    print(io, ", dn = ")
    show(io, model.dn)
    return print(io, ")")
end
