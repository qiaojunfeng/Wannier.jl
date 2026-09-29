export isisolated, isentangled, eigenvalue_mismatch
export kpoints, kgrid, kpb_k, kpb_G, bweights
export n_atoms, n_kpoints, n_bvectors, n_bands, n_wannier, real_lattice, reciprocal_lattice

"""
    $(TYPEDEF)

A high-level data structure containing necessary parameters and matrices for
constructing Wannier functions (WFs), or called, Wannierization.

In general, the problem of Wannierization is to find a set of unitary matrices
``U_{\\bm{k}}`` that gives a localized representation of the Bloch states
``\\psi_{n \\bm{k}}``. Depending on the inputs, the Wannierization problem can be
categorized into two classes:
- isolated manifold: when number of bands = number of Wannier functions
- entangled manifold: when number of bands > number of Wannier functions

# Fields
Using these acronyms,
    - `n_kpoints`: number of kpoints
    - `n_bvectors`: number of b-vectors
    - `n_bands`: number of bands
    - `n_wannier`: number of Wannier functions
the fields are defined as follows:
$(FIELDS)
"""
struct Model{T <: Real}
    """crystal structure: lattice (Å, columns) and atoms (fractional), see
    [`Crystal`](@ref)"""
    crystal::Crystal{T}

    """stencil for finite differences on the kpoint grid, also called
    ``\\mathbf{b}``-vectors. Should satisfy completeness condition, see
    [`KSpaceStencil`](@ref)"""
    kstencil::KSpaceStencil{T}

    """overlap matrices between neighboring wavefunctions, ``M_{\\bm{k},\\bm{b}}``.
    `n_bands × n_bands × n_bvectors × n_kpoints` array.
    Also called `mmn` matrices in wannier90"""
    overlaps::Array{Complex{T}, 4}

    """unitary or semi-unitary gauge transformation matrices, ``U_{\\bm{k}}``,
    or called the gauge matrices.
    `n_bands × n_wannier × n_kpoints` array"""
    gauges::Array{Complex{T}, 3}

    """energy eigenvalues, ``\\varepsilon_{n \\bm{k}}``,
    `n_bands × n_kpoints` matrix, in eV unit"""
    eigenvalues::Matrix{T}

    """mask of frozen states, `n_bands × n_kpoints` BitMatrix.
    If `true` the state at that band index and kpoint is kept unchanged
    during the disentanglement procedure. On an isolated manifold
    (`n_bands == n_wannier`) the Wannier functions span every state, so every
    state is frozen, whatever mask the constructor is given."""
    frozen_states::BitMatrix

    """mask of the states that may enter the disentangled subspace,
    `n_bands × n_kpoints` BitMatrix, a superset of `frozen_states`. States
    outside it are excluded from disentanglement, as the Wannier90 outer
    window (`dis_win_min`/`dis_win_max`) or its projectability criterion
    (`dis_proj_min`) do. See [`disentanglement_states`](@ref)."""
    included_states::BitMatrix

    # An inner constructor suppresses the default positional one, which would
    # otherwise bypass the validating outer constructor below whenever the
    # argument types match the field types exactly.
    function Model{T}(
            crystal::Crystal{T}, kstencil::KSpaceStencil{T},
            overlaps::Array{Complex{T}, 4}, gauges::Array{Complex{T}, 3},
            eigenvalues::Matrix{T}, frozen_states::BitMatrix, included_states::BitMatrix,
        ) where {T <: Real}
        return new{T}(
            crystal, kstencil, overlaps, gauges, eigenvalues, frozen_states, included_states
        )
    end
end

function Model(
        crystal::Crystal,
        kstencil::KSpaceStencil,
        overlaps::AbstractArray{<:Complex, 4},
        gauges::AbstractArray{<:Complex, 3},
        eigenvalues::AbstractMatrix{<:Real},
        frozen_states::AbstractMatrix{Bool},
        included_states::AbstractMatrix{Bool} = trues(size(frozen_states)),
    )
    nkpts = n_kpoints(kstencil)
    nbvecs = n_bvectors(kstencil)
    @assert nkpts > 0 "empty kpoints"
    @assert size(overlaps, 4) == nkpts "overlaps has wrong number of kpoints"
    @assert size(overlaps, 3) == nbvecs "overlaps has wrong number of b-vectors"
    @assert size(gauges, 3) == nkpts "gauges has wrong number of kpoints"
    @assert size(eigenvalues, 2) == nkpts "eigenvalues has wrong number of kpoints"
    @assert size(frozen_states, 2) == nkpts "frozen_states has wrong number of kpoints"

    nbands = size(overlaps, 1)
    nwann = size(gauges, 2)
    @assert size(overlaps, 2) == nbands "overlaps must be square in band dimensions"
    @assert nbands ≥ nwann "number of bands must ≥ number of Wannier functions"
    @assert size(gauges, 1) == nbands "gauges has wrong number of bands"
    @assert size(eigenvalues, 1) == nbands "eigenvalues has wrong number of bands"
    @assert size(frozen_states, 1) == nbands "frozen_states has wrong number of bands"
    for ik in 1:nkpts
        nfrozen = count(view(frozen_states, :, ik))
        nfrozen <= nwann || throw(
            ArgumentError(
                "kpoint $ik freezes $nfrozen bands but there are only $nwann Wannier functions"
            )
        )
    end
    check_included_states(included_states, frozen_states, nwann)
    # every state of an isolated manifold is frozen: the XY and Schur layouts
    # then carry only the unitary rotation, no redundant subspace factor
    frozen = nbands == nwann ? trues(size(frozen_states)) : BitMatrix(frozen_states)

    T = promote_type(eltype(crystal.lattice), real(eltype(overlaps)), real(eltype(gauges)))
    CT = Complex{T}

    return Model{T}(
        Crystal{T}(crystal),
        kstencil,
        Array{CT, 4}(overlaps),
        Array{CT, 3}(gauges),
        Matrix{T}(eigenvalues),
        frozen,
        BitMatrix(included_states),
    )
end

"""
    $(SIGNATURES)

Construct a `Model` from an existing `Model`, reuse the crystal structure,
but change the `kstencil` and `overlaps`.

For instance, use a cubic-6-neighbors `KSpaceStencil` for
[`parallel_transport`](@ref).
"""
function Model(
        model::Model,
        kstencil::KSpaceStencil,
        overlaps::AbstractArray{<:Complex, 4},
        gauges::AbstractArray{<:Complex, 3} = model.gauges,
        eigenvalues::AbstractMatrix{<:Real} = model.eigenvalues,
        frozen_states::AbstractMatrix{Bool} = model.frozen_states,
        included_states::AbstractMatrix{Bool} = model.included_states,
    )
    return Model(
        model.crystal,
        kstencil,
        overlaps,
        gauges,
        eigenvalues,
        frozen_states,
        included_states,
    )
end

n_atoms(model::Model) = n_atoms(model.crystal)
n_kpoints(model::Model) = n_kpoints(model.kstencil)
n_bvectors(model::Model) = n_bvectors(model.kstencil)
n_bands(model::Model) = size(model.gauges, 1)
n_wannier(model::Model) = size(model.gauges, 2)
CrystalBase.real_lattice(model::Model) = model.crystal.lattice
CrystalBase.reciprocal_lattice(model::Model) = reciprocal_lattice(model.kstencil)

"""
    kpoints(::Model)
    kpoints(::KSpaceStencil)

Fractional coordinates of the kpoint grid.
"""
kpoints(model::Model) = model.kstencil.kpoints
kpoints(kstencil::KSpaceStencil) = kstencil.kpoints

"""
    kgrid(::Model)
    kgrid(::KSpaceStencil)

Number of kpoints along the three reciprocal lattice vectors.
"""
kgrid(model::Model) = model.kstencil.kgrid
kgrid(kstencil::KSpaceStencil) = kstencil.kgrid

"""
    kpb_k(::Model)
    kpb_k(::KSpaceStencil)

Indices of ``\\mathbf{k+b}`` kpoints.
"""
kpb_k(model::Model) = model.kstencil.kpb_k
kpb_k(kstencil::KSpaceStencil) = kstencil.kpb_k

"""
    kpb_G(::Model)
    kpb_G(::KSpaceStencil)

Reciprocal lattice displacements for ``\\mathbf{k+b}`` kpoints.
"""
kpb_G(model::Model) = model.kstencil.kpb_G
kpb_G(kstencil::KSpaceStencil) = kstencil.kpb_G

"""
    bweights(::Model)
    bweights(::KSpaceStencil)

Weights of the ``\\mathbf{b}``-vectors.
"""
bweights(model::Model) = model.kstencil.bweights
bweights(kstencil::KSpaceStencil) = kstencil.bweights

"""
    $(SIGNATURES)

Is entangled manifold?
"""
isentangled(model::Model) = n_bands(model) > n_wannier(model)

"""
    $(SIGNATURES)

Is isolated manifold?
"""
isisolated(model::Model) = n_bands(model) == n_wannier(model)

"""
Read-only accessors every model-like wrapper forwards to its inner `Model`.

A wrapper (`SpinModel`) forwards this whole list with one `@eval` loop, so the
accessor surface of `Model` and its wrappers cannot drift apart. A
[`SymmetricModel`](@ref) is not a wrapper: it defines these accessors for its
IBZ data, except `kpb_k`/`kpb_G`. `real_lattice` / `reciprocal_lattice` are `CrystalBase` functions and
are listed by their qualified names.
"""
const MODEL_ACCESSORS = (
    :n_atoms, :n_kpoints, :n_bvectors, :n_bands, :n_wannier,
    :kpoints, :kgrid, :kpb_k, :kpb_G, :bweights,
    :isentangled, :isisolated,
    :(CrystalBase.real_lattice), :(CrystalBase.reciprocal_lattice),
)

function Base.show(io::IO, ::MIME"text/plain", model::Model)
    _show_sections(io, model.crystal, model.kstencil)
    _show_summary(io, model, string(n_kpoints(model)))
    return nothing
end

# The crystal and the k-space stencil, each followed by a separator; shared by
# the `text/plain` displays of `Model` and `SymmetricModel`.
function _show_sections(io::IO, crystal::Crystal, kstencil::KSpaceStencil)
    for section in (crystal, kstencil)
        show(io, MIME"text/plain"(), section)
        println(io)
        println(io, repeat("-", 80))
    end
    return nothing
end

# The closing summary of the model displays; `nkpoints` is preformatted so
# that a `SymmetricModel` can report its IBZ and full-mesh counts.
function _show_summary(io::IO, model, nkpoints::AbstractString)
    println(io, "Summary:")
    @printf(io, "  kgrid       =  %d %d %d\n", kgrid(model)...)
    @printf(io, "  n_kpoints   =  %s\n", nkpoints)
    @printf(io, "  n_bvectors  =  %d\n", n_bvectors(model))
    @printf(io, "  n_bands     =  %d\n", n_bands(model))
    @printf(io, "  n_wannier   =  %d", n_wannier(model))
    return nothing
end

"""
    $(SIGNATURES)

Compare two `Model` objects.
"""
function Base.isapprox(a::Model, b::Model; kwargs...)
    return isapprox_struct(a, b; kwargs...)
end

"""
    eigenvalue_mismatch(a::Model, b::Model; atol = 1e-6) -> Float64

Largest absolute difference between the eigenvalues of two models on the same
k mesh, after matching the kpoints of `a` to those of `b` modulo reciprocal
lattice vectors ([`match_kpoints`](@ref)); the two meshes may be ordered
differently. Typical use: a directly computed full-mesh model against one
reconstructed from the IBZ, where the mismatch measures the eigenvalue noise
of the symmetry data.
"""
function eigenvalue_mismatch(a::Model, b::Model; atol::Real = 1.0e-6)
    size(a.eigenvalues, 1) == size(b.eigenvalues, 1) ||
        throw(DimensionMismatch("models have different numbers of bands"))
    mapping = match_kpoints(kpoints(a), kpoints(b); atol)
    return maximum(abs, a.eigenvalues .- view(b.eigenvalues, :, mapping))
end
