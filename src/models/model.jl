export isisolated, isentangled, eigenvalue_mismatch, overlap_hermiticity_residual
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

    """the kpoints and their finite-difference neighbors: the
    ``\\mathbf{b}``-vector stencil, which should satisfy the completeness
    condition, applied to the kpoint grid; see [`KpointNeighbors`](@ref)"""
    kneighbors::KpointNeighbors{T}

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
            crystal::Crystal{T}, kneighbors::KpointNeighbors{T},
            overlaps::Array{Complex{T}, 4}, gauges::Array{Complex{T}, 3},
            eigenvalues::Matrix{T}, frozen_states::BitMatrix, included_states::BitMatrix,
        ) where {T <: Real}
        return new{T}(
            crystal, kneighbors, overlaps, gauges, eigenvalues, frozen_states, included_states
        )
    end
end

function Model(
        crystal::Crystal,
        kneighbors::KpointNeighbors,
        overlaps::AbstractArray{<:Complex, 4},
        gauges::AbstractArray{<:Complex, 3},
        eigenvalues::AbstractMatrix{<:Real},
        frozen_states::AbstractMatrix{Bool},
        included_states::AbstractMatrix{Bool} = trues(size(frozen_states)),
    )
    nkpts = n_kpoints(kneighbors)
    nbvecs = n_bvectors(kneighbors)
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
        kneighbors,
        _spread_copy(CT, overlaps),
        _spread_copy(CT, gauges),
        Matrix{T}(eigenvalues),
        frozen,
        BitMatrix(included_states),
    )
end

"""
    Model(model::Model; crystal, kneighbors, overlaps, gauges, eigenvalues,
          frozen_states, included_states)

A copy of `model` with the given fields replaced; every keyword defaults to
the field of `model`, and the result is validated as by the field-wise
constructor.

For instance, `Model(model; gauges = U)` starts a localization from the gauge
`U`, and `Model(model; kneighbors, overlaps)` swaps the k-space stencil, e.g.
for the cubic 6-neighbor `KSpaceStencil` of [`parallel_transport`](@ref).
"""
function Model(
        model::Model;
        crystal::Crystal = model.crystal,
        kneighbors::KpointNeighbors = model.kneighbors,
        overlaps::AbstractArray{<:Complex, 4} = model.overlaps,
        gauges::AbstractArray{<:Complex, 3} = model.gauges,
        eigenvalues::AbstractMatrix{<:Real} = model.eigenvalues,
        frozen_states::AbstractMatrix{Bool} = model.frozen_states,
        included_states::AbstractMatrix{Bool} = model.included_states,
    )
    return Model(
        crystal, kneighbors, overlaps, gauges, eigenvalues, frozen_states, included_states
    )
end

n_atoms(model::Model) = n_atoms(model.crystal)
n_kpoints(model::Model) = n_kpoints(model.kneighbors)
n_kpoints_fbz(model::Model) = n_kpoints(model)
n_bvectors(model::Model) = n_bvectors(model.kneighbors)
n_bands(model::Model) = size(model.gauges, 1)
n_wannier(model::Model) = size(model.gauges, 2)
real_lattice(model::Model) = model.crystal.lattice
reciprocal_lattice(model::Model) = reciprocal_lattice(model.kneighbors)

"""
    kpoints(::Model)
    kpoints(::KpointNeighbors)
    kpoints(::SymmetricModel)
    kpoints(::SymmetryConstraint)

Fractional coordinates of the kpoint grid; on the IBZ objects, of the IBZ
kpoints (as full-mesh kpoints, see [`n_kpoints_fbz`](@ref) for the full mesh).
"""
kpoints(model::Model) = kpoints(model.kneighbors)
kpoints(kneighbors::KpointNeighbors) = kneighbors.kpoints

"""
    kgrid(::Model)
    kgrid(::KpointNeighbors)
    kgrid(::KSpaceStencil)

Number of kpoints along the three reciprocal lattice vectors.
"""
kgrid(model::Model) = kgrid(model.kneighbors)
kgrid(kneighbors::KpointNeighbors) = kgrid(kneighbors.kstencil)
kgrid(kstencil::KSpaceStencil) = kstencil.kgrid

"""
    kpb_k(::Model)
    kpb_k(::KpointNeighbors)

Indices of ``\\mathbf{k+b}`` kpoints.
"""
kpb_k(model::Model) = kpb_k(model.kneighbors)
kpb_k(kneighbors::KpointNeighbors) = kneighbors.kpb_k

"""
    kpb_G(::Model)
    kpb_G(::KpointNeighbors)

Reciprocal lattice displacements for ``\\mathbf{k+b}`` kpoints.
"""
kpb_G(model::Model) = kpb_G(model.kneighbors)
kpb_G(kneighbors::KpointNeighbors) = kneighbors.kpb_G

"""
    bweights(::Model)
    bweights(::KpointNeighbors)
    bweights(::KSpaceStencil)

Weights of the ``\\mathbf{b}``-vectors.
"""
bweights(model::Model) = bweights(model.kneighbors)
bweights(kneighbors::KpointNeighbors) = bweights(kneighbors.kstencil)
bweights(kstencil::KSpaceStencil) = kstencil.bweights

bvectors(model::Model; fractional::Bool = false) = bvectors(model.kneighbors; fractional)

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
IBZ data, except `kpb_k`/`kpb_G`.
"""
const MODEL_ACCESSORS = (
    :n_atoms, :n_kpoints, :n_bvectors, :n_bands, :n_wannier,
    :kpoints, :kgrid, :kpb_k, :kpb_G, :bvectors, :bweights,
    :isentangled, :isisolated,
    :real_lattice, :reciprocal_lattice,
)

function Base.show(io::IO, ::MIME"text/plain", model::Model{T}) where {T}
    println(
        io, "Model{", T, "}: ", formula_prefix(model.crystal), n_bands(model), " bands → ",
        n_wannier(model), " WFs, ", n_kpoints(model), " kpoints (",
        join(kgrid(model), " × "), "), ", n_bvectors(model), " b-vectors",
    )
    show_nested(io, model.crystal)
    println(io)
    show_nested(io, model.kneighbors.kstencil)
    return nothing
end

function Base.show(io::IO, model::Model)
    return print(
        io, "Model(", formula_prefix(model.crystal), n_bands(model), " bands, ",
        n_wannier(model), " WFs, ", n_kpoints(model), " kpoints)",
    )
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

"""
    overlap_hermiticity_residual(overlaps, kneighbors; bands = nothing) -> Real
    overlap_hermiticity_residual(model::Model; bands = nothing) -> Real

How far the overlaps `overlaps[:, :, ib, ik]` (in the b-vector order of
`kneighbors`) are from the Hermiticity-pair identity
``M(\\mathbf{k}+\\mathbf{b}, -\\mathbf{b}) = M(\\mathbf{k}, \\mathbf{b})^†``, which
holds in any gauge: the largest Frobenius norm of
``M(\\mathbf{k}+\\mathbf{b}, -\\mathbf{b}) - M(\\mathbf{k}, \\mathbf{b})^†`` over all
links ``(\\mathbf{k}, \\mathbf{b})``. A value at the level of the numerical noise
says the overlaps are consistent; an O(1) value that they are not in the
b-vector order of `kneighbors`.

`bands[ik]` (indices or a `BitVector`) restricts the block at
``(\\mathbf{k}, \\mathbf{b})`` to the rows `bands[ik]` and the columns `bands[ikb]`,
with `ikb` the kpoint of ``\\mathbf{k}+\\mathbf{b}``; for example the bands that a
symmetry constraint keeps, see the `SymmetricModel` method.
"""
function overlap_hermiticity_residual(
        overlaps::AbstractArray{<:Complex, 4}, kneighbors::KpointNeighbors;
        bands::Union{Nothing, AbstractVector} = nothing,
    )
    isnothing(bands) || length(bands) == size(overlaps, 4) ||
        throw(DimensionMismatch("expected bands for $(size(overlaps, 4)) kpoints, got $(length(bands))"))
    minus_b = _opposite_bvector_indices(bvectors(kneighbors; fractional = true))
    residual = zero(real(eltype(overlaps)))
    for ik in axes(overlaps, 4), ib in axes(overlaps, 3)
        ikb = kneighbors.kpb_k[ib, ik]
        rows, cols = isnothing(bands) ? (Colon(), Colon()) : (bands[ik], bands[ikb])
        M = view(overlaps, rows, cols, ib, ik)
        Mr = view(overlaps, cols, rows, minus_b[ib], ikb)
        residual = max(residual, norm(Mr - M'))
    end
    return residual
end

overlap_hermiticity_residual(model::Model; bands = nothing) =
    overlap_hermiticity_residual(model.overlaps, model.kneighbors; bands)
