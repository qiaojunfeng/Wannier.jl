export BerryConnection

struct _BerryConnectionLaw <: OperatorLaw end

component_size(::_BerryConnectionLaw) = (3,)
_law_label(::_BerryConnectionLaw) = "Berry connection"

"""
    BerryConnection(; translation_invariant = false, imlog_diag = !translation_invariant,
                    force_hermiticity = !translation_invariant)

Construction recipe for the finite-difference Wannier-gauge Berry connection.
Supply it as the `:berry_connection` entry of `TightBindingModel(...;
operators = ...)`.

The connection has an inhomogeneous gauge-transformation law and is therefore
kept distinct from a pointwise [`BlochOperator`](@ref).

With `translation_invariant = true` the position matrix
``\\langle \\mathbf{0} i | \\mathbf{r} | \\mathbf{R} j \\rangle`` is measured
from the midpoint ``\\bar{\\mathbf{r}}_{ij\\mathbf{R}} = (\\mathbf{r}_i +
\\mathbf{r}_j + \\mathbf{R})/2`` of the two Wannier functions,

```math
\\langle \\mathbf{0} i | \\mathbf{r} | \\mathbf{R} j \\rangle =
\\bar{\\mathbf{r}}_{ij\\mathbf{R}} \\delta_{ij} \\delta_{\\mathbf{R}\\mathbf{0}}
+ \\frac{i}{N_k} \\sum_{\\mathbf{k},\\mathbf{b}} w_{\\mathbf{b}} \\mathbf{b}\\,
e^{i \\mathbf{b}\\cdot(\\bar{\\mathbf{r}}_{ij\\mathbf{R}} - \\mathbf{R})}
e^{-i \\mathbf{k}\\cdot\\mathbf{R}}
\\tilde M_{ij}^{(\\mathbf{k},\\mathbf{b})},
```

so that a rigid shift of every Wannier function by ``\\mathbf{t}`` changes it
by exactly ``\\mathbf{t}\\, \\delta_{ij} \\delta_{\\mathbf{R}\\mathbf{0}}``.
``\\mathbf{r}_i`` are the centers of the Fréchet spread ([`Frechet`](@ref)) of
the gauge, at which the diagonal of the formula returns the center itself:
the ``\\mathbf{R} = \\mathbf{0}`` diagonal is the center, with no
logarithm and nothing set by hand. With a symmetry (a `SymmetricModel`, or the
`symmetry` of `TightBindingModel(::Model)`), the members of a multiplet share
their center, so the connection is covariant; the diagonal then gives the
common center as the mean over the multiplet. The phase
``e^{-i \\mathbf{b}\\cdot\\mathbf{R}/2}`` is applied on the R-vectors of the
`Rspace_scheme` (``\\mathbf{R} + \\mathbf{T}`` for [`MinimumDistance`](@ref)).
This is postw90's `transl_inv_full` (Lihm et al.) with the Fréchet centers in
place of the Marzari–Vanderbilt ones, which it pins to the diagonal. The
overlaps enter without ``-I`` and without the logarithm of the diagonal,
which no multiplicative phase could make invariant, and without the Hermitian
symmetrization, Hermiticity holding by construction, so `imlog_diag` and
`force_hermiticity` must be `false`.
Both constructions of a `SymmetricModel` support it and give the same
coefficients; the [`IBZConstruction`](@ref) reconstructs the overlaps of every
link from those of the irreducible ones.

# Fields
$(FIELDS)
"""
struct BerryConnection
    """use the imaginary part of the logarithm for the diagonal elements,
    MV1997 Eq. 31; wannier90 default is true"""
    imlog_diag::Bool

    """symmetrize the connection to its Hermitian part, `(A + A') / 2`"""
    force_hermiticity::Bool

    """measure the position from the midpoint of the Fréchet centers of the two
    Wannier functions"""
    translation_invariant::Bool
end

function BerryConnection(
        ;
        translation_invariant::Bool = false,
        imlog_diag::Bool = !translation_invariant,
        force_hermiticity::Bool = !translation_invariant && default_w90_berry_position_force_hermiticity(),
    )
    translation_invariant && (imlog_diag || force_hermiticity) && throw(
        ArgumentError(
            "translation_invariant = true needs imlog_diag = false and force_hermiticity = false"
        ),
    )
    return BerryConnection(imlog_diag, force_hermiticity, translation_invariant)
end

_operator_description(::BerryConnection) = (;
    law = _BerryConnectionLaw(), hermitian = true,
)

function _validate_operator_input(
        ::Symbol,
        ::BerryConnection,
        ::Integer,
        ::Integer,
    )
    return nothing
end

"""
    $(SIGNATURES)

Wannier-gauge Berry connection in kspace, WYSV Eq. 44 or MV Eq. C14

# Keyword arguments
- `imlog_diag`: use imaginary part of logrithm for diagonal elements,
    MV1997 Eq. 31. wannier90 default is true.
"""
function _berry_connection_kspace(
        kneighbors::KpointNeighbors,
        overlaps::AbstractArray{<:Complex, 4},
        gauges::AbstractArray{<:Complex, 3};
        imlog_diag::Bool = true,
        force_hermiticity::Bool = default_w90_berry_position_force_hermiticity(),
    )
    n_kpts = size(gauges, 3)
    @assert n_kpts > 0 "empty gauges"
    n_wann = size(gauges, 2)
    n_bvecs = size(overlaps, 3)

    # the b-vectors are the same at every kpoint (see the note on kpoint
    # coordinate precision in the `KSpaceStencil` docstring)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights

    # Aᵂ can be indexed by Aᵂ[ik][m, n][α], where
    # - ik: kpoint index
    # - m, n: WF indices
    # - α ∈ {1, 2, 3} for x, y, z directions
    Aᵂ = map(1:n_kpts) do ik
        Uₖ = view(gauges, :, :, ik)
        Aᵂₖ = zeros(Vec3{eltype(Uₖ)}, n_wann, n_wann)
        for ib in 1:n_bvecs
            ik2 = kneighbors.kpb_k[ib, ik]
            Mᴴ = view(overlaps, :, :, ib, ik)
            Uₖ₂ = view(gauges, :, :, ik2)
            Mᵂ = Uₖ' * Mᴴ * Uₖ₂
            # b isa Vec3, along x, y, z directions
            b = bvecs[ib]
            if imlog_diag
                N = im * (Mᵂ - I)
                N[diagind(N)] .= -imaglog.(diag(Mᵂ))
                Aᵂₖ .+= wb[ib] .* Ref(b) .* N
            else
                Aᵂₖ .+= im * wb[ib] .* Ref(b) .* (Mᵂ - I)
            end
        end
        if force_hermiticity
            # cannot use adjoint which recursively transpose the inner Vec3
            Aᵂₖ = (Aᵂₖ + conj(permutedims(Aᵂₖ))) / 2
        end
        return Aᵂₖ
    end
    return Aᵂ
end

@inline function _berry_connection_kspace(
        model::Model, gauges::AbstractArray{<:Complex, 3} = model.gauges; kwargs...
    )
    return _berry_connection_kspace(
        model.kneighbors, model.overlaps, gauges; kwargs...
    )
end

function _dense_berry_connection(connection::AbstractVector)
    isempty(connection) && throw(ArgumentError("Berry connection cannot be empty"))
    n_kpts = length(connection)
    n_wann = size(first(connection), 1)
    size(first(connection), 2) == n_wann ||
        throw(DimensionMismatch("Berry-connection matrices must be square"))
    T = eltype(eltype(first(connection)))
    values = Array{T}(undef, n_wann, n_wann, 3, n_kpts)
    for ik in eachindex(connection)
        matrix = connection[ik]
        size(matrix) == (n_wann, n_wann) ||
            throw(DimensionMismatch("Berry-connection matrix sizes differ"))
        for column in 1:n_wann, row in 1:n_wann
            value = matrix[row, column]
            length(value) == 3 ||
                throw(DimensionMismatch("Berry connections need three components"))
            for component_index in 1:3
                values[row, column, component_index, ik] =
                    value[component_index]
            end
        end
    end
    return values
end

"""
The translation-invariant connection with its references resolved: the Fréchet
centers ``\\bar{\\mathbf{r}}_n`` of the gauge (Cartesian, Å, one per Wannier
function), the members of a multiplet sharing theirs. `TightBindingModel`
builds it from `BerryConnection(; translation_invariant = true)`
([`_resolve_operator`](@ref)).
"""
struct _MidpointConnection{T <: Real}
    centers::Vector{Vec3{T}}
end

_operator_description(::_MidpointConnection) = (; law = _BerryConnectionLaw(), hermitian = true)

"""
    _resolve_operator(operator, model, symmetry)

The recipe `TightBindingModel(model; symmetry)` transforms: `operator` itself,
or for the translation-invariant [`BerryConnection`](@ref) a
[`_MidpointConnection`](@ref) carrying the Fréchet centers of `model.gauges`,
with one center per multiplet of `symmetry` (a `WannierSymmetry`, or
`nothing` for one per Wannier function).
"""
_resolve_operator(operator, model::Model, symmetry) = operator

function _resolve_operator(connection::BerryConnection, model::Model, symmetry)
    connection.translation_invariant || return connection
    ks = model.kneighbors.kstencil
    z = _zone_average_diagonal_overlaps(model)
    groups = isnothing(symmetry) ? [[n] for n in axes(z, 1)] : _multiplets(symmetry)
    return _MidpointConnection(_group_frechet_centers(ks, z, _zone_average_centers(ks, z), groups))
end

"""The zone averages `z[n, ib]` of the diagonal overlaps of `model.gauges`."""
function _zone_average_diagonal_overlaps(model::Model)
    kpb_k, M, U = model.kneighbors.kpb_k, model.overlaps, model.gauges
    z = zeros(eltype(U), n_wannier(model), n_bvectors(model))
    MU = similar(U, size(U, 1), size(U, 2))
    for ik in axes(U, 3), ib in axes(z, 2)
        mul!(MU, view(M, :, :, ib, ik), view(U, :, :, kpb_k[ib, ik]))
        for n in axes(z, 1)
            z[n, ib] += dot(view(U, :, n, ik), view(MU, :, n))
        end
    end
    return z ./= size(U, 3)
end

_transform_operator_input(connection::_MidpointConnection, model::Model) =
    _midpoint_berry_connection_kspace(model, connection.centers)

_finalize_wannier_coefficients(
    connection::_MidpointConnection, coefficients::AbstractArray, vectors::AbstractVector, model::Model,
) = _midpoint_phase_sum(coefficients, vectors, model.kneighbors.kstencil.bvectors, real_lattice(model), connection.centers)

function _transform_operator_input(connection::BerryConnection, model::Model)
    values = _berry_connection_kspace(
        model,
        model.gauges;
        imlog_diag = connection.imlog_diag,
        force_hermiticity = connection.force_hermiticity,
    )
    return _dense_berry_connection(values)
end

"""
    _midpoint_berry_connection_kspace(model, r) -> Array (n_wann, n_wann, 3, n_bvectors, n_kpoints)

The b-resolved k-space input of the translation-invariant connection with the
Cartesian references `r`,
``i w_{\\mathbf{b}} \\mathbf{b}\\, \\tilde M_{ij}^{(\\mathbf{k},\\mathbf{b})}
e^{i \\mathbf{b}\\cdot(\\mathbf{r}_i + \\mathbf{r}_j)/2}``, see
[`BerryConnection`](@ref). The b-vectors stay a separate axis, because the
phase ``e^{-i \\mathbf{b}\\cdot\\mathbf{R}/2}`` of each is applied after the
Fourier transform ([`_finalize_wannier_coefficients`](@ref)).
"""
function _midpoint_berry_connection_kspace(model::Model, r::AbstractVector{<:Vec3})
    kneighbors, M, U = model.kneighbors, model.overlaps, model.gauges
    bvecs, wb = kneighbors.kstencil.bvectors, kneighbors.kstencil.bweights
    n_wann, n_kpts, n_bvecs = n_wannier(model), n_kpoints(model), n_bvectors(model)
    values = zeros(eltype(U), n_wann, n_wann, 3, n_bvecs, n_kpts)
    for ik in 1:n_kpts, ib in 1:n_bvecs
        Mt = view(U, :, :, ik)' * view(M, :, :, ib, ik) * view(U, :, :, kneighbors.kpb_k[ib, ik])
        _midpoint_link_term!(view(values, :, :, :, ib, ik), Mt, bvecs[ib], wb[ib], r)
    end
    return values
end

"""
`X[i, j, α] = i w b_α M̃_ij e^{i b·(r_i + r_j)/2}`: the term of one link
`(k, b)` with the Wannier-gauge overlap `Mt` in the b-resolved input of the
translation-invariant connection, `r` the Cartesian centers.
"""
function _midpoint_link_term!(X::AbstractArray{<:Complex, 3}, Mt::AbstractMatrix, b::Vec3, w::Real, r::AbstractVector{<:Vec3})
    for j in axes(Mt, 2), i in axes(Mt, 1)
        v = im * w * Mt[i, j] * cis(b ⋅ (r[i] + r[j]) / 2)
        for α in 1:3
            X[i, j, α] = v * b[α]
        end
    end
    return X
end

"""
    _midpoint_phase_sum(coefficients, vectors, bvecs, lattice, centers)

The translation-invariant connection on the selected R-vectors `vectors`
(integer fractional coordinates) from its b-resolved coefficients
`n_wann × n_wann × 3 × n_bvectors × length(vectors)`: their sum over the
b-vectors, each with the phase ``e^{-i \\mathbf{b}\\cdot\\mathbf{R}/2}`` of
the selected R-vector, plus the references, the Cartesian `centers`, on the
``\\mathbf{R} = \\mathbf{0}`` diagonal.
"""
function _midpoint_phase_sum(
        coefficients::AbstractArray, vectors::AbstractVector, bvecs::AbstractVector{<:Vec3},
        lattice::AbstractMatrix, centers::AbstractVector{<:Vec3},
    )
    n_wann = size(coefficients, 1)
    A = zeros(eltype(coefficients), n_wann, n_wann, 3, length(vectors))
    for (iR, R) in enumerate(vectors), ib in eachindex(bvecs)
        phase = cis(-(bvecs[ib] ⋅ (lattice * R)) / 2)
        A[:, :, :, iR] .+= view(coefficients, :, :, :, ib, iR) .* phase
    end
    iR0 = findfirst(iszero, vectors)
    isnothing(iR0) && error("the R-space domain has no R = 0 for the references")
    for (i, ri) in enumerate(centers), α in 1:3
        A[i, i, α, iR0] += ri[α]
    end
    return A
end
