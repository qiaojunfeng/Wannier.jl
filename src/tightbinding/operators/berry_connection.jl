export BerryConnection

struct _BerryConnectionLaw <: OperatorLaw end

component_shape(::_BerryConnectionLaw) = (3,)
_law_label(::_BerryConnectionLaw) = "Berry connection"

"""
    BerryConnection(; imlog_diag = true, force_hermiticity = true)

Construction recipe for the finite-difference Wannier-gauge Berry connection.
Supply it as the `:berry_connection` entry of `TightBindingModel(...;
operators = ...)`. `imlog_diag` and `force_hermiticity` have the same meaning as
in [`compute_berry_connection_kspace`](@ref).

The connection has an inhomogeneous gauge-transformation law and is therefore
kept distinct from a pointwise [`BlochOperator`](@ref).

# Fields
$(FIELDS)
"""
struct BerryConnection
    """use the imaginary part of the logarithm for the diagonal elements,
    MV1997 Eq. 31; wannier90 default is true"""
    imlog_diag::Bool

    """symmetrize the connection to its Hermitian part, `(A + A') / 2`"""
    force_hermiticity::Bool
end

function BerryConnection(
        ;
        imlog_diag::Bool = true,
        force_hermiticity::Bool = default_w90_berry_position_force_hermiticity(),
    )
    return BerryConnection(imlog_diag, force_hermiticity)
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
function compute_berry_connection_kspace(
        kneighbors::KpointNeighbors,
        overlaps::AbstractArray{<:Complex, 4},
        gauges::AbstractArray{<:Complex, 3};
        imlog_diag::Bool = true,
        force_hermiticity::Bool = default_w90_berry_position_force_hermiticity(),
    )
    nkpts = size(gauges, 3)
    @assert nkpts > 0 "empty gauges"
    nwann = size(gauges, 2)
    nbvecs = size(overlaps, 3)

    # the b-vectors are the same at every kpoint (see the note on kpoint
    # coordinate precision in the `KSpaceStencil` docstring)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights

    # Aᵂ can be indexed by Aᵂ[ik][m, n][α], where
    # - ik: kpoint index
    # - m, n: WF indices
    # - α ∈ {1, 2, 3} for x, y, z directions
    Aᵂ = map(1:nkpts) do ik
        Uₖ = view(gauges, :, :, ik)
        Aᵂₖ = zeros(Vec3{eltype(Uₖ)}, nwann, nwann)
        for ib in 1:nbvecs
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

@inline function compute_berry_connection_kspace(
        model::Model, gauges::AbstractArray{<:Complex, 3} = model.gauges; kwargs...
    )
    return compute_berry_connection_kspace(
        model.kneighbors, model.overlaps, gauges; kwargs...
    )
end

function _dense_berry_connection(connection::AbstractVector)
    isempty(connection) && throw(ArgumentError("Berry connection cannot be empty"))
    number_kpoints = length(connection)
    number_wannier = size(first(connection), 1)
    size(first(connection), 2) == number_wannier ||
        throw(DimensionMismatch("Berry-connection matrices must be square"))
    T = eltype(eltype(first(connection)))
    values = Array{T}(undef, number_wannier, number_wannier, 3, number_kpoints)
    for kpoint_index in eachindex(connection)
        matrix = connection[kpoint_index]
        size(matrix) == (number_wannier, number_wannier) ||
            throw(DimensionMismatch("Berry-connection matrix sizes differ"))
        for column in 1:number_wannier, row in 1:number_wannier
            value = matrix[row, column]
            length(value) == 3 ||
                throw(DimensionMismatch("Berry connections need three components"))
            for component_index in 1:3
                values[row, column, component_index, kpoint_index] =
                    value[component_index]
            end
        end
    end
    return values
end

function _transform_operator_input(connection::BerryConnection, model::Model)
    values = compute_berry_connection_kspace(
        model,
        model.gauges;
        imlog_diag = connection.imlog_diag,
        force_hermiticity = connection.force_hermiticity,
    )
    return _dense_berry_connection(values)
end
