const _DEFAULT_INTERPOLATION_MEMORY = 64 * 1024 * 1024
const _MAXIMUM_INTERPOLATION_BATCH = 4096

function _interpolation_batch_size(
        tb::TightBindingModel,
        n_kpts::Integer;
        operator_names::Tuple = (:hamiltonian,),
        derivative_operator_names::Tuple = (),
        memory::Integer = _DEFAULT_INTERPOLATION_MEMORY,
    )
    n_kpts > 0 || return 0
    T = eltype(tb.operators.hamiltonian.coefficients)
    n_wann = n_wannier(tb)
    n_Rvecs = n_Rvectors(tb)
    number_complex_values = n_Rvecs + 2n_wann^2
    if !isempty(derivative_operator_names)
        number_complex_values += n_Rvecs
        for operator_name in derivative_operator_names
            operator = getproperty(tb.operators, operator_name)
            number_complex_values +=
                3prod(size(operator.coefficients)[1:(end - 1)])
        end
    end
    for operator_name in operator_names
        operator_name == :hamiltonian && continue
        operator = getproperty(tb.operators, operator_name)
        number_complex_values += prod(size(operator.coefficients)[1:(end - 1)])
    end
    bytes_per_kpoint = sizeof(T) * number_complex_values
    memory_limited = max(1, memory ÷ max(1, bytes_per_kpoint))
    return min(n_kpts, memory_limited, _MAXIMUM_INTERPOLATION_BATCH)
end

function _fourier_phase_block!(
        phase::AbstractMatrix{T},
        Rspace::RSpaceDomain,
        kpoints::AbstractVector,
    ) where {T <: Complex}
    size(phase) == (length(Rspace), length(kpoints)) ||
        throw(DimensionMismatch("phase block has the wrong shape"))
    for (batch_index, kpoint) in enumerate(kpoints)
        length(kpoint) == 3 || throw(ArgumentError("each k point must have length three"))
        for (vector_index, vector) in enumerate(Rspace.vectors)
            phase[vector_index, batch_index] = cis(2π * dot(kpoint, vector))
        end
    end
    return phase
end

function _fourier_phase_block(
        Rspace::RSpaceDomain,
        kpoints::AbstractVector,
        kpoint_range::AbstractUnitRange,
        ::Type{T},
    ) where {T <: Complex}
    phase = Matrix{T}(undef, length(Rspace), length(kpoint_range))
    return _fourier_phase_block!(phase, Rspace, view(kpoints, kpoint_range))
end

function _evaluate_wannier_operator!(
        destination::AbstractArray,
        operator::WannierOperator,
        phase::AbstractMatrix,
    )
    coefficients = operator.coefficients
    n_Rvecs = size(coefficients, ndims(coefficients))
    size(phase, 1) == n_Rvecs ||
        throw(DimensionMismatch("operator and phase-block domains differ"))
    size(destination)[1:(end - 1)] == size(coefficients)[1:(end - 1)] ||
        throw(DimensionMismatch("operator and destination value shapes differ"))
    size(destination, ndims(destination)) == size(phase, 2) ||
        throw(DimensionMismatch("destination and phase-block batch sizes differ"))

    packed_coefficients = reshape(coefficients, :, n_Rvecs)
    packed_destination = reshape(destination, :, size(phase, 2))
    mul!(packed_destination, packed_coefficients, phase)
    return destination
end

function _evaluate_wannier_operator(
        operator::WannierOperator,
        Rspace::RSpaceDomain,
        kpoints::AbstractVector,
        kpoint_range::AbstractUnitRange,
    )
    coefficients = operator.coefficients
    T = eltype(coefficients)
    phase = _fourier_phase_block(Rspace, kpoints, kpoint_range, T)
    values = Array{T}(
        undef, size(coefficients)[1:(end - 1)]..., length(kpoint_range)
    )
    return _evaluate_wannier_operator!(values, operator, phase)
end

function _evaluate_wannier_operator_gradient!(
        destination::AbstractArray,
        operator::WannierOperator,
        Rspace::RSpaceDomain,
        phase::AbstractMatrix,
        derivative_phase::AbstractMatrix,
        derivative_values::AbstractMatrix,
    )
    n_wann = n_wannier(operator)
    n_Rvecs = n_Rvectors(operator)
    n_kpts = size(phase, 2)
    value_shape = size(operator.coefficients)[1:(end - 1)]
    size(destination) == (value_shape..., 3, n_kpts) || throw(
        DimensionMismatch("operator-gradient destination has the wrong shape"),
    )
    size(derivative_phase) == size(phase) ||
        throw(DimensionMismatch("derivative and ordinary phase blocks differ"))
    number_values = prod(value_shape)
    size(derivative_values, 1) >= number_values &&
        size(derivative_values, 2) == n_kpts ||
        throw(DimensionMismatch("operator-gradient buffer has the wrong shape"))

    packed_coefficients = reshape(operator.coefficients, number_values, n_Rvecs)
    active_derivative_values = view(derivative_values, 1:number_values, :)
    for cartesian_component in 1:3
        for ik in 1:n_kpts, vector_index in 1:n_Rvecs
            derivative_phase[vector_index, ik] =
                im * Rspace.vectors_cart[vector_index][cartesian_component] *
                phase[vector_index, ik]
        end
        mul!(
            active_derivative_values,
            packed_coefficients,
            derivative_phase,
        )
        component_destination = selectdim(
            destination, ndims(destination) - 1, cartesian_component
        )
        copyto!(
            component_destination, reshape(
                active_derivative_values, value_shape..., n_kpts
            )
        )
    end
    return destination
end

function _evaluate_hamiltonian_gradient!(
        destination::AbstractArray{<:Complex, 4},
        operator::WannierOperator,
        Rspace::RSpaceDomain,
        phase::AbstractMatrix,
        derivative_phase::AbstractMatrix,
        derivative_values::AbstractMatrix,
    )
    component_size(operator) == () ||
        throw(ArgumentError("Hamiltonian derivatives require a scalar operator"))
    return _evaluate_wannier_operator_gradient!(
        destination,
        operator,
        Rspace,
        phase,
        derivative_phase,
        derivative_values,
    )
end

# Hermiticity halving of the Fourier sum (SM Sec. Rspace_hermiticity, Eq.
# half_lattice_fourier): for a Hermitian operator on a domain closed under
# R → -R, O(q) = O(0) + A + A† and ∇O = C + C† with A = Σ_{R>0} e^{iq·R} O(R),
# C = Σ_{R>0} iR e^{iq·R} O(R), so the batched product runs over half the
# R-vectors. The domain is sorted lexicographically, so the R > 0 half is the
# contiguous range after R = 0 and negation reverses the order.

"""
The half of a domain closed under R → -R: the index `origin` of R = 0 and the
contiguous range `half` of the R-vectors after it, lexicographically positive.

# Fields
$(FIELDS)
"""
struct _HalfLattice
    """index of R = 0"""
    origin::Int

    """indices of the R-vectors greater than 0, `origin+1:n_Rvectors`"""
    half::UnitRange{Int}
end

function _half_lattice(Rspace::RSpaceDomain)
    vectors = Rspace.vectors
    n = length(vectors)
    isodd(n) || return nothing
    origin = (n + 1) ÷ 2
    all(iszero, vectors[origin]) || return nothing
    all(i -> vectors[i] == -vectors[n + 1 - i], 1:origin) || return nothing
    return _HalfLattice(origin, (origin + 1):n)
end

"""
The `_HalfLattice` on which `operator` can be evaluated by Hermiticity
halving, or `nothing`: a Hermitian operator whose coefficients obey
O(-R) = O(R)† to `rtol` on a domain closed under R → -R.
"""
function _hermitian_half_lattice(operator::WannierOperator, Rspace::RSpaceDomain; rtol::Real = 1.0e-12)
    operator.hermitian || return nothing
    half_lattice = _half_lattice(Rspace)
    isnothing(half_lattice) && return nothing
    _obeys_hermiticity_pairing(operator.coefficients, half_lattice, rtol) || return nothing
    return half_lattice
end

function _obeys_hermiticity_pairing(C::AbstractArray, half_lattice::_HalfLattice, rtol::Real)
    n_wann, n_Rvecs = size(C, 1), size(C, ndims(C))
    packed = reshape(C, n_wann, n_wann, :, n_Rvecs)
    scale = maximum(abs, packed; init = 0.0)
    for iR in 1:half_lattice.origin, c in axes(packed, 3)
        jR = n_Rvecs + 1 - iR
        for n in 1:n_wann, m in 1:n_wann
            abs(packed[m, n, c, jR] - conj(packed[n, m, c, iR])) <= rtol * scale || return false
        end
    end
    return true
end

"""`X .= X + X† + Y`, with `Y` = `nothing` for no constant term, in place on a square matrix."""
function _add_adjoint!(X::AbstractMatrix, Y)
    n = size(X, 1)
    @inbounds for j in 1:n
        for i in 1:(j - 1)
            a, b = X[i, j], X[j, i]
            X[i, j] = a + conj(b) + (isnothing(Y) ? zero(a) : Y[i, j])
            X[j, i] = b + conj(a) + (isnothing(Y) ? zero(a) : Y[j, i])
        end
        a = X[j, j]
        X[j, j] = a + conj(a) + (isnothing(Y) ? zero(a) : Y[j, j])
    end
    return X
end

_evaluate_wannier_operator!(destination::AbstractArray, operator::WannierOperator, phase::AbstractMatrix, ::Nothing) =
    _evaluate_wannier_operator!(destination, operator, phase)

function _evaluate_wannier_operator!(
        destination::AbstractArray, operator::WannierOperator, phase::AbstractMatrix,
        half_lattice::_HalfLattice,
    )
    C = operator.coefficients
    n_wann, n_Rvecs, n_kpts = size(C, 1), size(C, ndims(C)), size(phase, 2)
    packed = reshape(C, :, n_Rvecs)
    packed_destination = reshape(destination, :, n_kpts)
    mul!(packed_destination, view(packed, :, half_lattice.half), view(phase, half_lattice.half, :))
    D = reshape(destination, n_wann, n_wann, :, n_kpts)
    C0 = reshape(view(packed, :, half_lattice.origin), n_wann, n_wann, :)
    for ik in 1:n_kpts, c in axes(D, 3)
        _add_adjoint!(view(D, :, :, c, ik), view(C0, :, :, c))
    end
    return destination
end

_evaluate_wannier_operator_gradient!(destination, operator::WannierOperator, Rspace::RSpaceDomain, phase, derivative_phase, derivative_values, ::Nothing) =
    _evaluate_wannier_operator_gradient!(destination, operator, Rspace, phase, derivative_phase, derivative_values)

function _evaluate_wannier_operator_gradient!(
        destination::AbstractArray, operator::WannierOperator, Rspace::RSpaceDomain,
        phase::AbstractMatrix, derivative_phase::AbstractMatrix, derivative_values::AbstractMatrix,
        half_lattice::_HalfLattice,
    )
    C = operator.coefficients
    n_wann, n_Rvecs, n_kpts = size(C, 1), size(C, ndims(C)), size(phase, 2)
    value_shape = size(C)[1:(end - 1)]
    number_values = prod(value_shape)
    packed = reshape(C, number_values, n_Rvecs)
    active = view(derivative_values, 1:number_values, :)
    half = half_lattice.half
    for α in 1:3
        for ik in 1:n_kpts, iR in half
            derivative_phase[iR, ik] = im * Rspace.vectors_cart[iR][α] * phase[iR, ik]
        end
        mul!(active, view(packed, :, half), view(derivative_phase, half, :))
        D = reshape(active, n_wann, n_wann, :, n_kpts)
        for ik in 1:n_kpts, c in axes(D, 3)
            _add_adjoint!(view(D, :, :, c, ik), nothing)
        end
        copyto!(selectdim(destination, ndims(destination) - 1, α), reshape(active, value_shape..., n_kpts))
    end
    return destination
end
