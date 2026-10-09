const _DEFAULT_INTERPOLATION_MEMORY = 64 * 1024 * 1024
const _MAXIMUM_INTERPOLATION_BATCH = 4096

function _interpolation_batch_size(
        tb::TightBindingModel,
        n_kpts::Integer;
        operator_names::Tuple = (:hamiltonian,),
        derivative_operator_names::Tuple = (),
    )
    n_kpts > 0 || return 0
    T = eltype(tb.operators.hamiltonian.coefficients)
    n_wann = n_wannier(tb)
    n_Rvectors = length(tb.Rspace)
    number_complex_values = n_Rvectors + 2n_wann^2
    if !isempty(derivative_operator_names)
        number_complex_values += n_Rvectors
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
    memory_limited = max(1, _DEFAULT_INTERPOLATION_MEMORY ÷ max(1, bytes_per_kpoint))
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
    n_Rvectors = size(coefficients, ndims(coefficients))
    size(phase, 1) == n_Rvectors ||
        throw(DimensionMismatch("operator and phase-block domains differ"))
    size(destination)[1:(end - 1)] == size(coefficients)[1:(end - 1)] ||
        throw(DimensionMismatch("operator and destination value shapes differ"))
    size(destination, ndims(destination)) == size(phase, 2) ||
        throw(DimensionMismatch("destination and phase-block batch sizes differ"))

    packed_coefficients = reshape(coefficients, :, n_Rvectors)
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
    n_Rvectors = size(operator.coefficients, ndims(operator.coefficients))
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

    packed_coefficients = reshape(operator.coefficients, number_values, n_Rvectors)
    active_derivative_values = view(derivative_values, 1:number_values, :)
    for cartesian_component in 1:3
        for ik in 1:n_kpts, vector_index in 1:n_Rvectors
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
    component_shape(operator) == () ||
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
