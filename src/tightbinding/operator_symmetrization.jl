export symmetrize

function _wannier_operator_dictionary(
        coefficients::AbstractArray,
        vectors::AbstractVector,
    )
    ndims(coefficients) >= 3 ||
        throw(ArgumentError("Wannier-operator coefficients need two matrix axes"))
    size(coefficients, ndims(coefficients)) == length(vectors) ||
        throw(DimensionMismatch("coefficient and R-vector counts differ"))
    n_wann = size(coefficients, 1)
    n_comps = prod(size(coefficients)[3:(end - 1)]; init = 1)
    packed = reshape(
        coefficients, n_wann, n_wann, n_comps, length(vectors)
    )
    return Dict(
        Vec3{Int}(vector) => Array(view(packed, :, :, :, index))
            for (index, vector) in enumerate(vectors)
    )
end

function _zero_wannier_matrix(realization::AbstractDict)
    first_matrix = first(values(realization))
    return zeros(eltype(first_matrix), size(first_matrix))
end

function _hermitian_wannier_projection(realization::AbstractDict)
    vectors = union(collect(keys(realization)), [-vector for vector in keys(realization)])
    zero_matrix = _zero_wannier_matrix(realization)
    projected = empty(realization)
    for vector in vectors
        forward = get(realization, vector, zero_matrix)
        backward = get(realization, -vector, zero_matrix)
        value = similar(forward)
        for component_index in axes(forward, 3)
            view(value, :, :, component_index) .=
                (
                view(forward, :, :, component_index) +
                    view(backward, :, :, component_index)'
            ) / 2
        end
        projected[vector] = value
    end
    return projected
end

_time_reversal_sign(::Even) = 1
_time_reversal_sign(::Odd) = -1

_time_reversal_parity(law::OperatorLaw) = law.time_reversal

_supports_homogeneous_operator_symmetrization(::OperatorLaw) = true
_supports_homogeneous_operator_symmetrization(::_HamiltonianPositionLaw) = false
_supports_homogeneous_operator_symmetrization(::_PositionHamiltonianPositionLaw) = false

function _shift_position_center!(
        realization::AbstractDict,
        symmetry::WannierSymmetry,
        lattice::AbstractMatrix,
        sign::Integer,
    )
    origin = Vec3(0, 0, 0)
    origin_matrix = get!(realization, origin) do
        _zero_wannier_matrix(realization)
    end
    cartesian_centers = map(center -> lattice * center, symmetry.centers)
    for ib in eachindex(cartesian_centers), component_index in 1:3
        origin_matrix[ib, ib, component_index] +=
            sign * cartesian_centers[ib][component_index]
    end
    return realization
end

function _symmetrize_centered_position(
        vectors::AbstractVector,
        coefficients::AbstractArray,
        symmetry::WannierSymmetry,
        lattice::AbstractMatrix,
    )
    realization = _wannier_operator_dictionary(coefficients, vectors)
    _shift_position_center!(realization, symmetry, lattice, -1)
    projected = _symmetrize_homogeneous_realization(
        realization,
        PolarVector(time_reversal = Even()),
        true,
        symmetry,
        lattice,
    )
    _shift_position_center!(projected, symmetry, lattice, 1)
    return projected
end

function _symmetrize_homogeneous_realization(
        realization::AbstractDict,
        law::OperatorLaw,
        hermitian::Bool,
        symmetry::WannierSymmetry,
        lattice::AbstractMatrix,
    )
    hermitian && (realization = _hermitian_wannier_projection(realization))
    projected = _symmetry_project_wannier(realization, law, symmetry, lattice)
    hermitian && (projected = _hermitian_wannier_projection(projected))
    return projected
end

function _cartesian_rotation(operation::SymOp, lattice::AbstractMatrix)
    rotation = lattice * operation.W * inv(lattice)
    return real.(rotation)
end

function _component_representation(
        ::Scalar,
        ::SymOp,
        ::AbstractMatrix,
    )
    return ones(1, 1)
end

function _component_representation(
        ::PolarVector,
        operation::SymOp,
        lattice::AbstractMatrix,
    )
    return _cartesian_rotation(operation, lattice)
end

function _component_representation(
        ::AxialVector,
        operation::SymOp,
        lattice::AbstractMatrix,
    )
    rotation = _cartesian_rotation(operation, lattice)
    return sign(det(rotation)) .* rotation
end

function _component_representation(
        law::CartesianTensor,
        operation::SymOp,
        lattice::AbstractMatrix,
    )
    law.rank == 0 && return ones(1, 1)
    rotation = _cartesian_rotation(operation, lattice)
    component_indices = CartesianIndices(component_size(law))
    representation = Matrix{eltype(rotation)}(
        undef, length(component_indices), length(component_indices)
    )
    axial_factor = law.axial ? sign(det(rotation)) : one(eltype(rotation))
    for (output_linear, output_index) in enumerate(component_indices)
        for (input_linear, input_index) in enumerate(component_indices)
            value = axial_factor
            for tensor_axis in 1:law.rank
                value *= rotation[output_index[tensor_axis], input_index[tensor_axis]]
            end
            representation[output_linear, input_linear] = value
        end
    end
    return representation
end

function _symmetry_project_wannier(
        realization::AbstractDict,
        law::OperatorLaw,
        symmetry::WannierSymmetry,
        lattice::AbstractMatrix,
    )
    n_wann = n_wannier(symmetry)
    n_comps = n_components(law)
    number_symmetries = length(symmetry.symops)
    projected = empty(realization)

    for (ig, operation) in enumerate(symmetry.symops)
        representation = symmetry.orbital_reps[ig].D
        translations = symmetry.translations[ig]
        targets = [findall(!iszero, view(representation, :, source)) for source in 1:n_wann]
        component_representation = _component_representation(law, operation, lattice)
        size(component_representation) == (n_comps, n_comps) ||
            error("operator law returned a component representation of the wrong size")
        parity = operation.time_reversal ?
            _time_reversal_sign(_time_reversal_parity(law)) : 1

        for (vector, matrix) in realization
            transformed_vector = operation.W * vector
            for column in 1:n_wann, row in 1:n_wann
                output_vector = Vec3{Int}(
                    transformed_vector + translations[column] - translations[row]
                )
                all(iszero, view(matrix, row, column, :)) && continue
                output_matrix = get!(projected, output_vector) do
                    zeros(
                        eltype(matrix), n_wann, n_wann, n_comps
                    )
                end
                for input_component in 1:n_comps
                    value = matrix[row, column, input_component]
                    operation.time_reversal && (value = conj(value))
                    iszero(value) && continue
                    for output_component in 1:n_comps
                        component_factor = component_representation[
                            output_component, input_component,
                        ]
                        iszero(component_factor) && continue
                        for output_column in targets[column], output_row in targets[row]
                            output_matrix[output_row, output_column, output_component] +=
                                parity * component_factor *
                                representation[output_row, row] * value *
                                conj(representation[output_column, column]) /
                                number_symmetries
                        end
                    end
                end
            end
        end
    end
    return projected
end

function _symmetrize_wannier_operator(
        vectors::AbstractVector,
        description,
        coefficients::AbstractArray,
        symmetry::WannierSymmetry,
        lattice::AbstractMatrix,
    )
    description.law isa _BerryConnectionLaw && return _symmetrize_centered_position(
        vectors, coefficients, symmetry, lattice
    )
    _supports_homogeneous_operator_symmetrization(description.law) || throw(
        ArgumentError(
            "operator symmetrization of $(nameof(typeof(description.law))) requires " *
                "its dedicated inhomogeneous transformation law and is not " *
                "implemented yet",
        ),
    )
    size(coefficients, 1) == n_wannier(symmetry) || throw(
        DimensionMismatch("operator and Wannier symmetry have different basis sizes"),
    )

    realization = _wannier_operator_dictionary(coefficients, vectors)
    return _symmetrize_homogeneous_realization(
        realization,
        description.law,
        description.hermitian,
        symmetry,
        lattice,
    )
end

function _realization_vector_union(realizations::AbstractDict...; hermitian = false)
    vectors = Vec3{Int}[]
    for realization in realizations
        append!(vectors, keys(realization))
        hermitian && append!(vectors, (-vector for vector in keys(realization)))
    end
    return unique!(vectors)
end

function _center_hamiltonian_position(
        hamiltonian::AbstractDict,
        hamiltonian_position::AbstractDict,
        symmetry::WannierSymmetry,
        lattice::AbstractMatrix,
    )
    cartesian_centers = map(center -> lattice * center, symmetry.centers)
    zero_hamiltonian = _zero_wannier_matrix(hamiltonian)
    zero_position = _zero_wannier_matrix(hamiltonian_position)
    centered = empty(hamiltonian_position)
    for vector in _realization_vector_union(hamiltonian, hamiltonian_position)
        hamiltonian_matrix = get(hamiltonian, vector, zero_hamiltonian)
        position_matrix = get(hamiltonian_position, vector, zero_position)
        value = copy(position_matrix)
        for column in axes(value, 2), row in axes(value, 1), component_index in 1:3
            value[row, column, component_index] -=
                hamiltonian_matrix[row, column, 1] *
                cartesian_centers[column][component_index]
        end
        centered[vector] = value
    end
    return centered
end

function _restore_hamiltonian_position(
        hamiltonian::AbstractDict,
        centered_position::AbstractDict,
        symmetry::WannierSymmetry,
        lattice::AbstractMatrix,
    )
    cartesian_centers = map(center -> lattice * center, symmetry.centers)
    zero_hamiltonian = _zero_wannier_matrix(hamiltonian)
    zero_position = _zero_wannier_matrix(centered_position)
    restored = empty(centered_position)
    for vector in _realization_vector_union(hamiltonian, centered_position)
        hamiltonian_matrix = get(hamiltonian, vector, zero_hamiltonian)
        centered_matrix = get(centered_position, vector, zero_position)
        value = copy(centered_matrix)
        for column in axes(value, 2), row in axes(value, 1), component_index in 1:3
            value[row, column, component_index] +=
                hamiltonian_matrix[row, column, 1] *
                cartesian_centers[column][component_index]
        end
        restored[vector] = value
    end
    return restored
end

_tensor_component(first_component::Integer, second_component::Integer) =
    first_component + 3(second_component - 1)

function _center_position_hamiltonian_position(
        hamiltonian::AbstractDict,
        hamiltonian_position::AbstractDict,
        position_hamiltonian_position::AbstractDict,
        symmetry::WannierSymmetry,
        lattice::AbstractMatrix,
    )
    cartesian_centers = map(center -> lattice * center, symmetry.centers)
    zero_hamiltonian = _zero_wannier_matrix(hamiltonian)
    zero_position = _zero_wannier_matrix(hamiltonian_position)
    zero_second_moment = _zero_wannier_matrix(position_hamiltonian_position)
    centered = empty(position_hamiltonian_position)
    vectors = _realization_vector_union(
        hamiltonian,
        hamiltonian_position,
        position_hamiltonian_position;
        hermitian = true,
    )
    for vector in vectors
        hamiltonian_matrix = get(hamiltonian, vector, zero_hamiltonian)
        position_matrix = get(hamiltonian_position, vector, zero_position)
        adjoint_position_matrix = get(
            hamiltonian_position, -vector, zero_position
        )
        second_moment_matrix = get(
            position_hamiltonian_position, vector, zero_second_moment
        )
        value = copy(second_moment_matrix)
        for column in axes(value, 2), row in axes(value, 1)
            row_center = cartesian_centers[row]
            column_center = cartesian_centers[column]
            for second_component in 1:3, first_component in 1:3
                component_index = _tensor_component(
                    first_component, second_component
                )
                left_position = conj(
                    adjoint_position_matrix[column, row, first_component]
                )
                value[row, column, component_index] -=
                    left_position * column_center[second_component] +
                    row_center[first_component] *
                    position_matrix[row, column, second_component] -
                    row_center[first_component] *
                    hamiltonian_matrix[row, column, 1] *
                    column_center[second_component]
            end
        end
        centered[vector] = value
    end
    return centered
end

function _restore_position_hamiltonian_position(
        hamiltonian::AbstractDict,
        centered_hamiltonian_position::AbstractDict,
        centered_second_moment::AbstractDict,
        symmetry::WannierSymmetry,
        lattice::AbstractMatrix,
    )
    cartesian_centers = map(center -> lattice * center, symmetry.centers)
    zero_hamiltonian = _zero_wannier_matrix(hamiltonian)
    zero_position = _zero_wannier_matrix(centered_hamiltonian_position)
    zero_second_moment = _zero_wannier_matrix(centered_second_moment)
    restored = empty(centered_second_moment)
    vectors = _realization_vector_union(
        hamiltonian,
        centered_hamiltonian_position,
        centered_second_moment;
        hermitian = true,
    )
    for vector in vectors
        hamiltonian_matrix = get(hamiltonian, vector, zero_hamiltonian)
        position_matrix = get(
            centered_hamiltonian_position, vector, zero_position
        )
        adjoint_position_matrix = get(
            centered_hamiltonian_position, -vector, zero_position
        )
        second_moment_matrix = get(
            centered_second_moment, vector, zero_second_moment
        )
        value = copy(second_moment_matrix)
        for column in axes(value, 2), row in axes(value, 1)
            row_center = cartesian_centers[row]
            column_center = cartesian_centers[column]
            for second_component in 1:3, first_component in 1:3
                component_index = _tensor_component(
                    first_component, second_component
                )
                left_position = conj(
                    adjoint_position_matrix[column, row, first_component]
                )
                value[row, column, component_index] +=
                    left_position * column_center[second_component] +
                    row_center[first_component] *
                    position_matrix[row, column, second_component] +
                    row_center[first_component] *
                    hamiltonian_matrix[row, column, 1] *
                    column_center[second_component]
            end
        end
        restored[vector] = value
    end
    return restored
end

function _second_moment_hermitian_projection(realization::AbstractDict)
    vectors = _realization_vector_union(realization; hermitian = true)
    zero_matrix = _zero_wannier_matrix(realization)
    projected = empty(realization)
    for vector in vectors
        forward = get(realization, vector, zero_matrix)
        backward = get(realization, -vector, zero_matrix)
        value = similar(forward)
        for column in axes(value, 2), row in axes(value, 1)
            for second_component in 1:3, first_component in 1:3
                component_index = _tensor_component(
                    first_component, second_component
                )
                transposed_component = _tensor_component(
                    second_component, first_component
                )
                value[row, column, component_index] = (
                    forward[row, column, component_index] +
                        conj(backward[column, row, transposed_component])
                ) / 2
            end
        end
        projected[vector] = value
    end
    return projected
end

function _pack_real_space_dictionary(
        realization::AbstractDict,
        vectors::AbstractVector,
        law::OperatorLaw,
    )
    first_matrix = first(values(realization))
    n_wann = size(first_matrix, 1)
    packed = zeros(
        eltype(first_matrix),
        n_wann,
        n_wann,
        size(first_matrix, 3),
        length(vectors),
    )
    for (vector_index, vector) in enumerate(vectors)
        haskey(realization, vector) || continue
        view(packed, :, :, :, vector_index) .= realization[vector]
    end
    return reshape(
        packed, n_wann, n_wann, component_size(law)..., length(vectors)
    )
end

function _symmetrize_wannier_operators(
        lattice::AbstractMatrix,
        vectors::AbstractVector,
        descriptions::NamedTuple,
        coefficients,
        symmetry::WannierSymmetry,
    )
    names = keys(descriptions)
    coefficient_tuple = NamedTuple{names}(coefficients)
    raw_realizations = NamedTuple{names}(
        map(values -> _wannier_operator_dictionary(values, vectors), coefficient_tuple)
    )
    symmetrized_by_name = Dict{Symbol, Any}()
    for name in names
        description = getproperty(descriptions, name)
        description.law isa _HamiltonianPositionLaw && continue
        description.law isa _PositionHamiltonianPositionLaw && continue
        symmetrized_by_name[name] = _symmetrize_wannier_operator(
            vectors,
            description,
            getproperty(coefficient_tuple, name),
            symmetry,
            lattice,
        )
    end

    if haskey(descriptions, :hamiltonian_position)
        haskey(descriptions, :hamiltonian) || throw(
            ArgumentError("HamiltonianPosition operator symmetrization requires :hamiltonian"),
        )
        centered_position = _center_hamiltonian_position(
            raw_realizations.hamiltonian,
            raw_realizations.hamiltonian_position,
            symmetry,
            lattice,
        )
        centered_position = _symmetrize_homogeneous_realization(
            centered_position,
            PolarVector(time_reversal = Even()),
            false,
            symmetry,
            lattice,
        )
        symmetrized_by_name[:hamiltonian_position] = _restore_hamiltonian_position(
            symmetrized_by_name[:hamiltonian],
            centered_position,
            symmetry,
            lattice,
        )
    end

    if haskey(descriptions, :position_hamiltonian_position)
        haskey(descriptions, :hamiltonian_position) || throw(
            ArgumentError(
                "PositionHamiltonianPosition operator symmetrization requires " *
                    ":hamiltonian_position",
            ),
        )
        centered_second_moment = _center_position_hamiltonian_position(
            raw_realizations.hamiltonian,
            raw_realizations.hamiltonian_position,
            raw_realizations.position_hamiltonian_position,
            symmetry,
            lattice,
        )
        centered_second_moment = _second_moment_hermitian_projection(
            centered_second_moment
        )
        centered_second_moment = _symmetry_project_wannier(
            centered_second_moment,
            CartesianTensor(2; time_reversal = Even()),
            symmetry,
            lattice,
        )
        centered_second_moment = _second_moment_hermitian_projection(
            centered_second_moment
        )
        centered_position = _center_hamiltonian_position(
            symmetrized_by_name[:hamiltonian],
            symmetrized_by_name[:hamiltonian_position],
            symmetry,
            lattice,
        )
        symmetrized_by_name[:position_hamiltonian_position] =
            _restore_position_hamiltonian_position(
            symmetrized_by_name[:hamiltonian],
            centered_position,
            centered_second_moment,
            symmetry,
            lattice,
        )
    end
    realizations = map(name -> symmetrized_by_name[name], names)
    closed_vectors = sort!(
        unique!(vcat((collect(keys(realization)) for realization in realizations)...));
        by = Tuple,
    )
    packed = map(realizations, descriptions) do realization, description
        _pack_real_space_dictionary(realization, closed_vectors, description.law)
    end
    return closed_vectors, packed
end

"""
    symmetrize(tb::TightBindingModel, symmetry::WannierSymmetry)

The operator symmetrization (OS) of every operator of `tb`: the R-space support is
completed under the operations of `symmetry` and the symmetry projector is
applied once, as `TightBindingModel(model; symmetry)` does at construction.
The result carries `symmetry` and its centers `symmetry.centers`; `tb` is
unchanged, so the two can be compared directly.

To keep the centers of `tb`, build `symmetry` from them,
`WannierSymmetry(symops, orbital_reps, tb.centers)`, which throws unless they
form a symmetric set. The symmetrization starts from the R-vectors of `tb`: for a
model read from Wannier90 files it equals passing `symmetry` to the reader,
while for a minimum-distance model built from a `Model` the replicas were
selected around the gauge centers rather than `symmetry.centers`, so the
hoppings of the result agree with `TightBindingModel(model; symmetry)` on the
k-mesh but may differ at the far edge of the R-space domain.
"""
function symmetrize(tb::TightBindingModel, symmetry::WannierSymmetry)
    n_wannier(symmetry) == n_wannier(tb) || throw(
        DimensionMismatch("tb and Wannier symmetry have different basis sizes"),
    )
    descriptions = map(
        operator -> (; operator.law, operator.hermitian), tb.operators
    )
    coefficients = map(operator -> operator.coefficients, values(tb.operators))
    lattice = real_lattice(tb)
    vectors, symmetrized_coefficients = _symmetrize_wannier_operators(
        lattice, tb.Rspace.vectors, descriptions, coefficients, symmetry
    )
    Rspace, operators = _pack_wannier_operators(
        lattice, vectors, descriptions, symmetrized_coefficients
    )
    return TightBindingModel(tb.crystal, symmetry.centers, Rspace, operators, symmetry)
end

"""
    covariance_residual(tb::TightBindingModel, symmetry::WannierSymmetry)

Residual `max_R ‖O(R) − 𝒫[O](R)‖` of every operator `O` of `tb`, where `𝒫` is
the symmetry projector of [`symmetrize`](@ref) and an R-vector absent from
one of the two domains counts as zero. It is a `NamedTuple` keyed like
`tb.operators`, each entry in the units of its operator.

A residual of 0 means `tb` is covariant at every kpoint, since the
R-space coefficients determine O(k) everywhere. It tests the R-space domain
as well as the Wannier functions: a symmetry-adapted gauge on a domain whose
R-vector stars are cut, such as a Wigner-Seitz domain when the operations
move orbitals between sites, has a nonzero residual, which the operator
symmetrization removes by completing the stars.
"""
function covariance_residual(tb::TightBindingModel, symmetry::WannierSymmetry)
    symmetrized = symmetrize(tb, symmetry)
    return map(tb.operators, symmetrized.operators) do operator, projected
        _wannier_operator_residual(operator, tb.Rspace, projected, symmetrized.Rspace)
    end
end

function _wannier_operator_residual(
        operator::WannierOperator, Rspace::RSpaceDomain,
        projected::WannierOperator, projected_Rspace::RSpaceDomain,
    )
    zero_matrix = zero(selectdim(operator.coefficients, ndims(operator.coefficients), 1))
    function coefficients_at(O, domain, R)
        index = get(domain.vector_index, R, 0)
        return index == 0 ? zero_matrix : selectdim(O.coefficients, ndims(O.coefficients), index)
    end
    return maximum(union(Rspace.vectors, projected_Rspace.vectors)) do R
        norm(coefficients_at(operator, Rspace, R) - coefficients_at(projected, projected_Rspace, R))
    end
end

"""
Independent query-point Reynolds projection for lattice-periodic operators.
This is a reference implementation for validating one-shot R-space operator
symmetrization; production interpolation evaluates the already-symmetrized coefficients directly.
"""
function symmetrize_operator_at_kpoint(
        operator::WannierOperator,
        Rspace::RSpaceDomain,
        lattice::AbstractMatrix,
        symmetry::WannierSymmetry,
        kpoint::AbstractVector,
    )
    n_wann = n_wannier(operator)
    n_wann == n_wannier(symmetry) || throw(
        DimensionMismatch("operator and Wannier symmetry have different basis sizes"),
    )
    result = zeros(
        eltype(operator.coefficients), n_wann, n_wann, component_size(operator.law)...
    )
    for (ig, operation) in enumerate(symmetry.symops)
        inverse_operation = symmetry.symops[operation.ig_inv]
        source_kpoint = rotate_kpoint(kpoint, inverse_operation)
        source = selectdim(
            _evaluate_wannier_operator(operator, Rspace, [source_kpoint], Base.OneTo(1)),
            ndims(result) + 1, 1,
        )
        result .+= _transform_bloch_matrix(
            source, operator.law, symmetry, ig, source_kpoint, lattice
        )
    end
    return result ./ length(symmetry.symops)
end

# ---------------------------------------------------------------------------
# Pointwise covariance at chosen kpoints. A quantity A carried by a law with
# Cartesian representation Γ(g) and time-reversal sign s is covariant when
#   A(gk) = ±Γ(g) T_g[A(k)]   (− only for an antiunitary g with s = −1),
# where T_g is the identity for an observable and, for a Wannier-gauge matrix
# O(k), the conjugation 𝒦_g[𝓛_g(k)† O(k) 𝓛_g(k)] by the expansion matrix
# `L` (glossary). `_covariance_residuals` is shared by the operator method of
# `covariance_residual` below and its observable method
# (`interpolation/workflows/covariance_residual.jl`).
# ---------------------------------------------------------------------------

"""Whether `law` acts on the Cartesian components alone, so that O(k) has the pointwise covariance law above."""
_is_homogeneous_law(::Union{Scalar, PolarVector, AxialVector, CartesianTensor}) = true
_is_homogeneous_law(::OperatorLaw) = false

# The sign of the law under `operation`: its time-reversal sign for an
# antiunitary operation, 1 otherwise.
_operation_sign(law::OperatorLaw, operation::SymOp) =
    operation.time_reversal ? _time_reversal_sign(_time_reversal_parity(law)) : 1

"""
The value at `g k` that covariance predicts from the Wannier-gauge matrix
`O = O(k)` (`n_wannier × n_wannier × component_size...`), for the operation
`ig` of `symmetry`: `±Γ(g) 𝒦_g[𝓛_g(k)† O(k) 𝓛_g(k)]`.
"""
function _transform_bloch_matrix(
        O::AbstractArray, law::OperatorLaw, symmetry::WannierSymmetry, ig::Integer,
        k::AbstractVector, lattice::AbstractMatrix,
    )
    operation = symmetry.symops[ig]
    n_wann = size(O, 1)
    source = reshape(O, n_wann, n_wann, :)
    L = _expansion_matrix(symmetry, ig, k)
    Γ = _component_representation(law, operation, lattice)
    s = _operation_sign(law, operation)
    expected = zeros(eltype(O), size(source))
    for input in axes(source, 3)
        transformed = L' * view(source, :, :, input) * L
        operation.time_reversal && (transformed = conj.(transformed))
        for output in axes(source, 3)
            view(expected, :, :, output) .+= s * Γ[output, input] .* transformed
        end
    end
    return reshape(expected, size(O))
end

"""
Residuals of the pointwise covariance of one quantity: `evaluate(kpoints)`
returns its values with the kpoint on the last axis, and `transform(A, ig, k)`
the value at `g k` that covariance predicts from the value `A` at `k`. Returns
`(; residual, source_norm, target_norm)` with `residual[ik, ig] =
‖A(g k) − transform(A(k), ig, k)‖`, `source_norm[ik] = ‖A(k)‖` and
`target_norm[ik, ig] = ‖A(g k)‖`.
"""
function _covariance_residuals(evaluate, transform, symops::AbstractVector, kpoints::AbstractVector)
    at(values, ik) = selectdim(values, ndims(values), ik)
    n_kpts, n_ops = length(kpoints), length(symops)
    source = evaluate(kpoints)
    source_norm = [norm(at(source, ik)) for ik in 1:n_kpts]
    residual = zeros(n_kpts, n_ops)
    target_norm = zeros(n_kpts, n_ops)
    for (ig, operation) in enumerate(symops)
        target = evaluate([rotate_kpoint(k, operation) for k in kpoints])
        for (ik, k) in enumerate(kpoints)
            residual[ik, ig] = norm(at(target, ik) - transform(at(source, ik), ig, k))
            target_norm[ik, ig] = norm(at(target, ik))
        end
    end
    return (; residual, source_norm, target_norm)
end

"""
    covariance_residual(tb::TightBindingModel, symmetry::WannierSymmetry, kpoints)

Pointwise covariance of every operator of `tb` at `kpoints` (fractional) under
the operations of `symmetry`: for each operation g, the Wannier-gauge matrix
O(gk) is compared with the matrix `±Γ(g) 𝒦_g[𝓛_g(k)† O(k) 𝓛_g(k)]` that
covariance predicts from O(k), where `𝓛_g(k)` is the expansion matrix of the
Wannier representation, `Γ(g)` the Cartesian representation of the operator's
law, `𝒦_g` complex conjugation for an antiunitary g, and the sign is that of
the law under time reversal.

Returns a `NamedTuple` keyed like `tb.operators`, each entry
`(; residual, source_norm, target_norm)`: the `n_kpoints × n_symops` matrix
of the Frobenius residuals `‖O(gk) − …‖`, the norms `‖O(k)‖`
(length `n_kpoints`) and the `n_kpoints × n_symops` norms `‖O(gk)‖`, all in
the units of the operator. Operators whose law is not a Cartesian tensor law
(the Berry connection and the orbital-magnetization moments, which carry the
Wannier centers) are left out; [`covariance_residual(tb, symmetry)`](@ref
covariance_residual(::TightBindingModel, ::WannierSymmetry)) tests them in
R-space, where a residual of 0 implies covariance at every kpoint.
"""
function covariance_residual(
        tb::TightBindingModel, symmetry::WannierSymmetry, kpoints::AbstractVector,
    )
    n_wannier(symmetry) == n_wannier(tb) || throw(
        DimensionMismatch("tb and Wannier symmetry have different basis sizes"),
    )
    lattice = tb.crystal.lattice
    names = filter(name -> _is_homogeneous_law(getproperty(tb.operators, name).law), keys(tb.operators))
    residuals = map(names) do name
        operator = getproperty(tb.operators, name)
        evaluate(ks) = _evaluate_wannier_operator(operator, tb.Rspace, ks, Base.OneTo(length(ks)))
        transform(O, ig, k) = _transform_bloch_matrix(O, operator.law, symmetry, ig, k, lattice)
        _covariance_residuals(evaluate, transform, symmetry.symops, kpoints)
    end
    return NamedTuple{names}(residuals)
end
