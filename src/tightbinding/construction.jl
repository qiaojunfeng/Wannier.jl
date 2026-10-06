function _validate_bloch_operator(
        name::Symbol,
        operator::BlochOperator,
        number_bands::Integer,
        number_kpoints::Integer,
    )
    values = operator.values
    if ndims(values) == 2
        size(values) == (number_bands, number_kpoints) || throw(
            ArgumentError(
                "diagonal Bloch operator :$name must have size " *
                    "($number_bands, $number_kpoints), got $(size(values))",
            ),
        )
        isempty(component_shape(operator.law)) || throw(
            ArgumentError("a diagonal Bloch operator can only have a scalar transformation law"),
        )
        return nothing
    end

    size(values, 1) == number_bands && size(values, 2) == number_bands || throw(
        ArgumentError(
            "Bloch operator :$name must have two leading band axes of length $number_bands",
        ),
    )
    size(values, ndims(values)) == number_kpoints ||
        throw(ArgumentError("the final axis of Bloch operator :$name must index k points"))
    actual_shape = Tuple(size(values)[3:(end - 1)])
    expected_shape = component_shape(operator.law)
    actual_shape == expected_shape || throw(
        ArgumentError(
            "Bloch operator :$name has component shape $actual_shape; " *
                "its transformation law requires $expected_shape",
        ),
    )
    return nothing
end

function _validate_operator_input(
        name::Symbol,
        operator::BlochOperator,
        number_bands::Integer,
        number_kpoints::Integer,
    )
    return _validate_bloch_operator(name, operator, number_bands, number_kpoints)
end

_operator_description(operator::BlochOperator) = (;
    law = operator.law, hermitian = operator.hermitian,
)

function _transform_bloch_operator(operator::BlochOperator, gauges::AbstractArray{<:Complex, 3})
    values = operator.values
    number_bands, number_wannier, number_kpoints = size(gauges)
    T = promote_type(eltype(values), eltype(gauges))

    if ndims(values) == 2
        transformed = Array{T}(undef, number_wannier, number_wannier, number_kpoints)
        for kpoint_index in 1:number_kpoints
            gauge = view(gauges, :, :, kpoint_index)
            diagonal = Diagonal(view(values, :, kpoint_index))
            rotated = gauge' * diagonal * gauge
            if operator.hermitian
                transformed[:, :, kpoint_index] .= Hermitian(rotated)
            else
                transformed[:, :, kpoint_index] .= rotated
            end
        end
        return transformed
    end

    components = component_shape(operator.law)
    number_components = prod(components; init = 1)
    source = reshape(values, number_bands, number_bands, number_components, number_kpoints)
    transformed = Array{T}(
        undef, number_wannier, number_wannier, number_components, number_kpoints
    )
    for kpoint_index in 1:number_kpoints
        gauge = view(gauges, :, :, kpoint_index)
        for component_index in 1:number_components
            matrix = view(source, :, :, component_index, kpoint_index)
            rotated = gauge' * matrix * gauge
            if operator.hermitian
                transformed[:, :, component_index, kpoint_index] .= Hermitian(rotated)
            else
                transformed[:, :, component_index, kpoint_index] .= rotated
            end
        end
    end
    return reshape(
        transformed, number_wannier, number_wannier, components..., number_kpoints
    )
end

_transform_operator_input(operator::BlochOperator, model::Model) =
    _transform_bloch_operator(operator, model.gauges)

function _quotient_fourier_phase(
        kpoints::AbstractVector,
        vectors::AbstractVector,
        ::Type{T},
    ) where {T <: Complex}
    number_kpoints = length(kpoints)
    phase = Matrix{T}(undef, number_kpoints, length(vectors))
    normalization = inv(number_kpoints)
    for (vector_index, vector) in enumerate(vectors)
        for (kpoint_index, kpoint) in enumerate(kpoints)
            phase[kpoint_index, vector_index] =
                cis(-2π * dot(kpoint, vector)) * normalization
        end
    end
    return phase
end

function _quotient_fourier_coefficients(values::AbstractArray, phase::AbstractMatrix)
    number_kpoints = size(values, ndims(values))
    size(phase, 1) == number_kpoints ||
        throw(DimensionMismatch("the Fourier phase and operator k-point axes differ"))
    packed_values = reshape(values, :, number_kpoints)
    T = promote_type(eltype(values), eltype(phase))
    packed_coefficients = Matrix{T}(undef, size(packed_values, 1), size(phase, 2))
    mul!(packed_coefficients, packed_values, phase)
    return reshape(packed_coefficients, size(values)[1:(end - 1)]..., size(phase, 2))
end

function _canonical_vector_order(Rspace::RSpaceDomain, vectors::AbstractVector)
    input_index = Dict(Vec3{Int}(vector) => index for (index, vector) in enumerate(vectors))
    return map(Rspace.vectors) do vector
        get(input_index, vector) do
            error("canonical R-vector is absent from its source domain")
        end
    end
end

function _reorder_vector_axis(coefficients::AbstractArray, order::AbstractVector{<:Integer})
    indices = (ntuple(_ -> Colon(), ndims(coefficients) - 1)..., order)
    return coefficients[indices...]
end

function _pack_wannier_operators(
        lattice,
        representative_vectors,
        operator_descriptions::NamedTuple,
        selected_coefficients,
    )
    domain = RSpaceDomain(lattice, representative_vectors)
    order = _canonical_vector_order(domain, representative_vectors)
    real_space_operators = map(
        selected_coefficients, values(operator_descriptions)
    ) do coefficients, description
        sorted_coefficients = _reorder_vector_axis(coefficients, order)
        WannierOperator(
            sorted_coefficients,
            description.law,
            domain;
            hermitian = description.hermitian,
        )
    end
    return domain, NamedTuple{keys(operator_descriptions)}(real_space_operators)
end

"""
    TightBindingModel(model::Model, gauge; kwargs...)

Build the tight-binding model of `model` re-gauged with `gauge`
(`n_bands × n_wannier × n_kpoints`, for example an optimized gauge returned by
[`localize`](@ref)) instead of `model.gauges`. Keyword arguments are those of
`TightBindingModel(::Model)`.
"""
TightBindingModel(model::Model, gauge::AbstractArray{<:Complex, 3}; kwargs...) =
    TightBindingModel(Model(model; gauges = gauge); kwargs...)

function TightBindingModel(
        model::Model;
        operators::NamedTuple = (;),
        Rspace_scheme::RSpaceScheme = MinimumDistance(),
        symmetry = nothing,
    )
    isnothing(symmetry) || symmetry isa WannierSymmetry ||
        throw(ArgumentError("symmetry must be a WannierSymmetry or nothing"))
    haskey(operators, :hamiltonian) &&
        throw(ArgumentError(":hamiltonian is constructed from model.eigenvalues"))

    hamiltonian = BlochOperator(
        model.eigenvalues; law = Scalar(time_reversal = Even()), hermitian = true
    )
    operator_inputs = merge((; hamiltonian), operators)
    number_bands = n_bands(model)
    number_kpoints = n_kpoints(model)
    for (name, operator) in pairs(operator_inputs)
        applicable(
            _validate_operator_input, name, operator, number_bands, number_kpoints
        ) || throw(
            ArgumentError(
                "operator :$name must be a BlochOperator with an explicit " *
                    "transformation law or a supported construction recipe",
            ),
        )
        _validate_operator_input(name, operator, number_bands, number_kpoints)
    end
    operator_descriptions = map(_operator_description, operator_inputs)

    centers = if isnothing(symmetry)
        center(model; fractional = true)
    else
        n_wannier(symmetry) == n_wannier(model) || throw(
            DimensionMismatch("model and Wannier symmetry have different basis sizes"),
        )
        symmetry.centers
    end
    selection = _Rspace_selection(
        real_lattice(model), kgrid(model), centers, Rspace_scheme
    )

    transformed_operators = map(values(operator_inputs)) do operator
        _transform_operator_input(operator, model)
    end
    coefficient_type = promote_type(map(eltype, transformed_operators)...)
    phase = _quotient_fourier_phase(
        kpoints(model), _quotient_vectors(selection), coefficient_type
    )
    selected_coefficients = map(transformed_operators) do values
        quotient_coefficients = _quotient_fourier_coefficients(values, phase)
        _apply_Rspace_selection(selection, quotient_coefficients)
    end

    representative_vectors = _representative_vectors(selection)
    if !isnothing(symmetry)
        representative_vectors, selected_coefficients = _close_wannier_operators(
            real_lattice(model),
            representative_vectors,
            operator_descriptions,
            selected_coefficients,
            symmetry,
        )
    end

    domain, operator_tuple = _pack_wannier_operators(
        real_lattice(model),
        representative_vectors,
        operator_descriptions,
        selected_coefficients,
    )
    return TightBindingModel(
        model.crystal, centers, domain, operator_tuple, symmetry
    )
end

"""
    TightBindingModel(sm::SymmetricModel, U_ibz = project_covariant(sm.gauges, sm.constraint);
                      Rspace_scheme = MinimumDistance(), centers = :gauge, atol = 1e-4,
                      operators = (;))

Tight-binding model of the symmetry-constrained IBZ gauge `U_ibz`, expanded
with [`reconstruct_gauges`](@ref) on the full mesh of [`Model(sm)`](@ref), with
one-shot R-space symmetry closure under the constraint's own
[`WannierSymmetry`](@ref); no separate symmetry argument. `U_ibz` defaults to
the covariant projection of `sm.gauges`, the starting gauge of
[`spread(sm)`](@ref spread) and of the localization.

`centers` selects the Wannier centers that define the R-space replica
selection and the closure mapping. `:gauge` (default) computes them from the
gauged model, so the domain is built around where the WFs actually are, as
the plain `TightBindingModel(::Model)` does; the symmetry translations are
recomputed from those centers and checked within `atol`, which fails loudly
for a gauge that is covariant only to a loose optimizer tolerance. `:target`
keeps the constraint's prescribed centers. The two agree exactly when every
target sits on a Wyckoff position without free parameters; otherwise a
covariant gauge may place a center anywhere along the free direction and
`:gauge` follows it.
"""
function TightBindingModel(
        sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3} = _initial_U_ibz(sm);
        Rspace_scheme::RSpaceScheme = MinimumDistance(),
        centers::Symbol = :gauge,
        atol::Real = 1.0e-4,
        operators::NamedTuple = (;),
    )
    sc = sm.constraint
    size(U_ibz, 3) == n_kpoints(sc) || throw(
        DimensionMismatch("gauge has $(size(U_ibz, 3)) kpoints; expected the $(n_kpoints(sc)) IBZ kpoints")
    )
    full = Model(sm)
    gauged = Model(full; gauges = reconstruct_gauges(U_ibz, sc))
    symmetry = sc.wannier_symmetry
    if centers === :gauge
        fractional = center(gauged; fractional = true)
        symmetry = WannierSymmetry(symmetry.symops, symmetry.orbital_reps, fractional; symmetry.spinors, atol)
    elseif centers !== :target
        throw(ArgumentError("centers must be :gauge or :target, got :$centers"))
    end
    return TightBindingModel(gauged; Rspace_scheme, symmetry, operators)
end
