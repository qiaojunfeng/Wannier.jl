function _validate_bloch_operator(
        name::Symbol,
        operator::BlochOperator,
        n_bands::Integer,
        n_kpts::Integer,
    )
    values = operator.values
    if ndims(values) == 2
        size(values) == (n_bands, n_kpts) || throw(
            ArgumentError(
                "diagonal Bloch operator :$name must have size " *
                    "($n_bands, $n_kpts), got $(size(values))",
            ),
        )
        isempty(component_size(operator.law)) || throw(
            ArgumentError("a diagonal Bloch operator can only have a scalar transformation law"),
        )
        return nothing
    end

    size(values, 1) == n_bands && size(values, 2) == n_bands || throw(
        ArgumentError(
            "Bloch operator :$name must have two leading band axes of length $n_bands",
        ),
    )
    size(values, ndims(values)) == n_kpts ||
        throw(ArgumentError("the final axis of Bloch operator :$name must index k points"))
    actual_shape = Tuple(size(values)[3:(end - 1)])
    expected_shape = component_size(operator.law)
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
        n_bands::Integer,
        n_kpts::Integer,
    )
    return _validate_bloch_operator(name, operator, n_bands, n_kpts)
end

_operator_description(operator::BlochOperator) = (;
    law = operator.law, hermitian = operator.hermitian,
)

function _transform_bloch_operator(operator::BlochOperator, gauges::AbstractArray{<:Complex, 3})
    values = operator.values
    n_bands, n_wann, n_kpts = size(gauges)
    T = promote_type(eltype(values), eltype(gauges))

    if ndims(values) == 2
        transformed = Array{T}(undef, n_wann, n_wann, n_kpts)
        for ik in 1:n_kpts
            gauge = view(gauges, :, :, ik)
            diagonal = Diagonal(view(values, :, ik))
            rotated = gauge' * diagonal * gauge
            if operator.hermitian
                transformed[:, :, ik] .= Hermitian(rotated)
            else
                transformed[:, :, ik] .= rotated
            end
        end
        return transformed
    end

    components = component_size(operator.law)
    n_comps = n_components(operator.law)
    source = reshape(values, n_bands, n_bands, n_comps, n_kpts)
    transformed = Array{T}(
        undef, n_wann, n_wann, n_comps, n_kpts
    )
    for ik in 1:n_kpts
        gauge = view(gauges, :, :, ik)
        for component_index in 1:n_comps
            matrix = view(source, :, :, component_index, ik)
            rotated = gauge' * matrix * gauge
            if operator.hermitian
                transformed[:, :, component_index, ik] .= Hermitian(rotated)
            else
                transformed[:, :, component_index, ik] .= rotated
            end
        end
    end
    return reshape(
        transformed, n_wann, n_wann, components..., n_kpts
    )
end

_transform_operator_input(operator::BlochOperator, model::Model) =
    _transform_bloch_operator(operator, model.gauges)

"""
    _finalize_wannier_coefficients(operator, coefficients, vectors, model)

The Wannier operator of `operator` from its `coefficients` on the selected
R-vectors `vectors` (integer fractional coordinates): the coefficients
themselves, unless a recipe needs a phase of the selected R-vectors, as the
translation-invariant [`BerryConnection`](@ref) does.
"""
_finalize_wannier_coefficients(operator, coefficients::AbstractArray, vectors::AbstractVector, model::Model) =
    coefficients

function _quotient_fourier_phase(
        kpoints::AbstractVector,
        vectors::AbstractVector,
        ::Type{T},
    ) where {T <: Complex}
    n_kpts = length(kpoints)
    phase = Matrix{T}(undef, n_kpts, length(vectors))
    normalization = inv(n_kpts)
    for (vector_index, vector) in enumerate(vectors)
        for (ik, kpoint) in enumerate(kpoints)
            phase[ik, vector_index] =
                cis(-2π * dot(kpoint, vector)) * normalization
        end
    end
    return phase
end

function _quotient_fourier_coefficients(values::AbstractArray, phase::AbstractMatrix)
    n_kpts = size(values, ndims(values))
    size(phase, 1) == n_kpts ||
        throw(DimensionMismatch("the Fourier phase and operator k-point axes differ"))
    packed_values = reshape(values, :, n_kpts)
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
    n_bands, n_kpts = size(model.eigenvalues)
    for (name, operator) in pairs(operator_inputs)
        applicable(
            _validate_operator_input, name, operator, n_bands, n_kpts
        ) || throw(
            ArgumentError(
                "operator :$name must be a BlochOperator with an explicit " *
                    "transformation law or a supported construction recipe",
            ),
        )
        _validate_operator_input(name, operator, n_bands, n_kpts)
    end
    operator_inputs = map(operator -> _resolve_operator(operator, model, symmetry), operator_inputs)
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
    representative_vectors = _representative_vectors(selection)
    selected_coefficients = map(values(operator_inputs), transformed_operators) do operator, values
        quotient_coefficients = _quotient_fourier_coefficients(values, phase)
        selected = _apply_Rspace_selection(selection, quotient_coefficients)
        _finalize_wannier_coefficients(operator, selected, representative_vectors, model)
    end

    domain, operator_tuple = _pack_wannier_operators(
        real_lattice(model),
        representative_vectors,
        operator_descriptions,
        selected_coefficients,
    )
    tb = TightBindingModel(model.crystal, centers, domain, operator_tuple, nothing)
    # the replicas were selected around `symmetry.centers`, so symmetrizing
    # the packed tb is the operator symmetrization at construction
    return isnothing(symmetry) ? tb : symmetrize(tb, symmetry)
end

"""
    TightBindingModel(sm::SymmetricModel, U_ibz = project_covariant(sm.gauges, sm.constraint);
                      Rspace_scheme = MinimumDistance(), centers = :gauge, atol = 1e-6,
                      operators = (;), construction = IBZConstruction(),
                      Rspace_storage = FullRspace())

Tight-binding model of the symmetry-constrained IBZ gauge `U_ibz`, symmetric
under the constraint's own [`WannierSymmetry`](@ref); no separate symmetry
argument. `U_ibz` defaults to the covariant projection of `sm.gauges`, the
starting gauge of [`spread(sm)`](@ref spread) and of the localization.

`construction` selects how the R-space coefficients are computed.
[`IBZConstruction`](@ref) (default) rotates the band-space data only at
the IBZ kpoints and Fourier transforms only onto one representative per
symmetry orbit of the coefficients. [`FBZConstruction`](@ref) expands the
gauge with [`reconstruct_gauges`](@ref) on the full mesh of
[`Model(sm)`](@ref) and applies the one-shot operator symmetrization of
`TightBindingModel(::Model)`; it is the reference, and the route for
operators the IBZ construction does not support. For a covariant gauge
the two agree.

The gauge must be covariant under the constraint: a covariance residual
[`covariance_residual(U_ibz, sm.constraint)`](@ref covariance_residual) larger than
`atol` throws an `ArgumentError` instead of being symmetrized away, since it
signals a gauge that was not optimized under this constraint or
representation matrices that disagree with it. The operators are still
symmetrized: the finite-difference Berry connection is covariant only to the
accuracy of its stencil even for an exactly covariant gauge. To inspect
unsymmetrized coefficients, build `TightBindingModel(Model(sm), reconstruct_gauges(U_ibz, sm.constraint))`
without a symmetry and compare it with [`covariance_residual`](@ref
covariance_residual(::TightBindingModel, ::WannierSymmetry)).

`Rspace_storage` selects how the coefficients are stored: every R-space
coefficient ([`FullRspace`](@ref), default) or one block per symmetry orbit
([`IrreducibleRspace`](@ref)), which saves memory at the cost of one
expansion per kpoint batch during interpolation.

`operators` are built in the band gauge of the reconstructed states
``\\hat g_0 \\psi_{k_i}`` of [`Model(sm)`](@ref): a [`BlochOperator`](@ref) must
be given in that gauge on the full mesh, so full-mesh files of a separate DFT
run (`.spn`, `.uHu`) do not apply: the matrices of another nscf run carry that
run's phases and degenerate-subspace rotations. The spin matrices of the IBZ
run (`.ispn`) give it with [`reconstruct_bloch_operator`](@ref). The
construction checks that every star member equals the
tensor-rotated IBZ value and rejects an operator that fails. [`PositionHamiltonianPosition`](@ref),
which needs `.uHu` matrices, is therefore rejected; [`HamiltonianPosition`](@ref)
comes from the overlaps and eigenvalues, which both constructions provide.

`centers` selects the Wannier centers that define the R-space replica
selection and the operator symmetrization mapping. `:gauge` (default) takes the Fréchet
centers of the gauge (those of [`evaluate`](@ref) with [`Frechet`](@ref)), so the domain is
built around where the WFs actually are: they are mapped into each other by the
operations, and the members of a multiplet, which some operation mixes, share theirs, as
a Wannier symmetry needs (their individual centers are not symmetry objects). The symmetry
translations are recomputed from those centers and checked within `atol`, which fails
loudly for a gauge that is covariant only to a loose optimizer tolerance. `:target`
keeps the constraint's prescribed centers. The two agree exactly when every
target sits on a Wyckoff position without free parameters; otherwise a
covariant gauge may place a center anywhere along the free direction and
`:gauge` follows it.
"""
function TightBindingModel(
        sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3} = _initial_U_ibz(sm);
        Rspace_scheme::RSpaceScheme = MinimumDistance(),
        centers::Symbol = :gauge,
        atol::Real = 1.0e-6,
        operators::NamedTuple = (;),
        construction::SymmetricConstruction = IBZConstruction(),
        Rspace_storage::RSpaceStorage = FullRspace(),
    )
    sc = sm.constraint
    size(U_ibz, 3) == n_kpoints(sc) || throw(
        DimensionMismatch("gauge has $(size(U_ibz, 3)) kpoints; expected the $(n_kpoints(sc)) IBZ kpoints")
    )
    for (name, operator) in pairs(operators)
        operator isa PositionHamiltonianPosition && throw(
            ArgumentError(
                "operator :$name needs uHu matrices on the reconstructed full mesh of the " *
                    "SymmetricModel, which no IBZ file provides: a full-mesh .uHu belongs to " *
                    "the band gauge of another DFT run",
            ),
        )
    end
    residual = covariance_residual(U_ibz, sc)
    residual <= atol || throw(
        ArgumentError(
            "the gauge is not covariant under the symmetry constraint: covariance " *
                "residual $residual > atol = $atol. Optimize it under this constraint, " *
                "project it with `project_covariant`, or check the representation " *
                "matrices (`read_w90_ibz` cleans them by default)",
        ),
    )
    construction isa IBZConstruction &&
        return _ibz_factorized_tightbinding_model(sm, U_ibz, Rspace_scheme, centers, atol, operators, Rspace_storage)
    full = Model(sm)
    gauged = Model(full; gauges = reconstruct_gauges(U_ibz, sc))
    symmetry = sc.wannier_symmetry
    if centers === :gauge
        fractional = [inv(real_lattice(sm)) * r for r in evaluate(sm, Frechet(), U_ibz).r]
        symmetry = WannierSymmetry(symmetry.symops, symmetry.orbital_reps, fractional; symmetry.spinors, atol)
    elseif centers !== :target
        throw(ArgumentError("centers must be :gauge or :target, got :$centers"))
    end
    return _with_storage(TightBindingModel(gauged; Rspace_scheme, symmetry, operators), Rspace_storage)
end
