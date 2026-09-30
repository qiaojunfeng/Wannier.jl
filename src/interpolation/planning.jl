export interpolate

abstract type Observable end

function result_name end
function requirements end
function _allocate_observable_result end
function _assemble_observable! end
_allocate_observable_workspace(::TightBindingModel, ::Observable) = nothing

"""
What one observable recipe needs from a [`TightBindingModel`](@ref), as
returned by its `requirements` method.

# Fields
$(FIELDS)
"""
struct _ObservableRequirements{P <: Tuple, I <: Tuple}
    """names of the operators of `tb.operators` to interpolate"""
    primitive_operators::P

    """names of the intermediate quantities to compute, among
    `:eigensystem`, `:hamiltonian_gradient`, `:berry_connection_gradient`,
    and `:operator_rotation`"""
    intermediates::I
end

"""
The resolved request of one [`interpolate`](@ref) call: the union of the
requirements of all observables, and the kpoint batch size.

# Fields
$(FIELDS)
"""
struct _InterpolationPlan{M, O <: Tuple, P <: Tuple, D <: Tuple}
    """the [`TightBindingModel`](@ref) to interpolate"""
    model::M

    """the observable recipes, each requested once"""
    observables::O

    """names of the operators to interpolate, in the order of
    `model.operators`"""
    primitive_operators::P

    """names of the operators whose k-gradient is needed, in the order of
    `model.operators`"""
    derivative_operators::D

    """names of the required intermediate quantities"""
    intermediates::Set{Symbol}

    """maximum number of kpoints interpolated at once"""
    batch_size::Int
end

"""
Buffers of one kpoint batch of an [`_InterpolationPlan`](@ref), reused across
batches. The last axis of every per-kpoint buffer has length `batch_size`;
buffers that the plan does not need are `nothing`.

# Fields
$(FIELDS)
"""
struct _InterpolationWorkspace{P, DP, H, PV, PD, EV, U, B, OP, OW, E}
    """Fourier phase factors, `n_Rvectors × batch_size`"""
    phase::P

    """Fourier phase factors of the gradient, `n_Rvectors × batch_size`;
    `nothing` when no derivative is needed"""
    derivative_phase::DP

    """Wannier-gauge Hamiltonian, `n_wannier × n_wannier × batch_size`"""
    hamiltonian::H

    """named tuple of the interpolated operators other than the Hamiltonian;
    each has the shape of the operator coefficients with the R-vector axis
    replaced by the kpoint batch"""
    primitive_values::PV

    """named tuple of the k-gradients of the operators in
    `derivative_operators`; like `primitive_values`, with an extra Cartesian
    direction axis of length 3 before the kpoint batch"""
    primitive_derivatives::PD

    """eigenvalues of the Hamiltonian, `n_wannier × batch_size`"""
    eigenvalues::EV

    """eigenvectors of the Hamiltonian, `n_wannier × n_wannier × batch_size`"""
    eigenvectors::U

    """scratch of the gradient evaluation, (largest operator component count)
    × `batch_size`; `nothing` when no derivative is needed"""
    derivative_values::B

    """`n_wannier × n_wannier` scratch of the operator rotations; `nothing`
    when neither a derivative nor `:operator_rotation` is needed"""
    operator_product::OP

    """named tuple of the observable workspaces, keyed by the result name of
    each observable"""
    observable_workspaces::OW

    """LAPACK workspace of the batched Hamiltonian diagonalization"""
    diagonalization::E
end

function _normalize_observables(observables::Tuple)
    isempty(observables) && throw(ArgumentError("at least one observable is required"))
    all(observable -> observable isa Observable, observables) ||
        throw(ArgumentError("every interpolation request must be an observable recipe"))
    names = map(result_name, observables)
    length(unique(names)) == length(names) ||
        throw(ArgumentError("an observable can be requested only once"))
    return observables
end

function _derivative_operator(intermediate::Symbol)
    intermediate === :hamiltonian_gradient && return :hamiltonian
    intermediate === :berry_connection_gradient && return :berry_connection
    return nothing
end

function _plan_interpolation(
        tb::TightBindingModel,
        observables::Tuple,
        number_kpoints::Integer,
    )
    recipes = _normalize_observables(observables)

    required_operators = Set{Symbol}()
    required_intermediates = Set{Symbol}()
    for observable in recipes
        observable_requirements = requirements(observable)
        for operator_name in observable_requirements.primitive_operators
            haskey(tb.operators, operator_name) || throw(
                ArgumentError(
                    "$(nameof(typeof(observable))) requires the missing primitive " *
                        "operator :$operator_name",
                ),
            )
            push!(required_operators, operator_name)
        end
        union!(required_intermediates, observable_requirements.intermediates)
    end
    supported = Set(
        (
            :eigensystem,
            :hamiltonian_gradient,
            :berry_connection_gradient,
            :operator_rotation,
        )
    )
    unsupported = setdiff(required_intermediates, supported)
    isempty(unsupported) ||
        error("unsupported interpolation requirements: $(sort!(collect(unsupported)))")
    primitive_operators = Tuple(
        name for name in keys(tb.operators) if name in required_operators
    )
    requested_derivatives = Set{Symbol}()
    for intermediate in required_intermediates
        operator_name = _derivative_operator(intermediate)
        isnothing(operator_name) || push!(requested_derivatives, operator_name)
    end
    derivative_operators = Tuple(
        name for name in keys(tb.operators) if name in requested_derivatives
    )
    batch_size = _interpolation_batch_size(
        tb,
        number_kpoints;
        operator_names = primitive_operators,
        derivative_operator_names = derivative_operators,
    )
    return _InterpolationPlan(
        tb,
        recipes,
        primitive_operators,
        derivative_operators,
        required_intermediates,
        batch_size,
    )
end

function _allocate_interpolation_workspace(plan::_InterpolationPlan)
    model = plan.model
    number_wannier = n_wannier(model)
    number_vectors = n_Rvectors(model)
    batch_size = plan.batch_size
    T = eltype(model.operators.hamiltonian.coefficients)
    RT = typeof(real(zero(T)))

    phase = Matrix{T}(undef, number_vectors, batch_size)
    hamiltonian = Array{T}(undef, number_wannier, number_wannier, batch_size)
    additional_operator_names = Tuple(
        name for name in plan.primitive_operators if name != :hamiltonian
    )
    primitive_arrays = map(additional_operator_names) do operator_name
        operator = getproperty(model.operators, operator_name)
        Array{eltype(operator.coefficients)}(
            undef, size(operator.coefficients)[1:(end - 1)]..., batch_size
        )
    end
    primitive_values = NamedTuple{additional_operator_names}(primitive_arrays)
    derivative_arrays = map(plan.derivative_operators) do operator_name
        operator = getproperty(model.operators, operator_name)
        Array{eltype(operator.coefficients)}(
            undef, size(operator.coefficients)[1:(end - 1)]..., 3, batch_size
        )
    end
    primitive_derivatives = NamedTuple{plan.derivative_operators}(derivative_arrays)
    if isempty(plan.derivative_operators)
        derivative_phase = nothing
        derivative_values = nothing
    else
        derivative_phase = similar(phase)
        maximum_values = maximum(plan.derivative_operators) do operator_name
            operator = getproperty(model.operators, operator_name)
            prod(size(operator.coefficients)[1:(end - 1)])
        end
        derivative_values = Matrix{T}(
            undef, maximum_values, batch_size
        )
    end
    eigenvalues = Matrix{RT}(undef, number_wannier, batch_size)
    eigenvectors = similar(hamiltonian)
    diagonalization = _HermitianDiagonalizationWorkspace(T, number_wannier)
    operator_product = if !isempty(plan.derivative_operators) ||
            :operator_rotation in plan.intermediates
        Matrix{T}(undef, number_wannier, number_wannier)
    else
        nothing
    end
    observable_workspaces = NamedTuple{map(result_name, plan.observables)}(
        map(observable -> _allocate_observable_workspace(model, observable), plan.observables)
    )
    return _InterpolationWorkspace(
        phase,
        derivative_phase,
        hamiltonian,
        primitive_values,
        primitive_derivatives,
        eigenvalues,
        eigenvectors,
        derivative_values,
        operator_product,
        observable_workspaces,
        diagonalization,
    )
end

function _allocate_interpolation_result(
        tb::TightBindingModel,
        observables::Tuple,
        number_kpoints::Integer,
    )
    arrays = map(observables) do observable
        _allocate_observable_result(tb, observable, number_kpoints)
    end
    return NamedTuple{map(result_name, observables)}(arrays)
end

function _last_axis_view(array::AbstractArray, indices)
    selectors = (ntuple(_ -> Colon(), ndims(array) - 1)..., indices)
    return view(array, selectors...)
end

function _result_batch_view(result::NamedTuple, indices)
    arrays = map(array -> _last_axis_view(array, indices), values(result))
    return NamedTuple{keys(result)}(arrays)
end

function _interpolation_intermediates!(
        plan::_InterpolationPlan,
        kpoint_batch::AbstractVector,
        workspace::_InterpolationWorkspace,
    )
    number_kpoints = length(kpoint_batch)
    number_kpoints <= plan.batch_size ||
        throw(DimensionMismatch("k-point batch exceeds the planned batch size"))

    phase = view(workspace.phase, :, 1:number_kpoints)
    _fourier_phase_block!(phase, plan.model.real_space, kpoint_batch)
    hamiltonian = view(workspace.hamiltonian, :, :, 1:number_kpoints)
    _evaluate_real_space_operator!(
        hamiltonian, plan.model.operators.hamiltonian, phase
    )
    primitive_values = map(workspace.primitive_values) do buffer
        _last_axis_view(buffer, 1:number_kpoints)
    end
    for operator_name in keys(primitive_values)
        _evaluate_real_space_operator!(
            getproperty(primitive_values, operator_name),
            getproperty(plan.model.operators, operator_name),
            phase,
        )
    end

    primitive_derivatives = map(workspace.primitive_derivatives) do buffer
        _last_axis_view(buffer, 1:number_kpoints)
    end
    if !isempty(plan.derivative_operators)
        derivative_phase = view(workspace.derivative_phase, :, 1:number_kpoints)
        derivative_values = view(workspace.derivative_values, :, 1:number_kpoints)
        for operator_name in keys(primitive_derivatives)
            _evaluate_real_space_operator_gradient!(
                getproperty(primitive_derivatives, operator_name),
                getproperty(plan.model.operators, operator_name),
                plan.model.real_space,
                phase,
                derivative_phase,
                derivative_values,
            )
        end
    end

    eigenvalues = view(workspace.eigenvalues, :, 1:number_kpoints)
    eigenvectors = view(workspace.eigenvectors, :, :, 1:number_kpoints)
    _diagonalize_hermitian_batch!(
        eigenvalues, eigenvectors, hamiltonian, workspace.diagonalization
    )
    return (;
        hamiltonian,
        primitive_values,
        primitive_derivatives,
        eigenvalues,
        eigenvectors,
    )
end

function interpolate!(
        result_view::NamedTuple,
        plan::_InterpolationPlan,
        kpoint_batch::AbstractVector,
        workspace::_InterpolationWorkspace,
    )
    length(kpoint_batch) > 0 || throw(ArgumentError("k-point batches cannot be empty"))
    intermediates = _interpolation_intermediates!(plan, kpoint_batch, workspace)
    for observable in plan.observables
        destination = getproperty(result_view, result_name(observable))
        _assemble_observable!(destination, observable, intermediates, workspace)
    end
    return result_view
end

"""
    interpolate(tb, observable, kpoints)
    interpolate(tb, observables, kpoints)

Interpolate one observable recipe or a tuple of recipes at fractional-coordinate
`kpoints`. The result is always a named tuple, with the k-point index on the
final axis of every result array. A combined request shares Fourier phases,
Hamiltonian derivatives, and eigendecompositions.
"""
function interpolate(
        tb::TightBindingModel,
        observable::Observable,
        kpoints::AbstractVector,
    )
    return interpolate(tb, (observable,), kpoints)
end

function interpolate(
        tb::TightBindingModel,
        observables::Tuple,
        kpoints::AbstractVector,
    )
    number_kpoints = length(kpoints)
    number_kpoints > 0 || throw(ArgumentError("kpoints cannot be empty"))
    plan = _plan_interpolation(tb, observables, number_kpoints)
    result = _allocate_interpolation_result(tb, plan.observables, number_kpoints)
    workspace = _allocate_interpolation_workspace(plan)

    for first_index in 1:plan.batch_size:number_kpoints
        indices = first_index:min(first_index + plan.batch_size - 1, number_kpoints)
        interpolate!(
            _result_batch_view(result, indices),
            plan,
            view(kpoints, indices),
            workspace,
        )
    end
    return result
end
