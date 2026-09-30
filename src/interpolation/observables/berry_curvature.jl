export BerryCurvature, WYSV06, WYSV06BandResolved, LVTS12

abstract type BerryCurvatureAlgorithm end

"""Wang--Yates--Souza--Vanderbilt occupied-manifold formulation."""
struct WYSV06 <: BerryCurvatureAlgorithm end

"""Band-resolved Wang--Yates--Souza--Vanderbilt formulation."""
struct WYSV06BandResolved <: BerryCurvatureAlgorithm end

"""Lopez--Vanderbilt--Thonhauser--Souza occupied-manifold formulation."""
struct LVTS12 <: BerryCurvatureAlgorithm end

"""Convert a three-component axial vector to an antisymmetric Cartesian tensor."""
function axialvector_to_antisymmetrictensor(vector::AbstractVector)
    length(vector) == 3 || throw(DimensionMismatch("an axial vector must have length three"))
    x, y, z = vector
    return MMat3(
        [
            0 z -y
            -z 0 x
            y -x 0
        ],
    )
end

"""Convert a `3 × 3` antisymmetric Cartesian tensor to its axial vector."""
function antisymmetrictensor_to_axialvector(tensor::AbstractMatrix)
    size(tensor) == (3, 3) ||
        throw(DimensionMismatch("an antisymmetric Cartesian tensor must be 3 × 3"))
    return MVec3(tensor[2, 3], -tensor[1, 3], tensor[1, 2])
end

"""
    BerryCurvature(fermi_energy; formulation = LVTS12(), degen_tol = 1e-4)
    BerryCurvature(; formulation = WYSV06BandResolved(), degen_tol = 1e-4)

Request the antisymmetric Cartesian Berry-curvature tensor in Å². The
occupied-manifold formulations return `result.berry_curvature` with layout
`3 × 3 × n_kpoints`; `WYSV06BandResolved()` returns
`3 × 3 × n_wannier × n_kpoints`.

The interpolation model must contain a `:berry_connection` primitive, normally
constructed with [`BerryConnection`](@ref). `degen_tol` is reserved for the
degenerate-perturbation formulation; the current recipe follows Wannier90's
default non-perturbative branch.

# Fields
$(FIELDS)
"""
struct BerryCurvature{F <: BerryCurvatureAlgorithm, E} <: Observable
    """the formulation: `WYSV06()`, `WYSV06BandResolved()`, or `LVTS12()`"""
    formulation::F

    """Fermi energy; bands with eigenvalue `<= fermi_energy` are occupied.
    `nothing` for the band-resolved formulation"""
    fermi_energy::E

    """degeneracy tolerance, reserved for the degenerate-perturbation
    formulation (unused by the current non-perturbative recipe)"""
    degen_tol::Float64
end

function BerryCurvature(
        fermi_energy::Real;
        formulation::BerryCurvatureAlgorithm = LVTS12(),
        degen_tol::Real = default_w90_berry_degen_tol(),
    )
    formulation isa WYSV06BandResolved && throw(
        ArgumentError("the band-resolved formulation does not use a Fermi energy"),
    )
    return BerryCurvature(formulation, float(fermi_energy), float(degen_tol))
end

function BerryCurvature(
        ;
        formulation::BerryCurvatureAlgorithm = WYSV06BandResolved(),
        degen_tol::Real = default_w90_berry_degen_tol(),
    )
    formulation isa WYSV06BandResolved || throw(
        ArgumentError("an occupied-manifold formulation requires a Fermi energy"),
    )
    return BerryCurvature(formulation, nothing, float(degen_tol))
end

result_name(::BerryCurvature) = :berry_curvature
requirements(::BerryCurvature) = _ObservableRequirements(
    (:hamiltonian, :berry_connection),
    (
        :eigensystem,
        :hamiltonian_gradient,
        :berry_connection_gradient,
        :operator_rotation,
    ),
)

function _allocate_observable_result(
        tb::TightBindingModel,
        observable::BerryCurvature,
        number_kpoints::Integer,
    )
    T = typeof(real(zero(eltype(tb.operators.hamiltonian.coefficients))))
    observable.formulation isa WYSV06BandResolved &&
        return Array{T}(undef, 3, 3, n_wannier(tb), number_kpoints)
    return Array{T}(undef, 3, 3, number_kpoints)
end

"""
Per-kpoint scratch of [`BerryCurvature`](@ref), filled for one kpoint at a
time by `_prepare_berry_workspace!` (and `_prepare_lvts_workspace!` for
`LVTS12`). The Hamiltonian gauge is reached from the Wannier gauge by the
eigenvectors `V` of the Hamiltonian, `O ↦ V' * O * V`. The index α (β) is the
first (second) Cartesian component.

# Fields
$(FIELDS)
"""
struct _BerryCurvatureWorkspace{T <: Complex}
    """Wannier-gauge Hamiltonian gradient rotated into the Hamiltonian gauge,
    `V' * ∂_α H * V`; `n_wannier × n_wannier × 3`"""
    hamiltonian_gradient::Array{T, 3}

    """Wannier-gauge Berry connection rotated into the Hamiltonian gauge,
    `V' * A_α * V`; `n_wannier × n_wannier × 3`"""
    connection::Array{T, 3}

    """Wannier-gauge curvature `∂_α A_β - ∂_β A_α` from the gradient of the
    Berry connection, `n_wannier × n_wannier × 3 × 3`"""
    curvature_wannier::Array{T, 4}

    """`curvature_wannier` in the Hamiltonian gauge,
    `n_wannier × n_wannier × 3 × 3`"""
    curvature::Array{T, 4}

    """`D_α`: `hamiltonian_gradient[m, n, α] / (ε_n - ε_m)` off the diagonal,
    zero on it; `n_wannier × n_wannier × 3`"""
    gauge_derivative::Array{T, 3}

    """occupation of each band, `ε_n <= fermi_energy`; length `n_wannier`"""
    occupation::BitVector

    """occupation projector rotated back to the Wannier gauge,
    `V * Diagonal(occupation) * V'`; `n_wannier × n_wannier`"""
    occupation_wannier::Matrix{T}

    """`im * D_α` rotated back to the Wannier gauge,
    `n_wannier × n_wannier × 3`"""
    gauge_connection::Array{T, 3}

    """as `gauge_connection`, keeping only the elements with an occupied row
    and an unoccupied column"""
    gauge_connection_minus::Array{T, 3}

    """as `gauge_connection`, keeping only the elements with an unoccupied row
    and an occupied column"""
    gauge_connection_plus::Array{T, 3}

    """`n_wannier × n_wannier` scratch holding the matrix being rotated"""
    source::Matrix{T}

    """`n_wannier × n_wannier` scratch for the intermediate product of a
    rotation"""
    product::Matrix{T}
end

function _allocate_berry_curvature_workspace(tb::TightBindingModel)
    number_wannier = n_wannier(tb)
    T = promote_type(
        eltype(tb.operators.hamiltonian.coefficients),
        eltype(tb.operators.berry_connection.coefficients),
    )
    return _BerryCurvatureWorkspace(
        Array{T}(undef, number_wannier, number_wannier, 3),
        Array{T}(undef, number_wannier, number_wannier, 3),
        Array{T}(undef, number_wannier, number_wannier, 3, 3),
        Array{T}(undef, number_wannier, number_wannier, 3, 3),
        Array{T}(undef, number_wannier, number_wannier, 3),
        falses(number_wannier),
        Matrix{T}(undef, number_wannier, number_wannier),
        Array{T}(undef, number_wannier, number_wannier, 3),
        Array{T}(undef, number_wannier, number_wannier, 3),
        Array{T}(undef, number_wannier, number_wannier, 3),
        Matrix{T}(undef, number_wannier, number_wannier),
        Matrix{T}(undef, number_wannier, number_wannier),
    )
end

_allocate_observable_workspace(tb::TightBindingModel, ::BerryCurvature) =
    _allocate_berry_curvature_workspace(tb)

function _rotate_from_band_basis!(
        destination::AbstractMatrix,
        source::AbstractMatrix,
        eigenvectors::AbstractMatrix,
        product::AbstractMatrix,
    )
    mul!(product, source, eigenvectors')
    mul!(destination, eigenvectors, product)
    return destination
end

function _rotate_operator_component!(
        destination::AbstractMatrix,
        source::AbstractMatrix,
        eigenvectors::AbstractMatrix,
        product::AbstractMatrix,
    )
    mul!(product, source, eigenvectors)
    mul!(destination, eigenvectors', product)
    return destination
end

function _prepare_berry_workspace!(
        workspace::_BerryCurvatureWorkspace,
        intermediates,
        kpoint_index::Integer,
    )
    eigenvectors = view(intermediates.eigenvectors, :, :, kpoint_index)
    hamiltonian_gradient = intermediates.primitive_derivatives.hamiltonian
    connection = intermediates.primitive_values.berry_connection
    connection_gradient = intermediates.primitive_derivatives.berry_connection

    for component_index in 1:3
        _rotate_operator_component!(
            view(workspace.hamiltonian_gradient, :, :, component_index),
            view(hamiltonian_gradient, :, :, component_index, kpoint_index),
            eigenvectors,
            workspace.product,
        )
        _rotate_operator_component!(
            view(workspace.connection, :, :, component_index),
            view(connection, :, :, component_index, kpoint_index),
            eigenvectors,
            workspace.product,
        )
    end

    for second_component in 1:3, first_component in 1:3
        curvature_wannier = view(
            workspace.curvature_wannier, :, :, first_component, second_component
        )
        for column in axes(workspace.source, 2), row in axes(workspace.source, 1)
            curvature_wannier[row, column] =
                connection_gradient[
                row, column, second_component, first_component, kpoint_index,
            ] -
                connection_gradient[
                row, column, first_component, second_component, kpoint_index,
            ]
        end
        _rotate_operator_component!(
            view(workspace.curvature, :, :, first_component, second_component),
            curvature_wannier,
            eigenvectors,
            workspace.product,
        )
    end

    eigenvalues = view(intermediates.eigenvalues, :, kpoint_index)
    for component_index in 1:3
        for column in eachindex(eigenvalues), row in eachindex(eigenvalues)
            workspace.gauge_derivative[row, column, component_index] = if row == column
                zero(eltype(workspace.gauge_derivative))
            else
                workspace.hamiltonian_gradient[row, column, component_index] /
                    (eigenvalues[column] - eigenvalues[row])
            end
        end
    end
    return workspace
end


function _prepare_lvts_workspace!(
        workspace::_BerryCurvatureWorkspace,
        observable::BerryCurvature,
        intermediates,
        kpoint_index::Integer,
    )
    fermi_energy = observable.fermi_energy
    eigenvalues = view(intermediates.eigenvalues, :, kpoint_index)
    eigenvectors = view(intermediates.eigenvectors, :, :, kpoint_index)
    for band_index in eachindex(eigenvalues)
        workspace.occupation[band_index] = eigenvalues[band_index] <= fermi_energy
    end

    fill!(workspace.source, 0)
    for band_index in eachindex(eigenvalues)
        workspace.source[band_index, band_index] = workspace.occupation[band_index]
    end
    _rotate_from_band_basis!(
        workspace.occupation_wannier,
        workspace.source,
        eigenvectors,
        workspace.product,
    )

    for component_index in 1:3
        for column in eachindex(eigenvalues), row in eachindex(eigenvalues)
            value = im * workspace.gauge_derivative[row, column, component_index]
            workspace.source[row, column] = value
        end
        _rotate_from_band_basis!(
            view(workspace.gauge_connection, :, :, component_index),
            workspace.source,
            eigenvectors,
            workspace.product,
        )

        for column in eachindex(eigenvalues), row in eachindex(eigenvalues)
            value = im * workspace.gauge_derivative[row, column, component_index]
            workspace.source[row, column] =
                workspace.occupation[row] && !workspace.occupation[column] ? value : 0
        end
        _rotate_from_band_basis!(
            view(workspace.gauge_connection_minus, :, :, component_index),
            workspace.source,
            eigenvectors,
            workspace.product,
        )

        for column in eachindex(eigenvalues), row in eachindex(eigenvalues)
            value = im * workspace.gauge_derivative[row, column, component_index]
            workspace.source[row, column] =
                !workspace.occupation[row] && workspace.occupation[column] ? value : 0
        end
        _rotate_from_band_basis!(
            view(workspace.gauge_connection_plus, :, :, component_index),
            workspace.source,
            eigenvectors,
            workspace.product,
        )
    end
    return workspace
end

function _band_resolved_berry_curvature!(
        destination::AbstractArray{<:Real, 4},
        intermediates,
        workspace::_BerryCurvatureWorkspace,
    )
    number_wannier, number_kpoints = size(intermediates.eigenvalues)
    size(destination) == (3, 3, number_wannier, number_kpoints) ||
        throw(DimensionMismatch("band-resolved Berry-curvature destination has the wrong shape"))

    for kpoint_index in 1:number_kpoints
        _prepare_berry_workspace!(workspace, intermediates, kpoint_index)
        A = workspace.connection
        D = workspace.gauge_derivative
        omega = workspace.curvature
        for band_index in 1:number_wannier
            for second_component in 1:3, first_component in 1:3
                DA = zero(eltype(A))
                DA_transpose = zero(eltype(A))
                DD = zero(eltype(A))
                DD_transpose = zero(eltype(A))
                for inner_index in 1:number_wannier
                    DA +=
                        D[band_index, inner_index, first_component] *
                        A[inner_index, band_index, second_component] -
                        A[band_index, inner_index, second_component] *
                        D[inner_index, band_index, first_component]
                    DA_transpose +=
                        D[band_index, inner_index, second_component] *
                        A[inner_index, band_index, first_component] -
                        A[band_index, inner_index, first_component] *
                        D[inner_index, band_index, second_component]
                    DD +=
                        D[band_index, inner_index, first_component] *
                        D[inner_index, band_index, second_component]
                    DD_transpose +=
                        D[band_index, inner_index, second_component] *
                        D[inner_index, band_index, first_component]
                end
                destination[
                    first_component, second_component, band_index, kpoint_index,
                ] = real(
                    omega[
                        band_index, band_index, first_component, second_component,
                    ] -
                        (DA - DA_transpose) - im * (DD - DD_transpose),
                )
            end
        end
    end
    return destination
end

function _occupied_berry_curvature!(
        destination::AbstractArray{<:Real, 3},
        observable::BerryCurvature{<:WYSV06},
        intermediates,
        workspace::_BerryCurvatureWorkspace,
    )
    number_wannier, number_kpoints = size(intermediates.eigenvalues)
    size(destination) == (3, 3, number_kpoints) ||
        throw(DimensionMismatch("Berry-curvature destination has the wrong shape"))

    for kpoint_index in 1:number_kpoints
        _prepare_berry_workspace!(workspace, intermediates, kpoint_index)
        eigenvalues = view(intermediates.eigenvalues, :, kpoint_index)
        A = workspace.connection
        D = workspace.gauge_derivative
        omega = workspace.curvature
        for second_component in 1:3, first_component in 1:3
            value = zero(eltype(A))
            for band_index in 1:number_wannier
                occupation = eigenvalues[band_index] <= observable.fermi_energy
                if occupation
                    value += omega[
                        band_index, band_index, first_component, second_component,
                    ]
                end
                DA = zero(eltype(A))
                DA_transpose = zero(eltype(A))
                DD = zero(eltype(A))
                for inner_index in 1:number_wannier
                    inner_occupation =
                        eigenvalues[inner_index] <= observable.fermi_energy
                    occupation_difference = inner_occupation - occupation
                    DA +=
                        occupation_difference *
                        D[band_index, inner_index, first_component] *
                        A[inner_index, band_index, second_component]
                    DA_transpose +=
                        occupation_difference *
                        D[band_index, inner_index, second_component] *
                        A[inner_index, band_index, first_component]
                    DD +=
                        im * occupation_difference *
                        D[band_index, inner_index, first_component] *
                        D[inner_index, band_index, second_component]
                end
                value += DA - DA_transpose + DD
            end
            destination[first_component, second_component, kpoint_index] = real(value)
        end
    end
    return destination
end

function _occupied_berry_curvature!(
        destination::AbstractArray{<:Real, 3},
        observable::BerryCurvature{<:LVTS12},
        intermediates,
        workspace::_BerryCurvatureWorkspace,
    )
    number_wannier, number_kpoints = size(intermediates.eigenvalues)
    size(destination) == (3, 3, number_kpoints) ||
        throw(DimensionMismatch("Berry-curvature destination has the wrong shape"))

    for kpoint_index in 1:number_kpoints
        _prepare_berry_workspace!(workspace, intermediates, kpoint_index)
        _prepare_lvts_workspace!(workspace, observable, intermediates, kpoint_index)
        connection_wannier = view(
            intermediates.primitive_values.berry_connection, :, :, :, kpoint_index
        )
        for second_component in 1:3, first_component in 1:3
            value = zero(eltype(workspace.source))
            correction = zero(eltype(workspace.source))
            for column in 1:number_wannier, row in 1:number_wannier
                value +=
                    workspace.occupation_wannier[row, column] *
                    workspace.curvature_wannier[
                    column, row, first_component, second_component,
                ]
                correction +=
                    connection_wannier[row, column, first_component] *
                    workspace.gauge_connection_plus[
                    column, row, second_component,
                ] +
                    workspace.gauge_connection_minus[
                    row, column, first_component,
                ] *
                    (
                    connection_wannier[column, row, second_component] +
                        workspace.gauge_connection[
                        column, row, second_component,
                    ]
                )
            end
            destination[first_component, second_component, kpoint_index] =
                real(value) - 2imag(correction)
        end
    end
    return destination
end

function _assemble_observable!(
        destination,
        observable::BerryCurvature,
        intermediates,
        workspace,
    )
    berry_workspace = workspace.observable_workspaces.berry_curvature
    observable.formulation isa WYSV06BandResolved &&
        return _band_resolved_berry_curvature!(
        destination, intermediates, berry_workspace
    )
    observable.formulation isa WYSV06 &&
        return _occupied_berry_curvature!(
        destination, observable, intermediates, berry_workspace
    )
    observable.formulation isa LVTS12 &&
        return _occupied_berry_curvature!(
        destination, observable, intermediates, berry_workspace
    )
    error("unsupported Berry-curvature formulation $(typeof(observable.formulation))")
end
