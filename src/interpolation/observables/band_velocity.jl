export BandVelocity

"""
    BandVelocity()

Request the Cartesian band-energy derivative
``\\hbar \\mathbf{v}_n = \\partial \\varepsilon_n / \\partial \\mathbf{k}``.
The result is stored in eV Å with layout
`3 × n_wannier × n_kpoints`. At an exact degeneracy, individual diagonal
velocities depend on the eigenvector basis within the degenerate subspace; a
full velocity matrix is required when that subspace information is needed.
"""
struct BandVelocity <: Observable end

result_name(::BandVelocity) = :band_velocity
requirements(::BandVelocity) = _ObservableRequirements(
    (:hamiltonian,), (:eigensystem, :hamiltonian_gradient)
)

function _allocate_observable_result(
        tb::TightBindingModel,
        ::BandVelocity,
        n_kpts::Integer,
    )
    T = typeof(real(zero(eltype(tb.operators.hamiltonian.coefficients))))
    return Array{T}(undef, 3, n_wannier(tb), n_kpts)
end

function _band_velocity!(
        destination::AbstractArray{<:Real, 3},
        hamiltonian_gradient::AbstractArray{<:Complex, 4},
        eigenvectors::AbstractArray{<:Complex, 3},
        product::AbstractMatrix,
    )
    n_wann, _, _, n_kpts = size(hamiltonian_gradient)
    size(destination) == (3, n_wann, n_kpts) ||
        throw(DimensionMismatch("band-velocity destination has the wrong shape"))
    size(eigenvectors) == (n_wann, n_wann, n_kpts) ||
        throw(DimensionMismatch("Hamiltonian-gradient and eigenvector batches differ"))
    size(product) == (n_wann, n_wann) ||
        throw(DimensionMismatch("band-velocity matrix buffer has the wrong shape"))

    for ik in 1:n_kpts
        vectors = view(eigenvectors, :, :, ik)
        for cartesian_component in 1:3
            derivative = view(
                hamiltonian_gradient, :, :, cartesian_component, ik
            )
            mul!(product, derivative, vectors)
            for ib in 1:n_wann
                destination[cartesian_component, ib, ik] = real(
                    dot(view(vectors, :, ib), view(product, :, ib))
                )
            end
        end
    end
    return destination
end

function _assemble_observable!(
        destination::AbstractArray{<:Real, 3},
        ::BandVelocity,
        intermediates,
        workspace,
    )
    return _band_velocity!(
        destination,
        intermediates.primitive_derivatives.hamiltonian,
        intermediates.eigenvectors,
        workspace.operator_product,
    )
end
