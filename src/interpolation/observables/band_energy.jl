export BandEnergy

"""
    BandEnergy()

Request interpolated band energies in eV. The `band_energy` result field has
layout `n_wannier × n_kpoints`.
"""
struct BandEnergy <: Observable end

result_name(::BandEnergy) = :band_energy
_observable_law(::BandEnergy) = Scalar(Even())
requirements(::BandEnergy) = _ObservableRequirements(
    (:hamiltonian,), (:eigensystem,)
)

function _allocate_observable_result(
        tb::TightBindingModel,
        ::BandEnergy,
        n_kpts::Integer,
    )
    T = typeof(real(zero(eltype(tb.operators.hamiltonian.coefficients))))
    return Matrix{T}(undef, n_wannier(tb), n_kpts)
end

function _assemble_observable!(
        destination::AbstractMatrix,
        ::BandEnergy,
        intermediates,
        workspace,
    )
    copyto!(destination, intermediates.eigenvalues)
    return destination
end
