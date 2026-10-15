export frozen_eigenvalue_residual

"""
    frozen_eigenvalue_residual(model::Model, U) -> Float64
    frozen_eigenvalue_residual(model::Model, tb::TightBindingModel) -> Float64

How well the frozen states of `model` survive in the Wannier subspace, in eV.
At every kpoint, the frozen eigenvalues are paired one to one with the
eigenvalues of the projected Hamiltonian `U(k)† diag(ε(k)) U(k)`, and the
largest difference over all frozen states and kpoints is returned; 0 means
every frozen state lies exactly in the span of the gauge `U`
(`n_bands × n_wannier × n_kpoints`). The pairing is by index where the
frozen states of a kpoint start at its lowest band, and by the closest
contiguous block elsewhere, as in [`band_energy_residual`](@ref); a frozen
state the subspace misses is charged even when another frozen state sits
close to the eigenvalue that replaces it.

With a [`TightBindingModel`](@ref) instead of a gauge, the projected
Hamiltonian is replaced by the model's interpolated band energies at the
kpoints of `model`. For a model built from the same gauge without operator
symmetrization this reproduces the gauge value up to Fourier round-off; with
it, it measures how much the R-space symmetrization moved the frozen
eigenvalues.
"""
function frozen_eigenvalue_residual(model::Model, U::AbstractArray{<:Complex, 3})
    size(U) == (n_bands(model), n_wannier(model), n_kpoints(model)) ||
        throw(DimensionMismatch("gauge must be n_bands × n_wannier × n_kpoints of the model"))
    projected = similar(model.eigenvalues, n_wannier(model), n_kpoints(model))
    for ik in 1:n_kpoints(model)
        Uk = view(U, :, :, ik)
        H = Hermitian(Uk' * Diagonal(view(model.eigenvalues, :, ik)) * Uk)
        projected[:, ik] .= eigvals(H)
    end
    return _frozen_eigenvalue_residual(model, projected)
end

function frozen_eigenvalue_residual(model::Model, tb::TightBindingModel)
    n_wannier(tb) == n_wannier(model) ||
        throw(DimensionMismatch("tight-binding model and model have different numbers of Wannier functions"))
    energies = interpolate(tb, BandEnergy(), kpoints(model)).band_energy
    return _frozen_eigenvalue_residual(model, energies)
end

# `energies` is `n_wannier × n_kpoints`, sorted or not
function _frozen_eigenvalue_residual(model::Model, energies::AbstractMatrix{<:Real})
    any(model.frozen_states) || return zero(eltype(model.eigenvalues))
    residual = _band_energy_residual(
        sort(energies; dims = 1), model.eigenvalues, model.frozen_states, (_, _, frozen) -> frozen, :auto,
    )
    return residual.max
end
