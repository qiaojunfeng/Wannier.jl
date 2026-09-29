export frozen_eigenvalue_residual

"""
    frozen_eigenvalue_residual(model::Model, U) -> Float64
    frozen_eigenvalue_residual(model::Model, tb::TightBindingModel) -> Float64

How well the frozen states of `model` survive in the Wannier subspace, in eV.
At every kpoint, each frozen eigenvalue is compared with the nearest
eigenvalue of the projected Hamiltonian `U(k)† diag(ε(k)) U(k)`, and the
largest distance over all frozen states and kpoints is returned; 0 means
every frozen state lies exactly in the span of the gauge `U`
(`n_bands × n_wannier × n_kpoints`).

With a [`TightBindingModel`](@ref) instead of a gauge, the projected
Hamiltonian is replaced by the model's interpolated band energies at the
kpoints of `model`. For a model built from the same gauge without symmetry
closure this reproduces the gauge value up to Fourier round-off; with
closure, it measures how much the real-space symmetrization moved the frozen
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
    residual = zero(eltype(model.eigenvalues))
    for ik in 1:n_kpoints(model)
        εk = view(energies, :, ik)
        for n in 1:n_bands(model)
            model.frozen_states[n, ik] || continue
            ε = model.eigenvalues[n, ik]
            residual = max(residual, minimum(abs(e - ε) for e in εk))
        end
    end
    return residual
end
