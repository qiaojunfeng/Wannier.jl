export density_of_states

# Smeared delta functions, the negative derivatives of the `occupation`
# functions of fermi_energy.jl with respect to their argument.
_delta(x, ::FermiDiracSmearing) = 1 / (2 + 2cosh(x))

function _delta(x::T, ::ColdSmearing) where {T}
    # Marzari--Vanderbilt cold smearing, δ(x) = e^{-(x + 1/√2)²} (2 + √2 x) / √π
    y = x + 1 / sqrt(T(2))
    return exp(-y^2) * (2 + sqrt(T(2)) * x) / sqrt(T(π))
end

_delta(x, ::NoneSmearing) =
    throw(ArgumentError("a density of states needs a smearing function"))

"""
    density_of_states(tb, energies, kBT, smearing, kgrid; prefactor = 2)
    density_of_states(tb, energies, kBT, smearing, ibz::IrreducibleKpoints; prefactor = 2)

Density of states in states per eV per cell on the energy grid `energies`
(eV), from the band energies interpolated on the uniform mesh `kgrid` and
smeared by `smearing` with width `kBT` (eV). `prefactor` counts the spin
degeneracy: 2 for a spinless model, 1 for a spinor one.

A symmetrized [`TightBindingModel`](@ref) is evaluated on the
[`IrreducibleKpoints`](@ref) of the mesh with their weights; an
unsymmetrized one on the full mesh. Passing an `IrreducibleKpoints` uses
it as given.
"""
function density_of_states(
        tb::TightBindingModel,
        energies::AbstractVector{<:Real},
        kBT::Real,
        smearing::SmearingFunction,
        kgrid::AbstractVector{<:Integer};
        kwargs...,
    )
    if isnothing(tb.symmetry)
        eigenvalues = interpolate(tb, BandEnergy(), uniform_kpoints(kgrid)).band_energy
        weights = fill(1 / size(eigenvalues, 2), size(eigenvalues, 2))
        return _density_of_states(energies, eigenvalues, weights, kBT, smearing; kwargs...)
    end
    return density_of_states(tb, energies, kBT, smearing, IrreducibleKpoints(tb, kgrid); kwargs...)
end

function density_of_states(
        tb::TightBindingModel,
        energies::AbstractVector{<:Real},
        kBT::Real,
        smearing::SmearingFunction,
        ibz::IrreducibleKpoints;
        kwargs...,
    )
    eigenvalues = interpolate(tb, BandEnergy(), ibz.kpoints).band_energy
    return _density_of_states(energies, eigenvalues, ibz.weights, kBT, smearing; kwargs...)
end

function _density_of_states(
        energies::AbstractVector{<:Real},
        eigenvalues::AbstractMatrix{<:Real},
        weights::AbstractVector{<:Real},
        kBT::Real,
        smearing::SmearingFunction;
        prefactor::Real = default_occupation_prefactor(),
    )
    kBT > 0 || throw(ArgumentError("the smearing width must be positive"))
    size(eigenvalues, 2) == length(weights) ||
        throw(DimensionMismatch("eigenvalue and weight kpoint counts differ"))
    T = promote_type(eltype(energies), eltype(eigenvalues), typeof(float(kBT)))
    dos = zeros(T, length(energies))
    inv_kBT = 1 / kBT
    for ik in axes(eigenvalues, 2), ε in view(eigenvalues, :, ik)
        weight = prefactor * weights[ik] * inv_kBT
        for (ie, energy) in enumerate(energies)
            dos[ie] += weight * _delta((energy - ε) * inv_kBT, smearing)
        end
    end
    return dos
end
