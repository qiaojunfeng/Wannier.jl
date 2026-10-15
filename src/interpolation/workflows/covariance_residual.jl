# Pointwise covariance of an interpolated observable, A(gk) = ±Γ(g) A(k), for
# any TightBindingModel, with or without a Wannier symmetry: the observable is
# basis independent, so the test applies to an MLWF interpolant as well. The
# law of an observable says how its value transforms (`_observable_law`); the
# kernel `_covariance_residuals` and the notation are in
# `tightbinding/operator_symmetrization.jl`.

"""
    _observable_law(observable) -> OperatorLaw

How the value of `observable` at one kpoint transforms under the operations,
as the law of an operator: its Cartesian components are the leading axes of
the value. Only observables that do not depend on the gauge of a degenerate
group of bands have one: the band energies, sorted at every kpoint, and the
sums over the occupied bands.
"""
function _observable_law(observable::Observable)
    throw(
        ArgumentError(
            "covariance_residual is defined for band energies and occupied-manifold " *
                "observables; $(nameof(typeof(observable))) is band resolved, and its " *
                "value for one band of a degenerate group depends on the gauge of the group",
        ),
    )
end

"""
    covariance_residual(tb::TightBindingModel, observable, symops, kpoints)

Pointwise covariance of an interpolated `observable` at `kpoints`
(fractional) under the operations `symops`: for each operation g = {W|v},
the value A(gk) is compared with `±Γ(g) A(k)`, where `Γ(g)` is the Cartesian
representation of the observable (`R` for a polar vector, `R ⊗ R` for a
rank-2 tensor, `R` the Cartesian rotation of `W`) and the sign is `−` for an
antiunitary g acting on a time-reversal-odd observable. The Berry curvature
tensor, for example, is covariant when `Ω(gk) = ±R Ω(k) Rᵀ`.

The observable does not depend on the basis, so `tb` needs no symmetry: the
test measures how far the interpolant of any gauge breaks `symops`, while
[`covariance_residual(tb, symmetry)`](@ref
covariance_residual(::TightBindingModel, ::WannierSymmetry)) tests the
operators of a symmetric basis. Supported are [`BandEnergy`](@ref) and the
occupied-manifold [`BerryCurvature`](@ref) and
[`OrbitalMagnetization`](@ref); band-resolved observables are rejected,
since the value of one band of a degenerate group depends on its gauge.

Returns `(; residual, source_norm, target_norm)`: the `n_kpoints × n_symops`
matrix of the Frobenius residuals `‖A(gk) − ±Γ(g) A(k)‖`, the norms `‖A(k)‖`
(length `n_kpoints`), and the `n_kpoints × n_symops` norms `‖A(gk)‖`, all in
the units of the observable.
"""
function covariance_residual(
        tb::TightBindingModel, observable::Observable, symops::AbstractVector{<:SymOp},
        kpoints::AbstractVector,
    )
    law = _observable_law(observable)
    lattice = tb.crystal.lattice
    name = result_name(observable)
    evaluate(ks) = getproperty(interpolate(tb, observable, ks), name)
    transform(A, ig, _) = _transform_observable(A, law, symops[ig], lattice)
    return _covariance_residuals(evaluate, transform, symops, kpoints)
end

"""`±Γ(g) A` for the value `A` of an observable at one kpoint, Cartesian components leading."""
function _transform_observable(
        A::AbstractArray, law::OperatorLaw, operation::SymOp, lattice::AbstractMatrix,
    )
    Γ = _component_representation(law, operation, lattice)
    s = _operation_sign(law, operation)
    return reshape(s * Γ * reshape(A, n_components(law), :), size(A))
end
