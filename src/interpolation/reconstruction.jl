# Interpolation on the irreducible kpoints of a uniform mesh and symmetry
# reconstruction of the full mesh from the results, the counterpart of
# `reconstruct_gauges` for interpolated observables. A symmetrized TightBindingModel
# is covariant at every k (SM Eq. (Oscov)), so an observable at g·k follows
# from the one at k by the transformation law of the observable alone: band
# energies are invariant, a vector rotates by the Cartesian matrix R of the
# spatial part of g (times det R for an axial vector), a rank-two tensor by
# R ⊗ R, and a time-odd quantity changes sign under an antiunitary g. The
# band index is preserved because the band energies are. The component
# representations are those of the R-space closure
# (`_component_representation`), so the two agree by construction.

function IrreducibleKpoints(tb::TightBindingModel, kgrid::AbstractVector{<:Integer})
    isnothing(tb.symmetry) && throw(
        ArgumentError(
            "the tight-binding model carries no symmetry; build it with a " *
                "WannierSymmetry or pass the symmetry operations explicitly",
        ),
    )
    return IrreducibleKpoints(kgrid, tb.symmetry.symops)
end

"""
Transformation law of the result of an observable under the symmetry
operations: the `OperatorLaw` that acts on its leading component
axes, with the time-reversal parity of the quantity. The result layout is
`component_shape(law)... × (band axes)... × n_kpoints`.
"""
function _result_law end

_result_law(::BandEnergy) = Scalar(time_reversal = Even())
_result_law(::BandVelocity) = PolarVector(time_reversal = Odd())
_result_law(::BerryCurvature) = CartesianTensor(2; axial = false, time_reversal = Odd())
_result_law(::OrbitalMagnetization) = CartesianTensor(2; axial = false, time_reversal = Odd())

function _result_law(observable::SpinExpectation)
    isnothing(observable.direction) || throw(
        ArgumentError(
            "a projected spin expectation is not covariant; request " *
                "SpinExpectation() on the irreducible kpoints and project the " *
                "reconstructed vector instead",
        ),
    )
    return AxialVector(time_reversal = Odd())
end

"""
Reconstruct one result array on the full mesh of `ibz` from the irreducible kpoints (last axis, length
`n_kpoints(ibz)`) under the transformation `law`.
`lattice` is the direct lattice, whose columns are the lattice vectors.
"""
function _reconstruct_result(
        values::AbstractArray,
        law::OperatorLaw,
        ibz::IrreducibleKpoints,
        lattice::AbstractMatrix,
    )
    size(values, ndims(values)) == n_kpoints(ibz) || throw(
        DimensionMismatch(
            "result has $(size(values, ndims(values))) kpoints; expected the " *
                "$(n_kpoints(ibz)) irreducible kpoints",
        ),
    )
    shape = component_shape(law)
    number_components = prod(shape; init = 1)
    size(values)[1:length(shape)] == shape || throw(
        DimensionMismatch("result leading axes $(size(values)) do not match the law $(shape)"),
    )
    inner = size(values)[(length(shape) + 1):(end - 1)]
    number_inner = prod(inner; init = 1)
    source = reshape(values, number_components, number_inner, :)
    number_kpoints = length(ibz.fbz2ibz)
    reconstructed = similar(values, shape..., inner..., number_kpoints)
    destination = reshape(reconstructed, number_components, number_inner, number_kpoints)

    parity = _time_reversal_sign(law.time_reversal)
    representations = map(ibz.symops) do symop
        representation = _component_representation(law, symop, lattice)
        symop.time_reversal ? parity * representation : representation
    end
    for (ikf, (iki, ig)) in enumerate(ibz.fbz2ibz)
        mul!(
            view(destination, :, :, ikf),
            representations[ig],
            view(source, :, :, iki),
        )
    end
    return reconstructed
end

"""
    interpolate(tb, observable, ibz::IrreducibleKpoints)
    interpolate(tb, observables, ibz::IrreducibleKpoints)

Evaluate the observables on the irreducible kpoints of the mesh only and
reconstruct the full mesh from them, in [`uniform_kpoints`](@ref) order of
`ibz.kgrid`. The result has the layout of a direct evaluation on the full
mesh. Exact for a symmetrized [`TightBindingModel`](@ref), where it saves a
factor of up to the number of symmetry operations; for an unsymmetrized
model it differs from the direct evaluation by the covariance residual of
the interpolant.
"""
function interpolate(
        tb::TightBindingModel,
        observable::Observable,
        ibz::IrreducibleKpoints,
    )
    return interpolate(tb, (observable,), ibz)
end

function interpolate(
        tb::TightBindingModel,
        observables::Tuple,
        ibz::IrreducibleKpoints,
    )
    laws = map(_result_law, observables)
    result = interpolate(tb, observables, ibz.kpoints)
    lattice = real_lattice(tb)
    reconstructed = map(values(result), laws) do values, law
        _reconstruct_result(values, law, ibz, lattice)
    end
    return NamedTuple{keys(result)}(reconstructed)
end
