# Interpolation

```@meta
CurrentModule = Wannier
```

Wannier interpolation starts by constructing one persistent
[`TightBindingModel`](@ref):

```julia
tb = TightBindingModel(
    model;
    Rspace_scheme = MinimumDistance(),
)

result = interpolate(tb, BandEnergy(), kpoints)
result.band_energy
```

`interpolate` always returns a named result. Every result array places the
k-point index on its final axis; `band_energy` therefore has shape
`n_wannier × n_kpoints` and is measured in eV.

## Interface at a glance

The public interface separates persistent construction from inexpensive
evaluation:

| Task | Interface |
|:-----|:----------|
| Construct from a Wannier model | `TightBindingModel(model; operators, Rspace_scheme, symmetry)` |
| Construct from a symmetry-constrained model | `TightBindingModel(sm, U_ibz; operators, Rspace_scheme, construction, Rspace_storage)` |
| Construct from Wannier90 R-space data | `read_w90_hr`, `read_w90_tb`, or `read_w90_tb_chk_spn` |
| Store in or load from HDF5, JLD2 or Zarr | `write_operator(file, SparseOperatorPack(OperatorPack(tb)))`, `TightBindingModel(OperatorPack(read_operator(file)))` |
| Symmetrize the operators of an existing model | `symmetrize(tb, symmetry)`, `covariance_residual(tb, symmetry)` |
| Test covariance at chosen kpoints | `covariance_residual(tb, symmetry, kpoints)`, `covariance_residual(tb, observable, symops, kpoints)` |
| Evaluate one or several observables | `interpolate(tb, observable_or_tuple, kpoints)` |
| Retain labeled path metadata | `band_structure(tb, kpath)` |
| Reconstruct a uniform mesh from its irreducible kpoints | `interpolate(tb, observable_or_tuple, IrreducibleKpoints(tb, kgrid))` |
| Compute a Fermi energy | `fermi_energy(tb, n_electrons, kBT, smearing, grid_size)` |
| Compute a density of states | `density_of_states(tb, energies, kBT, smearing, kgrid)` |

Query points are length-three fractional reciprocal coordinates and need not
belong to the source mesh. The currently supported result contracts are:

| Observable | Result field and shape | Units |
|:-----------|:-----------------------|:------|
| `BandEnergy()` | `band_energy`: `n_wannier × n_kpoints` | eV |
| `BandVelocity()` | `band_velocity`: `3 × n_wannier × n_kpoints` | eV Å (``\hbar\mathbf v``) |
| `SpinExpectation()` | `spin_expectation`: `3 × n_wannier × n_kpoints` | primitive-dependent |
| `SpinExpectation(direction)` | `spin_expectation`: `n_wannier × n_kpoints` | primitive-dependent |
| `BerryCurvature(fermi_energy)` | `berry_curvature`: `3 × 3 × n_kpoints` | Å² |
| `BerryCurvature(; formulation = WYSV06BandResolved())` | `berry_curvature`: `3 × 3 × n_wannier × n_kpoints` | Å² |
| `OrbitalMagnetization(fermi_energy)` | `orbital_magnetization`: `3 × 3 × n_kpoints` | eV Å² |

Several observables can be requested together:

```julia
result = interpolate(
    tb,
    (BandEnergy(), BandVelocity()),
    kpoints,
)
result.band_energy
result.band_velocity
```

The combined calculation shares its Fourier phase block, Hamiltonian
derivatives, and eigendecomposition. `band_velocity` stores
``\hbar \mathbf{v}_n = \partial\varepsilon_n/\partial\mathbf{k}`` in eV Å,
with shape `3 × n_wannier × n_kpoints`; the leading axis contains Cartesian
components.

For a labeled `KPath`, [`band_structure`](@ref) also retains the linear
path coordinate and high-symmetry labels:

```julia
bands = band_structure(tb, kpath)
bands.path_coordinate
bands.symmetry_point_labels
bands.band_energy
```

Adaptive Fermi-energy refinement and Fermi-surface export consume the same
model rather than constructing a separate Hamiltonian interpolator:

```julia
εF = fermi_energy(
    tb,
    number_electrons,
    kBT,
    ColdSmearing(),
    [12, 12, 12],
)

Wannier.Tools.fermi_surface(
    tb; kgrid = [50, 50, 50], fermi_energy = εF, out_prefix = "bands"
)
```

Adaptive refinement evaluates only each newly created k-point batch through
`interpolate`. The Fermi-surface workflow writes a periodic WannierIO `Bxsf`
grid with `BandEnergy()` on its final interpolation mesh.

Evaluation is internally divided into bounded k-point batches. The returned
arrays still contain the complete query, but Fourier phases, operator values,
derivatives, and eigensolver workspaces are reused one batch at a time. A
multi-observable request also shares those intermediates, so it should be
preferred to separate calls when observables are needed at the same points.

## R-space scheme

[`MinimumDistance`](@ref) is the default and selects the nearest periodic image
for each pair of Wannier orbitals. [`WignerSeitz`](@ref) instead uses one common
Wigner--Seitz selection. Scheme-specific degeneracies and replica translations
are absorbed during construction; evaluation uses one ordinary Fourier sum on
the resulting [`RSpaceDomain`](@ref).

```@docs
WignerSeitz
MinimumDistance
```

Every primitive operator in an `TightBindingModel` uses the same domain. Its
coefficients have the layout

```text
n_wannier × n_wannier × component_size... × n_Rvectors
```

so scalar, vector, and rank-two operators retain their natural physical axes.
Only numerical kernels flatten these axes.

## Operator symmetrization

Construct [`WannierSymmetry`](@ref) from standardized `.isym` data and the
prescribed fractional Wannier centers, then pass it to the interpolation-model
constructor:

```julia
symmetry = WannierSymmetry(isym, fractional_centers)
tb = TightBindingModel(
    model;
    Rspace_scheme = MinimumDistance(),
    symmetry,
)
```

Construction completes the R-space support under unitary, antiunitary, and
Hermitian partners and applies the symmetry projector once. Subsequent queries
remain ordinary Fourier sums while satisfying off-mesh covariance. Scalar,
polar-vector, axial-vector, and general Cartesian-tensor laws are supported;
their time-reversal parity is part of the operator law. Minimum-distance ties
are mapped together with their orbital-pair-dependent cell shifts and weights.

To compare a model with its symmetrized counterpart, symmetrize an existing
one afterwards; the result carries `symmetry` and its centers, and `tb` is left
unchanged:

```julia
tb_symmetric = symmetrize(tb, symmetry)
```

[`covariance_residual`](@ref covariance_residual(::TightBindingModel, ::WannierSymmetry))
measures, per operator, how far `tb` is from its operator symmetrization in R-space, which
is 0 exactly when `tb` is covariant at every kpoint. Two pointwise variants
test chosen kpoints instead and return the residual of every pair of a
kpoint and an operation:
[`covariance_residual(tb, symmetry, kpoints)`](@ref
covariance_residual(::TightBindingModel, ::WannierSymmetry, ::AbstractVector))
compares the Wannier-gauge operator matrices, and
[`covariance_residual(tb, observable, symops, kpoints)`](@ref
covariance_residual(::TightBindingModel, ::Observable, ::AbstractVector{<:SymOp}, ::AbstractVector))
an interpolated observable, which does not depend on the basis and so tests
the interpolant of any gauge, an MLWF one included.

`SymmetryConstraint` used by SAWF localization contains this same
`WannierSymmetry` as `constraint.wannier_symmetry`; its remaining tables are
specific to the IBZ optimization.

```@docs
Wannier.WannierSymmetry
symmetrize
covariance_residual(::TightBindingModel, ::WannierSymmetry)
covariance_residual(::TightBindingModel, ::WannierSymmetry, ::AbstractVector)
covariance_residual(::TightBindingModel, ::Observable, ::AbstractVector{<:SymOp}, ::AbstractVector)
```

### From a symmetry-constrained model

The gauge of a [`SymmetricModel`](@ref) lives on the IBZ, and
`TightBindingModel(sm, U_ibz)` builds the symmetric model from it directly.
By default ([`IBZConstruction`](@ref)) the band-space rotations run only at
the IBZ kpoints and the full mesh is reached through Wannier-space star
conjugations. The sampled Wannier-gauge matrices are then averaged over the
group on the mesh—the R-space symmetry projection of `symmetrize`, moved
before the Fourier transform, with which it commutes—and the transform
targets one representative per symmetry orbit of the coefficients, which are
expanded afterwards. [`FBZConstruction`](@ref) is the reference: it expands
the gauge to the full mesh and symmetrizes the operators as
`TightBindingModel(model; symmetry)` does, and it is the route for operators
the IBZ construction does not support. Both give the same coefficients.

The operators are symmetrized, but the gauge is checked: a gauge whose
covariance residual under the constraint exceeds `atol` (default `1e-6`)
throws an `ArgumentError`, since it was either not optimized under this
constraint or meets representation matrices that disagree with it. The
finite-difference Berry connection, by contrast, is covariant only to the
accuracy of its stencil even for an exactly covariant gauge, and its
symmetrization is part of the construction.

```julia
tb = TightBindingModel(sm, U_ibz; operators = (; berry_connection = BerryConnection()))
tb_reference = TightBindingModel(sm, U_ibz; construction = FBZConstruction())
```

```@docs
SymmetricConstruction
FBZConstruction
IBZConstruction
```

A symmetric model can also be stored by one coefficient block per symmetry
orbit, `Rspace_storage = IrreducibleRspace()`, which saves up to the order of
the group in memory (twice that for Hermitian operators). Interpolation then
expands one chunk of R-vectors at a time and runs the same batched product,
so it costs one expansion per kpoint batch on top of the full-storage
evaluation; the stored coefficients still read as an ordinary array.

```@docs
RSpaceStorage
FullRspace
IrreducibleRspace
```

### Uniform meshes through the irreducible kpoints

A symmetrized model is covariant at every kpoint, so a quantity on a uniform
mesh follows from its values on the irreducible kpoints of that mesh: band
energies are copied, vectors and tensors rotate with the Cartesian matrix of
the operation, and time-odd quantities change sign under an antiunitary one.
[`IrreducibleKpoints`](@ref) reduces a Γ-centered mesh under the operations of
`tb.symmetry`, and `interpolate` accepts it in place of a kpoint list:

```julia
ibz = IrreducibleKpoints(tb, [60, 60, 60])
result = interpolate(tb, (BandEnergy(), BerryCurvature(εF)), ibz)
```

The result has the layout of a direct evaluation on `ibz.kpoints_fbz`, by
default `Wannier.uniform_kpoints(kgrid)`, so
Brillouin-zone sums run over it unchanged, at the cost of the irreducible
points only. `ibz.weights` are the orbit sizes over the mesh size, for sums
of invariant quantities that never need the full mesh;
[`density_of_states`](@ref) uses them. For an unsymmetrized model the
reconstructed result differs from the direct one by the covariance residual of
its interpolant, which makes the comparison a covariance test. A projected
`SpinExpectation(direction)` is not covariant and is rejected; reconstruct
the three-component `SpinExpectation()` and project afterwards.

```@docs
IrreducibleKpoints
density_of_states
```

## Wannier90 R-space data

Already constructed Wannier90 operators enter the same model without a legacy
tight-binding wrapper. The high-level readers absorb the optional `wsvec.dat`
automatically:

```julia
tb = read_w90_tb(prefix)

hamiltonian_model = read_w90_hr(
    prefix,
    lattice;
    fractional_centers,
)
```

`read_w90_tb` constructs both `:hamiltonian` and `:berry_connection` and can
infer fractional Wannier centers from the diagonal `R = 0` position elements.
`hr.dat` contains no position data, so its reader requires explicit centers.
The file degeneracies and minimum-distance translations are absorbed directly
into the common `RSpaceDomain` representation during construction. The
lower-level `TightBindingModel(::HrDat, ...)` and
`TightBindingModel(::TbDat, ...)` adapters remain available when the data
have already been parsed.

Writers consume the common model as well:

```julia
write_w90_hr(prefix, tb)
write_w90_tb(prefix, tb)
```

They write the already-expanded packed domain with unit degeneracies and an
optional non-MDRS `wsvec.dat`, so reading the result does not reconstruct a
second R-space representation. `read_w90_tb_chk_spn` similarly combines
`tb.dat`, `chk`, and `spn` directly into a model with a shared `:spin`
primitive.

## Compressed storage

For compact files, a model is exported to a `WannierIO.OperatorPack`, converted
to a sparse `SparseOperatorPack`, and written in HDF5, JLD2 or Zarr; the
backend package must be loaded. The conversion chooses the precision, and a
file reads back as the sparse pack it holds:

```julia
using HDF5

pack = OperatorPack(tb)
# lossless: every element in Float64, only exact zeros dropped
write_operator("tb.h5", SparseOperatorPack(pack))
# Float32 values: each element rounded to about 7 significant digits
write_operator("tb.h5", SparseOperatorPack{Float32}(pack))
# compact: Float32 values, and parts below atol (in eV or Å) dropped
write_operator("tb.h5", SparseOperatorPack{Float32}(pack; atol = 1e-6))

tb = TightBindingModel(OperatorPack(read_operator("tb.h5")); crystal)
```

The lossless file reads back as the same model, bit for bit; it is still much
smaller than `tb.dat` and `wsvec.dat`, since the files are compressed and the
elements that are exactly zero (many, for a symmetry-adapted model) are not
stored. The lattice (in Float64) and the integer R-vectors are stored exactly
in every file, so only the operator values change. For a 70-WF Cu₂P₂Zr model
with spin-orbit coupling (923 R-vectors), `tb.dat` and `wsvec.dat` take 950 MB;
the lossless file takes 110 MB, the Float32 one 72 MB with bands within
0.8 µeV, and the compact one 45 MB with bands within 16 µeV. Rounding costs
little, and across the models of WannierDatasets Float32 halves the lossless
file with bands within about 1 µeV. The cost of `atol` depends on the model,
from no gain at 5 µeV (Fe) to half the file at 130 µeV (Si, 18 WFs), since
it zeroes the small imaginary parts of the kept elements; Float32 alone is the
safe compact choice, and an `atol` calls for a check of the bands.

The pack keeps the coefficients of every operator on the packed R-space
domain, under the operator names, with their component axes. It does not keep
the atoms, the Wannier centers, the operator laws or the symmetry: reading
back takes the `crystal`, the `fractional_centers` (inferred from
`:berry_connection` by default) and a `symmetry` as keywords, and knows the
laws of the operators Wannier.jl builds by name. A reduced-precision pack is
promoted back to Float64 on reading.

## General operators

Additional lattice-periodic operators are supplied in Bloch space:

```julia
spin = BlochOperator(
    spin_matrices;
    law = AxialVector(time_reversal = Odd()),
    hermitian = true,
)

tb = TightBindingModel(
    model;
    operators = (; spin),
    Rspace_scheme = MinimumDistance(),
)
```

Wannier90 spin matrices have a direct adapter:

```julia
spin = BlochOperator(read_spn(prefix * ".spn"))
```

Full input matrices have layout
`n_bands × n_bands × component_size... × n_kpoints`. A diagonal scalar
operator may instead use `n_bands × n_kpoints`. The operator law and Hermiticity
are explicit so operator symmetrization can apply the correct transformation to
every matrix and physical-component index.

Choose the law according to how the physical components transform:

| Law | Component shape | Spatial behavior | Default time-reversal parity |
|:----|:----------------|:-----------------|:-----------------------------|
| `Scalar()` | `()` | unchanged by rotations | `Even()` |
| `PolarVector()` | `(3,)` | ordinary Cartesian vector | `Even()` |
| `AxialVector()` | `(3,)` | gains a determinant sign under improper rotations | `Odd()` |
| `CartesianTensor(rank; axial)` | `(3, ..., 3)` | one Cartesian rotation per index, optionally axial | `Even()` |

Pass `time_reversal = Odd()` or `Even()` explicitly when the physical operator
differs from the default. `hermitian = true` declares that each component is a
Hermitian matrix; it is not inferred from sampled numerical values.

Construction validates this contract before performing a Fourier transform.
In particular, every entry of `operators` must be a `BlochOperator` with an
explicit law or a supported construction recipe; the two leading full-matrix
axes must match the model's band count, component axes must match the law, and
the final axis must match the source k-point count. The name `:hamiltonian` is
reserved because it is constructed from `model.eigenvalues`. Evaluation checks
the primitive dependencies of each observable and reports both the observable
and missing operator, for example `SpinExpectation` and `:spin`.

The spin primitive is consumed by [`SpinExpectation`](@ref). Without an axis,
the result has shape `3 × n_wannier × n_kpoints`; supplying a Cartesian axis
returns its projection with shape `n_wannier × n_kpoints`:

```julia
result = interpolate(
    tb,
    (
        BandEnergy(),
        SpinExpectation(),
    ),
    kpoints,
)

spin_z = interpolate(
    tb,
    SpinExpectation([0, 0, 1]),
    kpoints,
)
```

Both requests reuse the Hamiltonian eigensystem. Spin values inherit the units
of the primitive operator and are dimensionless for Wannier90 `spn` data.

The finite-difference Wannier-gauge Berry connection is constructed directly
from the model overlaps and gauges:

```julia
tb = TightBindingModel(
    model;
    operators = (;
        berry_connection = BerryConnection(; imlog_diag = false),
    ),
    Rspace_scheme = MinimumDistance(),
)
```

`BerryConnection` is a construction recipe rather than a `BlochOperator`: a
connection has an inhomogeneous gauge-transformation law and cannot be treated
as a lattice-periodic Cartesian vector. Its coefficients use the physical
layout `n_wannier × n_wannier × 3 × n_Rvectors`. When symmetry is supplied,
construction subtracts the prescribed Wannier-center term, symmetrizes
the resulting homogeneous polar vector, and restores the affine center term.
The interpolated connection therefore obeys its proper affine law rather than
being incorrectly projected as an ordinary vector.

Berry curvature is selected as an observable formulation. The default
occupied-manifold recipe uses the Lopez--Vanderbilt--Thonhauser--Souza formula
and returns an antisymmetric Cartesian tensor of shape `3 × 3 × n_kpoints` in
Å²:

```julia
occupied = interpolate(
    tb,
    BerryCurvature(εF),
    kpoints,
)

by_band = interpolate(
    tb,
    BerryCurvature(; formulation = WYSV06BandResolved()),
    kpoints,
)
```

The band-resolved result has shape
`3 × 3 × n_wannier × n_kpoints`. `WYSV06()` selects the alternative
occupied-manifold formulation. Berry curvature shares the Hamiltonian,
Fourier phases, eigensystem, and the requested Hamiltonian and connection
derivatives with other observables in the same call.

Orbital magnetization additionally needs the two Hamiltonian-weighted position
moments derived from a Wannier90 `uHu` file:

```julia
uHu = read_uHu(prefix * ".uHu").uHu
tb = TightBindingModel(
    model;
    operators = (;
        berry_connection = BerryConnection(; imlog_diag = false),
        hamiltonian_position = HamiltonianPosition(),
        position_hamiltonian_position = PositionHamiltonianPosition(uHu),
    ),
    Rspace_scheme = MinimumDistance(),
)

result = interpolate(
    tb,
    OrbitalMagnetization(εF),
    kpoints,
)
```

`result.orbital_magnetization` is the antisymmetric Cartesian integrand with
shape `3 × 3 × n_kpoints` and units eV Å². Under symmetry, the two moment
recipes are centered on the Wannier functions adjacent to their coordinate
legs. Their centered polar-vector and rank-two-tensor coefficients are closed
and projected jointly with the Hamiltonian before the conventional uncentered
moments are restored.

## Public interface

```@autodocs
Modules = [Wannier]
Pages = [
    "tightbinding/operator_laws.jl",
    "tightbinding/Rspace_domain.jl",
    "tightbinding/tightbinding_model.jl",
    "tightbinding/construction.jl",
    "tightbinding/ibz_construction.jl",
    "tightbinding/hopping_decay.jl",
    "io/w90/interpolation.jl",
    "io/w90/hr.jl",
    "io/w90/spn.jl",
    "io/operator_pack.jl",
    "interpolation/planning.jl",
    "interpolation/diagonalization.jl",
    "interpolation/observables/band_energy.jl",
    "interpolation/observables/band_velocity.jl",
    "interpolation/observables/spin_expectation.jl",
    "tightbinding/operators/berry_connection.jl",
    "tightbinding/operators/orbital_magnetization.jl",
    "interpolation/observables/berry_curvature.jl",
    "interpolation/observables/orbital_magnetization.jl",
    "interpolation/workflows/band_structure.jl",
    "interpolation/workflows/band_energy_residual.jl",
    "interpolation/workflows/frozen_residual.jl",
    "interpolation/reconstruction.jl",
]
```

## Fermi energy

```@autodocs
Modules = [Wannier]
Pages = ["interpolation/fermi_energy.jl"]
```

## Internals

```@autodocs
Modules = [Wannier]
Pages = ["tightbinding/Rspace_scheme.jl", "tightbinding/operator_symmetrization.jl", "tightbinding/orbits.jl", "tightbinding/ibz_construction.jl", "tightbinding/irreducible_rspace.jl", "interpolation/reconstruction.jl", "interpolation/workflows/covariance_residual.jl"]
Public = false
```

## Migration status

The former operator-specific R-space containers and interpolator wrappers
have been removed. All supported pointwise physical quantities use
`TightBindingModel`, observable recipes, and `interpolate`.
