# Architecture

This page describes how the package is put together: what the core types are,
which one owns which responsibility, and where to plug in when extending it.
For the function-by-function reference, see the
[Localization API](@ref Localization) page.

## The two layers

Wannier.jl separates *physics data* from *optimization machinery*.

```
   data layer (long-lived)              optimization layer (per run)
┌────────────────────────┐        ┌────────────────────────────────────────┐
│ Model / SpinModel      │ ◄───── │ Problem                                │
│                        │        │   objective :: Objective               │
│  crystal               │        │   model                                │
│  kneighbors            │        │   layout    :: Layout                  │
│  overlaps              │        │   evaluation                           │
│  gauges                │        │   workspace :: Workspace               │
│  eigenvalues           │        └────────────────────┬───────────────────┘
│  frozen_states         │        ┌────────────────────▼───────────────────┐
│  included_states       │        │ solve(problem, solver)                 │
└────────────────────────┘        │   initial variables → optimize        │
                                  │   assemble → fg! → pullback            │
                                  │   solver :: Solver                     │
                                  └────────────────────────────────────────┘
```

A [`Model`](@ref Wannier.Model) is *data only*. It is constructed once (typically by
`read_w90`) and reused across many operations: localization runs,
interpolation, real-space evaluation, post-processing. It carries no solver
state and no scratch buffers.

A [`Problem`](@ref Wannier.Problem) is *ephemeral*. It bundles everything one optimization run
needs, is consumed by [`solve`](@ref Wannier.solve), and is discarded afterwards. It holds
no solver options — those live on the solver object passed separately.

## Source layout

Each folder of `src/` holds one layer or subsystem, and `src/Wannier.jl`
includes them in dependency order.

| Folder | Holds |
|:--|:--|
| `utils/` | helpers without Wannier types: constants, printing, linear algebra, kpoint threading, atomic neighbors |
| `kpoints/` | kpoint lists, the k-space stencil and its neighbor tables |
| `models/` | the data layer: `Model`, `SpinModel`, `SymmetricModel`, their sizes, gauges and disentanglement states |
| `localization/` | the optimization layer: spread, layouts, workspaces, objectives, solvers, `localize`, parallel transport; `symmetric/` holds the evaluations, layouts and objectives of a `SymmetricModel` |
| `symmetry/` | group theory and IBZ data, with no objective, layout or workspace: operations, the symmetries of the Bloch states (`BlochSymmetry`) and of the Wannier basis, the irreducible kpoints of a uniform mesh (`IrreducibleKpoints`), orbital representations, the standard setting (`StandardSetting`), gauge rotation, the `SymmetryConstraint`, the Schur basis and feasibility |
| `tightbinding/` | `TightBindingModel`: operator laws, the R-space domain and its scheme, construction from Bloch data or from hoppings, operator symmetrization, the orbits of the coefficients and the IBZ construction of a `SymmetricModel`, and the way back to a `Model` or a `SymmetricModel` |
| `interpolation/` | evaluation of a `TightBindingModel` at arbitrary kpoints: Fourier kernel, planning, observables, workflows, reconstruction of uniform meshes from their irreducible kpoints, Fermi energy, density of states |
| `realspace/` | real-space grids and Wannier functions |
| `io/` | wannier90 files (`w90/`) and volumetric formats (`volume/`) |
| `band_topology/` | the types and stubs of the band-representation analysis, filled by the Crystalline extension |
| `basis_selection/` | the search for the smallest Wannier basis of an energy window (`select_basis`): the shared windows, the candidates recombined from a superset of projections, their localization and scoring, the result types; the enumeration of the candidates is filled by the Crystalline extension |
| `analytic_models/` | the `Wannier.AnalyticModels` submodule of ready-made models |
| `tools/` | the `Wannier.Tools` submodule of file-to-file workflows, and the `wannier` command line that runs them (`command.jl`) |

`Datasets.jl` is the `Wannier.Datasets` submodule and `extensions.jl` holds the
stubs of the package extensions.

Tests mirror this tree: `test/<folder>/<file>.jl` tests
`src/<folder>/<file>.jl`, so `runtests.jl test/symmetry/` runs the tests of
`src/symmetry/`. Whole-workflow localization tests
(`test/localization/max_localize.jl`, `disentangle.jl`, …) stay one file per
workflow, end-to-end runs on the datasets live in `test/integration/`, and
tests that need an extension sit with the code they exercise (`test/plot/`,
`test/band_topology/`).

## Data layer

### Model storage layout

All per-``k``-point quantities are stored as contiguous dense arrays, not
nested vectors of matrices:

| Field | Type | Shape |
|---|---|---|
| `crystal` | `Crystal{T}` | lattice (`3 × 3`, columns, Å), fractional atom positions, atomic numbers and labels |
| `kneighbors` | `KpointNeighbors{T}` | kpoints, and their ``\mathbf{k+b}`` neighbors under the finite-difference stencil `kneighbors.kstencil :: KSpaceStencil{T}` |
| `overlaps` | `Array{Complex{T},4}` | `n_bands × n_bands × n_bvectors × n_kpoints` |
| `gauges` | `Array{Complex{T},3}` | `n_bands × n_wannier × n_kpoints` |
| `eigenvalues` | `Matrix{T}` | `n_bands × n_kpoints` (eV) |
| `frozen_states` | `BitMatrix` | `n_bands × n_kpoints` |
| `included_states` | `BitMatrix` | `n_bands × n_kpoints`, ⊇ `frozen_states` |

Dense storage keeps hot kernels cache-friendly, lets them take slices with
`@view overlaps[:, :, ib, ik]`, and leaves the door open for batched and
device-array backends.

`Model` is deliberately flat — there is no nested `Crystal` bundle, because
`kneighbors` is a reciprocal-space object and does not belong in a real-space
container.

### Accessors, not property forwarding

Derived quantities are read through functions, never through magic
`getproperty` forwarding:

```julia
n_bands(model)          n_kpoints(model)      n_bvectors(model)
n_wannier(model)        n_atoms(model)
kpoints(model)          kgrid(model)          bweights(model)
kpb_k(model)            kpb_G(model)
real_lattice(model)     reciprocal_lattice(model)
```

Genuine fields (`model.overlaps`, `model.gauges`, `model.eigenvalues`,
`model.frozen_states`, `model.included_states`) are still reached with dot
syntax. The list of accessors is the constant `Wannier.MODEL_ACCESSORS`; the
wrappers `SpinModel` and `SymmetricModel` forward the whole list to their inner
`Model` in one loop, so code written against the accessors works unchanged for
all three and the surfaces cannot drift apart.

### Composition rule: products outside decorators

Two model types build on `Model`, of two different kinds. `SymmetricModel` is
a *decorator*: one gauge plus a `SymmetryConstraint`, with the Bloch data of a
`Model` kept on the IBZ. `SpinModel` is a
*product*: two independent gauges plus a coupling. Products always sit outside
decorators, so the channel type of `SpinModel{M}` may be `Model` or
`SymmetricModel`; the reverse nesting would force `SymmetricModel` to know
about channels and hold a tuple of constraints.

### SpinModel

[`SpinModel`](@ref Wannier.SpinModel) (`src/models/spin_model.jl`) is a pair of
channel models plus the Bloch-basis ``\uparrow\downarrow`` overlap used by the
co-optimization coupling term:

```julia
struct SpinModel{M, T}
    up::M                                # Model or SymmetricModel
    dn::M
    overlaps_updn::Array{Complex{T},3}   # ⟨u_nk^↑ | u_mk^↓⟩, (n_bands, n_bands, n_kpoints)
end
```

The inner constructor enforces that `up` and `dn` describe the same system —
matching lattice, atom positions, atom labels, and ``k``-space stencil — and
have the same band and Wannier counts.
Duplicating the stencil across the two channels is negligible next to the
overlap arrays.

### TightBindingModel

[`TightBindingModel`](@ref Wannier.TightBindingModel) is the long-lived data model
for Wannier operators in a localized orthonormal basis. Its primitive
operators are a typed named collection on one common R-space domain; the
Hamiltonian is the `:hamiltonian` entry rather than a special storage type.
Construction from a `Model`, `HrDat`, or `TbDat` absorbs Wigner--Seitz or
minimum-distance weights before evaluation; construction from a hopping
table, `TightBindingModel(lattice, centers, hoppings)`, gives analytic models.

It is used in both directions. Wannier interpolation evaluates its operators
at arbitrary momenta (`interpolate`). Re-Wannierization turns it back into a
`Model` on a k mesh, `Model(tb, kgrid; bands, projections)`, with eigenvalues
from `H(k)`, overlaps from the position operator in the Wannier90 Bloch
convention, and Löwdin-orthonormalized projections; the symmetry-constrained
counterpart `SymmetricModel(tb, basis, kgrid; target, projections)` builds,
in memory, the irreducible-zone data a DFT calculation writes, from the
`WannierSymmetry` of the basis orbitals under the magnetic group. Analytic
models such as Kane--Mele and the 3D lattice Dirac model of Qi, Hughes and
Zhang therefore exercise the whole constrained pipeline without any DFT
input (see `test/analytic_models/`).

The external seam stays small:

```julia
tb = TightBindingModel(model; Rspace_scheme = MinimumDistance())
result = interpolate(
    tb, (BandEnergy(), BandVelocity()), kpoints
)
```

Observable recipes declare primitive operators and derived intermediates. An
internal typed plan unions those requirements, then each k-point batch shares
one Fourier phase block, Hamiltonian evaluation, derivative evaluation, and
Hermitian eigendecomposition. The allocation-reusing `Wannier.interpolate!`
implementation writes into views whose final axis is the current k-point
batch; only the public result arrays scale with the complete request. Adding an
observable therefore extends the recipe interface without adding fields to
`TightBindingModel` or creating another observable-specific interpolator.
For example, `BandEnergy`, `BandVelocity`, `SpinExpectation`, and
`BerryCurvature` share the Hamiltonian eigensystem. The spin recipe alone adds
evaluation of the `:spin` primitive on the already-computed Fourier phase
block. Berry curvature adds a finite-difference `:berry_connection` primitive
and requests first derivatives of both that connection and the Hamiltonian;
these derivatives are generated from R-vector factors rather than
stored as separate persistent operators. Observable-specific scratch is owned
by the plan workspace and reused for each k-point batch.

Most primitives enter as `BlochOperator`s with homogeneous transformation
laws. `BerryConnection` instead owns its construction from overlaps because a
connection transforms inhomogeneously. Keeping this distinction at the
construction seam prevents the generic Cartesian-tensor machinery from making
an incorrect symmetry promise. `HamiltonianPosition` and
`PositionHamiltonianPosition` follow the same recipe seam for the additional
moments consumed by `OrbitalMagnetization`; the latter owns the external `uHu`
neighbor-pair data while `TightBindingModel` stores only its packed
R-space result. Symmetry construction centers these affine moments on their
adjacent Wannier functions, applies the ordinary homogeneous polar-vector or
rank-two-tensor projector, and restores the uncentered representation. This
keeps the general `OperatorLaw` interface homogeneous while implementing the
coupled affine laws in one construction adapter.

When symmetry is supplied, [`WannierSymmetry`](@ref Wannier.WannierSymmetry)
is the shared basis-level object: it owns space-group operations, prescribed
Wannier centers, orbital representations, and orbital cell shifts. Construction
uses it to symmetrize the R-space coefficient orbits once (operator symmetrization). The hot
interpolation path is unchanged and needs no per-query group average.
`SymmetryConstraint` contains the same object but separately owns the
IBZ/FBZ, little-group, overlap-reconstruction, and parameterization tables needed by
localization.

## Localization layer

The layer is a stack of tiers, each dispatching on one axis and speaking one
set of coordinates. From the top, which users call, to the bottom, which
objectives implement:

| Tier | Names | Coordinates | Role |
|---|---|---|---|
| driver | `localize(model, obj, layout; evaluation)` | model and options | run a localization and return the gauge |
| problem | `Problem`, `solve(prob, solver)`, `LocalizationResult`, `Solver` (`OptimLBFGS`, `ManoptLBFGS`) | optimizer variables `x` | bundle one run and drive a backend |
| bridge | `objective_and_gradient!(G, prob, x)` | `x` → `U` → `x` | the one function every solver minimizes: assemble, `fg!`, pull back |
| objective | `Objective` (`MarzariVanderbilt`, …), `fg!(F, GU, model, obj, U, ws)`, `default_layout`, `default_evaluation`, `allocate_workspace` | canonical gauge `U`, gradient `GU = dΩ/dU*` | value and gradient of one functional |
| layout | `Layout` (`ULayout`, `SchurLayout`, …), `initial_variables`, `assemble_gauge!`, `pullback_gradient!`, `finalize_result`, `manifold` | `x` ↔ `U` | parameterization, masks and constraints |
| evaluation | `SymmetricEvaluation` (`FBZEvaluation`, `IBZEvaluation`), `Workspace` | scratch buffers | how a `SymmetricModel` objective is computed |
| observables | `evaluate(model, obj, U)`, `spread`, `center`, `symmetry_cost` | a gauge `U` | reports on a gauge, no gradient, no solver |

The two value-and-gradient functions sit on different tiers and must not be
confused. `fg!` is the *objective's* kernel: it sees the canonical gauge and
never the layout, and is what a new functional implements.
`objective_and_gradient!` is the *problem's* bridge: it sees the optimizer's
variables, assembles the gauge through the layout, calls `fg!`, and pulls the
gradient back; it is what a solver calls, and no objective ever overrides it.
`evaluate(model, obj, U)` is the gradient-free report of `fg!`, in the
caller's coordinates: its return type follows the objective (`Spread` for
`MarzariVanderbilt`, `CoupledSpinsSpread` for `CoupledSpins`), which is why it
is a verb while the fixed observables (`spread`, `center`) keep their nouns,
as `factorize` beside `eigvals` in LinearAlgebra. `spread` never takes an
objective: it is the Marzari–Vanderbilt spread of a gauge, whatever is being
minimized.

### Objective — what is minimized

An `Objective` is a *scalar functional* plus its gradient. Each functional is
its own concrete type, so it can hand-order its fused value+gradient sweep;
terms that apply to any functional are wrappers around it:

| Type | Minimizes | Runs on |
|---|---|---|
| [`MarzariVanderbilt`](@ref Wannier.MarzariVanderbilt) | Marzari–Vanderbilt spread ``\Omega`` | `Model`, `SymmetricModel` |
| [`ConstrainedCenters`](@ref Wannier.ConstrainedCenters)`(objective, targets, λ)` | objective + WF-center penalty ``\lambda \sum_n \lvert\mathbf r_n - \mathbf t_n\rvert^2`` | as its objective (MV) |
| [`CoupledSpins`](@ref Wannier.CoupledSpins)`(objective, λ)` | ``\Omega_\uparrow + \Omega_\downarrow + \lambda \Omega_{\uparrow\downarrow}``, objective per channel | `SpinModel` |
| [`Quartic`](@ref Wannier.Quartic) | quartic gradient energy ``Q_4 = \langle \rho_{\mathbf k}^2 \rangle``, the ``W^{1,4}`` obstruction test | `Model`, `SymmetricModel` |
| [`Chord`](@ref Wannier.Chord) (abstract) | chord functionals ``2 \sum_{\mathbf b} w_{\mathbf b} \sum_n [1 - \mathrm{Re}(e^{i\alpha_{n\mathbf b}} \langle M_{nn} \rangle_{\mathbf k})]``, the family of the next two | |
| [`StengelSpaldin`](@ref Wannier.StengelSpaldin) `<: Chord` | Stengel–Spaldin spread ``2 \sum_{\mathbf b} w_{\mathbf b} \sum_n (1 - \lvert\langle M_{nn} \rangle_{\mathbf k}\rvert)`` | `Model`, `SymmetricModel` |
| [`Frechet`](@ref Wannier.Frechet) `<: Chord` | Fréchet spread ``2 \sum_{\mathbf b} w_{\mathbf b} \sum_n [1 - \mathrm{Re}(e^{i\mathbf b\cdot\bar{\mathbf r}_n} \langle M_{nn} \rangle_{\mathbf k})]`` with stationary centers ``\bar{\mathbf r}_n`` | `Model`, `SymmetricModel` |

Each subtype supplies one kernel and three traits:

```julia
fg!(F, GU, model, obj, U, ws)                      # fused value + gradient
default_layout(model, obj)                         # → Layout
default_evaluation(model, obj, layout)             # → evaluation strategy
allocate_workspace(model, obj, layout, evaluation) # → Workspace
```

`fg!` works in **canonical coordinates**: `U` is the gauge array (or the
`(up, dn)` pair for a `SpinModel`), and the gradient `dΩ/dU*` goes into `GU`.
The objective never sees the layout. Both slots follow the Optim.jl convention
— pass `nothing` for `GU` to skip the gradient, `nothing` for `F` to skip the
value.

Fusing matters because the value and the gradient share the expensive ``MU``
and ``U^\dagger M U`` products held in `ws`; computing them in one sweep avoids
repeating that work.

### Layout — how gauges are parameterized

A [`Layout`](@ref Wannier.Layout) owns the map from the optimizer's variable
container `x` to the canonical gauge array `U`, the corresponding gradient
pullback, and the manifold on which `x` lives.

| Layout | Variable `x` | Used for |
|---|---|---|
| [`ULayout`](@ref Wannier.ULayout) | `U` itself, `(n_bands, n_wannier, n_kpoints)` | isolated manifold |
| [`XYLayout`](@ref Wannier.XYLayout) | flat vector of full `X` and active `(n_bands-n_frozen) × (n_wannier-n_frozen)` `Y` blocks | entangled manifold |
| [`ProductLayout`](@ref Wannier.ProductLayout) | two layouts side by side | `SpinModel` |
| [`WLayout`](@ref Wannier.WLayout) | a single rotation matrix `W` | rotation-only refinement |
| [`SymmetricXYLayout`](@ref Wannier.SymmetricXYLayout) | the same compact `XY` vector at IBZ kpoints only | `SymmetricModel` |
| [`SchurLayout`](@ref Wannier.SchurLayout) | flat real per-irrep Schur block variables | `SymmetricModel` |

```julia
initial_variables(model, layout)          # model.gauges → starting x
assemble_gauge!(model, layout, x, ws)      # x → canonical U; cache intermediates
pullback_gradient!(g, model, layout, ws)   # ws.GU → layout-native gradient
finalize_result(model, layout, x)           # final x → caller-facing result
manifold(model, layout)                     # → the manifold to optimize on
```

Two consequences worth knowing:

- **Frozen-band masking lives here.** Nothing outside the layout applies a
  frozen mask; call sites elsewhere never need to think about it.
- **Manifold construction lives here.** Solvers do not hand-assemble
  `Stiefel` / `ProductManifold` / `PowerManifold` piles; they ask the layout.
- **The final result lives here.** Gauge layouts return canonical gauges that do
  not alias workspace buffers; `WLayout` returns the optimized shared rotation `W`.

The layout is normally picked for you: `default_layout(model, obj)` returns
`ULayout()` for an isolated manifold and `XYLayout()` for an entangled one.
Pass a layout explicitly only when you want something else, e.g. `WLayout()`.

### Workspace — preallocated scratch

A `Workspace` holds the buffers reused across optimizer iterations. Buffers
are sized once at construction and never reassigned, so the large
per-``k``-point arrays are not rebuilt on every iteration. The concrete type
follows the model and the evaluation:

- `FullMeshWorkspace`, for a plain `Model`: `MU`, `Mt`, the canonical
  gradient `GU` (that is `dΩ/dU*`, as distinct from the layout-native `g`),
  the assembled `X` / `Y` / `U`, and the WF centers `r`;
- `SymmetricFullMeshWorkspace` and `IBZFactorizedWorkspace`, for the two
  evaluations of a `SymmetricModel`;
- `SchurWorkspace`, wrapping either of those for the `SchurLayout`;
- `SpinWorkspace`, pairing one per channel plus the ``\uparrow\downarrow``
  overlap used by the co-optimization objectives.

A workspace displays as its type, float type, and memory, e.g.
`FullMeshWorkspace{Float64} (3.2 MiB)`.

### Threads

The kpoint loops of the spread kernels, the layouts and their manifolds run
on Julia's threads (`julia -t N`) through one helper, `_foreach_chunk` in
`src/utils/threading.jl`. It splits the kpoints into one contiguous chunk per
thread, sets BLAS to one thread meanwhile, and with `-t 1` runs serially and
leaves BLAS threaded as before. A solver sets BLAS to one thread once around
the whole optimization (`_with_single_threaded_blas`), so that the loops
inside do not switch it back and forth. A loop goes through it under one rule: no
result may depend on the thread count. A kernel either writes only the
entries of its own kpoints, or stores one partial per kpoint (as `center!`
and `_omega!` do) and sums the partials in kpoint order on the calling task;
a test compares the results of two thread counts bitwise. Scratch is indexed
by chunk, never by `threadid()`.

### Problem and Solver

```julia
Problem(model, objective)                 # layout via default_layout
Problem(model, objective, layout)         # explicit layout
Problem(model, objective, layout; evaluation) # independent evaluation strategy
```

Construction resolves the layout and evaluation, allocates the corresponding
workspace, and stores the five pieces. That is all it does — a `Problem` is
solver-agnostic. (`WLayout` is the
one exception: because a shared rotation only makes sense against a model whose
gauge has been folded into the overlaps, its constructor does that transform on
a copy, leaving your model untouched.)

Because the objective, layout, and evaluation choices compose, one bridge
serves every combination after construction has selected the workspace. It is
public as [`objective_and_gradient!`](@ref), the function every solver
minimizes:

```julia
function objective_and_gradient!(G, prob::Problem, x)
    model, obj, layout, ws = prob.model, prob.objective, prob.layout, prob.workspace
    U = assemble_gauge!(model, layout, x, ws)                  # layout
    GU = G === nothing ? nothing : _canonical_gradient(ws)     # ws.GU, or (up, dn)
    Ω = fg!(true, GU, model, obj, U, ws)                       # objective
    G === nothing || pullback_gradient!(G, model, layout, ws)  # layout
    return Ω
end
```

and one `solve` drives it for every objective and layout. There is no
per-combination method to write.

Solvers are pluggable behind `Solver`:

| Solver | Backend | Coverage |
|---|---|---|
| [`OptimLBFGS`](@ref Wannier.OptimLBFGS) | Optim.jl | all objectives and layouts (default) |
| [`ManoptLBFGS`](@ref Wannier.ManoptLBFGS) | Manopt.jl + Manifolds.jl, via package extension | `MarzariVanderbilt` + `ULayout` |

The solver owns tolerances, iteration limits, linesearch, and history size:

```julia
result = solve(Problem(model, MarzariVanderbilt()), OptimLBFGS(; g_tol = 1e-8, max_iter = 500))
U = result.solution
```

`ManoptLBFGS` lives in a package extension, so the main package does not
depend on Manopt.jl; `using Manopt, Manifolds` activates it.

`solve` returns a [`LocalizationResult`](@ref Wannier.LocalizationResult) and does
**not** mutate `prob.model`. The result keeps backend-independent convergence
diagnostics while `result.solution` holds the optimized gauge.

### The `localize` driver

Everyday use goes through one polymorphic entry point:

```julia
localize(model)                                  # MarzariVanderbilt, layout auto-picked
localize(sm; λ_spin = 1.0)                           # CoupledSpins(MarzariVanderbilt(), 1.0) on a SpinModel
localize(model, ConstrainedCenters(MarzariVanderbilt(), r0, λ))         # explicit objective
localize(model, MarzariVanderbilt(), WLayout())           # explicit layout
localize(model, ParallelTransport())             # closed-form, no solver
```

Objective calls expand to `solve(Problem(model, obj, layout), OptimLBFGS(; kwargs...)).solution`;
keyword arguments forward to the solver.

### Symmetry-adapted WFs ride the same rails

Symmetry-constrained (SAWF) localization is not a separate driver — it is the
same `Objective` × `Layout` × evaluation × solver composition on a different
model bundle.
A [`SymmetricModel`](@ref Wannier.SymmetricModel) wraps a full-mesh `Model` (global-b stencil,
overlaps reconstructed from the IBZ) together with the
[`SymmetryConstraint`](@ref Wannier.SymmetryConstraint) tables and the IBZ overlaps; the
optimization variables live at the IBZ kpoints only. The evaluation strategy
selects either [`IBZEvaluation`](@ref Wannier.IBZEvaluation),
which keeps the band-dimensional algebra on the IBZ, or
[`FBZEvaluation`](@ref Wannier.FBZEvaluation), which reconstructs the
gauge and runs the reference full-mesh kernels. Independently, the layout owns
the parameterization and constraint handling:
[`SymmetricXYLayout`](@ref Wannier.SymmetricXYLayout) assembles through the
covariance projector (and pulls the gradient back through its adjoint), while
[`SchurLayout`](@ref Wannier.SchurLayout), the default, parameterizes the
covariant gauges exactly by their per-irrep Schur blocks — fewer real
variables, no projector calls. The layout owns the Schur basis, built once
from the model at `SchurLayout(sm)`.
Its setup extracts irrep copies using a random Hermitian commutant, but
matches them deterministically: character inner products identify equivalent
copies and an SVD solves their intertwining equations. Numerical residuals
are checked against representation accuracy. Failed magnetic-corepresentation
classification raises an error with the IBZ point and class indices; the
solver does not fall back to a linear average, which could violate
semiunitarity and frozen-state inclusion. Because
these axes are separate, either layout can use either evaluation:

```julia
U_ibz = localize(sm) # SchurLayout(sm) + IBZEvaluation
U_ibz = localize(sm, MarzariVanderbilt(), SymmetricXYLayout())
U_ibz = localize(
    sm, MarzariVanderbilt(), SchurLayout(sm); evaluation = FBZEvaluation()
)
U_ibz = solve(Problem(sm, MarzariVanderbilt()), OptimLBFGS(; max_iter = 300)).solution
U_fbz = reconstruct_gauges(U_ibz, sm.constraint)   # the same gauge on the full mesh
```

A constraint can be cut down to a subgroup of its operations without new
Bloch data: `SymmetryConstraint(sc, operations)` derives the little-group
representations at the subgroup's extra irreducible kpoints from the
group's by conjugation with the star operation, and
`SymmetricModel(sm, operations)` restricts a whole model, rotating the
sliced overlaps into the subgroup's full-mesh band gauge
(`src/symmetry/subgroup.jl`). This is how the control calculations under part
of the symmetry are set up: time reversal alone
(`findall(op -> op.W == I, symmetry_operations(sm))`), the unitary
subgroup, or any closed subset.

`SymmetricModel` holds one gauge on the IBZ; the spin product sits outside
it (see *Composition rule* above). `SpinModel{SymmetricModel}` composes
through the existing rails: a
[`ProductLayout`](@ref Wannier.ProductLayout) of the two channels' Schur
layouts (the default), one
[`SymmetryConstraint`](@ref Wannier.SymmetryConstraint) per channel, and each
channel's own spread kernel. The ``\uparrow\downarrow`` coupling
``\Omega_{\uparrow\downarrow}`` is a plain k sum without b-vectors, so it is
evaluated on the reconstructed full-mesh gauges and its gradient pulled back to
the IBZ with the adjoint of the reconstruction (`src/localization/symmetric/spin.jl`); this
is cheap next to the spread kernels and exact for any pair of constraints.

```julia
spin = SpinModel(sm_up, sm_dn, overlaps_updn)   # two SymmetricModels
U_ibz_up, U_ibz_dn = localize(spin; λ_spin = 1.0)
```

The per-channel constraints are valid only when no (antiunitary) symmetry
operation couples the spin channels; magnetic systems may instead need a
spin-space-group constraint on the composite gauge.

Interpolating a symmetry-constrained gauge needs no separate symmetry
argument: `TightBindingModel(sm, U_ibz)` builds the R-space domain around the
computed WF centers (`centers = :gauge`, the default, or `:target` for the
prescribed ones) and makes the operators symmetric under the constraint's own
`WannierSymmetry`, either from the IBZ data and the orbits of the
coefficients (`IBZConstruction`, the default) or by expanding the gauge
to the full mesh and symmetrizing the operators (`FBZConstruction`, the
reference). `TightBindingModel(model, U)` is the
unconstrained counterpart for a re-gauged `Model`.

A `SymmetricModel` stores the Bloch data on the IBZ only (the `.immn`
overlaps, the `.ieig` eigenvalues, the initial gauge and the masks) and the
`SymmetryConstraint` in the place of the `kneighbors` of a `Model`: the
constraint holds the IBZ and full-mesh kpoints and the `KSpaceStencil` shared
with the full-mesh `Model`. The constraint is assembled from components, each
depending only on those before it:

```
SymmetryConstraint
   bloch_symmetry       :: BlochSymmetry        little-group reps d(ĥ, ki) of the bands
   wannier_symmetry     :: WannierSymmetry      orbital reps, no k
   kpoint_stars         :: KpointStars          ki, kf, their index maps and 𝒦_f
   neighbor_stars       :: NeighborStars        (ki, bi) ↔ (kf, bf) index maps, ĥ and phases
   projector            :: CovarianceProjector  little-group reps at ki
   kpoint_star_reps     :: KpointStarReps       star reps at kf       (𝓛, `Lmat`)
   neighbor_star_reps   :: NeighborStarReps     star reps at (kf, bf) (𝓡, `Rmat`)
```

The stars hold what the operations and the Bloch symmetry fix (index maps,
conjugation flags, phases and little-group elements), the reps the matrices
of the Wannier basis; `reconstruct_overlaps` needs only the stars and the
`BlochSymmetry`, and `neighbor_stars` plays
for the IBZ the role the `kpb_k`/`kpb_G` tables of `KpointNeighbors` play on
the full mesh. Nothing on the localization path needs the full mesh: the
IBZ-factorized kernels reach every star member through the star reps.
`Model(sm)` reconstructs the full-mesh `Model` for the tools that need it (a
full-mesh evaluation, interpolation, an unconstrained MLWF), and
`SymmetricModel(model, sc)` restricts a full-mesh model back:
`SymmetryConstraint` pins the symmetry operation of every star representative
to the identity, so the IBZ data are index slices of the full-mesh arrays at
`constraint.kpoint_stars.ibz2fbz`.

### Parallel transport is a separate path

[`ParallelTransport`](@ref Wannier.ParallelTransport) is a *gauge-construction recipe*, not a scalar
functional: it builds a smooth gauge in closed form, with no `Problem`, no
`fg!`, and no solver. It participates in `localize` as its own dispatch path
and shares no supertype with `Objective` — the two live at different
abstraction levels, and pretending otherwise would only blur both.

## Gradient convention

The derivation behind `_omega_grad!` uses the physics convention

```math
\mathrm{d}f(x) = 2\,\mathrm{Re}\langle \nabla f, \mathrm{d}x \rangle
```

which is why explicit factors of 2 and 4 appear inside the kernel. That is a
statement about the derivation, not a mismatch to correct: those factors are
exactly what make the emitted gradient the true derivative of the spread in the
real-inner-product convention Optim.jl consumes. **No rescaling is applied at
the solver boundary, and none is needed** — the finite-difference gradient
checks in the test suite verify it directly, comparing the analytic gradient
elementwise against finite differences of the same value function.

## Extension points

| You want to… | Do this |
|---|---|
| add a new functional (symmetry, custom penalty, …) | define a new `Objective` subtype with one `fg!` method plus `default_layout`, `default_evaluation`, and `allocate_workspace`. It then works with every compatible layout, evaluation, and solver backend. Add an `evaluate` method returning its breakdown and `show_every` reports it |
| add a new parameterization | define a new `Layout` with `initial_variables` / `assemble_gauge!` / `pullback_gradient!` / `finalize_result` / `manifold`. It then works with every objective |
| add a symmetry evaluation strategy | define a `SymmetricEvaluation` subtype and its `allocate_workspace` methods; layouts and solvers remain unchanged |
| add a new optimizer backend | define `S <: Solver` and `solve(::Problem, ::S)` returning `LocalizationResult` |
| run on a device (GPU) | dispatch `allocate_workspace(model, obj, layout, evaluation; backend)` to return device arrays |

The `backend` keyword on `allocate_workspace` is the single seam where array
storage is chosen; `CPU()` is the only backend implemented today. Kernels are
written against `AbstractArray`, so they do not need to change when another
backend lands.

## Design principles

- **One kernel per operation.** No near-duplicate copies of the spread,
  objective, or gradient code — shared math is factored into helpers that each
  objective calls before adding its own penalty or coupling term.
- **One canonical gradient convention**, documented in one place, converted at
  one boundary.
- **Explicit over magic.** Accessor functions instead of property forwarding;
  concrete objective types instead of runtime term composition; layouts
  instead of symbol-keyed dispatch.
- **Dense from the start.** Contiguous arrays everywhere in the hot path.
