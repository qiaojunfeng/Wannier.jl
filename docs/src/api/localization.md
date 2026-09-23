# Localization

`localize(...)` has two independent dispatch paths that share no supertype:

- **Gradient-based** — pass a concrete [`Objective`](@ref) (`Variance`, `CenteredVariance`, `SpinCoupledVariance`, `CenteredSpinCoupledVariance`). `Objective` is a scalar functional (mathematical); the call bundles `(objective, model, layout, evaluation, workspace)` into a [`Problem`](@ref) and hands it to [`solve`](@ref) with an [`AbstractLocalizationSolver`](@ref Wannier.AbstractLocalizationSolver) backend (`OptimLBFGS` by default; additional backends like `Manopt.jl` plug in here). `Layout` (`ULayout`, `XYLayout`, `ProductLayout`, `WLayout`) implements the gauge parameterization and parameter packing. For a `SymmetricModel`, `evaluation` independently selects full-mesh or IBZ-factorized objective evaluation.
- **Closed-form** — pass a [`ParallelTransport`](@ref). This routes through [`parallel_transport`](@ref) directly; there is no functional, no `Problem`, no solver.

`Objective` and `ParallelTransport` live at different abstraction levels (a scalar functional versus a whole gauge-construction recipe), so there is no common ancestor. `localize` just dispatches on whichever the caller hands in.

See [Architecture](@ref) for how these types fit together and where to plug in when extending them.

## Quick start

```julia
using Wannier

model = read_w90(dataset"Si2/Si2")              # or any other Model constructor

# Everyday entry point — single polymorphic driver.
U = localize(model)                             # → Variance + auto-picked layout
U = localize(model, max_iter = 500, g_tol = 1e-8)

# With a WF-center penalty
U = localize(CenteredVariance(r0, λ), model)

# Co-optimization of spin-polarized WFs on a SpinModel
U_up, U_dn = localize(sm; λ_spin = 1.0)

# Rotation-only refinement (single W matrix)
W = localize(Variance(), model, WLayout())

# Symmetry-constrained localization: choose parameterization and evaluation independently
U_fbz, U_ibz = localize(
    Variance(), symmetric_model, SymmetricXYLayout();
    evaluation = IBZFactorizedEvaluation(),
)

# Closed-form parallel-transport construction (no solver, no scalar functional)
U = localize(ParallelTransport(), model)
U = localize(ParallelTransport(; use_U = true, log_interp = true), model)
# flux-adapted transport tree of the whole mesh, then one linearized Coulomb-gauge step
U = localize(ParallelTransport(; use_U = true, tree = :flux_adapted_3d), model)
U = coulomb_gauge(model, U)
```

Objective calls expand to

```julia
solve(Problem(objective, model, layout), OptimLBFGS(; kwargs...)).solution
```

Construct a `Problem` explicitly when you need convergence diagnostics, an
iteration trace, timing, or another backend:

```julia
prob = Problem(Variance(), model)
result = solve(
    prob,
    OptimLBFGS(; g_tol = 1e-8, max_iter = 500, store_trace = true);
    warmup = true,
)
U = result.solution
@show result.objective_value result.gradient_norm result.iterations

using Manopt, Manifolds        # activates the WannierManoptExt extension
manopt_result = solve(prob, ManoptLBFGS(; g_tol = 1e-8, max_iter = 500))
```

`show_every=0` keeps a solver quiet. With `OptimLBFGS`, `show_every = n`
prints the spread of the starting point, one line of spread components every
`n` iterations, and the spread of the solution; since `localize` forwards its
keywords to the solver, `localize(model; show_every = 10)` is the usual way to
watch a run. `ManoptLBFGS` prints Manopt's own cost and gradient-norm line
instead. `store_trace` controls whether scalar trace entries are retained,
independently of printing. `warmup=true` performs one untimed value-and-gradient
evaluation before the solver timer starts.

`ParallelTransport` calls expand to [`parallel_transport`](@ref) directly.

!!! note "Manopt.jl backend coverage"
    `ManoptLBFGS` currently implements only the `Variance + ULayout` combination (isolated `max_localize`). Other `(Objective, Layout)` pairs — `XYLayout`, `ProductLayout`, `WLayout` — still require `OptimLBFGS`.

## Migration from the pre-rewrite API

```julia
# before                                   # after
max_localize(model; …)                     localize(model; …)
disentangle(model; …)                      localize(model; …)
disentangle(model, r0, λ; …)               localize(CenteredVariance(r0, λ), model; …)
coopt(sm; λ_spin=1.0, …)                    localize(sm; λ_spin=1.0, …)
constrain_center_coopt(sm, r0, λ; λ_spin, …) localize(CenteredSpinCoupledVariance(r0, λ, λ_spin), sm; …)
opt_rotate(model; …)                            localize(Variance(), model, WLayout(); …)

# Symmetric evaluation formerly selected through the layout constructor:
SymmetricXYLayout(:fullmesh)                    SymmetricXYLayout(); evaluation=FullMeshEvaluation()

get_fg!_disentangle(model)                 fg! = Wannier._optimizer_callback(Problem(Variance(), model))
get_fg!_maxloc(model)                      fg! = Wannier._optimizer_callback(Problem(Variance(), model))
```

The legacy symbol-keyed `LocalizationProblem(:disentangle, …)` / `build_fg!` / `_build_fg_*` / `AbstractLocalizationTerm` / `VarianceTerm` / `CenterConstraintTerm` / `omega(terms, …)` surface no longer exists — every gradient-based driver now routes through `Problem` + `solve`.

## Contents

```@contents
Pages = ["localization.md"]
Depth = 2
```

## Index

```@index
Pages = ["localization.md"]
```

## Entry point

```@autodocs
Modules = [Wannier]
Pages   = ["localization/localize.jl"]
```

For a symmetry-adapted Wannier90 interface, `read_w90_ibz(prefix)` reads the
`.nnkp`, `.isym`, `.ieig`, `.immn`, `.iamn`, and `.win` files and returns a
localization-ready `SymmetricModel`. Exact centers or fixed frozen-band indices
can be supplied as keywords when they are more appropriate than the rounded
projection centers or energy thresholds stored in the interface files.

## Gauge method

```@autodocs
Modules = [Wannier]
Pages   = ["localization/method.jl"]
```

## Objective

```@autodocs
Modules = [Wannier]
Pages   = ["localization/objective.jl"]
```

## Solver

```@autodocs
Modules = [Wannier]
Pages   = ["localization/solver.jl"]
```

## Layouts

```@autodocs
Modules = [Wannier]
Pages   = ["common/layouts.jl"]
```

## Disentanglement helpers

```@autodocs
Modules = [Wannier]
Pages   = ["localization/disentangle.jl"]
```

## Co-optimization (SpinModel)

```@autodocs
Modules = [Wannier]
Pages   = ["spin_model.jl", "localization/coopt.jl", "symmetry/spin.jl"]
```

## Gauge transforms

```@autodocs
Modules = [Wannier]
Pages   = ["localization/gauge.jl"]
```

## Symmetry-adapted (SAWF) localization

Symmetry-constrained localization on the irreducible Brillouin zone composes
with the framework through [`SymmetricModel`](@ref Wannier.SymmetricModel)
and the [`SymmetricXYLayout`](@ref Wannier.SymmetricXYLayout) /
[`SchurLayout`](@ref Wannier.SchurLayout) layouts. The independent
[`FullMeshEvaluation`](@ref Wannier.FullMeshEvaluation) and
[`IBZFactorizedEvaluation`](@ref Wannier.IBZFactorizedEvaluation) strategies
select how the objective is evaluated; see
[Architecture](@ref) for the design. A [`SpinModel`](@ref Wannier.SpinModel)
of two `SymmetricModel`s runs the spin co-optimization objectives on the
IBZ gauges of both channels.

```@autodocs
Modules = [Wannier]
Pages   = ["symmetry/model.jl", "symmetry/localization.jl"]
```

```@docs
Wannier.clean_littlegroup_reps!
Wannier.orbital_reps
Wannier.orbital_reps_mismatch
Wannier.snap_centers
Wannier.wannier_orbits
Wannier.center_covariance_residual
```

## Parallel transport

```@autodocs
Modules = [Wannier]
Pages   = [
    "localization/parallel_transport/parallel_transport.jl",
    "localization/parallel_transport/flux_tree.jl",
    "localization/parallel_transport/contraction.jl",
    "localization/parallel_transport/coulomb_gauge.jl",
    "localization/parallel_transport/constant_rotation.jl",
]
```

## Splitting the Model

```@autodocs
Modules = [Wannier]
Pages   = ["localization/split.jl"]
```
