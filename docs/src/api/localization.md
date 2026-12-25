# Localization

`localize(...)` has two independent dispatch paths that share no supertype:

- **Gradient-based** — pass a concrete [`Objective`](@ref) (`MarzariVanderbilt`, wrapped as needed in `ConstrainedCenters` or `CoupledSpins`). `Objective` is a scalar functional (mathematical); the call bundles `(objective, model, layout, evaluation, workspace)` into a [`Problem`](@ref) and hands it to [`solve`](@ref) with an [`Solver`](@ref Wannier.Solver) backend (`OptimLBFGS` by default; additional backends like `Manopt.jl` plug in here). `Layout` (`ULayout`, `XYLayout`, `ProductLayout`, `WLayout`) implements the gauge parameterization and variable packing. For a `SymmetricModel`, `evaluation` independently selects full-mesh or IBZ-factorized objective evaluation.
- **Closed-form** — pass a [`ParallelTransport`](@ref). This routes through [`parallel_transport`](@ref) directly; there is no functional, no `Problem`, no solver.

`Objective` and `ParallelTransport` live at different abstraction levels (a scalar functional versus a whole gauge-construction recipe), so there is no common ancestor. `localize` just dispatches on whichever the caller hands in.

See [Architecture](@ref) for how these types fit together and where to plug in when extending them.

## Quick start

```julia
using Wannier

model = read_w90(dataset"Si2/Si2")              # or any other Model constructor

# Everyday entry point — single polymorphic driver.
U = localize(model)                             # → MarzariVanderbilt + auto-picked layout
U = localize(model, max_iter = 500, g_tol = 1e-8)

# With a WF-center penalty
U = localize(model, ConstrainedCenters(MarzariVanderbilt(), r0, λ))

# Co-optimization of spin-polarized WFs on a SpinModel
U_up, U_dn = localize(sm; λ_spin = 1.0)

# Rotation-only refinement (single W matrix)
W = localize(model, MarzariVanderbilt(), WLayout())

# Symmetry-constrained localization: choose parameterization and evaluation independently;
# the result is the IBZ gauge, expanded on the full mesh by reconstruct_gauges
U_ibz = localize(
    symmetric_model, MarzariVanderbilt(), SymmetricXYLayout();
    evaluation = IBZEvaluation(),
)
U_fbz = reconstruct_gauges(U_ibz, symmetric_model.constraint)

# Closed-form parallel-transport construction (no solver, no scalar functional)
U = localize(model, ParallelTransport())
U = localize(model, ParallelTransport(; initial_frame = :model, log_interp = true))
# flux-adapted transport tree of the whole mesh, then one linearized Coulomb-gauge step
U = localize(model, ParallelTransport(; initial_frame = :model, tree = :flux_adapted_3d))
U = coulomb_gauge(model, U)
```

For parallel transport, `initial_frame = :identity` (the default) starts
from the Bloch basis at the first k-point of the tree. Use
`initial_frame = :model` to take the frame there from `model.gauges`.
The tree determines which k-point comes first.

Objective calls expand to

```julia
solve(Problem(model, objective, layout), OptimLBFGS(; kwargs...)).solution
```

Construct a `Problem` explicitly when you need convergence diagnostics, an
iteration trace, timing, or another backend:

```julia
prob = Problem(model, MarzariVanderbilt())
result = solve(
    prob,
    OptimLBFGS(; g_tol = 1e-8, max_iter = 500, store_trace = true),
)
U = result.solution
@show result.objective_value result.gradient_norm result.iterations

using Manopt, Manifolds        # activates the WannierManoptExt extension
manopt_result = solve(prob, ManoptLBFGS(; g_tol = 1e-8, max_iter = 500))
```

To benchmark the objective, compare evaluation strategies, or drive another
optimizer, evaluate it directly at the optimizer variables with
[`objective_and_gradient!`](@ref). The variables `x` are in the native format
of the layout, so build them with [`initial_variables`](@ref) and use them
only with the `Problem` they came from:

```julia
x = initial_variables(prob)
G = similar(x)
Ω = objective_and_gradient!(G, prob, x)          # value, gradient into G
Ω = objective_and_gradient!(nothing, prob, x)    # value only
```

`show_every=0` keeps a solver quiet, and is the default of the solvers. With
`OptimLBFGS`, `show_every = n` prints the spread of the initial gauge, one line
of spread components every `n` iterations and at the last one, and the spread
of the solution. Since a run can take minutes, `localize` defaults to
`show_every = 10`; pass `show_every = 0` to call it quietly, e.g. from library
code. `ManoptLBFGS` prints Manopt's own cost and gradient-norm line
instead. Since `localize` returns only the solution, it reports a run that
stopped without converging (e.g. at `max_iter`) with `@warn`; `solve` stays
silent and returns `converged` and `termination_reason` in the result.
`store_trace` controls whether scalar trace entries are retained,
independently of printing. `result.objective_calls` and
`result.gradient_calls` count the evaluations the optimizer requested, which
the line search makes more numerous than the iterations.
`result.elapsed_seconds` includes compilation in a fresh session; benchmark
with BenchmarkTools.jl instead (see `benchmark/`).

`ParallelTransport` calls expand to [`parallel_transport`](@ref) directly.

!!! note "Manopt.jl backend coverage"
    `ManoptLBFGS` currently implements only the `MarzariVanderbilt + ULayout` combination (isolated `max_localize`). Other `(Objective, Layout)` pairs — `XYLayout`, `ProductLayout`, `WLayout` — still require `OptimLBFGS`.

## Migration from the pre-rewrite API

```julia
# before                                   # after
max_localize(model; …)                     localize(model; …)
disentangle(model; …)                      localize(model; …)
disentangle(model, r0, λ; …)               localize(model, ConstrainedCenters(MarzariVanderbilt(), r0, λ); …)
coopt(sm; λ_spin=1.0, …)                    localize(sm; λ_spin=1.0, …)
constrain_center_coopt(sm, r0, λ; λ_spin, …) localize(sm, CoupledSpins(ConstrainedCenters(MarzariVanderbilt(), r0, λ), λ_spin); …)
opt_rotate(model; …)                            localize(model, MarzariVanderbilt(), WLayout(); …)

# Symmetric evaluation formerly selected through the layout constructor:
SymmetricXYLayout(:fullmesh)                    SymmetricXYLayout(); evaluation=FBZEvaluation()

get_fg!_disentangle(model)                 prob = Problem(model, MarzariVanderbilt())
get_fg!_maxloc(model)                      Ω = objective_and_gradient!(G, prob, x)

# The breakdown of an objective at a gauge; spread(model, U) is the MV spread alone:
spread(model, obj, U)                      evaluate(model, obj, U)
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

## Objective

The chord functionals, [`Frechet`](@ref) and [`StengelSpaldin`](@ref), have
their own page: [Chord functionals](@ref).

```@autodocs
Modules = [Wannier]
Pages   = ["localization/objective.jl", "localization/quartic.jl", "localization/subspace_angles.jl"]
```

## Solver

```@autodocs
Modules = [Wannier]
Pages   = ["localization/solver.jl"]
```

## Layouts

```@autodocs
Modules = [Wannier]
Pages   = ["localization/layouts.jl"]
```

## Disentanglement helpers

```@autodocs
Modules = [Wannier]
Pages   = ["models/disentanglement.jl"]
```

## Co-optimization (SpinModel)

```@autodocs
Modules = [Wannier]
Pages   = ["models/spin_model.jl", "localization/spin_overlap.jl", "localization/symmetric/spin.jl"]
```

## Gauges

```@autodocs
Modules = [Wannier]
Pages   = ["models/gauge.jl"]
```

## Symmetry-adapted localization and parallel transport

The symmetry-constrained (SAWF) machinery — `SymmetricModel`, its layouts and
evaluations, `wannier_feasibility`, the orbital representations — is documented
on [Symmetry-adapted localization](symmetry.md), and the closed-form
transport gauges on [Parallel transport](parallel_transport.md).

## Splitting the Model

```@autodocs
Modules = [Wannier]
Pages   = ["localization/split.jl"]
```
