# # Under the hood: objectives, layouts, and solvers

#=
```@meta
CurrentModule = Wannier
```
=#

#=
Every localization in the previous tutorials was a one-liner:

```julia
U = localize(model)
```

This tutorial opens that box. `localize` is a thin driver over a handful of
composable types, and knowing them lets you swap the functional being
minimized, the parameterization it is minimized over, and the optimizer that
does the minimizing — independently of each other.

The cast:

| Type | Answers |
|---|---|
| [`Model`](@ref Wannier.Model) | *what system?* — lattice, overlaps, gauges, eigenvalues |
| `Objective` | *what is minimized?* — a scalar functional and its gradient |
| [`Problem`](@ref Wannier.Problem) | *this run* — wraps objective + model, and derives the next three |
| `Layout` | *over what variables?* — how the gauge is packed for the optimizer |
| [`SymmetricEvaluation`](@ref Wannier.SymmetricEvaluation) | *evaluated how?* — IBZ-factorized or full-mesh spread of a [`SymmetricModel`](@ref Wannier.SymmetricModel); `nothing` otherwise |
| `Workspace` | *with which scratch?* — buffers the kernels reuse across iterations |
| `Solver` | *by which optimizer?* — backend, tolerances, linesearch |

See the [Architecture](@ref) page for the design rationale behind this split.
=#

# ## Preparation
using Wannier
using Wannier.Datasets

#=
## The Model: data only

A [`Model`](@ref Wannier.Model) is pure input data. It holds no solver state and no scratch
buffers, so the same `Model` is reused across localization runs,
interpolation, and post-processing.
=#
model = read_w90(dataset"Si2_valence/Si2_valence")

#=
Its size is read through accessor functions rather than by poking at fields:
=#
(
    n_bands = n_bands(model),
    n_wannier = n_wannier(model),
    n_kpoints = n_kpoints(model),
    n_bvectors = n_bvectors(model),
    n_atoms = n_atoms(model),
    kgrid = kgrid(model),
)

#=
The matrices themselves are dense, contiguous arrays — not nested vectors of
matrices — which is what keeps the inner kernels fast:
=#
(overlaps = size(model.overlaps), gauges = size(model.gauges), eigenvalues = size(model.eigenvalues))

#=
Here `n_bands == n_wannier`, so this is an *isolated* manifold:
=#
(isisolated = isisolated(model), isentangled = isentangled(model))

#=
## Objectives: what gets minimized

An `Objective` is a scalar functional plus its gradient. The plain
Marzari–Vanderbilt spread is [`MarzariVanderbilt`](@ref Wannier.MarzariVanderbilt):
=#
objective = MarzariVanderbilt()

#=
Wrappers add terms to an objective:

- [`ConstrainedCenters`](@ref Wannier.ConstrainedCenters)`(objective, targets, λ)` — the objective plus
  a penalty pulling WF centers towards `targets`; see the
  [Constraining Wannier function centers](@ref) tutorial.
- [`CoupledSpins`](@ref Wannier.CoupledSpins)`(objective, λ)` — the objective on both spin channels plus
  an ``\uparrow\downarrow`` overlap coupling, on a [`SpinModel`](@ref Wannier.SpinModel).
- `CoupledSpins(ConstrainedCenters(MarzariVanderbilt(), targets, λc), λ)` — both of the above.

Each functional is still a concrete type that hand-orders its own fused
value-and-gradient sweep; a wrapper only adds its term.

## Problem: one run

A [`Problem`](@ref Wannier.Problem) wraps an objective and a model into one run. Those two are
all you pass; construction derives the other three pieces from them — the
layout, the evaluation strategy, and the workspace — in that order, since
each depends on the ones before it:
=#
prob = Problem(model, objective)

#=
Unlike the `Model`, a `Problem` is ephemeral — build it, solve it, drop it.
The rest of this section goes through its derived fields.

### Layout: what the optimizer actually varies

The gauge `U` is not always the thing handed to the optimizer. A `Layout`
owns the packing, and which one an objective needs depends on the manifold.
`Problem` asks [`default_layout`](@ref Wannier.default_layout): for an isolated manifold the
variables are the gauge itself (`ULayout`, above). For an entangled manifold
the disentanglement introduces a second block, and the variables become a
compact vector of full `X` and active `Y` blocks (`XYLayout`):
=#
model_entangled = read_w90(dataset"Si2/Si2")
(isentangled = isentangled(model_entangled), layout = Problem(model_entangled, objective).layout)

#=
Layouts also own frozen-band masking and the construction of the matrix
manifold that the optimizer moves on — no other part of the code applies a
frozen mask or assembles a `Stiefel` product by hand.

You can override the layout when you want something other than the default:

```julia
Problem(model, objective, WLayout())   # optimize a single rotation matrix W
```

### Evaluation: how the objective is computed

The `evaluation` is `nothing` here, because a plain `Model` leaves nothing to
choose: its gauge lives on the full mesh, and the spread is summed over that
mesh directly. A [`SymmetricModel`](@ref Wannier.SymmetricModel) is different. Its gauge lives only at
the irreducible kpoints, and the rest of the mesh is reached through the
symmetry operations, so the same spread can be computed in two ways. A
[`SymmetricEvaluation`](@ref Wannier.SymmetricEvaluation) picks one, independently of the layout:
[`IBZEvaluation`](@ref Wannier.IBZEvaluation) (the default) stays on the irreducible kpoints and
accounts for the rest of the mesh through the reconstruction identities, while
[`FBZEvaluation`](@ref Wannier.FBZEvaluation) reconstructs the full-mesh gauge and evaluates the
ordinary spread there, as the reference implementation.

### Workspace: scratch for one run

The `workspace` is what a `Problem` adds beyond its inputs. Its concrete
type follows from the model and the evaluation: a plain `Model` gets a
`FullMeshWorkspace`, a `SymmetricModel` a `SymmetricFullMeshWorkspace` or an
`IBZFactorizedWorkspace`, and a `SpinModel` a `SpinWorkspace` pairing one per
channel. Its display gives that type and the memory it holds:
=#
ws = prob.workspace

#=
For a `FullMeshWorkspace` that memory is the buffers every spread kernel
shares: the products `MU` = ``M U`` and `Mt` = ``\tilde M = U^\dagger M U`` at
every ``(k, b)``, the gradient `GU` = ``\partial\Omega / \partial U^*`` in
gauge coordinates, the assembled gauge `U`, and the WF centers. They are sized
once, when the `Problem` is built, for the layout and evaluation chosen above:
=#
(MU = size(ws.MU), Mt = size(ws.Mt), GU = size(ws.GU), U = size(ws.U))

#=
Every optimizer iteration overwrites them in place, so the large
per-``k``-point arrays are never reallocated. Two consequences:

- After `solve`, the workspace holds whatever gauge the optimizer evaluated
  last, which may be a rejected line-search trial point. Read the answer from
  the result, whose `solution` never aliases the workspace.
- A `Problem` is scratch for one run at a time: to localize in parallel, build
  one `Problem` per task rather than sharing one.

## Solvers: which optimizer, and how hard

The solver is a separate object carrying the backend choice, tolerances,
iteration limits, linesearch, and history size:
=#
solver = OptimLBFGS(; max_iter = 4, g_tol = 1.0e-6)

# Keep a copy of the starting gauge, so we can see what `solve` touches:
gauges_before = copy(model.gauges);

# [`solve`](@ref Wannier.solve) runs it and returns diagnostics together with the solution:
result = solve(prob, solver);
U = result.solution;

# The spread went down,
spread(model, U)

# versus the initial gauge,
spread(model)

#=
and — worth emphasizing — `solve` did **not** touch the model you passed in.
The model still holds the gauge it started with:
=#
model.gauges == gauges_before

#=
That is why `Model` is safe to reuse: nothing that optimizes it mutates it.
Assign the result back explicitly when you do want to keep it, with `.=`
since `Model` is immutable:

```julia
model.gauges .= U
```

## Putting it together

`localize` is exactly the composition of the above, except that it reports
its progress by default (`show_every = 10`) while `OptimLBFGS` is quiet:

```julia
localize(model, obj; kwargs...)  ==  solve(Problem(model, obj), OptimLBFGS(; show_every = 10, kwargs...)).solution
```

so these two are the same computation:
=#
U_driver = localize(model; max_iter = 4, g_tol = 1.0e-6)
U_manual = solve(Problem(model, MarzariVanderbilt()), OptimLBFGS(; max_iter = 4, g_tol = 1.0e-6)).solution
U_driver ≈ U_manual

#=
Reach for the explicit form when you want to hold a `Problem` across several
solver settings, or to drive a non-default backend.

## Swapping the layout: rotation-only optimization

Passing a layout explicitly changes what is optimized without changing the
functional. `WLayout` optimizes a single rotation matrix ``W`` shared by all
``k``-points, rather than an independent gauge at every ``k``-point:
=#
W = localize(model, MarzariVanderbilt(), WLayout(); max_iter = 4)

#=
So the result is one small ``n_{\textrm{wann}} \times n_{\textrm{wann}}``
matrix instead of one gauge per ``k``-point.
=#
size(W)

#=
Fold it into a gauge with `merge_gauge`:
=#
spread(model, merge_gauge(model.gauges, W))

#=
For this dataset the spread barely moves: the projections are already at a
rotation optimum, so the best global `W` is essentially the identity — notice
how small the gradient norm was at iteration 0 above. Rotation-only
optimization earns its keep after a disentanglement, where the ``k``-point
gauges are converged but the overall orbital mixing is not.
=#

#=
## Swapping the solver: alternative backends

[`OptimLBFGS`](@ref Wannier.OptimLBFGS) (Optim.jl) is the default and covers every objective and
layout. A second backend, [`ManoptLBFGS`](@ref Wannier.ManoptLBFGS), is available as a package
extension built on Manopt.jl and Manifolds.jl:

```julia
using Manopt, Manifolds        # activates the extension
U = solve(Problem(model, MarzariVanderbilt()), ManoptLBFGS(; g_tol = 1e-8, max_iter = 500)).solution
```

It currently implements the `MarzariVanderbilt` + `ULayout` combination; the other
combinations still need `OptimLBFGS`. Because both backends drive the same
gradient code, the results agree to optimizer tolerance.

## Not everything is an optimization

[`ParallelTransport`](@ref Wannier.ParallelTransport) constructs a smooth gauge directly — there
is no scalar functional, no `Problem`, and no solver involved. It rides the
same `localize` entry point as a separate dispatch path:

```julia
U = localize(model, ParallelTransport())
```

See the
[parallel transport tutorial](@ref "Parallel transport for Wannierization of MoS2 top valence band")
for what it does and when to prefer it.

## Where to go next

- [Architecture](@ref) — how these types relate, and the extension points for
  adding your own objective, layout, or solver backend.
- [Localization](@ref) — the full API reference for everything used here.
=#
