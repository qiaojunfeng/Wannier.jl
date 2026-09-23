# # Disentanglement of entangled manifold

#=
```@meta
CurrentModule = Wannier
```
=#

#=
In this tutorial, we will run the disentanglement algorithm on
the silicon valence + conduction bands.
=#

# ## Preparation
# Load the package
using Wannier
using Wannier.Datasets

#=
## Model construction

We load a pre-computed dataset
=#
model = read_w90(dataset"Si2/Si2")

#=
!!! tip

    [`read_w90`](@ref) parses the `win` file and sets the frozen window for the
    `Model` according to its `dis_froz_min` and `dis_froz_max` parameters.
    However, you can also change these parameters by calling the
    [`set_frozen_win!`](@ref) function.
=#

#=
## Disentanglement and maximal localization

The [`localize`](@ref) function disentangles and maximally localizes the spread
functional, and returns the final gauge matrices `U`. Here we call
[`solve`](@ref), which `localize` wraps, to also keep the spread history in
`result.trace`,
=#
result = solve(Problem(Variance(), model); store_trace = true)
U = result.solution;

# The initial spreads are
spread(model)

# The final spreads are
spread(model, U)

#=
It seems contradictory that the final spread is larger than the initial spread.
However, the optimization does not start from the initial gauge itself: the
frozen window first forces the states inside it into the Wannier subspace,
which raises the spread. That starting spread is the first trace entry,
=#
result.trace[1].objective_value

#=
Compared with it, the minimization decreases the spread to a large extent.

!!! note

    See keyword arguments of [`localize`](@ref) for convergence thresholds.
    Pass `show_every = n` to print every `n`th iteration while it runs.
=#

#=
## Save the new gauge

Again, we can save the new gauge to an `amn` file,
=#
write_amn("si2.dis.amn", U)

#=
Great! Now you have finished the disentanglement tutorial.

As you may have noticed, the workflow is identical to the previous tutorial —
the same [`localize`](@ref) function drives both the isolated and entangled
cases. Internally it picks a [`ULayout`](@ref) layout when the model has no
frozen/disentangled bands and an [`XYLayout`](@ref) layout when it does; the
caller does not have to distinguish.
=#
