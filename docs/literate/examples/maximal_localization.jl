# # Maximal localization of isolated manifold

#=
```@meta
CurrentModule = Wannier
```
=#

#=
In the first tutorial, we maximally localize the spread of silicon valence bands
to construct maximally localized Wannier functions (MLWFs) for an isolated manifold.

In general, a Wannierization of a material consists of the following steps:

1. Compute the initial guess, the overlap matrices, and the engery eigenvalues
    from a density function theory (DFT) calculation
    - These files, following wannier90's convention, are called
        `amn`, `mmn`, and `eig`, respectively. In addition, wannier90 defines
        a `win` file containing some input parameters, e.g., the crystal structure.
    - We have pre-computed them using Quantum ESPRESSO (QE) code, and the
        results are stored hosted in
        [WannierDatasets](https://huggingface.co/datasets/atomology/WannierDatasets) repo.
        For more details, please refer to [WannierDatasets](@ref) section.
2. Construct a `Wannier.jl` [`Model`](@ref), by reading the `win`, `amn`, `mmn`,
    and `eig` files
3. Run `Wannier.jl` [`localize`](@ref) on the `Model` to minimize the spread
4. Store the maximal-localized gauge matrices
=#

# ## Preparation
# Load the package
using Wannier
using Wannier.Datasets
#=
The `Wannier` package contains functions for Wannierization and Wannier
interpolation.
In addition, we also provide a submodule `Wannier.Datasets`, which gives us
access to pre-computed datasets, so that we don't need to run time-consuming
DFT calculations to obtain the `amn`/`mmn`/`eig` files.

## The dataset

A dataset is just a folder of wannier90 files. Here is what the silicon
valence dataset holds:
=#
show_dataset("Si2_valence"; maxfiles = 6)

#=
!!! note

    Each folder is listed up to `maxfiles` entries -- six of them here -- and
    the rest are summarized on one line. This particular dataset ships 216 `UNK`
    wavefunction files, which would otherwise bury everything else; most
    datasets are listed in full without passing `maxfiles` at all.

The `dataset`-string gives the path of that folder on disk,
=#
dataset"Si2_valence"

#=
!!! tip

    Julia's [artifact system](https://pkgdocs.julialang.org/v1/artifacts/) will
    automatically download the dataset from the
    [WannierDatasets](https://huggingface.co/datasets/atomology/WannierDatasets) repo and
    place it under the folder `~/.julia/artifacts/`.

The same string addresses the files inside that folder, so we can read any of
them directly -- here the first five lines of the `win` file,
=#
open(dataset"Si2_valence/Si2_valence.win") do io
    for i in 1:5
        println(readline(io))
    end
end

#=
!!! tip

    Here we are using four bond-centered ``s`` orbitals as initial projections,
    see [Localization with center penalty](@ref) in the
    [Constraining Wannier function centers](@ref) tutorial for how to compute
    the bond center coordinates.

## Model construction

Now we can build a [`Model`](@ref), by handing the `seedname` of the
calculation to the [`read_w90`](@ref) function,
=#
model = read_w90(dataset"Si2_valence/Si2_valence")

#=
The path spells `Si2_valence` twice: the first is the dataset folder, the
second the seedname (wannier90's term for the common prefix of
`Si2_valence.win`, `Si2_valence.amn`, and so on) of the files inside it.
[`read_w90`](@ref) reads those four files and returns a [`Model`](@ref) that
stores the matrices and parameters of the Wannierization.
=#

#=
## Maximal localization

Maximal localization can be easily achieved by calling the
[`localize`](@ref) function, which returns the maximally-localized gauge
matrices `U`. It prints the spread every 10 iterations and at the last one,
bracketed by the full spread of the initial gauge and of the solution;
`show_every = 2` prints every 2 iterations instead (and `show_every = 0`
nothing),
=#
U = localize(model; show_every = 2);
#=
Here we append a semicolon `;` to suppress the printing of the content of `U`,
which are many complex numbers; the progress report is still printed.

Since we have very good initial guess, the spreads only decrease a little bit.
The spread of any gauge can also be computed directly, e.g. `spread(model)` for
the gauge stored in the model, or `spread(model, U)` for the optimized one.

!!! note

    The convergence thresholds are the keyword arguments of
    [`localize`](@ref) (see [`OptimLBFGS`](@ref)): by default the run stops
    when the spread changes by less than `spread_tol = 1e-6` Å² on
    `spread_window = 5` consecutive iterations, or when the gradient norm
    drops below `g_tol = 1e-5`, within `max_iter = 1000` iterations. The
    result reports which criterion fired in `termination_reason`; a run
    that hit the iteration cap or a failed line search is not converged.
    Stricter thresholds lower the spread a little further at a
    disproportionate cost in iterations.
=#

#=
## Save the new gauge

You can assign the new gauge back to the `Model` by
=#
model.gauges .= U;
#=
!!! tip

    You need to use `.=` to assign the `U` to the `model`,  because the `model`
    is an immutable Julia `struct`, so the field itself cannot be rebound —
    i.e., `model.gauges = U` is not allowed, you have to mutate in place.

Or save the new gauge to an `amn` file, which can be loaded again in
`Wannier.jl`, or used as an initial guess in wannier90.
=#
write_amn("Si2.maxloc.amn", U)

#=
Voilà! We have finished the first tutorial! 🎉🎉🎉
=#
