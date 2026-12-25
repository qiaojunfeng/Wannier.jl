# Examples

```@meta
CurrentModule = Wannier
```

Start with silicon to learn the basic workflow, or choose a group to browse
examples by calculation. Each example includes Julia code and a notebook.

```@raw html
<script setup>
import ExampleIndex from '../components/ExampleIndex.vue'
</script>

<ExampleIndex />
```

For background on the Quantum ESPRESSO and Wannier90 workflow, see the
[Wannier90 tutorials](https://github.com/wannier-developers/wannier-tutorials).

!!! warning

    In this repo, the convergence parameters (kpoint sampling, ...) when generating
    the input files (e.g., `amn`/`mmn`/`eig`/...) are quite loose!
    This is on purpose to reduce storage size and save computational time.
    Thus, it is expected that the band interpolation might have some defects.

    In real applications, one should always run calculations with production-quality
    convergence parameters for high-quality band interpolations.

## WannierDatasets

Throughout the examples, we need to load input files to construct `Model`s for
Wannierizations.
Often, preparing these input files requires density-functional-theory
calculations which can be time-consuming, and distracting ourselves from
the main purpose of Wannierizations and Wannier interpolations.

Julia has a convenient [`artifact`](https://pkgdocs.julialang.org/v1/artifacts/)
system allowing us to load binaries or data files easily in Julia script or REPL,
without the need of manually downloading and placing them in the right folder.

In `Wannier.jl`, we use such system to load our pre-computed
[`WannierDatasets`](https://huggingface.co/datasets/atomology/WannierDatasets), which
contains some typical materials, e.g., silicon, copper, graphene, etc.
This allows easy loading of input files and construct Wannier functions hassle-free.

The `Wannier.Datasets` submodule provides several functions to help inspect and
load the datasets.
First, we need to `using` the submodule to bring the functions into scope

```@repl intro_datasets
using Wannier.Datasets
```

List all available datasets by

```@repl intro_datasets
list_datasets()
```

A dataset is just a folder of Wannier90 files; inspect its contents by

```@repl intro_datasets
show_dataset("Si2")
```

The `dataset` string macro turns a path inside a dataset into an absolute path
on disk, and that is all it does

```@repl intro_datasets
dataset"Si2/Si2.win"
```

so you hand it to whichever reader you need, exactly as you would for your own
files

```@repl intro_datasets
readlines(dataset"Si2/Si2.win")
```

In particular, a `Wannier.jl` [`Model`](@ref) is constructed by passing the
seedname of a calculation to [`read_w90`](@ref)

```@repl intro_datasets
model = read_w90(dataset"Si2/Si2")
```

A folder often holds several calculations (a coarse and a dense mesh, the
Wannier90 outputs under `outputs/`, ...), which is why the seedname is always
spelled out rather than inferred from the folder name.
