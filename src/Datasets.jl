"""
A submodule to discover and access the `WannierDatasets` artifacts.

A dataset is just a directory of Wannier90 files, so the only primitive needed
is a path: `dataset"name/prefix"` expands to an absolute path inside the
artifact, which is then handed to whichever reader the calculation needs
(`read_w90`, `read_w90_with_chk`, `read_win`, ...). A directory can hold
several calculations, so the prefix is always spelled out by the caller.
"""
module Datasets

# need this for lazy artifacts
using LazyArtifacts

using Artifacts

# for pretty printing directory tree
using PrintFileTree: printfiletree

export list_datasets, show_dataset, @dataset_str

"""
    list_datasets()

List the names of all available datasets.
"""
function list_datasets()
    artifacts_toml = Artifacts.find_artifacts_toml(@__DIR__)
    artifact_dict = Artifacts.load_artifacts_toml(artifacts_toml)
    return collect(keys(artifact_dict))
end

"""
    show_dataset(name)

Print the directory tree of the dataset `name`, to see which files it contains.
"""
function show_dataset(name)
    return printfiletree(Artifacts.@artifact_str(name))
end

"""
Works like `Artifacts.@artifact_str`, but the `Artifacts.toml` points to the
`Wannier.jl/Artifacts.toml`.

Defined as a new macro to avoid overwriting the original `@artifact_str`.
Cannot directly `export @artifact_str` because it can not locate `Artifacts.toml`.

# Example

```julia
using Wannier.Datasets
dataset"Si2"
dataset"Si2/Si2.win"
```
"""
macro dataset_str(s)
    # `Artifacts.@artifact_str` locates `Artifacts.toml` relative to the file it
    # is expanded in, so it cannot simply be re-exported: expanded at a call
    # site it would look for the caller's `Artifacts.toml`. Evaluating it here,
    # inside `Datasets`, pins the lookup to `Wannier.jl/Artifacts.toml`; the
    # resulting path is spliced into the caller as a literal string.
    return @eval Artifacts.@artifact_str $s

    # For testing purpose, use local files
    # return joinpath(homedir(), "git/WannierDatasets/datasets", s)
end

end
