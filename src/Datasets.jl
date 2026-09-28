"""
A submodule to discover and access the `WannierDatasets` artifacts.

A dataset is just a directory of Wannier90 files, so the only primitive needed
is a path: `dataset"name/prefix"` expands to an absolute path inside the
artifact, which is then handed to whichever reader the calculation needs
(`read_w90`, `read_win`, ...). A directory can hold
several calculations, so the prefix is always spelled out by the caller.

Setting the environment variable `WANNIER_DATASETS_DIR` to a local checkout of
the datasets, e.g. `WannierDatasets/datasets`, resolves every dataset there
instead of in the artifacts, so a dataset can be edited and tested without
rebuilding its tarball. This is for development only: an artifact holds just the
git-tracked files of its folder, without `inputs/`, so a release still needs
the artifact built and tested.
"""
module Datasets

# need this for lazy artifacts
using LazyArtifacts

using Artifacts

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
    show_dataset(name; maxfiles = 30)

Print the directory tree of the dataset `name`, to see which files it contains.

At most `maxfiles` entries of each directory are listed; the rest are
summarized on one line. The default is large enough to list every dataset in
full except the `UNK` folders of wavefunction datasets, which hold hundreds of
files. The trailing count always reports the whole tree, listed or not.
"""
function show_dataset(name; maxfiles = 30)
    root = dataset_path(name)
    println(name)
    _print_tree(root, ""; maxfiles)
    n_dirs, n_files = _count_tree(root)
    dirs = n_dirs == 1 ? "directory" : "directories"
    files = n_files == 1 ? "file" : "files"
    println("\n$n_dirs $dirs, $n_files $files")
    return nothing
end

"""Entries of `dir` in listing order, excluding hidden ones."""
_entries(dir) = filter(!startswith("."), readdir(dir))

"""Recursively count the directories and files under `dir`."""
function _count_tree(dir)
    n_dirs = n_files = 0
    for entry in _entries(dir)
        path = joinpath(dir, entry)
        if isdir(path)
            sub_dirs, sub_files = _count_tree(path)
            n_dirs += 1 + sub_dirs
            n_files += sub_files
        else
            n_files += 1
        end
    end
    return n_dirs, n_files
end

"""
Print the contents of `dir` as a tree, each line indented by `prefix`, listing
at most `maxfiles` entries per directory.
"""
function _print_tree(dir, prefix; maxfiles)
    entries = _entries(dir)
    n_shown = min(length(entries), maxfiles)
    truncated = length(entries) > n_shown

    for (i, entry) in enumerate(entries[1:n_shown])
        # the last printed line of this directory carries the closing corner
        is_last = i == n_shown && !truncated
        path = joinpath(dir, entry)
        println(prefix, is_last ? "└── " : "├── ", entry, isdir(path) ? "/" : "")
        if isdir(path)
            _print_tree(path, prefix * (is_last ? "    " : "│   "); maxfiles)
        end
    end

    if truncated
        println(prefix, "└── … ", length(entries) - n_shown, " more entries")
    end
    return nothing
end

"""
    dataset_path(name)

Absolute path of `name` (`"Si2"`, `"Si2/Si2.win"`, or a file prefix like
`"Si2/Si2"`): inside the local directory
`ENV["WANNIER_DATASETS_DIR"]` when that is set and non-empty, otherwise inside
the artifact of `Wannier.jl/Artifacts.toml`, downloaded on first use.
"""
function dataset_path(name::AbstractString)
    root = get(ENV, "WANNIER_DATASETS_DIR", "")
    if isempty(root)
        # `Artifacts.@artifact_str` finds its `Artifacts.toml` from
        # `__source__.file`; `@eval` resolves it against this file, not the caller's
        return @eval Artifacts.@artifact_str $name
    end
    # only the dataset folder must exist: `name` may be a file prefix like "Si2/Si2"
    folder = first(splitpath(name))
    isdir(joinpath(root, folder)) ||
        throw(ArgumentError("dataset $folder not found under WANNIER_DATASETS_DIR = $root"))
    return joinpath(root, name)
end

"""
Works like `Artifacts.@artifact_str`, but the `Artifacts.toml` points to the
`Wannier.jl/Artifacts.toml`; see [`dataset_path`](@ref), which it calls.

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
    # resolved when the code runs, so `WANNIER_DATASETS_DIR` also applies to
    # code compiled before it was set
    return :($dataset_path($s))
end

end
