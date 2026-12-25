# Documentation

Documenter processes the Markdown in `src/` and the Julia docstrings.
Literate generates the example pages, notebooks and scripts from
`literate/examples/`. Edit the Julia sources, such as
[`maximal_localization.jl`](literate/examples/maximal_localization.jl)
and [`band_structure.jl`](literate/examples/band_structure.jl).
Only the [example index](src/examples/index.md) is handwritten in
`src/examples/`.

## Local preview

From the repository root, run

```sh
julia --project -e 'using Pkg; Pkg.instantiate()'
DOCS_EXAMPLES=maximal_localization julia --project=docs docs/make.jl
cd docs
npm run docs:preview
```

Open <http://127.0.0.1:4173/>. Omit `DOCS_EXAMPLES` to execute every example,
supply comma-separated example names to run a subset, or set it to
`none` to preview the layout without running any examples.

DocumenterVitepress uses its bundled Node.js on Linux and macOS to install
the npm dependencies and build the site. The preview command requires npm
on your PATH. On Windows, run `npm install` and `npm run docs:build` from
`docs/` before previewing. Re-run the Julia step after changing sources.
Generated Markdown lives in `docs/build/.documenter/` and the local site
in `docs/build/1/`.

## Publishing

The Documentation workflow executes all examples. Pull requests build
the site under the `/dev/` base URL without publishing. Pushes to `main`
publish to <https://wannierjl.org/dev/>. Release tags build separate sites
for the full release tag and applicable version aliases, including `/stable/`
for the newest release. The build lists those paths in `docs/build/bases.txt`
in the same order as the numbered output directories.
