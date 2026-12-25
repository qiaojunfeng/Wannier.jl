# Documentation

## Writing

The documentation is written in Markdown, then processed by `Documenter.jl`.

### Examples

1. The examples are written as Julia scripts, in folder `literate/examples/`
2. The scripts are processed by `Literate.jl`, converted to
    - Markdown
    - Jupyter notebook
    - Julia script without comments
3. The Markdowns are processed by `Documenter.jl` to generate HTMLs

The quickest starting point is looking at existing examples,
e.g. [`maximal_localization.jl`](literate/examples/maximal_localization.jl),
or [`band_structure.jl`](literate/examples/band_structure.jl) for plotting with `CairoMakie`.

## Local VitePress prototype

This branch renders Documenter Markdown with DocumenterVitepress and
VitePress. It has no deployment step. From the repository root, with Julia
and Node.js installed, run

```sh
julia --project -e 'using Pkg; Pkg.instantiate()'
DOCS_EXAMPLES=maximal_localization julia --project=docs docs/make.jl
cd docs
npm install
npm run docs:build
npm run docs:preview
```

Open <http://127.0.0.1:4173/>. Omit `DOCS_EXAMPLES` to execute every example
or set it to `none` to preview the layout without running any examples.
The Julia step regenerates `build/.documenter` from `src`. Run it again
after editing the source pages or theme. The npm build stages notebooks,
scripts and the Pluto export, then renders the site in `build/1`.
