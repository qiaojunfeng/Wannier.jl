# Benchmark performance

## Usage

From the repository root, instantiate the benchmark environment once:

```bash
julia --project=benchmark -e 'using Pkg; Pkg.instantiate()'
```

Run the complete package benchmark suite with the reproducible single-threaded
configuration used by `PkgBenchmark`:

```bash
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
    julia --project=benchmark benchmark/runbenchmarks.jl
```

The interpolation group can be run directly, either single-threaded or in a
representative four-thread configuration while keeping BLAS single-threaded to
avoid nested oversubscription:

```bash
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --project=benchmark -e \
    'using BenchmarkTools; include("benchmark/benchmarks.jl"); run(SUITE["interpolation"])'

JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 julia --project=benchmark -e \
    'using BenchmarkTools; include("benchmark/benchmarks.jl"); run(SUITE["interpolation"])'
```

`SUITE["interpolation"]["band energy"]` contains source-mesh, 256-point path,
and ``32^3`` dense-grid Hamiltonian-only workloads for both correctness and
performance tracking. The `band-energy stages` subgroup separates phase
construction, the Fourier sum, and diagonalization. The remaining groups
compare combined observable requests with independent calls.

## Paper benchmark: Ge₄Ru₄ localization

`paper_ge4ru4.jl` is a standalone script, not part of `SUITE`: it takes several
minutes and uses multithreaded BLAS. It times the objective-and-gradient call
and 100 L-BFGS iterations (the windowed spread criterion disabled) for
ordinary MLWF and the three SAWF paths of the Ge₄Ru₄ example
(`docs/literate/examples/sawf_ge4ru4.jl`), and writes the minimum and median
of each BenchmarkTools.jl trial, the final spread, iteration count and real
parameter count to a CSV file:

```bash
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=8 \
    julia --project=benchmark benchmark/paper_ge4ru4.jl paper_ge4ru4.csv
```

`@benchmark` runs each call once untimed before sampling, so compilation and
other first-call costs are excluded; the objective-and-gradient trial samples
for 10 s, the solver trial takes 5 samples. `LocalizationResult.elapsed_seconds`
includes compilation in a fresh session and is not a benchmark.

Inspired by <https://github.com/JuliaFolds/Transducers.jl/tree/master/benchmark>.
