# Performance

## Threads

Localization runs on Julia's threads. Start Julia with as many threads as the
machine has physical cores:

```bash
julia -t 16
```

or set `JULIA_NUM_THREADS=16` in the environment, which also reaches the
`wannier` command line:

```bash
JULIA_NUM_THREADS=16 wannier localize si2
```

The spread and its gradient, the gauge layouts and the manifold operations of
the optimizer are split over the kpoints, one contiguous block of kpoints per
thread, for every objective, on a [`Model`](@ref Wannier.Model) and on a
[`SymmetricModel`](@ref) alike. On a 48-core node, 30 iterations of a
729-kpoint silicon model (40 bands, 18 Wannier functions) take 6.2 s with
`-t 48` against 18 s with `-t 1`; one evaluation of a model with 200 bands,
100 Wannier functions and 1000 kpoints is 12× faster.
Threads pay off even on a mesh with fewer kpoints than threads, so there is no
reason to start with `-t 1`.

The result does not depend on the thread count: every sum over kpoints is
taken in kpoint order whatever the split, so `-t 1` and `-t 48` give the same
numbers to the last bit.

### Hyperthreads

Use at most one thread per physical core. Hyperthreads (two logical CPUs on
one core) share the core's floating-point units and make each thread slower.
`lscpu -e` lists the logical CPUs with their `CORE`; `nproc` counts logical
CPUs, hyperthreads included.

### BLAS

With one thread, BLAS runs multithreaded as before. With several, each
thread multiplies matrices of its own kpoints, so Wannier.jl sets BLAS to one
thread for the duration of a localization and restores the previous setting
afterwards. The setting is global to the process: localizations running
concurrently in one Julia process share it.

[MKL.jl](https://github.com/JuliaLinearAlgebra/MKL.jl) (`using MKL` before
`using Wannier`) was 11–14% faster than the default OpenBLAS on an Intel node.
Do not set `OMP_PROC_BIND` or `OMP_PLACES` together with Julia threads: with
MKL they made the evaluation 5–100× slower, most likely by binding the BLAS
calls of every Julia thread to the same core.

## Pinning threads to cores

The operating system may move threads between cores, or place two of them on
the hyperthreads of one core. Pinning each thread to its own core avoids that.
It made one large evaluation (200 bands, 100 Wannier functions, 1000 kpoints)
up to 1.9× faster on a two-socket node, and made no measurable difference to
the localization of the Si2_3d and TiO2 datasets. Wannier.jl does not pin
threads itself; on Linux:

- `JULIA_EXCLUSIVE=1` pins thread `i` to logical CPU `i - 1`, with no package.
  This is right when CPUs `0…N-1` are distinct physical cores, as `lscpu -e`
  shows on most Linux machines (the hyperthreads come last):

  ```bash
  JULIA_EXCLUSIVE=1 julia -t 16
  ```

- [ThreadPinning.jl](https://github.com/carstenbauer/ThreadPinning.jl), from
  your own environment, pins to physical cores whatever their numbering:

  ```julia
  using ThreadPinning
  pinthreads(:cores)
  ```

- Under SLURM, let the scheduler bind the job instead
  (`srun --cpu-bind=cores`).

Do not pin when several Julia processes share the machine: each would pin to
the same first cores. macOS does not allow pinning threads.

## Tests

`julia --project=test test/runtests.jl --jobs=N` runs `N` worker processes at
one thread each and divides the BLAS threads among them, since most test
files are too small to gain from threads.
