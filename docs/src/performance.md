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

Two parts of the package run on the threads:

- **Localization.** The spread and its gradient, the gauge layouts and the
  manifold operations of the optimizer are split over the kpoints, one
  contiguous block of kpoints per thread, for every objective, on a
  [`Model`](@ref Wannier.Model) and on a [`SymmetricModel`](@ref) alike.
- **Interpolation.** [`interpolate`](@ref) splits the kpoints it evaluates
  the same way, for every observable.

Threads pay off even on a mesh with fewer kpoints than threads, so there is no
reason to start with `-t 1`. How much they gain depends on the BLAS library:
see [BLAS](@ref performance-blas) below.

The localization does not depend on the thread count: every sum over kpoints
is taken in kpoint order whatever the split, so `-t 1` and `-t 48` give the
same numbers to the last bit. The interpolation agrees across thread counts
up to rounding, well within ``10^{-12}`` relative: the number of kpoints sent to
one matrix product, and the BLAS threads it runs on, change with the thread
count, and so does the order of the floating-point additions inside it.

### Hyperthreads

Use at most one thread per physical core. Hyperthreads (two logical CPUs on
one core) share the core's floating-point units and make each thread slower.
`lscpu -e` lists the logical CPUs with their `CORE`; `nproc` counts logical
CPUs, hyperthreads included.

### [BLAS](@id performance-blas)

With one thread, BLAS runs multithreaded as before. With several, each
thread multiplies the small matrices of its own kpoints, so Wannier.jl sets
BLAS to one thread for the duration of a localization or an interpolation and
restores the previous setting afterwards. The setting is global to the
process: computations running concurrently in one Julia process share it.

**On x86 machines, use [MKL.jl](https://github.com/JuliaLinearAlgebra/MKL.jl)
with threads**, by loading it before Wannier.jl:

```julia
using MKL
using Wannier
```

The OpenBLAS bundled with Julia (0.3.30 in Julia 1.13) runs small matrix
products from concurrent Julia threads nearly one at a time: on a 48-core
node, an 18 × 18 complex matrix product takes 1.6 µs on one thread and 68 µs
per call when 48 threads call it at once, so the threads gain almost nothing
on models of a few tens of Wannier functions. MKL takes 2.7 µs in the same
test. Setting `OPENBLAS_NUM_THREADS=1` does not help. Wall time on that node
(two 24-core Xeon Gold 6248R, threads pinned), for the Si2_3d dataset (40
bands, 18 Wannier functions, 729 kpoints):

| | OpenBLAS `-t 1` | OpenBLAS `-t 48` | MKL `-t 1` | MKL `-t 48` |
|---|---|---|---|---|
| 30 iterations of the localization | 18 s | 6.3 s | 13.6 s | 2.8 s |
| `interpolate` band energies on a 60³ mesh | 20.4 s | 15.5 s | 18.0 s | 0.57 s |

The gap shrinks as the matrices grow: at 100 Wannier functions MKL was
11–14% faster than OpenBLAS. Apple silicon has no MKL; its BLAS libraries
have not been measured here.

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
