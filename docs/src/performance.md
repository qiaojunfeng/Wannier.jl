# Performance

## Quick start

Wannier.jl runs on Julia's threads, and Julia starts with **one** thread
unless told otherwise. Start it with one thread per physical core of the
machine (`lscpu` prints `Core(s) per socket` and `Socket(s)`):

```bash
julia -t 16
```

The environment variable `JULIA_NUM_THREADS=16` does the same. The `wannier`
command line takes either; Julia options go before a `--`, the command after
it:

```bash
JULIA_NUM_THREADS=16 wannier localize si2
wannier -t 16 -- localize si2
```

Nothing else is needed: every localization and interpolation uses the threads
it finds. Without `-t`, Wannier.jl runs on one thread and only the BLAS
library parallelizes the matrix products, several times slower (compare the
`-t 1` and `-t 48` columns of the table under
[BLAS library](@ref performance-blas)).

On a node with several sockets or NUMA domains, a large model also gains from
pinning the threads and interleaving the memory (see
[Pinning threads](@ref performance-pinning) and
[Memory on several NUMA domains](@ref performance-numa)):

```bash
JULIA_EXCLUSIVE=1 numactl --interleave=all julia -t 128
```

Under SLURM, take the whole node (`--exclusive`) with one task, and set
`--cpus-per-task` to its number of cores; `--hint=nomultithread` makes SLURM
count physical cores rather than hyperthreads. On a node of two 64-core
processors:

```bash
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=128
#SBATCH --hint=nomultithread
#SBATCH --exclusive

export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
JULIA_EXCLUSIVE=1 numactl --interleave=all wannier localize si2
```

A Julia script runs the same way, with `julia script.jl` in place of
`wannier localize si2`.

With several Julia processes on one node, pin with ThreadPinning.jl instead
(see [Pinning threads](@ref performance-pinning)).

## What runs in parallel

- **Localization.** The overlap products of the spread and its gradient, the
  largest part of the work, are split over the links
  ``(\mathbf{k}, \mathbf{b})``, a kpoint with one b-vector. The gauge layouts,
  the symmetry projections and the manifold operations of the optimizer are
  split over the kpoints. Inside both, matrix products with more than 128
  columns are split further into blocks of columns. This holds for every
  objective, on a [`Model`](@ref Wannier.Model) and on a
  [`SymmetricModel`](@ref) alike, so even a mesh with fewer kpoints than
  threads keeps every thread busy.
- **Interpolation.** [`interpolate`](@ref) splits the kpoints it evaluates
  over the threads, for every observable.

With several threads, Wannier.jl sets BLAS to one thread for the duration of a
localization or an interpolation and restores the previous setting
afterwards: the threads themselves keep the cores busy. With `-t 1`, BLAS
runs multithreaded as before. The setting is global to the process, so
computations running concurrently in one Julia process share it.

The localization does not depend on the thread count: every sum over kpoints
is taken in kpoint order whatever the split, and the column blocks depend on
the matrix size alone, so `-t 1` and `-t 48` give the same numbers to the
last bit. The interpolation agrees across thread counts up to rounding, well
within ``10^{-12}`` relative: the number of kpoints sent to one matrix
product changes with the thread count, and so does the order of the
floating-point additions inside it.

## How many threads

Use at most one thread per physical core. Hyperthreads (two logical CPUs on
one core) share the core's floating-point units and make each thread slower.
`nproc`, and `julia -t auto`, count logical CPUs, hyperthreads included;
`lscpu -e` lists the logical CPUs with their `CORE`.

Large models use every core. Small models, of a few tens of Wannier
functions, run out of work to share: on a node of two 64-core AMD EPYC 7742,
one evaluation, retraction and projection of the Si2_3d dataset (18 Wannier
functions, 729 kpoints) took 40 ms on 27 threads and 58 ms on 128, with
OpenBLAS. For such models, 16 to 32 threads are enough.

## [BLAS library](@id performance-blas)

**For models of up to about a hundred Wannier functions on x86 machines, Intel
or AMD, use [MKL.jl](https://github.com/JuliaLinearAlgebra/MKL.jl)**, by
loading it before Wannier.jl:

```julia
using MKL
using Wannier
```

The OpenBLAS bundled with Julia (0.3.30 in Julia 1.13) runs small matrix
products from concurrent Julia threads nearly one at a time: on a 48-core
node, an 18 × 18 complex matrix product takes 1.6 µs on one thread and 68 µs
per call when 48 threads call it at once, while MKL takes 2.7 µs. Setting
`OPENBLAS_NUM_THREADS=1` does not help. Wall time on that node (two 24-core
Xeon Gold 6248R, threads pinned), for the Si2_3d dataset (40 bands, 18
Wannier functions, 729 kpoints):

| | OpenBLAS `-t 1` | OpenBLAS `-t 48` | MKL `-t 1` | MKL `-t 48` |
|---|---|---|---|---|
| 30 iterations of the localization | 18 s | 6.3 s | 13.6 s | 2.8 s |
| `interpolate` band energies on a 60³ mesh | 20.4 s | 15.5 s | 18.0 s | 0.57 s |

AMD processors behave the same for small models: on the EPYC node, 27
threads, one evaluation, retraction and projection took 41 ms with OpenBLAS
and 10 ms with MKL for Si2_3d, and 9.4 ms and 5.3 ms for the Fe SAWF dataset
(18 Wannier functions, 59 irreducible kpoints).

The gap closes as the matrices grow; on the Xeon node MKL was still 11–14%
faster at 100 Wannier functions. **For hundreds of Wannier functions on AMD,
keep OpenBLAS**: on the EPYC node, one 1000 × 1000 complex matrix product runs
at 50 GFLOPS per core with OpenBLAS and 34–40 with MKL, and one evaluation,
retraction and projection at 1000 Wannier functions took 1.99 s with OpenBLAS
and 2.43 s with MKL on 128 threads. Apple silicon has no MKL; its BLAS
libraries have not been measured here.

Do not set `OMP_PROC_BIND` or `OMP_PLACES` together with Julia threads: with
MKL they made the evaluation 5–100× slower, most likely by binding the BLAS
calls of every Julia thread to the same core.

## [Pinning threads](@id performance-pinning)

The operating system may move threads between cores, or place two of them on
the hyperthreads of one core. Pinning each thread to its own core avoids that.
It made one large evaluation (200 bands, 100 Wannier functions, 1000 kpoints)
up to 1.9× faster on a two-socket node, and made no measurable difference to
the localization of the Si2_3d and TiO2 datasets. Wannier.jl does not pin
threads itself; on Linux:

- `JULIA_EXCLUSIVE=1` pins thread `i` to logical CPU `i - 1`, with no package.
  This is right when the process has the machine to itself and CPUs `0…N-1`
  are distinct physical cores, as `lscpu -e` shows on most Linux machines (the
  hyperthreads come last). It ignores the CPUs a scheduler assigned: two
  processes on one node both pin to CPUs `0…N-1`.
- [ThreadPinning.jl](https://github.com/carstenbauer/ThreadPinning.jl), from
  your own environment, pins to physical cores whatever their numbering:

  ```julia
  using ThreadPinning
  pinthreads(:cores)
  ```

- Under SLURM, `srun --cpu-bind=cores` binds the process, not its threads:
  every Julia thread may still run on any core of the task, so the threads
  are not pinned. With the whole node to one Julia process, use
  `JULIA_EXCLUSIVE=1`; with several processes per node, ThreadPinning.jl's
  `pinthreads(:affinitymask)` pins each process's threads to the cores SLURM
  gave it.

Do not use `JULIA_EXCLUSIVE=1` when several Julia processes share the
machine: each would pin to the same first cores. macOS does not allow pinning
threads.

## [Memory on several NUMA domains](@id performance-numa)

A node with several sockets, or a processor split into NUMA domains, has
memory channels per domain; `lscpu | grep NUMA` lists the domains. Linux
places a page of memory on the domain of the thread that first writes it, so
an array filled by one thread sits on one domain, whose channels then serve
every thread. Wannier.jl fills the overlaps of a
[`Model`](@ref Wannier.Model) and its own work arrays from all threads, which
places them on the domains of the threads. The arrays the optimizer
allocates, the variables it updates and its gradient and history, are filled
by one thread. For large models, interleave all memory over the domains with
`numactl` (from the `numactl` package of the Linux distribution), as in the
[Quick start](@ref).

Wall time of one evaluation of the spread and its gradient, one retraction
and one tangent projection, at 1000 Wannier functions on 27 kpoints, on the
node of two 64-core AMD EPYC 7742 (8 NUMA domains), 128 threads:

| | pinned | not pinned |
|---|---|---|
| all memory on one domain | 5.2 s | 5.7 s |
| overlaps and work arrays on all domains (default) | 2.8 s | 3.4 s |
| `numactl --interleave=all` | 2.0 s | |

A laptop or a single-socket desktop has one domain and needs none of this.

## Tests

`julia --project=test test/runtests.jl --jobs=N` runs `N` worker processes at
one thread each and divides the BLAS threads among them, since most test
files are too small to gain from threads.
