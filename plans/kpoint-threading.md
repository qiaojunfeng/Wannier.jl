# Kpoint thread parallelization of localization

## Status and motivation

Not started. Decided 2026-11-11 over MPI and GPU, from a benchmark of the
full-mesh Marzari-Vanderbilt evaluation (`compute_MU_Mt!`, `center!`,
`_omega!`, `_omega_grad!`) on synthetic overlaps, 6 b-vectors, on a
2 × 24-core Xeon Gold 6248R with an RTX 3090. Seconds per evaluation:

| bands / WFs, n_kpts | current (serial loop, BLAS 48) | 48 threads, BLAS 1 | 48 MPI ranks | 3090 FP64 |
|---|---|---|---|---|
| 60 / 40, 1000  | 0.50 | 0.034 | 0.14 | 0.038 |
| 200 / 100, 1000 | 2.39 | 0.29 | 1.33 | 0.71 |
| 400 / 200, 512 | 4.15 | 1.17 | 3.34 | 2.36 |

The current code is already multicore through threaded BLAS, but each
product is small (at most `n_bands × n_bands × n_wann` per link), so BLAS
threads scale poorly; threading over kpoints with single-threaded BLAS is
3.6–15× faster. MPI with a replicated optimizer spends 67–89% of its time
gathering the gauge and gradient. The 3090's FP64 rate is 1/64 of FP32.
The scripts and the full report live outside the repo (`~/wjl_gpu_bench/` on
theoswsgpu; report in `~/Documents/parallelization_benchmark/`).

MPI's computation alone (total minus the gathers) scaled to about 19× at 24
ranks against 11× for 24 threads, most likely because each rank's overlaps
sit in its own socket's memory. Thread pinning and first-touch placement are
an open item below.

## Goals

1. Every `fg!` of `localize` on a `Model`, `SpinModel` or `SymmetricModel`
   runs its kpoint loops on Julia threads, with BLAS set to one thread inside
   them.
2. Results do not depend on the thread count: bitwise equal under `-t 1` and
   `-t N`.
3. `julia -t 1` keeps today's behavior, BLAS threading included, so nothing
   regresses for users who do not start Julia with threads.
4. No public API changes: no new keyword, no new exported name. Julia's `-t`
   is the switch.
5. Exceptions raised inside a threaded loop reach the caller unchanged (the
   vanishing-overlap `DomainError` of `_omega_grad!` that `OptimLBFGS`
   handles).

## Non-goals

- MPI or any multi-process execution, and GPU execution. The chunked loop
  structure should not prevent either later.
- Interpolation: its batch-level parallelism is specified in the "Parallel
  execution" section of `plans/dense-grid-interpolation.md`. It reuses the
  helper of this plan but is planned there.
- File reading, `Model` construction, disentanglement initialization, parallel
  transport, `generate_nnkp`, and other one-shot setup code.
- Thread pinning or NUMA placement in the first version (open item).

## Design

### One helper, in `src/utils/threading.jl`

All threaded loops go through one internal helper, so that BLAS control,
chunking, determinism and exception handling live in one place:

```julia
_kpoint_chunks(n_kpts) -> Vector{UnitRange{Int}}
_foreach_chunk(f, chunks)   # calls f(ic, range) for each chunk, as tasks
```

- **Chunks.** `_kpoint_chunks` splits `1:n_kpts` into
  `min(n_kpts, KPOINT_CHUNK_COUNT)` contiguous ranges, with a constant count
  (start with 128) that does not depend on `Threads.nthreads()`. 128 chunks
  balance load for up to about 64 threads; revisit if larger nodes matter.
- **Serial fallback.** With `Threads.nthreads() == 1`, `_foreach_chunk` runs
  the chunks in order on the calling task and leaves BLAS untouched.
- **BLAS.** With more threads, `_foreach_chunk` sets
  `BLAS.set_num_threads(1)` for its duration and restores the previous value
  in a `finally`. The BLAS setting is global, so two concurrent localizations
  in one process share it; document that, nothing more.
- **Tasks.** `Threads.@spawn` per chunk inside `@sync`, never `@threads` with
  `threadid()`-indexed scratch (tasks can migrate between threads).
- **Exceptions.** `_foreach_chunk` catches the `CompositeException` of `@sync`
  and rethrows the first `TaskFailedException`'s original exception, so
  callers and tests see the `DomainError` itself.

### Determinism

A reduction over kpoints (centers, Ω terms, the `WLayout` gradient, the
smallest diagonal overlap) accumulates one partial per chunk into a
preallocated vector indexed by chunk, then sums the partials in chunk order
on the calling task. Since the partition is fixed, the result is bitwise
independent of the thread count.

It is not bitwise equal to today's single running sum. Expect a one-time
shift of order 1e-15 relative; reference values in tests that compare tighter
than that are updated in the same commit, each one checked to differ only at
round-off.

### Scratch

Per-chunk scratch (the `n_bands × n_wann` buffer of `_omega_grad!`, the
`r²` and partial-center accumulators) is preallocated in the workspace as one
buffer per chunk, so the hot loop stays allocation-free. Workspace structs
gain fields; their constructors size them from `_kpoint_chunks(n_kpts)`.
Field docstrings follow the DocStringExtensions rule in `AGENTS.md`.

## Loop inventory

Kinds: **independent** (each kpoint writes only its own slices),
**reduction** (sums or a minimum over kpoints), **scatter** (several kpoints
add into one shared target).

### Phase 1: full-mesh Marzari-Vanderbilt path

| Function | File | Kind |
|---|---|---|
| `compute_MU_Mt!` | `src/localization/spread.jl` | independent |
| `_omega!` (both passes) | `src/localization/spread.jl` | reduction |
| `center!` | `src/localization/spread.jl` | reduction |
| `_omega_grad!` | `src/localization/spread.jl` | independent, scratch per chunk, `DomainError` |
| `_smallest_diagonal_overlap` | `src/localization/workspaces.jl` | reduction (minimum) |
| `assemble_gauge!` / `_unpack_xy!` / `_form_u_compact!` (`XYLayout`) | `src/localization/layouts.jl` | independent per block |
| `pullback_gradient!` (`XYLayout`) | `src/localization/layouts.jl` | independent per block |
| `Optim.retract!`, `Optim.project_tangent!` (`XYManifold`) | `src/localization/layouts.jl` | independent per block (Löwdin SVDs) |
| `assemble_gauge!` (`WLayout`) | `src/localization/layouts.jl` | independent |
| `pullback_gradient!` (`WLayout`) | `src/localization/layouts.jl` | reduction (per-chunk `n_wann × n_wann` partials) |

`ConstrainedCenters` reuses these kernels and needs nothing of its own. The
isolated-manifold `ULayout` retracts through Optim's `PowerManifold` of
`Stiefel_SVD`, which is serial: see open items.

Acceptance for phase 1: the full test suite passes under `-t 1` and `-t 4`;
on theoswsgpu with `-t 48`, one `fg!` of the 200 / 100 synthetic case is at
least 5× faster than today's code with BLAS 48, and an end-to-end `localize`
of the largest dataset is reported with its speedup.

### Phase 2: the other objectives

Each objective's `fg!` kernels, in the files that define them:
`src/localization/spin_overlap.jl` and the `SpinWorkspace` path of
`CoupledSpins` in `src/localization/objective.jl`, `quartic.jl`,
`chord_functional.jl`, `frechet.jl`, `stengel_spaldin.jl`, and the
`ProductLayout` split (independent by construction once its two halves are
threaded). Classify every kpoint loop on the `fg!` path of each file with the
three kinds above before editing it.

### Phase 3: symmetric models

`src/localization/symmetric/evaluations.jl`:

- `_fg_fullmesh_core!` (`SymmetricFullMeshWorkspace`): like phase 1.
- `IBZFactorizedWorkspace` kernels (`_factorized_diagonals!`,
  `_fg_factorized_core!`, `_fg_factorized_quartic!`,
  `_factorized_diagonal_grad!`, `spread_ibz`): the loops over full-mesh links
  are reductions, but the gradient seeds add into IBZ targets through
  `_add_seed!`, a scatter. Prefer regrouping the loop by IBZ kpoint and its
  star, so that each task owns its targets; fall back to per-chunk
  accumulators only if the regrouping costs more than it saves.
- `SchurWorkspace` assembly and pullback in `symmetric/layouts.jl`, and
  `symmetric/transfer.jl`, `symmetric/spin.jl`: classify, then thread.

### Phase 4: documentation and defaults

- A short "Performance" section in `docs/src/api/localization.md` (or
  `docs/src/start.md` if it reads better to new users): start Julia with
  `-t N` (at most the physical core count); BLAS is set to one thread inside
  the threaded loops automatically.
- `test/runtests.jl --jobs=N` keeps its workers at `-t 1` and divides the BLAS
  threads among them as today, since many small tests gain nothing from
  threads.

## Tests

- `test/utils/threading.jl`: `_kpoint_chunks` covers `1:n_kpts` exactly once
  and in order, including `n_kpts` below the chunk count; `_foreach_chunk`
  restores the BLAS thread count after a normal return and after an
  exception; an exception thrown in one chunk reaches the caller as itself,
  not as a `TaskFailedException`.
- Thread-count independence: one test runs a subprocess
  `julia -t 4 --project=test` that evaluates `fg!` (value and gradient) on a
  small dataset (`Si2_valence`; for phase 3, a symmetric one) and writes the
  results; the parent process, under its own thread count, compares them
  bitwise.
- The existing kernel tests (`test/localization/spread.jl` and those of each
  objective) must pass unchanged under `-t 1` and `-t 4`, apart from the
  round-off reference updates described under Determinism.
- The vanishing-overlap tests (the `DomainError` and `_smallest_diagonal_overlap`
  checks in `test/localization/quartic.jl`, `frechet.jl`, `stengel_spaldin.jl`
  and the band-inversion integration tests such as
  `test/integration/kane_mele_tqc.jl`) pass under `-t 4`.

## Open items

1. **`ULayout` retraction.** Optim's `PowerManifold(Stiefel_SVD())` loops over
   kpoints serially. Either a small Wannier-owned manifold like `XYManifold`
   whose `retract!` and `project_tangent!` use `_foreach_chunk`, or leave it
   if profiling shows the SVDs are a small share.
2. **Pinning and NUMA.** Measure `-t 48` with threads pinned to cores
   (`JULIA_EXCLUSIVE=1` or ThreadPinning.jl) and with the overlaps first
   touched in the same chunks as the kernels, against the MPI computation-only
   numbers above. Document the setting if it closes the gap; first-touch
   would belong in `read_mmn` and `Model` construction, which this plan
   otherwise leaves alone.
3. **Small meshes.** With `n_kpts` well below the thread count (e.g. 4 × 4 × 4
   on 128 cores), threaded BLAS on large bands may beat kpoint threads.
   Decide from a measurement whether `_foreach_chunk` should fall back to the
   serial path below some `n_kpts / nthreads()` ratio.
4. **Share outside the kernels.** Profile one `localize` iteration end to end
   (L-BFGS vector updates, line search, gauge assembly) after phase 1, to know
   the ceiling the kernels leave.

## Effort

| Phase | Estimate |
|---|---|
| Helper and its tests | 0.5 day |
| 1. Full-mesh MV path, benchmark | 2–3 days |
| 2. Other objectives | 2 days |
| 3. Symmetric models (IBZ regrouping) | 2–3 days |
| 4. Documentation | 0.5 day |

## Completion checklist

- [ ] `src/utils/threading.jl` with `_kpoint_chunks` and `_foreach_chunk`, tested
- [ ] Phase 1 loops threaded; suite passes under `-t 1` and `-t 4`
- [ ] Thread-count independence test (subprocess) passes bitwise
- [ ] Phase 1 benchmark on theoswsgpu recorded in this file
- [ ] Phase 2 objectives threaded
- [ ] Phase 3 symmetric kernels threaded, IBZ scatter regrouped
- [ ] Open items 1–4 measured and decided
- [ ] Docs "Performance" section; `docs/make.jl` builds
- [ ] The test file of the helper mirrors its source path (`test/utils/threading.jl`)
