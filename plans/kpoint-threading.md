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
ranks against 11× for 24 threads. Open item 2 traced this to unpinned
threads landing on hyperthreads, not to memory placement: pinned threads
beat MPI's computation alone.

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
- Pinning threads from inside Wannier, and NUMA first-touch placement
  (open item 2: pinning is documented for users, placement is not worth it).

## Design

### One helper, in `src/utils/threading.jl`

All threaded loops go through one internal helper, so that BLAS control,
chunking, determinism and exception handling live in one place:

```julia
_kpoint_chunks(n_kpts) -> Vector{UnitRange{Int}}     # one range per thread
_reduction_chunks(n_kpts) -> Vector{UnitRange{Int}}  # fixed count, see Determinism
_foreach_chunk(f, chunks)   # calls f(ic, range) for each chunk
```

Execution and determinism are decoupled: how kpoints are split over threads
may depend on the thread count, because no result depends on that split
(Determinism below). The split is chosen for speed alone, from the
measurements of open item 2.

- **Chunks.** `_kpoint_chunks` splits `1:n_kpts` into
  `min(n_kpts, Threads.nthreads(:default))` contiguous ranges of near-equal
  length, one per thread. Measured on 48 pinned threads, this beats a fixed
  128 chunks by 12–15% (with 128, each thread gets 2 or 3 chunks).
- **Scheduling.** `_foreach_chunk` runs `@threads :static` over the chunk
  index, so chunk `ic` always runs on default-pool thread `ic`; with pinned
  threads this was 15–35% faster than `Threads.@spawn` per chunk (cause not
  identified). `:static` throws when nested in another threaded loop (and
  when two start at the same instant), so `_foreach_chunk` first checks
  `ccall(:jl_in_threaded_region, Cint, ()) != 0` and in that case falls back
  to `Threads.@spawn` per chunk inside `@sync`; this covers a localization
  called from interpolation's batches or from a user's `@threads` loop. The
  check is internal Julia API: guard it with a test, so that a Julia release
  that changes it fails loudly. Scratch is always indexed by chunk, never by
  `threadid()`.
- **Serial fallback.** With `Threads.nthreads(:default) == 1`,
  `_foreach_chunk` runs the chunks in order on the calling task and leaves
  BLAS untouched.
- **BLAS.** With more threads, `_foreach_chunk` sets
  `BLAS.set_num_threads(1)` for its duration and restores the previous value
  in a `finally`. The BLAS setting is global, so two concurrent localizations
  in one process share it; document that, nothing more.
- **Exceptions.** `@threads` and `@sync` both wrap task failures in a
  `CompositeException` of `TaskFailedException`s; `_foreach_chunk` catches it
  and rethrows the first original exception, so callers and tests see the
  `DomainError` itself.

### Determinism

Every reduction over kpoints gives a result that is bitwise independent of
the thread count, without depending on the execution split:

- **Per-kpoint partials** for the small reductions: the Ω terms (one scalar
  per kpoint) and the centers (`3 × n_wann` per kpoint) are written into
  preallocated arrays indexed by kpoint, then summed in kpoint order on the
  calling task. The arrays cost `n_kpts × (3 n_wann + 2)` reals, a few MB.
- **The smallest diagonal overlap** is a minimum, exact in any order: one
  partial per chunk, then the minimum of the partials.
- **The `WLayout` gradient** (`n_wann × n_wann` per partial, too large per
  kpoint) accumulates over a fixed partition, `_reduction_chunks(n_kpts)`:
  `min(n_kpts, 128)` contiguous ranges, independent of the thread count, run
  through `_foreach_chunk` and summed in chunk order. The 2-or-3-chunks
  granularity loss applies only to this pullback, which costs much less than
  `fg!`.

It is not bitwise equal to today's single running sum. Expect a one-time
shift of order 1e-15 relative; reference values in tests that compare tighter
than that are updated in the same commit, each one checked to differ only at
round-off.

### Scratch

Per-chunk scratch (the `n_bands × n_wann` buffer of `_omega_grad!`) and the
per-kpoint partial arrays are preallocated in the workspace, so the hot loop
stays allocation-free. Workspace structs gain fields; their constructors size
the scratch from `_kpoint_chunks(n_kpts)`, which depends on
`Threads.nthreads()` and so is fixed for the process. Field docstrings follow
the DocStringExtensions rule in `AGENTS.md`.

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
| `Optim.retract!`, `Optim.project_tangent!` (`XYManifold`) | `src/localization/layouts.jl` | independent per block; retraction through the polar helper below |
| `Optim.retract!`, `Optim.project_tangent!` (new `ULayout` manifold) | `src/localization/layouts.jl` | independent per kpoint; retraction through the polar helper below |
| `assemble_gauge!` (`WLayout`) | `src/localization/layouts.jl` | independent |
| `pullback_gradient!` (`WLayout`) | `src/localization/layouts.jl` | reduction (per-chunk `n_wann × n_wann` partials) |

`ConstrainedCenters` reuses these kernels and needs nothing of its own.

**Manifold operations.** The retraction, not `fg!`, is the largest cost of an
isolated-manifold evaluation once `fg!` is threaded (open item 1, decided).
Phase 1 therefore also:

- replaces `manifold(model, ::ULayout)`, today Optim's
  `PowerManifold(Stiefel_SVD(), …)` with a serial loop of SVDs, with a
  Wannier-owned `Optim.Manifold` on the `n_wann × n_wann × n_kpts` array,
  like `XYManifold`, whose `retract!` and `project_tangent!` run over
  `_foreach_chunk` with per-chunk scratch;
- adds one polar-retraction helper in `src/utils/linalg.jl`, used by both
  manifolds (and by `lowdin_orthonormalize` callers on the `fg!` path, which
  today use the same SVD): Newton–Schulz, `X ← X (3I − X'X) / 2`, iterated
  until `‖X'X − I‖` is at round-off, in place on preallocated buffers. It
  falls back to the SVD polar factor `U V'` when `‖X'X − I‖_F ≥ 1/2` on entry
  (Newton–Schulz needs the singular values of `X` in `(0, √3)`; the Frobenius
  bound is a safe proxy for the spectral one) or when it has not converged
  after a fixed number of iterations. The choice is made per kpoint from
  `X` alone, so it does not depend on the thread count. The polar factor is
  unique for full-rank `X`, so results differ from today's at round-off only,
  under the rule of the Determinism section.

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

- A dedicated page `docs/src/performance.md` ("Performance", in the
  `docs/make.jl` navigation after "Getting Started"), since pinning is the
  user's job and is worth 1.7–1.9× (open item 2). It covers:
  - threads: start Julia with `-t N`, at most the physical core count; BLAS
    is set to one thread inside the threaded loops automatically;
  - pinning, on Linux: `JULIA_EXCLUSIVE=1` (no package) where CPUs `0…N−1`
    are distinct physical cores, how to check that with `lscpu -e`, and
    ThreadPinning.jl `pinthreads(:cores)` from the user's own environment
    otherwise; under SLURM, the scheduler's `--cpu-bind` instead; never pin
    when several Julia processes share the machine, since each would pin to
    the same cores; macOS cannot pin threads;
  - the `wannier` CLI: the same through environment variables,
    `JULIA_NUM_THREADS=N JULIA_EXCLUSIVE=1 wannier localize …`;
  - BLAS: `using MKL` is optional, 11–14% faster than OpenBLAS on the Intel
    node of open item 2; do not set `OMP_PROC_BIND` / `OMP_PLACES` with
    MKL and Julia threads, which made it 5–100× slower (open item 3);
  - small meshes: threads help even with fewer kpoints than threads (open
    item 3), so `-t N` is the right choice there too.
- `test/runtests.jl --jobs=N` keeps its workers at `-t 1` and divides the BLAS
  threads among them as today, since many small tests gain nothing from
  threads.

## Tests

- `test/utils/threading.jl`: `_kpoint_chunks` and `_reduction_chunks` cover
  `1:n_kpts` exactly once and in order, including `n_kpts` below the chunk
  count; `_foreach_chunk` restores the BLAS thread count after a normal
  return and after an exception; an exception thrown in one chunk reaches the
  caller as itself, not as a `TaskFailedException`; called inside a
  `@threads` loop, it takes the `@spawn` fallback and returns the same result
  instead of throwing (this also guards the `jl_in_threaded_region` check).
- `test/utils/linalg.jl`: the polar-retraction helper agrees with the SVD
  polar factor to round-off near the manifold, takes the SVD fallback far
  from it (e.g. a random non-unitary `X`) and for a slowly converging one,
  and leaves an exactly unitary `X` unitary.
- The `ULayout` manifold: `retract!` and `project_tangent!` agree with
  Optim's `PowerManifold(Stiefel_SVD())` to round-off, and an isolated
  `localize` (`Si2_valence`) converges to the same spread as before.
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

1. **`ULayout` retraction. Decided 2026-11-26:** a Wannier-owned manifold
   with a threaded Newton–Schulz retraction and SVD fallback, for `ULayout`
   and `XYManifold` alike (see "Manifold operations" under phase 1).
   Measured on theoswsgpu (scripts and logs in
   `~/wjl_gpu_bench/ulayout/`), isolated manifold, gauge 1e-3 off the
   manifold. Optim's L-BFGS does about 2 retraction sweeps and 3 tangent
   projections per `fg!` (`update_state!`, plus the `retract` copy and
   projection of `ManifoldObjective`). Seconds per call:

   | n_wann, n_kpts | `fg!` today (BLAS 48) | retract today | `fg!` 48 threads | manifold ops share, threaded `fg!` + Optim's serial manifold |
   |---|---|---|---|---|
   | 40, 1000 | 0.25 | 0.37 | 0.026 | 97% |
   | 100, 1000 | 1.35 | 5.6 | 0.125 | 98% |
   | 200, 512 | 2.2 | 8.6 | 0.36 | 98% |

   The manifold operations already cost 3.5–8.7× one `fg!` today. Polar
   factor per kpoint at 48 threads, BLAS 1 (n_wann = 100, 1000 kpoints):
   `svd` (gesdd) 1.21 s, slower than at 12 threads (0.64 s), cause not
   identified; `svd(; alg = QRIteration())` 0.61 s, 4× slower serially;
   Hermitian-eigen Löwdin 0.36 s; Newton–Schulz, 3 iterations, 0.13 s,
   matching the SVD to 1e-14. These polar-factor timings ran on unpinned
   threads (open item 2), which may explain part of the `svd` slowdown past
   12 threads; re-measure pinned. Still to measure before fixing the iteration
   count: `‖X'X − I‖` of the trial points of a real `localize` (the 1e-3
   offset above is synthetic), and how often the SVD fallback triggers.
2. **Pinning and NUMA. Decided 2026-11-26:** document pinning, do not pin
   in Wannier, no first-touch changes; it also changed the Design section
   (one chunk per thread, `:static`). Measured on theoswsgpu (scripts and
   logs in `~/wjl_gpu_bench/numa/`), 48 threads, BLAS 1, seconds per `fg!`
   for the 200 / 100 and 400 / 200 synthetic cases:

   | setup | 200 / 100 | 400 / 200 |
   |---|---|---|
   | unpinned, one chunk per thread, `@spawn` (the first benchmark) | 0.299 | 0.945 |
   | pinned, one chunk per thread, `:static`, first touch per chunk | 0.157 | 0.569 |
   | same, all data first-touched by one thread | 0.170 | 0.574 |
   | same as pinned row, MKL instead of OpenBLAS | 0.140 | 0.487 |
   | pinned, one chunk per thread, `@spawn` | 0.187 | 0.633 |
   | pinned, 128 chunks, `:static` | 0.182 | 0.627 |
   | pinned, 128 chunks, `@spawn` | 0.244 | 0.830 |
   | MPI computation only, 48 / 24 ranks | 0.26 / 0.25 | 1.10 / 0.87 |

   - Unpinned, Linux placed many Julia threads on hyperthreads (CPUs 48–95,
     siblings of 0–47) while physical cores stayed idle. Pinning gives
     1.7–1.9× and puts threads ahead of MPI's computation alone, so the 19×
     against 11× gap above was thread placement, not memory.
   - First touch matters at most 8%: the kernels are compute-bound. The
     overlaps stay allocated as today.
   - Wannier does not pin threads, by default or on request, and adds no
     ThreadPinning.jl dependency, neither for the library nor for the
     `wannier` CLI (which is the root project's app, so a CLI flag would make
     it a dependency of Wannier itself). Reasons: several Julia processes on
     one machine (parallel restarts, `runtests.jl --jobs=N`) would each pin
     to the same cores; cluster schedulers already bind jobs to cores that
     are often not `0…N−1`; pinning changes every thread of the session; it
     works only on Linux; and the gain comes from hyperthread placement, so
     nodes with hyperthreading off may gain little (not measured). No
     unpinned-threads hint either. The dedicated "Performance" docs page of
     phase 4 tells users how to pin.
   - Since Julia 1.12, `-t 48` also starts one interactive thread, which
     `JULIA_EXCLUSIVE=1` leaves unpinned; it idles during the kernels.
3. **Small meshes. Decided 2026-11-26:** kpoint threads always, no serial
   fallback in `_foreach_chunk`. Measured on theoswsgpu
   (`~/wjl_gpu_bench/numa/small_bench.jl`, `small.log`), 48 pinned threads,
   OpenBLAS, seconds per `fg!`; "today" is the serial kpoint loop with BLAS
   48, kpoint threads use BLAS 1, hybrid runs 8 kpoint chunks with BLAS 6
   each (it differs only at 8 kpoints):

   | bands / WFs | n_kpts | today | kpoint threads | hybrid |
   |---|---|---|---|---|
   | 60 / 40 | 8 | 0.0038 | 0.0013 | 0.0237 |
   | 60 / 40 | 64 | 0.0228 | 0.0056 | — |
   | 200 / 100 | 8 | 0.0188 | 0.0062 | 0.0128 |
   | 200 / 100 | 64 | 0.150 | 0.0165 | — |
   | 400 / 200 | 8 | 0.068 | 0.037 | 0.032 |
   | 400 / 200 | 27 | 0.208 | 0.057 | — |
   | 800 / 400 | 8 | 0.320 | 0.246 | 0.164 |
   | 800 / 400 | 27 | 0.989 | 0.404 | — |
   | 800 / 400 | 216 | 8.05 | 3.69 | — |

   - Kpoint threads beat today's path in all 16 cases (bands 60–800, meshes
     2³–6³); even at 8 kpoints, with 40 of 48 cores idle, by 1.3–3×,
     because BLAS on 48 threads scales poorly on these matrix sizes.
   - Hybrid wins only at 8 kpoints with large bands (1.1× at 400 / 200,
     1.5× at 800 / 400) and loses up to 18× on small bands. Not in this
     plan: a later improvement could give each chunk `nthreads() ÷ n_chunks`
     BLAS threads when `n_kpts ≤ nthreads() ÷ 4` and the bands are large,
     after tuning that threshold on more than one machine and checking that
     concurrent multithreaded OpenBLAS calls return correct results (not
     checked here).
   - An MKL run with `OMP_PLACES=cores OMP_PROC_BIND=close` was 5–100×
     slower in every mode and is discarded: most likely the first OpenMP
     call of each Julia thread bound it to the same core. The docs page
     warns against it.
4. **Share outside the kernels.** Profile one `localize` iteration end to end
   (L-BFGS vector updates, line search, gauge assembly) after phase 1, to know
   the ceiling the kernels leave.

## Effort

| Phase | Estimate |
|---|---|
| Helper and its tests | 0.5 day |
| 1. Full-mesh MV path, manifolds, benchmark | 3–4 days |
| 2. Other objectives | 2 days |
| 3. Symmetric models (IBZ regrouping) | 2–3 days |
| 4. Documentation | 0.5 day |

## Completion checklist

- [ ] `src/utils/threading.jl` with `_kpoint_chunks` and `_foreach_chunk`, tested
- [ ] Phase 1 loops threaded; suite passes under `-t 1` and `-t 4`
- [ ] `ULayout` manifold and polar-retraction helper (Newton–Schulz, SVD
      fallback), used by `XYManifold` too; tested
- [ ] Thread-count independence test (subprocess) passes bitwise
- [ ] Phase 1 benchmark on theoswsgpu recorded in this file
- [ ] Phase 2 objectives threaded
- [ ] Phase 3 symmetric kernels threaded, IBZ scatter regrouped
- [x] Open items 1–3 measured and decided (2026-11-26)
- [ ] Open item 4 measured and decided
- [ ] Docs "Performance" page (`docs/src/performance.md`); `docs/make.jl` builds
- [ ] The test file of the helper mirrors its source path (`test/utils/threading.jl`)
