# Kpoint thread parallelization of localization

## Status and motivation

Phase 1 done 2026-11-26 (branch `kpoint-threading`, benchmark below);
phases 2–4 open. Decided 2026-11-11 over MPI and GPU, from a benchmark of the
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
_even_chunks(n, n_chunks) -> Vector{UnitRange{Int}}  # contiguous, near-equal
_kpoint_chunks(n_kpts) = _even_chunks(n_kpts, Threads.nthreads(:default))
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
- **BLAS.** With more threads, `_foreach_chunk` runs its chunks inside
  `_with_single_threaded_blas`, which sets `BLAS.set_num_threads(1)` and
  restores the previous value in a `finally`, and does nothing when BLAS is
  on one thread already. `_run_optim` wraps the whole `Optim.optimize` in it,
  so the loops of a localization find BLAS on one thread and never switch it:
  switching around every loop (about ten per `fg!`) made a localization with
  48 pinned threads 1.7–2.8× slower (open item 4). The BLAS setting is global, so two
  concurrent localizations in one process share it; document that, nothing
  more.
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
- **The `WLayout` gradient** `Σ_k U(k)' G(k)` (`n_wann × n_wann`, too large
  for a partial per kpoint) is split over fixed blocks of 8 of its columns
  instead of over kpoints: each block is summed over the kpoints in order by
  one task, with no partials, and the blocks do not depend on the thread
  count. (Implemented so in place of the fixed 128-chunk partition of
  partials planned first, which cost `128 n_wann²` complex numbers per call.)

It is not bitwise equal to today's single running sum. Expect a one-time
shift of order 1e-15 relative; reference values in tests that compare tighter
than that are updated in the same commit, each one checked to differ only at
round-off.

### Scratch

As implemented, no workspace struct gained fields:

- `_omega_grad!` needs no scratch: it accumulates `4 w_b (MU c)` straight
  into `G(k)`, with the same rounding as the former buffer.
- The per-kpoint partials of `center!` and `_omega!` are allocated per call,
  `n_kpts × n_wann × 4` reals (6 MB at 1000 kpoints and 200 WFs), small
  against the kernels; the low-level kernels behind `spread` and `center`
  then keep one signature, without a workspace.
- The manifolds (`UManifold`, `XYManifold`) hold one `_StiefelScratch` per
  chunk, sized at construction from `_kpoint_chunks`, which depends on
  `Threads.nthreads()` and so is fixed for the process.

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

As implemented (2026-11-26): the manifold is `UManifold{T}` (on the
`n_bands × n_wann × n_kpts` gauge, not only square ones), the helpers are
`_polar!` and `_project_stiefel_tangent!` with a `_StiefelScratch` per chunk.
Like the SVD of `lowdin_orthonormalize`, `_polar!` is not bitwise idempotent:
on an orthonormal point it still takes one step, which moves it by 1e-16.
That matters only where the objective jumps (an Im-log branch of the centers
flipping), and there either choice is luck: making it idempotent stopped the
`ConstrainedCenters` valence test at a jump (Ω 44.8 instead of 6.95, Optim's
"objective unchanged"), where the non-idempotent step lets L-BFGS take an
uphill step (`allow_f_increases`) and go on, as on `orb`; it also lets the
principal-branch quartic minimization of `Si2_coarse` wander uphill from its
stall at 137 to 195, where `orb` stopped at 137. Kept non-idempotent.

Two tests depended on round-off and were made robust in the same change, both
traced to the objective, not the threading: the progress-report test of
`max_localize.jl` started from a gauge converged within round-off in two
iterations, so Optim's "objective unchanged" stop could fire before the
iteration cap (it now starts from a random gauge); and the quartic
minimization test asserted "converged" at that stall (it now uses guiding
centers and reaches the minimum, Q4 = 118.62 with |g| < 1e-3, on `orb` and
here alike). `evaluate(model, ::Quartic, U)` ignores the objective's guiding
centers, as `evaluate(model, ::MarzariVanderbilt, U)` does: it reports the
principal branch, a pre-existing behavior this plan leaves alone.

Acceptance for phase 1: the full test suite passes under `-t 1` and `-t 4`;
on theoswsgpu with `-t 48`, one `fg!` of the 200 / 100 synthetic case is at
least 5× faster than today's code with BLAS 48, and an end-to-end `localize`
of the largest dataset is reported with its speedup.

**Phase 1 benchmark (2026-11-26, theoswsgpu).** Met. Today = `orb` at
`-t 1` with BLAS 48; branch = `kpoint-threading` at `-t 48` with BLAS 48
(the default; the solver switches it to one thread). Isolated calls are the
minimum of three; the solve is 30 L-BFGS iterations of the MV spread from
the dataset's gauge (2 on the synthetic models, whose random overlaps stop
on a vanishing overlap after 2), timed inside the solve. Scripts
`bench_wjl.jl` (isolated calls) and `profile_wjl.jl` (in-solve split) in
`~/wjl_gpu_bench/code/`; logs `phase1.log`, `profile.log`.

| case (bands / WFs, n_kpts, layout) | `fg!` today → branch | retract today → branch | solve today → branch |
|---|---|---|---|
| synthetic 200 / 100, 1000, XY | 2.11 → 0.218 s (9.7×) | 14.2 → 0.39 s (36×) | — |
| synthetic 100 / 100, 1000, U | 1.19 → 0.159 s (7.5×) | 5.55 → 0.13 s (42×) | 50.0 → 14.0 s (3.6×) |
| Si2_3d 40 / 18, 729, XY | 0.116 → 0.027 s (4.2×) | 0.080 → 0.019 s (4.2×) | 26.6 → 6.2 s (4.3×) |
| TiO2 26 / 26, 288, U | 0.046 → 0.014 s (3.4×) | 0.044 → 0.005 s (8.8×) | 14.5 → 2.6 s (5.5×) |

Pinned (`JULIA_EXCLUSIVE=1`) and unpinned solves are within 2% on the two
datasets; branch at `-t 1` is 1.5× faster than today (the Newton–Schulz
retraction), and allocates 0.7 GB instead of 10.9 GB in the Si2_3d solve.
In the solve, a retraction of the synthetic models costs 9–11× its isolated
time: their line search steps far from the manifold, beyond the
Newton–Schulz radius, and the SVD fallback runs (1.1 s per retraction of the
100 / 100 case, 4.1 s of the 200 / 100 one). The datasets stay on the
Newton–Schulz path (in-solve retraction = isolated). A cheaper fallback
(the polar factor from the Hermitian eigendecomposition of `X'X`) would help
only starts far from the manifold; not pursued.

### Phase 2: the other objectives

Each objective's `fg!` kernels, in the files that define them:
`src/localization/spin_overlap.jl` and the `SpinWorkspace` path of
`CoupledSpins` in `src/localization/objective.jl`, `quartic.jl`,
`chord_functional.jl`, `frechet.jl`, `stengel_spaldin.jl`, and the
`ProductLayout` split (independent by construction once its two halves are
threaded). Classify every kpoint loop on the `fg!` path of each file with the
three kinds above before editing it.

Done 2026-11-26:

| Function | File | Kind | Done |
|---|---|---|---|
| `_diagonal_overlap_grad!` (Stengel–Spaldin, Fréchet, quartic) | `stengel_spaldin.jl` | scatter: both endpoints of every link | gather per kpoint: own links, and the links ending at it through `_link_sources` (the inverse of `kpb_k[ib, :]`) |
| ρ, seeds `K[n, ib, ik]` of `quartic_fg!` | `quartic.jl` | independent | threaded; `DomainError` from a chunk |
| `B` of `quartic_fg!` | `quartic.jl` | reduction | per-kpoint partials |
| `_zone_average_overlaps` | `stengel_spaldin.jl` | reduction | serial: `n_wann · n_bvecs` adds per kpoint |
| `overlap_updn`, `overlap_updn_grad` | `spin_overlap.jl` | independent + reduction | per-kpoint partials (only the diagonal in the gradient) |
| `CoupledSpins`, `ProductLayout` | `objective.jl`, `layouts.jl` | — | nothing of their own: channels and the kernels above |

`_diagonal_overlap_grad!` now takes the seed per b-vector (`K[n, ib]`) or per
link (`K[n, ib, ik]`), so the quartic energy shares it instead of its own copy
of the scatter. The thread-count independence test covers every objective
(`Quartic`, `StengelSpaldin`, `Frechet`, `CoupledSpins` on Fe). One test
assertion depended on round-off: Ω_F ≥ Ω_SS holds with equality under
inversion (Si2), and failed by one ulp; it now allows 1e-12.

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

Done 2026-11-26:

| Function | File | Kind | Done |
|---|---|---|---|
| `reconstruct_gauges!` | `symmetry/constraint.jl` | independent per full-mesh kpoint | threaded |
| `pullback_gauges!` | `symmetry/constraint.jl` | scatter onto the IBZ | gather per IBZ kpoint over `members[iki]` (ascending, the order of the serial loop) |
| `project_covariant!` (band mask, `_group_average_entries!`) | `symmetry/constraint.jl` | independent per IBZ kpoint | threaded, scratch per chunk |
| `_factorized_diagonals!` loops A, B, C | `symmetric/evaluations.jl` | independent per IBZ kpoint | threaded; C after B (it reads canonical partners); its `tmp1`/`tmp2` move from the workspace into each chunk |
| `_factorized_diagonals!` sweep 1 | `symmetric/evaluations.jl` | independent per full-mesh kpoint + reduction (centers) | threaded, per-kpoint partials |
| value of `_fg_factorized_core!`; ρ, B of `_fg_factorized_quartic!` | `symmetric/evaluations.jl` | reduction / independent | per-kpoint partials |
| sweep 2 + assembly (core, quartic, `_factorized_diagonal_grad!`) | `symmetric/evaluations.jl` | scatter onto IBZ links | one helper `_assemble_ibz_gradient!(seed!, …)`: per IBZ kpoint, its star members in ascending order, then `Σ_bi MU_i 𝒦`; the three copies now pass their seed |
| `spread_ibz`, `_symmetric_part`, `transfer_gauges` | | not on the `fg!` path | serial |
| Schur `assemble_gauge!` | `symmetric/layouts.jl` | blocks of one kpoint add into one `U(ki)` | chunks of IBZ kpoints; each finds its blocks by binary search (`_first_block`) |
| Schur `pullback_gradient!`, `SchurManifold` | `symmetric/layouts.jl` | independent per block | chunks of blocks; the retraction is `_polar!` (Newton–Schulz) instead of the SVD |
| symmetric `CoupledSpins` | `symmetric/spin.jl` | — | through the transfers and `overlap_updn*` |

The regrouped scatters sum every target in the order of the serial loop, so
they are bitwise those of today's code. The Schur maps allocated nothing with
their per-block scratch, and a test checks it: `_even_chunks` now returns a
lazy `_EvenChunks <: AbstractVector{UnitRange{Int}}`, so that `-t 1` still
allocates nothing (with several threads, `@threads` allocates its tasks and
the test checks only one thread). The thread-count independence test covers
the Si2_hse `SymmetricModel` with both evaluations, the quartic and the
Stengel–Spaldin objectives, and the transfers.

Benchmark (theoswsgpu, `profile_wjl.jl`, log `profile_sym.log`): 30 L-BFGS
iterations of the MV spread on the default `SchurLayout` with
`IBZEvaluation`, today = `orb` at `-t 1` with BLAS 48:

| dataset (bands / WFs, IBZ / full kpoints) | today | branch `-t 1` | branch `-t 48` |
|---|---|---|---|
| Ge4Ru4 (80 / 40, 11 IBZ kpoints) | 1.51 s | 1.35 s | 0.44 s (3.4×) |
| Fe SOC SAWF (40 / 18, 59 IBZ kpoints) | 4.13 s | 3.75 s | 1.23 s (3.4×) |

Same Ω to all digits printed. The IBZ meshes are small: pass 0, the heavy
part, has only 11 or 59 IBZ kpoints to share among 48 threads, so `fg!`
gains 3.8–3.9×. The Newton–Schulz retraction is 3–4× faster than the SVD
at `-t 1`.

### Phase 4: documentation and defaults

- A dedicated page `docs/src/performance.md` ("Performance", in the
  `docs/make.jl` navigation after "Getting Started"), since pinning is the
  user's job and is worth 1.7–1.9× on one large `fg!` (open item 2),
  1.3× on the in-solve `fg!` of the 100 / 100 synthetic case, and nothing on
  the Si2_3d and TiO2 solves once BLAS is set per solve (open item 4). It
  covers:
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

- `test/utils/threading.jl`: `_even_chunks` and `_kpoint_chunks` cover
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

   *Decided 2026-11-26: Optim's share stays; BLAS is set once per solve.*
   Measured inside the solve (a timed `fg!` closure, including the
   vanishing-overlap check, and a timed manifold around `_run_optim`), 30
   iterations, `-t 48`. Per iteration L-BFGS makes about 3 `fg!` calls, 4
   retractions and 6 projections:

   | | s / iteration | `fg!` | retract | project | rest (Optim) |
   |---|---|---|---|---|---|
   | Si2_3d, today | 0.887 | 41% | 45% | 8% | 6% |
   | Si2_3d, BLAS toggled per loop | 0.331 | 44% | 22% | 15% | 19% |
   | Si2_3d, BLAS once per solve | 0.205 | 32% | 25% | 14% | 29% |
   | TiO2, today | 0.483 | 36% | 50% | 8% | 6% |
   | TiO2, BLAS toggled per loop | 0.171 | 52% | 15% | 13% | 20% |
   | TiO2, BLAS once per solve | 0.088 | 40% | 13% | 8% | 38% |

   - The first phase 1 code toggled BLAS between 48 and 1 threads around
     every threaded loop. In the solve, `fg!` then cost 1.7–2.7× its
     isolated time, and pinned threads were slower than unpinned (Si2_3d
     10.7 against 7.9 s, TiO2 7.3 against 3.2 s): Optim's vector operations
     in between woke the 48 OpenBLAS threads, which competed with the
     pinned Julia threads. Setting BLAS to one thread around the whole
     `Optim.optimize` (`_with_single_threaded_blas` in `_run_optim`) brings
     `fg!` back to its isolated time and pinned to unpinned, and costs the
     rest nothing: Optim's part was 1.9 s with BLAS 48 and 1.9 s with BLAS 1
     on Si2_3d, so its vector operations gained nothing from BLAS threads.
   - The rest is Optim's own serial work, 1.7–1.9 s of Si2_3d and 0.8–1.0 s
     of TiO2 at any thread count (memory-bound vector updates, the copies of its
     manifold objective, line search bookkeeping), 0.03–0.06 s per
     iteration. It caps any further speedup of the kernels at 3.4× for
     Si2_3d and 2.6× for TiO2 at 48 threads. Reducing it needs an L-BFGS of
     our own with threaded vector operations, outside this plan; not
     pursued.
   - The Laplacian preconditioner (opt-in, `precondition = :laplacian`) runs
     its mesh DFT as GEMMs inside the solve, now on one BLAS thread. Their
     inner dimension is one mesh size (≤ 12), so they are memory-bound and
     BLAS threads gained little; not measured. Phase 2 can move them into
     `_foreach_chunk` if a preconditioned benchmark shows them.

## Effort

| Phase | Estimate |
|---|---|
| Helper and its tests | 0.5 day |
| 1. Full-mesh MV path, manifolds, benchmark | 3–4 days |
| 2. Other objectives | 2 days |
| 3. Symmetric models (IBZ regrouping) | 2–3 days |
| 4. Documentation | 0.5 day |

## Completion checklist

- [x] `src/utils/threading.jl` with `_kpoint_chunks` and `_foreach_chunk`, tested
- [x] Phase 1 loops threaded; suite passes under `-t 1` and `-t 4`
- [x] `ULayout` manifold and polar-retraction helper (Newton–Schulz, SVD
      fallback), used by `XYManifold` too; tested
- [x] Thread-count independence test (subprocess) passes bitwise
- [x] Phase 1 benchmark on theoswsgpu recorded in this file
- [x] Phase 2 objectives threaded
- [x] Phase 3 symmetric kernels threaded, IBZ scatter regrouped
- [x] Open items 1–3 measured and decided (2026-11-26)
- [x] Open item 4 measured and decided; BLAS set once per solve
- [ ] Docs "Performance" page (`docs/src/performance.md`); `docs/make.jl` builds
- [x] The test file of the helper mirrors its source path (`test/utils/threading.jl`)
