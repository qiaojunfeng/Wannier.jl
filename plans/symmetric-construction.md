# Symmetric construction of tight-binding models from IBZ data

## Status and spec

The design is the SM subsection "Where symmetry enters the interpolation"
(`sec:interp_symmetry_map`: Table `tab:interp_symmetry`, paragraphs "The
fastest route" and "A memory-saving variant") and "Hermiticity pairing in R
space" (`sec:Rspace_hermiticity`). Implemented on branch `ibz`:

| Commit | Content |
|---|---|
| `b37870c9` | `src/tightbinding/orbits.jl`: orbits of `(block, block, supercell class)` triples under `G` or `G × {1, †}`; stabilizer-averaged representatives; expansion |
| `1ac20b0d` | `src/tightbinding/ibz_construction.jl`: IBZ rotations, Wannier-space star conjugates, transform onto representative classes |
| `cd583fe5` | names: `SymmetricConstruction`, `FBZConstruction` (reference), `IBZConstruction` (default), keyword `construction`; `FBZEvaluation`, `IBZEvaluation` |
| `3023a706` | `read_w90_ibz` restores the group law of the cleaned little-group matrices (`_restore_group_law!`, factor system `_littlegroup_product`) |
| `23fd4490` | mesh group average (SM Eq. Osym at the input momenta) before the representative-only transform; `TightBindingModel(sm, U_ibz)` rejects a gauge whose covariance residual exceeds `atol` (default `1e-6`) |

## Decisions (agreed with the paper author)

- Gauges are checked loudly, operators are always symmetrized; no silent
  thresholds and no switch for the mesh average. Raw coefficients for
  diagnostics: `TightBindingModel(Model(sm), reconstruct_gauges(U_ibz, sc))`
  without a symmetry, with `covariance_residual(tb, symmetry)`.
- The mesh average equals the R-space projection of `FBZConstruction`
  because the transform commutes with the group action; tests compare the
  two to roundoff (Kane–Mele, Si2, including the Berry connection).
- The finite-difference Berry connection is non-covariant from its stencil,
  not from the gauge (Si2 raw residual ~0.1); the average symmetrizes it. The
  centering by the Wannier centers spans the average, the transform and the
  orbit expansion, and is undone on the class of R = 0.
- Representation noise: per-matrix cleaning left `d(g) K_g[d(h)] = ω d(gh)`
  violated by ~1e-4 (top Kramers doublet of ZrSiS at Γ), so Schur gauges sat
  1e-4 off the projector. `ω = s · e^{-2πiσ k·T}` from `compose_symops`,
  `σ = -1` for antiunitary products, verified on six data sets. Truncated
  multiplets are skipped; a block with a defect > 0.01 warns and is left.

## Open items

1. Irreducible R storage is done (`Rspace_storage = IrreducibleRspace(; chunk_size)`,
   `src/tightbinding/irreducible_rspace.jl`): a lazy `IrreducibleCoefficients`
   array in `WannierOperator.coefficients`, chunked expansion in the value and
   gradient kernels. With `IBZConstruction` and `MinimumDistance` on blocks
   that share one center it is built from the class representatives directly
   (`_realization_orbits`: replicas of each class representative seed the
   realization orbits, closure checked by a count); otherwise the dense
   coefficients are compressed. The bookkeeping is two compact tables
   (Int32 orbit, Int16 signed element) per (block, block, R): live size
   ZrSiS 10.4 vs 46 MiB dense, Fe 4.6 vs 11.8 MiB. For one-orbital blocks the
   tables, not the coefficients, set the memory.
2. Hermiticity halving is done for storage (orbits under G × {1, †}) and
   evaluation (`O(q) = O(0) + A + A†`, `∇O = C + C†`, SM Eq.
   half_lattice_fourier), chosen per interpolation plan when the domain is
   closed under R → -R and the coefficients obey O(-R) = O(R)† to 1e-12.
3. Streaming is done: the mesh average is kept at the IBZ points, one star
   of sampled matrices at a time, and streamed to the transform by star
   conjugation. The class-level coefficients (output-sized) are still formed;
   irreducible storage still compresses after construction.
4. `HamiltonianPosition` is done in `IBZConstruction`: `U† E M U` at the IBZ
   pairs reconstructs like M̃; it is centered by `H τ` and restored from the
   symmetrized Hamiltonian, as the closure does. `PositionHamiltonianPosition`
   and spin wait for IBZ exports in pw2wannier90.
5. Timings (single-thread BLAS, 2026-10-10): construction with the Berry
   connection, IBZ vs FBZ, ZrSiS 5x5x3 1.5 vs 2.3 s, Fe 8^3 1.3 vs 2.2 s;
   H(q) on 512 q, full vs halved sum, ZrSiS 35 vs 23 ms, Fe 9.5 vs 5.2 ms;
   irreducible storage stores 132x (ZrSiS) and 22x (Fe) fewer numbers and
   evaluates halved in 31 and 8.8 ms. The minimum-distance search was the
   former bottleneck with gauge centers (8.3 s, now 0.7 s).
6. SM: the † marks of `tab:interp_symmetry` and the `alg:post` box still
   describe the full-mesh path; the "optimizer tolerance" passages become
   "roundoff" for Schur gauges once the archive is regenerated.

## Regeneration in progress

WannierDatasets (`/scratch/git/WannierDatasets`, generators
`datasets/*/reference/generate.jl` with `REFERENCE_OPTIMIZE=1`; the seven that
import Crystalline need `--project=Wannier.jl/test`), then tarballs with
`make_artifacts.jl` (git-tracked files only, so commit first), installed into
`~/.julia/artifacts/<git-tree-sha1>` and bound in `Artifacts.toml` (not
uploaded, as in `04c87eda`). Then the paper archive
(`/scratch/git/mlwf_symmetry_manifold`): re-optimize only the Schur SAWF
gauges (ZrSiS both meshes, Fe, graphene, TQC), re-analyze everything, keep the
MLWF baselines and Ge4Ru4 benchmark timings, run `compare`, then
`paper/values.py` and `sync.sh`.
