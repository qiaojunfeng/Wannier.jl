# Select a Wannier basis for a fixed band window

## Goal and selection rule

Implement `wannier select-basis`. Given a pool of trial orbitals, a fixed energy window and independent DFT bands, compare symmetry-compatible Wannier bases and return the smallest tested basis that reproduces the target bands within the requested error. Every candidate sees the same target, outer window, training mesh, validation points and tolerances.

For example, a user may want all retained valence states through 10 eV above the SCF Fermi energy. A user interested only in conduction states can specify both window edges. Record the reference energy, absolute bounds in eV and band exclusions. Require an explicit reference when a calculation supplies no Fermi level.

**Proposed ranking.** Require both the held-out RMS and maximum absolute energy errors to pass. Among passing candidates, prefer fewer Wannier functions, then lower maximum error, then lower RMS error. Use a stable orbital ordering for exact ties. Report spread, convergence and symmetry residuals so the result can be inspected. A search stopped by a budget must identify the candidates or dimensions left unexplored.

## Command and ownership

Proposed invocation from a directory holding the IBZ export:

```sh
wannier select-basis w90 target.toml --out-prefix=selected
```

The request describes the target and outer energy windows, energy reference, validation data, tolerances and optional search limits. An omitted lower target bound means all retained bands below the upper bound. Keep solver settings and candidate limits reproducible. A Julia caller should be able to pass the corresponding data directly.

- **Wannier.jl** owns candidate construction, localization, interpolation, scoring and selection. Expose the in-memory operation as `select_basis`. Add a thin file method in `Wannier.Tools`, using the existing command registry. The `cli/` app loads Crystalline and Spglib only when the parsed command needs their methods. Include a fresh-process check for `select-basis --help`.
- **Antia** runs and caches SCF, NSCF, PAO generation, the QE IBZ export and independent reference-band calculations. It invokes the Julia command once per requested window and stages its report and artifacts. A change of window can reuse an export that still covers it. The antia recipe is a downstream integration deliverable.

## Repositories and implementation entry points

The local checkouts below are siblings under `~/git/`. The repository links identify their upstream sources.

| Repository | Where to inspect or implement |
| --- | --- |
| [PseudoAtomicOrbitals.jl](https://github.com/qiaojunfeng/PseudoAtomicOrbitals.jl) · `~/git/PseudoAtomicOrbitals.jl` | Inspect `src/command_line.jl` for the `pao` arguments and `src/pw2wannier90.jl` for the external projector format and orbital ordering. The antia job should invoke the installed `pao` executable with the QE UPF and ordered shell list, producing a complete `<species>.dat` for each QE species. |
| [antia](https://github.com/atomology/antia) · `~/git/antia` | The workflow engine defines `Code`, jobs, flows, caching and artifact staging. Start with `src/antia/skills/recipe-authoring/SKILL.md` for the conventions used by both recipe packages below. |
| [antia-qe](https://github.com/atomology/antia-qe) · `~/git/antia-qe` | Reuse the SCF and NSCF jobs in `src/antia_qe/jobs/pw.py`. Extend the QE interface in `src/antia_qe/jobs/pw2wan.py` to stage the PAO files and expose the IBZ matrices, symmetry data and projector column map. |
| [antia-wannier90](https://github.com/atomology/antia-wannier90) · `~/git/antia-wannier90` | Implement the window-selection flow here, using `src/antia_wannier90/flows/wannier_bands.py` as the existing orchestration example. Bind `pao` and `wannier select-basis` as external jobs, stage their artifacts, and parse the selection report to decide whether another QE or PAO calculation is needed. |

## Search on one IBZ export

1. **Read the pool once.** Use the IBZ eigenvalues, neighbour overlaps, trial projections and symmetry data through [the IBZ reader](../src/io/w90/ibz.jl). Reconstruct the ordered projector identities from explicit `.nnkp` orbitals or the external PAO `.orb` column map. Preserve site, radial key, angular and spin information. Record QE's `atom_proj_ortho` setting. Julia's `orthonormalize_projections=false` preserves the input columns for recombination, including any orthogonalization already applied by QE.
2. **Resolve and check the window.** Build common frozen and outer masks from the retained Bloch spectrum. Check the upper band coverage at every IBZ point, complete degenerate multiplets and the dimension bounds `max(n_frozen) ≤ num_wann ≤ min(n_outer)`. Report the limiting k-point when extra NSCF bands are needed. Apply identical masks to every candidate and reject any window setting that cuts a multiplet.
3. **Enumerate realizable bases.** Use `bloch_irreps`, `decompose_band_representation` and `projection_options` on the outer bands and frozen multiplets. Search dimensions in ascending order and expand to the next size if the smaller bases miss the accuracy goal. Check the candidate irrep multiplicities against the frozen and outer spaces on the mesh using [the feasibility machinery](../src/symmetry/feasibility.jl). Record missing maximal k-points when they leave the candidates underdetermined. Keep alternative radial shells of the same symmetry as distinct candidates.
4. **Localize each surviving candidate.** Reuse [the candidate model constructor](../src/models/symmetric_model.jl) for subsets, rotations and hybrids spanned by the pool at the required centres and radial functions. Explicitly set the candidate's frozen and included states. Track missing centres or shells separately from symmetry failures. Trial overlaps can prioritize work within a dimension. Acceptance depends on independent band errors. Reuse the Bloch data and run the symmetry-constrained solver on the IBZ for each trial.
5. **Score against independent QE bands.** Interpolate the candidate at the reference fractional k-points, checking cell, energy zero, band exclusions and spin convention. Score points outside the training mesh with at least one target state. Reuse [band_energy_residual](../src/interpolation/workflows/band_energy_residual.jl) with a hard window. Match by index where the retained lower bands are known. For an interior window use contiguous block matching and record its offsets to expose ambiguous matches. Record the number of compared states, RMS and maximum errors in eV, and the worst k-point. A failed solver, empty comparison or missing target state cannot qualify a candidate.

## Results and retries

Write a machine-readable report with the resolved request, pool identity, candidate orbitals, dimension, feasibility, solver outcome, errors and selection reason. On success write the selected IBZ gauge and enough basis metadata to reconstruct its symmetry representation and tight-binding Hamiltonian from the shared export. Verify a round trip when the selected basis is smaller than the pool.

A completed search can find no passing basis. Return that as a scientific outcome with the best measured errors and the reason, distinguishing insufficient band coverage, a required projector outside the pool, and an exhausted candidate budget. Antia can then rerun the appropriate producer. Malformed files and inconsistent column mappings are command errors. Publish a winning model only on success so a retry cannot present an earlier winner as its own.

## Implementation order and acceptance

1. Start with explicit candidate lists in Julia. Adapt the [CsSnI₃ example](../docs/literate/examples/tqc_cssni3.jl) to compare several bases against **one shared window**. Check its direct Sn projection cross-check, then test ranking, exact ties and no passing candidate using known errors.
2. Add automatic enumeration and whole-mesh feasibility. Use the [Ge₄Ru₄ ranking example](../docs/literate/examples/tqc_ge4ru4_ranking.jl) for inequivalent orbital choices with the same symmetry. Test a missing maximal k-point, a window crossing a degeneracy and a search that must increase dimension.
3. Validate external PAOs on Si with two radial shells of the same angular momentum. Compare a candidate derived from the pool with a direct QE projection using matched orthogonalization conventions. Add a spin–orbit case to check the column map and symmetry multiplets.
4. Wire up the CLI, report and model artifacts. Exercise success, insufficient input coverage, failed accuracy and output round trips through the installed command. Use the report from a real run as the fixture for the downstream antia parser.
