# Select a Wannier basis for a fixed band window

## Goal

Implement `wannier select-basis`. Given a superset of trial projections, a fixed energy window and independent DFT bands, compare symmetry-compatible Wannier bases and return the smallest one that reproduces the target bands within the requested tolerance **on the given k-mesh**. Every candidate sees the same target, outer window, mesh, validation points and tolerances.

The mesh is an input, not a search axis. Antia supplies its default (`KPOINT_DENSITY_W90 = 5.0` in `antia_wannier90/kmesh.py`, a 0.2 Å⁻¹ spacing). The command reports when a smaller basis fails because of the mesh, and antia decides whether to rerun on a denser one.

Example requests: all retained valence states through 10 eV above the SCF Fermi energy (lower bound omitted), or conduction states only (both bounds given). The request records the reference energy, absolute bounds in eV and band exclusions. A calculation that supplies no Fermi level needs an explicit reference.

## What decides a candidate

The target states are frozen, so every feasible basis reproduces them exactly on the training mesh, and on a dense enough mesh every feasible basis passes. A basis is therefore never "too small" by its band error alone. Four checks separate the causes, in this order:

| Check | Kind | Question | Failure outcome |
| --- | --- | --- | --- |
| Window and counts | hard, before localization | Does the export cover the window, without cutting a multiplet, with `max(n_frozen) ≤ n_wann ≤ min(n_outer)`? | `insufficient_band_coverage` |
| Superset projectability | hard, before localization | Does the span of all superset columns hold every target state? | `projector_outside_superset` |
| Symmetry feasibility | hard, before localization | Do the candidate's irrep multiplicities fit between the frozen and outer spaces at every IBZ kpoint? | candidate rejected |
| Held-out band residual | the judge, after localization | Do the interpolated bands match independent DFT bands away from the mesh? | candidate is `mesh_too_coarse` |

Two more quantities guide the search and explain a failure. Neither accepts or rejects.

- **Candidate projectability.** The weight of the frozen states inside the span of the candidate's columns orders the candidates of one dimension. It is not a gate: the 4-function Sn 5s 5p basis of CsSnI₃ is the correct minimal basis, yet its Wannier functions are Sn–I antibonding hybrids and the frozen states carry much I 5p weight.
- **Real-space decay.** `hopping_decay`, the ratio of the largest `‖H(R)‖` in the outer shell of the R-space domain to the largest overall, is recorded per candidate but decides nothing. Measured on CsSnI₃, it does not separate the cases: the hoppings of a coarse mesh are aliased and look decayed (Sn 5s 5p on 4³: 8·10⁻⁴ with an RMS residual of 0.41 eV; I 5p + Sn 5p on the same mesh: 4·10⁻⁴ with 9 meV). A converged candidate that fails the residual is `mesh_too_coarse` by the argument above, since the frozen states are exact on the mesh; a candidate that did not converge is `not_converged`.

Projectability uses the overlap metric, since the raw columns are not orthonormal: with `A` the columns in question at one kpoint, the weight of state `n` is the `n`-th diagonal element of `A (A†A)⁻¹ A†`. Thresholds are keywords of the request.

**Measured on Si** (PseudoDojo, PAO superset 3s 3p 3d 4s 4p on both atoms, 8³ mesh, tolerances 10 and 50 meV). The valence bands select the 3s 3p basis of 8 functions (2.5 meV RMS). For the bands to 4 eV above the valence-band top, no basis passes when the frozen window ends at the target edge: the best, 18 functions (s p d), has 14 meV RMS and 134 meV at worst, at target states next to the edge. With a frozen margin of 1 eV the same basis passes at 4.4 and 37 meV. The margin is therefore not optional for a window that ends inside a group of bands; the antia flow sets 1 eV by default.

## Ranking

Both the held-out RMS and the maximum absolute residual must pass. Among passing candidates prefer fewer Wannier functions, then the smaller spread, then the smaller maximum residual. Residuals below the tolerance are all acceptable, and the spread tracks robustness to the mesh and the range of the tight-binding model. Exact ties follow a stable orbital ordering.

By default every candidate of the winning dimension is localized so that the ranking is complete; `stop_at_first_pass` returns the first passing one in projectability order. A search stopped by a budget lists the candidates and dimensions left unexplored.

The report states the smallest feasible dimension beside the selected one. When they differ it lists the smaller candidates that failed as `mesh_too_coarse`, with their decay diagnostics.

## Command and ownership

Proposed invocation from a directory holding the IBZ export:

```sh
wannier select-basis w90 target.toml --out-prefix=selected
```

`target.toml` holds the target and outer windows, energy reference, validation data, tolerances, the frozen margin and optional search limits. An omitted lower target bound means all retained bands below the upper bound. Solver settings and candidate limits are recorded so a run is reproducible. A Julia caller passes the same data as arguments.

- **Wannier.jl** owns candidate construction, localization, interpolation, scoring and selection, exposed in memory as `select_basis`, which returns a `BasisSelection`. `Wannier.Tools` adds a thin file method through the existing command registry. The `cli/` app loads Crystalline and Spglib only when the parsed command needs their methods; a fresh-process check covers `select-basis --help`.
- **Antia** runs and caches SCF, NSCF, PAO generation, the QE IBZ export and the independent reference bands. It invokes the command once per requested window and stages its report and artifacts. A change of window reuses an export that still covers it. The antia recipe is a downstream deliverable.

**Reference bands.** Wannier.jl does not read QE XML. Antia writes the reference in the wannier90 band format, `<reference>_band.dat` and `<reference>_band.kpt` (`WannierIO.read_w90_band`): fractional kpoints and eigenvalues in eV on the absolute scale of the `.ieig`. The files carry no metadata, so the request names their prefix and states the energy reference, the excluded bands and the spin convention. The reference is a band path, the QE bands calculation antia already runs: the training mesh cannot serve, since the frozen states are reproduced on it exactly, and step 7 drops the path points that coincide with it. The reader takes the kpoints from the `.kpt` file alone, without the label file, so any other kpoints off the training mesh are scored the same way.

**Default superset.** The flow starts from a superset that is large enough for most windows and no larger, so that `pw2wannier90.x` normally runs once. Shells are added in tiers per species. Tier 0 is the chemical valence, with `n` the principal quantum number of the outermost occupied shell: `n`s, `n`p, `(n−1)`d and, when occupied, `(n−2)`f, whether filled or empty, plus the semicore shells the pseudopotential carries. Where `(n−1)`d does not exist or is a filled shell below occupied `n`p states (Si, Ge, Sn, I), the d shell is `n`d. The principal quantum numbers follow the filling order, not the row: K and Ca take 3d, not 4d, and Cs takes 5d.

| Tier | Shells | Si | K | Cu | Cs |
| --- | --- | --- | --- | --- | --- |
| 0 | chemical valence and semicore of the pseudopotential | 3s 3p 3d | (3s 3p) 4s 4p 3d | (3s 3p) 3d 4s 4p | (5s 5p) 6s 6p 5d |
| 1 | the next radial shell of each valence angular momentum | + 4s 4p | + 5s 4d | + 5s 4d | + 7s 6d |
| 2 | `l = 3`, or the shells a report names | + 4f | + 4f | + 4f | + 4f |

The default is the lowest tier that passes a count check on the NSCF eigenvalues, not a fixed one: after the detached groups below are removed, the superset must hold at least as many orbitals as the largest number of target states at a kpoint. A window to a few eV above the gap thus stays at tier 0, and a high one starts at tier 1. Tier 1 is not included always: its empty shells are set by the confinement radius, they are nearly dependent on the tier 0 shell of the same site and angular momentum, which degrades the overlap metric, and each multiplies the candidates of a dimension. Atomic levels do not choose the tier: they have another energy zero than the bands of the solid, and they broaden and shift by several eV on bonding. After the export the superset projectability the command measures decides. The cost of a larger superset is one projection column per orbital in the `.iamn` and more candidates per dimension, bounded by `max_candidates`; it does not change the NSCF or the overlaps.

**Detached groups.** A group of bands below the target that never touches the bands above it can be removed from the search together with the shells that carry it, which shrinks both the window and the superset. The command detects such a group by three conditions on the export: a gap above it at every IBZ kpoint; a projectability of its states onto a closed set of superset shells above the threshold, with as many bands as those shells have orbitals; and irreps at the maximal kpoints equal to those the shells induce (`irreps_mismatch` of `bloch_irreps` and `induced_irreps`). The first two alone would accept a group that hybridizes; the third makes the removal exact in symmetry. Every detected group is reported with its bands, gap, shells and projectability. Groups of the semicore shells of the pseudopotential are removed by default. A deeper valence group that qualifies (O 2s, I 5s) changes what "all retained bands below the upper bound" means, so it is removed only when the request asks for it. A group without a gap stays in the window with its shells.

These conditions replace the semicore exclusion flag of the antia flow, which drops a fixed number of bands counted from the pseudopotential and so cuts through the bands whenever a semicore shell overlaps the valence manifold. For this command the flow turns that flag off and exports every band from the lowest one the pseudopotential holds, since the conditions need the projections and little-group representations of the bands in question. The pseudopotential metadata remains only as a hint: the request lists the semicore shells, which selects the groups removed by default. The price is a larger `.immn`, whose cost grows with the square of the number of bands.

**Extending the superset.** When the command returns `projector_outside_superset`, the flow calls `pao` for the shells the report names, or for the next tier when it names none, and reruns only the projection step of the export: the NSCF, `.immn` and `.ieig` are reused. New columns are appended, so the existing ones keep their positions and identities. The flow stops after a fixed number of extensions and returns the last report.

**Superset export.** Antia exports the projections without QE orthogonalization (`atom_proj_ortho = .false.`): a Löwdin step over the whole superset mixes sites and shells into every column, so a subset is no longer the named orbitals. The command records the setting and rejects an orthogonalized superset unless the request allows it. Julia reads with `orthonormalize_projections = false`.

## Repositories and implementation entry points

The local checkouts below are siblings under `~/git/`.

| Repository | Where to inspect or implement |
| --- | --- |
| [PseudoAtomicOrbitals.jl](https://github.com/qiaojunfeng/PseudoAtomicOrbitals.jl) · `~/git/PseudoAtomicOrbitals.jl` | `src/command_line.jl` for the `pao` arguments, `src/pw2wannier90.jl` for the external projector format and orbital ordering. The antia job invokes the installed `pao` with the QE UPF and ordered shell list, producing a complete `<species>.dat` per QE species. |
| [antia](https://github.com/atomology/antia) · `~/git/antia` | The workflow engine: `Code`, jobs, flows, caching, artifact staging. Start with `src/antia/skills/recipe-authoring/SKILL.md`. |
| [antia-qe](https://github.com/atomology/antia-qe) · `~/git/antia-qe` | Reuse the SCF and NSCF jobs in `src/antia_qe/jobs/pw.py`. Extend `src/antia_qe/jobs/pw2wan.py` to stage the PAO files and expose the IBZ matrices, symmetry data and projector column map. |
| [antia-wannier90](https://github.com/atomology/antia-wannier90) · `~/git/antia-wannier90` | The window-selection flow, after `src/antia_wannier90/flows/wannier_bands.py`. Bind `pao` and `wannier select-basis` as external jobs, stage their artifacts, write the reference bands, and parse the report to choose the next producer (below). |

## Search on one IBZ export

1. **Read the superset once.** Use the IBZ eigenvalues, neighbor overlaps, trial projections and symmetry data through [the IBZ reader](../src/io/w90/ibz.jl). Reconstruct the ordered projector identities from explicit `.nnkp` orbitals or the external PAO `.orb` column map, keeping site, radial shell, angular and spin information. Each PAO radial shell maps to a distinct radial key of its `Orbital`, because the recombination matches a candidate to superset columns by centre and radial function (`_projection_combination`).
2. **Resolve and check the window.** Build one frozen and one outer mask from the retained Bloch spectrum and apply them to every candidate. The frozen window is the target widened by the frozen margin at its open edges, so that the scored states sit inside it; the residual is scored on the target alone. Check the band coverage at every IBZ kpoint, complete degenerate multiplets and the dimension bounds. Report the limiting kpoint when more NSCF bands are needed, and reject a window that cuts a multiplet.
3. **Check the superset.** Compute the superset projectability of every target state. Where it falls below the threshold, stop with `projector_outside_superset` and report the kpoints, bands, energies and the weight per angular momentum that is present, so that antia can choose the PAO shells to add.
4. **Enumerate realizable bases.** Use `bloch_irreps`, `decompose_band_representation` (`frozen`, `dimension`; `basis = :projections` for spinors) and `projection_options` on the outer bands and frozen multiplets, in ascending dimension. Restrict `projection_options` through its `orbitals` argument to the angular momenta the superset holds per species, then expand each option over the radial shells of the superset, which stay distinct candidates until step 5 keeps one per band representation. Track a band representation that needs a centre or shell absent from the superset separately from a symmetry failure. Check the survivors on the whole mesh with [the feasibility machinery](../src/symmetry/feasibility.jl), and record missing maximal kpoints when they leave the decomposition under-determined.
5. **Order by projectability.** Sort the candidates of one dimension by their smallest frozen-state projectability over the IBZ, most promising first, and localize one candidate per band representation: of the radial variants that realize it, the one of highest projectability. Over 250 localizations of the pilot materials that variant gave the lowest residual of its band representation (within 10%) in 67 of 70 cases, and in 31 every variant converged to the same functions, so the others are not run and `max_candidates` counts band representations. Between band representations the order decides nothing: the search stops at the first dimension where a candidate meets both tolerances, and every candidate of that dimension is tested unless `max_candidates` or `stop_at_first_pass` cuts it short. A ranking of the next dimension by the residual weight of each superset orbital was considered and dropped for the same reason.
6. **Localize.** Build each candidate with [the candidate model constructor](../src/models/symmetric_model.jl), which covers subsets, rotations and hybrids of the superset at its centres and radial functions, and set the shared frozen and included states explicitly. Reuse the Bloch data and run the symmetry-constrained solver on the IBZ. One run from the projected starting gauge is the default; restarts are an option of the request and are recorded.
7. **Score.** Interpolate at the reference kpoints after checking cell, energy zero, band exclusions and spin convention. Score the points outside the training mesh that hold at least one target state, with [band_energy_residual](../src/interpolation/workflows/band_energy_residual.jl) and a hard window: by index where the retained lower bands are known, by contiguous block for an interior window, recording `first_band` to expose ambiguous matches. Record the number of compared states, the RMS and maximum residuals in eV, the worst kpoint, the spread, the solver outcome, the symmetry residuals and the decay diagnostic. A failed solver, an empty comparison or a missing target state cannot qualify a candidate.

## Results and retries

Write a machine-readable report: the resolved request, superset identity, mesh, and per candidate its orbitals, dimension, feasibility, projectability, solver outcome, residuals, decay diagnostic and selection reason. Diagnostic fields use the glossary's `residual` and `mismatch` suffixes.

On success the outputs under `out_prefix` are a complete IBZ input set of the selected basis plus its gauge, so that the other commands run on it as on any prefix (`wannier tb selected --symmetric`), with no knowledge of the superset:

- `out_prefix_u_ibz.mat`, the gauge in the format of `localize --symmetric`: `n_bands × n_wann` in DFT band order at the irreducible kpoints;
- the selected orbitals, as the projections of `out_prefix.nnkp` or as `out_prefix.orb` for external PAOs;
- `out_prefix.iamn`, the superset columns recombined into the selected orbitals, and `out_prefix.isym` with their orbital representations;
- `out_prefix.immn`, `.ieig` and `.win`, which do not depend on the basis, linked to the shared export.

Verify the round trip: `read_w90_ibz(out_prefix)` with the written gauge reproduces the spread and the tight-binding Hamiltonian of the selection. Publish a winning model only on success, and remove stale outputs first, so that a retry cannot present an earlier winner as its own.

A completed search can end without a passing basis, or with one larger than the smallest feasible one. Both are scientific outcomes, and each names the producer antia reruns:

| Outcome | Meaning | Antia's next step |
| --- | --- | --- |
| `selected` | A basis passed | Stage the model. If smaller candidates were `mesh_too_coarse` and the flow prefers a small basis, rerun the NSCF and export on a denser mesh and select again. |
| `insufficient_band_coverage` | The window needs more bands at some kpoint | NSCF with more bands |
| `projector_outside_superset` | Target states lie outside the superset, or a band representation needs a missing centre or shell | `pao` with the reported shells, then the projection step of the export, appended to the superset |
| `mesh_too_coarse` | Feasible candidates exist, none passes, their decay is slow | Denser mesh |
| `outer_window_too_narrow` | More states are frozen at one kpoint than the outer window holds at another | Raise the outer edge; the flow sets it to the top of the bands the NSCF covers, and adds bands when that leaves too little room |
| `budget_exhausted` | Candidates or dimensions left untested | Raise the limits |
| `no_passing_basis` | Every candidate was tested and none passes for another reason (infeasible, not converged) | Inspect the report |

Malformed files, an inconsistent column map and an orthogonalized superset are command errors (`ArgumentError`, exit code 1).

## Implementation order and acceptance

1. **Explicit candidate lists in Julia.** Adapt the [CsSnI₃ example](../docs/literate/examples/tqc_cssni3.jl), whose candidates each have their own frozen window, to compare them on **one shared window**. Keep its direct Sn projection cross-check. With the 3.0–5.6 eV window the 4-function basis fails on the 4³ mesh and passes on 12³, which tests `mesh_too_coarse`, the decay diagnostic and the report of the smallest feasible dimension. Test ranking, exact ties and no passing candidate with known residuals.
2. **Projectability.** Superset and candidate projectability with the overlap metric, the ordering, and the residual-weight ranking. Test a target state outside the superset and the CsSnI₃ case where a moderate candidate projectability must not reject the minimal basis.
3. **Automatic enumeration and whole-mesh feasibility.** Use the [Ge₄Ru₄ ranking example](../docs/literate/examples/tqc_ge4ru4_ranking.jl) for inequivalent orbital choices of one symmetry. Test a missing maximal kpoint, a window crossing a degeneracy and a search that must increase the dimension.
4. **External PAOs.** Si with two radial shells of one angular momentum: compare a candidate derived from the superset with a direct QE projection, both without orthogonalization. Add a spin–orbit case for the column map and the symmetry multiplets.
5. **CLI, report and model artifacts.** Exercise every outcome of the table and the output round trip through the installed command. The report of a real run is the fixture of the downstream antia parser.
