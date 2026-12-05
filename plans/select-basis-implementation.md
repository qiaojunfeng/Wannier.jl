# `select-basis`: API, names and file layout

Companion of [select-basis.md](select-basis.md), which fixes what the command decides and why. This file fixes where the code goes and what it is called. Signatures follow the argument order of `AGENTS.md`: subject, configuration, point of evaluation; tuning thresholds are keywords.

## Status (2026-12-05)

Implemented and tested:

| Piece | Where | Checked by |
| --- | --- | --- |
| `subspace_projectability`, `hopping_decay`, `BandEnergyResidual.max_kpoint`, PAO recombination | Wannier.jl | unit tests |
| `select_basis` on explicit lists, the enumerating method, `basis_candidates`, `detached_groups` | Wannier.jl, Crystalline extension | CsSnI₃ 4³ and 12³ (`test/integration/cssni3_select_basis.jl`, `test/band_topology/basis_selection.jl`) |
| `wannier select-basis`, report, output files, lazy loading of the extension | `src/tools/select_basis.jl`, `cli/` | `test/tools/select_basis.jl` with a `wannier tb` round trip, `cli/test` |
| `write_isym` | WannierIO.jl, branch `select-basis` | round trip on a dataset `.isym` |
| `pw2wan` with the `irr_bz` export, `build_pw2wan_ibz_param` | antia-qe, branch `select-basis` | unit tests |
| `wannier_basis` flow, `pao_dat`, `wjl_nnkp`, `wjl_select_basis`, superset tiers, band-file writers, gear, skill | antia-wannier90, branch `select-basis` | unit tests; live runs on prnmarvel |

Live runs through antia (QE with the IBZ export, `pao`, the `wannier` app; `/mnt/backup/test_antia_wjl/project`):

| System | Window | Mesh | Selected | RMS / max (meV) |
| --- | --- | --- | --- | --- |
| Si | to 4 eV above the VBM (the reference is now the CBM) | 12³ | 12 functions, 3s 3p + 3d (E) | 4.0 / 25 |
| Cu | to 3 eV above E_F | 16³ | 9 functions, 4s 3d 4p | 1.4 / 32 |
| Si | to 10 eV above the CBM | 12³ | 20 functions, 3s 3p 3d + 4f (A₁), after tier 0 → 1 → 2 and 24 → 52 bands | 6.3 / 44 |

Not done:

- In that last run tier 2 was needed: the selected basis takes its second A₁ function from 4f, and at tier 1 nothing is realizable even with 51 bands. An earlier note here claimed the opposite from the label of the band representation alone. The flow sizes `nbnd` as `band_headroom` (1.3) times the superset size and goes to the next tier on such a report; a step that tried more bands first, and an `outer_margin` check, were removed as unneeded once the bands follow the superset.
- Of the paths of the flow that follow a report, the next superset tier and the added bands ran live (Si to 10 eV above the CBM); the dense mesh did not. The projection-only rerun was dropped: `pw2wannier90.x` writes the `.isym` in its overlap step only.
- External PAOs in the Wannier.jl test suite (design step 4): the Si export exists (`/mnt/backup/test_antia_wjl/si_manual`, 8³) but is not a dataset.
- Spin-orbit through antia has no live run (the test project has no fully relativistic library). In Wannier.jl it is done: a superset of `|l j m_j⟩` shells takes its candidates from the elementary coreps (`_is_j_resolved`, `_column_j`). PbTe, PseudoDojo FR, PAOs 5d 6s 6p 6d / 4d 5s 5p 5d, 8³, bands to 3 eV above the CBM: the 20 semicore d bands leave as a detached group, 20 functions are selected at 2.5 meV RMS and 17 meV at worst (`/mnt/backup/test_antia_wjl/pbte_soc`).
- The report names the worst-spanned state, not the shells to add; the flow goes to the next tier.
- A section of the CsSnI₃ example page that calls `select_basis`.
- `[sources]` of Wannier.jl points at the `select-basis` branch of WannierIO.jl, which is local only: push it before Wannier.jl.

## What exists and what is missing

| Need | Exists | Missing |
| --- | --- | --- |
| Read the export | `read_w90_ibz(prefix; orthonormalize_projections = false)`; `.orb` through `_read_orb_without_nnkp_projections` | The ordered superset orbitals are not returned to the caller: the Tools method reads `nnkp.projections` or `read_orb` itself |
| Windows | `disentanglement_states(eigenvalues; dis_win_*, dis_froz_*, atol_degeneracy)`, `_check_included_multiplets` | Coverage check with the limiting kpoint |
| Recombination | `SymmetricModel(sm, projections, candidates; frozen_states, included_states)` | `_projection_combination` compares `p.n` and `p.α`, which an `AtomicOrbital` does not have. It must use the existing `_same_radial`, `_scalar_coefficients` and `_spinor_coefficients` |
| Enumeration | `bloch_irreps`, `decompose_band_representation(; frozen, dimension, basis)`, `projection_options(; orbitals)`, `induced_irreps`, `irreps_mismatch` (Crystalline extension) | Restriction to the superset, expansion over radial shells |
| Feasibility | `wannier_feasibility(sm, projections; frozen_ibz)`, `isfeasible`, `infeasible_kpoints` | — |
| Projectability | `total_projectability(U)` = `Σ_n |U_mn|²`, valid for orthonormal columns only | The overlap-metric form |
| Localization | `Problem(model, obj, layout)`, `solve(problem, OptimLBFGS(...))` → `LocalizationResult` with `converged`, `termination_reason` | — (`localize` drops the result, so the search calls `solve`) |
| Interpolation | `TightBindingModel(sm, U_ibz; centers = :target)`, `interpolate(tb, observables, kpoints)` | — |
| Scoring | `band_energy_residual(E, E_ref; bands, window, block_search)` → `BandEnergyResidual` | The kpoint of the largest residual |
| Decay | Only as a test (`test/integration/si2_wyckoff.jl`, "hopping decay") | A function |
| Reference bands | `WannierIO.read_w90_band_dat`, `read_w90_band_kpt` | — (`read_w90_band` also wants the label file; call the two readers) |
| Output set | `write_amn`, `write_nnkp`, `write_orb`, `write_u_mat`, `write_win` | **`WannierIO.write_isym`**: only `read_isym` exists |
| Report | `TOML` is a dependency; Python reads it with `tomllib` | — |

## New code in Wannier.jl

### `src/utils/linalg.jl` — projectability in the overlap metric

```julia
subspace_projectability(A::AbstractArray{<:Number, 3}; rtol = 1e-8) -> Matrix   # n_bands × n_kpoints
```

The weight of each Bloch state inside the span of the columns of `A` (`n_bands × n_columns × n_kpoints`): the diagonal of `A (A†A)⁻¹ A†`, computed from the thin SVD of `A` at each kpoint with singular values below `rtol` times the largest dropped. It equals `total_projectability` for orthonormal columns. Exported, next to `total_projectability`.

### `src/symmetry/orbital_reps.jl` — external PAOs as candidates

- `_projection_combination` matches by `_same_radial(p, c; atol)` and takes the coefficients from `_scalar_coefficients` / `_spinor_coefficients`, so that `AtomicOrbital`s combine like the hydrogen-like orbitals.
- `_with_radial(candidate::HydrogenOrbital, shell::AtomicOrbital) -> AtomicOrbital` (and the spinor method): the angular function of `candidate` with the species and radial key of a superset shell. This is how an option of `projection_options`, which is hydrogen-like, becomes a candidate inside a PAO superset.
- `_radial_shells(projections) -> Dict{(center, l) => Vector{radial identity}}`: the radial functions the superset holds per site and angular momentum, `(n, α)` or `(species, radial)`.

### `src/interpolation/workflows/band_energy_residual.jl`

`BandEnergyResidual` gains the field `max_kpoint::Int`, the column of the largest weighted `|ΔE|`. One constructor call to update; a public struct change, not a rename.

### `src/tightbinding/hopping_decay.jl` (new)

```julia
hopping_decay(tb::TightBindingModel; outer_fraction = 0.8) -> Float64
```

The largest Frobenius norm of `H(R)` among the R-vectors with `‖R‖ ≥ outer_fraction · max‖R‖`, divided by the largest over all R. Small when the Hamiltonian has decayed inside the supercell of the mesh. Exported. The test of `si2_wyckoff.jl` becomes its first user.

### `src/basis_selection/` (new folder, included after `band_topology/`)

One row for `docs/src/architecture.md`: "`basis_selection/` — the search for the smallest Wannier basis of an energy window: windows, candidates, their localization and scoring, the result types".

**`types.jl`**

```julia
struct DetachedGroup
    bands::UnitRange{Int}        # rows of the export
    gap::Float64                 # smallest gap to the band above, eV
    orbitals::Vector{Int}        # superset columns that carry it
    projectability::Float64      # smallest over its states and the IBZ
    irreps_match::Bool
    removed::Bool
end

struct BasisCandidate{T <: Real}
    orbitals::Vector{Orbital}
    columns::Vector{Int}                         # superset columns it uses; empty for a rotation or hybrid
    combination::String                          # the band representation, "" for an explicit list
    feasibility::Union{Nothing, WannierFeasibility{T}}
    projectability::T                            # smallest frozen-state value over the IBZ
    status::Symbol                               # see below
    gauges::Union{Nothing, Array{Complex{T}, 3}} # U_ibz, kept for passing candidates only
    Ω::Union{Nothing, Spread{T}}
    converged::Bool
    termination_reason::Symbol
    covariance_residual::T
    residual::Union{Nothing, BandEnergyResidual{T}}
    hopping_decay::T
end

struct BasisSelection{T <: Real}
    outcome::Symbol
    selected::Union{Nothing, Int}                # index into `candidates`
    candidates::Vector{BasisCandidate{T}}
    smallest_feasible_dimension::Union{Nothing, Int}
    frozen_states::BitMatrix
    included_states::BitMatrix
    detached_groups::Vector{DetachedGroup}
    superset_projectability::Matrix{T}           # n_bands × nk_ibz, of the target states
    unexplored_dimensions::Vector{Int}
    message::String
end
```

Fields carry docstrings and `$(FIELDS)`, as elsewhere. `n_wannier(c::BasisCandidate) = length(c.orbitals)`.

- `outcome`: `:selected`, `:insufficient_band_coverage`, `:projector_outside_superset`, `:mesh_too_coarse`, `:budget_exhausted`, `:no_passing_basis`.
- `status`: `:passed`, `:infeasible`, `:outside_superset`, `:missing_target_state`, `:not_converged`, `:mesh_too_coarse`, `:not_run`.

**`windows.jl`**

```julia
_selection_states(eigenvalues, target_window, outer_window, frozen_margin; atol_degeneracy)
    -> (; target, frozen, included)
_band_coverage(eigenvalues, outer_max) -> Union{Nothing, Int}   # the limiting IBZ kpoint
```

`target` marks the scored states, `frozen` the target widened by the margin at its finite edges, both closed over degenerate multiplets through `disentanglement_states(...; atol_degeneracy)`. The bounds `max(n_frozen) ≤ n_wann ≤ min(n_outer)` come from the masks.

**`candidates.jl`**

```julia
_order_candidates!(candidates, sm, projections, frozen)        # by subspace_projectability, drop the vanishing ones
_radial_variants(option, projections; max_variants)            # one candidate per choice of radial shell
_off_mesh(kpoints, kgrid; atol = 1e-6) -> BitVector            # reference kpoints outside the training mesh
```

**`select_basis.jl`**

```julia
select_basis(sm::SymmetricModel, projections, candidates, kpoints, E_ref; kwargs...) -> BasisSelection
select_basis(sm::SymmetricModel, projections, setting::StandardSetting, kpoints, E_ref; kwargs...) -> BasisSelection
```

- `sm`: the superset model, read with `orthonormalize_projections = false`; `projections` its ordered orbitals (`HydrogenOrbital`s, spinor orbitals or `AtomicOrbital`s).
- `candidates::AbstractVector{<:AbstractVector{<:Orbital}}`: explicit lists; this method needs no extension and is the first deliverable.
- `setting`: the method that enumerates. It is a stub in `src/basis_selection/` and the Crystalline extension fills it, calling the first method once per dimension.
- `kpoints`, `E_ref`: reference kpoints (fractional) and eigenvalues (`n_bands × n_kpoints`, eV, on the scale of `sm.eigenvalues`).

Keywords, the same for both methods unless marked:

| Keyword | Default | Meaning |
| --- | --- | --- |
| `target_window::Tuple{Real, Real}` | required | scored states, absolute eV; `-Inf` for an open lower edge |
| `outer_window::Tuple{Real, Real}` | required | included states |
| `frozen_margin::Real` | `0` | widening of the frozen window beyond the target, eV |
| `atol_rms::Real`, `atol_max::Real` | required | tolerances on the held-out residual, eV |
| `reference_bands::AbstractUnitRange` | `axes(E_ref, 1)` | rows of `E_ref` that correspond to the rows of `sm.eigenvalues`, for bands excluded from either |
| `min_superset_projectability::Real` | `0.9` | gate of the superset check |
| `stop_at_first_pass::Bool` | `false` | |
| `max_candidates::Int` | `20` | per dimension |
| `max_dimension::Union{Nothing, Int}` | `nothing` | enumeration only; `nothing` is the outer bound |
| `semicore::AbstractVector{<:Integer}` | `Int[]` | enumeration only: superset columns of the semicore shells |
| `detach::Symbol` | `:semicore` | enumeration only: `:none`, `:semicore`, `:all` |
| `n_restarts::Int` | `0` | perturbed restarts per candidate |
| `max_iter`, `g_tol` | solver defaults | forwarded to `OptimLBFGS` |
| `atol_degeneracy::Real` | `1e-4` | |

Internal steps, one function each so that each has a test:

```julia
_evaluate_candidate(sm, projections, orbitals, masks, kpoints, E_ref; ...) -> BasisCandidate
_rank(candidates) -> Union{Nothing, Int}          # dimension, then Ω, then residual.max, then orbital order
_outcome(candidates, ...) -> Symbol
```

`_evaluate_candidate` chains `SymmetricModel(sm, projections, orbitals; frozen_states, included_states)`, `wannier_feasibility`, `solve(Problem(model, obj, layout), OptimLBFGS(...))`, `covariance_residual`, `spread`, `TightBindingModel(model, U_ibz; centers = :target)`, `interpolate`, `band_energy_residual` (by index when the target starts at the lowest included band, else `block_search = true`) and `hopping_decay`.

### `ext/WannierCrystallineExt/basis_selection.jl` (new)

```julia
Wannier.basis_candidates(sm, projections, setting; frozen_states, included_states,
                         dimension, max_candidates) -> Vector{Vector{Orbital}}
Wannier.detached_groups(sm, projections, setting; semicore, below, min_projectability,
                        atol_gap) -> Vector{DetachedGroup}
Wannier.select_basis(sm, projections, setting::StandardSetting, kpoints, E_ref; ...)
```

Stubs with docstrings in `src/basis_selection/`, exported, like the stubs of `src/band_topology/`.

- `basis_candidates`: `bloch_irreps(sm, setting; window)` → `decompose_band_representation(irreps; frozen, dimension, basis = :projections, allow_missing_kpoints = true)` → `projection_options(combination, setting; orbitals)` with `orbitals` built from `_radial_shells(projections)` → `_radial_variants`. A combination that `projection_options` cannot realize inside the superset is returned as a candidate of status `:outside_superset`, not as an error.
- `detached_groups`: gap, `subspace_projectability` onto the shell columns, and `irreps_mismatch(bloch_irreps(sm, setting; bands), induced_irreps(orbitals, setting))`.
- The enumerating `select_basis`: coverage → detached groups → superset projectability → for each dimension from `max(n_frozen)`: `basis_candidates`, order, `select_basis` on the explicit list; stop at the first dimension with a pass.

### `src/tools/select_basis.jl` (new)

```julia
@command function Wannier.select_basis(
        prefix::AbstractString, request_file::AbstractString;
        out_prefix::AbstractString = "wjl",
    )
```

Docstring summary (≤ 60 characters): "Select the smallest Wannier basis of an energy window." The command is always symmetric, so it takes no `--symmetric`. It reads the export and the request, builds the `StandardSetting` from the `.win`, calls the enumerating method (or the explicit one when the request lists candidates), and writes the report and, on `:selected`, the model. Helpers in the same file:

```julia
_read_request(file) -> NamedTuple                 # TOML → keywords, eV absolute
_read_superset(prefix) -> (sm, projections)
_read_reference_bands(prefix) -> (kpoints, E_ref) # read_w90_band_kpt + read_w90_band_dat
_write_report(file, selection, request)
_write_selected_model(out_prefix, prefix, sm, projections, candidate)
_remove_outputs(out_prefix)
```

`Wannier.Tools.main` loads the extension before a command that needs it: `@command` records `requires_symmetry` for the method, and `WannierCLI` passes a loader (`() -> @eval import Crystalline, Spglib`) that `main` calls for such a command only. `cli/test/runtests.jl` already checks that `--help` loads neither package; it gains `select-basis --help`.

**Request, `target.toml`**

```toml
[energy]
reference = 6.2031            # eV, absolute; "fermi" is resolved by antia before the call
target = [-inf, 10.0]         # relative to `reference`
outer = [-inf, 14.0]
frozen_margin = 0.5

[reference_bands]
prefix = "bands/qe"           # qe_band.dat, qe_band.kpt
first_band = 1                # row of the export that the first reference band is
spin = "none"                 # "none", "spinor"

[tolerance]
rms = 0.010
max = 0.050

[superset]
shells = { Cu = ["3s", "3p", "3d", "4s", "4p"] }  # per species, in the order of the radial keys of the .orb
semicore = ["Cu:3s", "Cu:3p"] # species:shell, resolved to columns through `shells`
allow_orthogonalized = false
min_projectability = 0.9

[search]
detach = "semicore"
max_candidates = 20
stop_at_first_pass = false
# candidates = [[1, 2, 3, 4], [1, 2, 3, 4, 8, 9, 10]]   # explicit superset columns, skips the enumeration

[solver]
max_iter = 3000
g_tol = 1e-8
n_restarts = 0
```

**Outputs under `out_prefix`**

| File | Content | When |
| --- | --- | --- |
| `out_prefix_select_basis.toml` | the report | always |
| `out_prefix_u_ibz.mat` | selected gauge | `:selected` |
| `out_prefix.nnkp` or `out_prefix.nnkp` + `out_prefix.orb` | selected orbitals | `:selected` |
| `out_prefix.iamn` | superset columns recombined, `A C` | `:selected` |
| `out_prefix.isym` | the export's operations and little-group matrices with the orbital representations of the selection | `:selected` |
| `out_prefix.win` | the export's `.win` with `num_wann` and the `dis_*` windows of the selection | `:selected` |
| `out_prefix.immn`, `out_prefix.ieig` | relative symlinks to the export | `:selected` |

The `.win` is written, not linked: `read_w90_ibz` takes `num_wann` and the windows from it.

**Report**

```toml
outcome = "selected"
message = "..."
selected = 3                       # index into [[candidates]]
smallest_feasible_dimension = 4
unexplored_dimensions = []

[request]        # the resolved request, absolute energies
[superset]       # prefix, n_orbitals, orthogonalized, sha256 of the .iamn, orbitals = ["Sn1:5s", ...]
[mesh]           # kgrid, n_kpoints_ibz
[windows]        # target, frozen, outer (absolute eV), n_frozen_max, n_outer_min, limiting_kpoint
[superset_projectability]   # min, and the states below the threshold: kpoint, band, energy, weight_by_l

[[detached_groups]]         # bands, gap, shells, projectability, irreps_match, removed

[[candidates]]
orbitals = ["Sn1:5s", "Sn1:5p"]
columns = [5, 6, 7, 8]
n_wann = 4
combination = "(1b|A1g)+(1b|T1u)"
status = "mesh_too_coarse"
feasible = true
infeasible_kpoints = []
projectability = 0.41
converged = true
termination_reason = "gradient_tolerance"
spread = 26.9                       # Å²
covariance_residual = 1e-12
residual_rms = 0.335                # eV
residual_max = 0.9
residual_max_kpoint = [0.5, 0.25, 0.0]
n_compared_states = 412
first_band_min = 1
first_band_max = 1
hopping_decay = 0.21
```

### WannierIO.jl (branch `orb`)

`write_isym(file, isym::Isym)`, the inverse of `read_isym`, with a round-trip test on a dataset `.isym`. Nothing else is needed there.

## Tests

| File | Covers |
| --- | --- |
| `test/utils/linalg.jl` | `subspace_projectability`: equals `total_projectability` for orthonormal columns, invariant under a change of basis of the columns, 0 for an orthogonal state |
| `test/symmetry/orbital_reps.jl` | `_projection_combination` with `AtomicOrbital`s, two radial shells of one `l` |
| `test/tightbinding/hopping_decay.jl` | Kane–Mele (short range, exact), Si2_wyckoff 16c vs 16d |
| `test/interpolation/band_energy_residual.jl` | `max_kpoint` |
| `test/basis_selection/windows.jl` | margin, multiplet closure, coverage and its limiting kpoint |
| `test/basis_selection/select_basis.jl` | ranking, ties, no pass, budget, with synthetic `BasisCandidate`s through `_rank` and `_outcome` |
| `test/band_topology/basis_selection.jl` | `basis_candidates` on CsSnI₃ (4 → Sn sp, unique) and Ge₄Ru₄ (several options); `detached_groups` on a dataset with semicore bands; a missing maximal kpoint |
| `test/integration/cssni3_select_basis.jl` | 4³ selects a larger basis with the 4-function one `:mesh_too_coarse`; 12³ selects the 4-function basis (stored gauges, as the example) |
| `test/tools/select_basis.jl` | the command on CsSnI₃ 4³ with explicit candidates: report, outputs, `read_w90_ibz(out_prefix)` round trip, stale outputs removed on a failing rerun |

## Order of work

Each step is one commit with its tests, in the order of "Implementation order and acceptance" of the design file.

1. `subspace_projectability`, `hopping_decay`, `max_kpoint`, the `AtomicOrbital` path of `_projection_combination`.
2. `src/basis_selection/`: types, windows, the explicit-list `select_basis`; CsSnI₃ integration test.
3. Extension: `basis_candidates`, `detached_groups`, the enumerating `select_basis`.
4. `WannierIO.write_isym`; `src/tools/select_basis.jl`, the lazy loading in `main`, the CLI test.
5. Docs: a page section in the CsSnI₃ example that calls `select_basis`, the API listing, the `architecture.md` row, and the `AGENTS.md` glossary entry "superset — the trial projections a basis is selected from".
6. Antia (below).

## Antia

Facts from the survey of the four repositories:

- Neither Python package knows the IBZ files, `irr_bz`, external projectors, the `.orb` file or any Julia executable. `pw2wan` keeps only `w90.amn`, `w90.mmn`, `w90.eig`, and its `inputpp` is a free dictionary.
- `wannier_bands` runs the NSCF with `nosym = True` on the full mesh and excludes semicore bands by count (`ProjectionSetup.include_semicore`, `num_exclude_bands`, `exclude_orbital_indices`, the `separability` check of `manifold.py`).
- `PwBandsOutput` holds the path eigenvalues, kpoints and Fermi energy; antia-wannier90 reads the wannier90 band files but has no writer.
- The `<species>.dat` of `pao` carries `l` (and `j`) per column and the shell labels only in comments, so the `.orb` radial key is a column counter. The map from radial key to shell (`3d`, `4s`) exists only in the label list the flow passed to `pao`; the flow writes it to `[superset] shells` of the request.
- A slot may be called several times in one flow body, bodies do not touch the filesystem, results are parsed by a `parser=`, and names follow `<bin>_<mode>` for jobs and `<domain>_<outcome>` for flows.

### antia-qe

| File | Change |
| --- | --- |
| `jobs/pw2wan.py` | One job: `pw2wan(code, param, nscf_save, nnkp, projectors = [])` stages the `<species>.dat` files, sets `atom_proj_ext` and `atom_proj_dir` when they are given, and keeps `.iamn`, `.immn`, `.ieig`, `.isym`, `.orb` beside the full-mesh files, all `Maybe`. One builder: `build_pw2wan_param(*, atom_proj_exclude = (), irr_bz = False, atom_proj_ortho = None)`. A separate `pw2wan_ibz` job existed for a day, to keep the cache keys of existing `pw2wan` runs (antia hashes a job's source and default-filled arguments); the two differed by one upload line and the list of kept files, and losing those keys was judged fine. |
| `jobs/pw.py` | Unchanged: `build_pw_nscf_param` no longer forces `nosym`, so the flow builder only swaps the explicit kpoints for `KPointsCard.automatic(mp_grid)`. |

`pw2wannier90.x` must be the build with the IBZ export and external projectors; the codeset names it as its own `Code`.

### antia-wannier90

| File | Content |
| --- | --- |
| `files/band.py` | `render_w90_band_dat(eigenvalues, kpoints)`, `render_w90_band_kpt(kpoints)`, beside the readers |
| `files/select_basis.py` | `SelectBasisRequest` (the TOML above) with `render_select_basis_request`, and `read_select_basis_report` → `SelectBasisReport` (`outcome`, `selected`, `candidates`, `smallest_feasible_dimension`, missing shells, limiting kpoint) |
| `superset.py` | `superset_shells(classification, tier) -> list[str]`, `superset_size`, `starting_tier`; originally sketched as `superset_shells(pseudo, tier) -> list[str]` (the tier table of the design file, from the valence configuration that `orbital.py` already classifies) and `superset_count(structure, shells)` for the count check |
| `jobs/pao.py` | `pao_dat(code, param: PaoParam, pseudo) -> JobDef`: `pao <upf> <labels...> -o <species>.dat`, one call per species; `PaoParam` holds the labels and the confinement options |
| `jobs/wjl.py` | `wjl_nnkp(code, param: WjlNnkpParam) -> JobDef`: renders `w90.win` with the existing `.win` renderer and runs `wannier nnkp w90`, keeping `w90.nnkp` and `w90.win`. `wjl_select_basis(code, param: SelectBasisParam, export, reference_bands) -> JobDef`: `wannier select-basis w90 target.toml --out-prefix=selected`; `parser=` reads the report; `remote` keeps the report always and the model files as `Maybe(...)`. A completed search without a selection exits 0, so no `checker` is needed for it |
| `flows/wannier_basis.py` | `@flow(spec=WannierBasisSpec) def wannier_basis(code: WannierBasisCode, param: WannierBasisParam) -> WannierBasisOutput` and `build_wannier_basis_param(structure, pseudos, *, target, outer, tolerance, kpoint_density_w90 = KPOINT_DENSITY_W90, prefer_small_basis = False, max_extensions = 2, ...)` |
| `gears/wannier_basis.py` | the user-facing gear, after `gears/wannier_bands.py` |
| `tests/test_flows.py` | builders and the pure helper `_next_step(report, state) -> Step` on the report fixture of a real run |

Slots of `WannierBasisCode`: `scf`, `nscf`, `bands`, `nnkp`, `pao`, `pw2wan`, `select_basis`. The flow needs no wannier90: `nnkp` and `select_basis` are two `Code` fields that the codeset binds to the one `wannier` executable of Wannier.jl. The jobs are prefixed `wjl_`, as the wannier90 jobs are `w90_pp` and `w90_wann`. The flow body:

1. `pw_scf` → `pw_bands` on the k-path → an internal job that renders the reference band files.
2. `pw_nscf` on the IBZ of the mesh, with the bands the outer window needs and every semicore band.
3. `wjl_nnkp` for the `.nnkp`. It replaces `w90_pp` and with it the `correct_bvector` corrector, so a stencil failure of `wannier nnkp` is a command error the flow reports; to check on the first real run that `generate_nnkp` writes the `auto_projections` block `pw2wannier90.x` expects with `atom_proj`.
4. `superset_shells` at the lowest tier that passes `superset_count` → `pao_dat` per species → `pw2wan_ibz` → `wjl_select_basis`.
5. `_next_step` on the report:

| Outcome | Step |
| --- | --- |
| `selected` | return; with `prefer_small_basis` and smaller `mesh_too_coarse` candidates, once more from 2 on a denser `KMesh` |
| `projector_outside_superset` | 4 with the reported shells or the next tier, `pw2wan_ibz(write_mmn = False)`, reusing the `.immn` and `.ieig` artifacts; at most `max_extensions` times |
| `insufficient_band_coverage` | 2 with more bands |
| `mesh_too_coarse` | 2 on a denser `KMesh`, once |
| `budget_exhausted` | return the report |

`WannierBasisOutput` holds the report, the artifacts of the selected model and the history of steps.

## Decided names

`subspace_projectability` and `hopping_decay` (exported), `BasisCandidate`, `DetachedGroup`, `BasisSelection`, the folder `src/basis_selection/`, the antia jobs `wjl_nnkp` and `wjl_select_basis`, the flow `wannier_basis`.
