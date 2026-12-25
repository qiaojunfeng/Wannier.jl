# AGENTS.md

## Scope
- These instructions apply to the entire repository.
- `CLAUDE.md` is a symlink to this file; edit only `AGENTS.md`.

## Development
- Use the latest stable Julia release.
- From the repo root, instantiate once with `julia --project -e 'using Pkg; Pkg.instantiate()'`.
- After dependency changes, keep the environment in sync with `julia --project -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'`.
- While iterating, run focused tests with `julia --project=test test/runtests.jl <test file name>...`.
  - Example: `julia --project=test test/runtests.jl test/symmetry/symops.jl`.
- This repo uses separate projects for `test` and `docs`; use the matching `--project` flag when needed.

## Testing
- Run the full package test suite from the repo root with `julia --project=test test/runtests.jl`.
  - Add `--jobs=N` to split the test files over `N` worker processes (about 4 min with `--jobs=4`, against 8 serially). The split balances the per-file times every run records in the git-ignored `test/.testitem_times.tsv`, so it needs no list of groups; each worker takes up to about 4 GB.
- If you change docs content or public APIs, also verify the docs build with `julia --project=docs docs/make.jl`.
  - To execute only some examples, list their file stems in `DOCS_EXAMPLES`, e.g. `DOCS_EXAMPLES=sawf_fe,tqc_gaas julia --project=docs docs/make.jl`; the rest build in draft mode (`DOCS_EXAMPLES=none` executes none).
- In tests, call non-exported APIs with module qualification, for example `Wannier.project_covariant!(...)`.
- Put new code in the `src/` folder of its layer, and its tests in the mirrored path: tests of `src/<folder>/<file>.jl` go in `test/<folder>/<file>.jl`, end-to-end dataset runs in `test/integration/`. The "Source layout" section of `docs/src/development/architecture.md` lists what each folder holds.
- To test edits to a dataset without rebuilding its artifact, point `WANNIER_DATASETS_DIR` at a local `WannierDatasets/datasets` checkout; `dataset"..."` then resolves there. Build and test the artifact itself before a release, since it holds only the git-tracked files of the folder.

## Test data
- Tests and documentation pages read their input files from
  [WannierDatasets](https://huggingface.co/datasets/atomology/WannierDatasets),
  as the lazy artifacts of `Artifacts.toml`, through `dataset"<name>"`. Do not
  bundle data files in this repository.
- A feature that needs new input files gets a dataset there first, then a
  test and, when it teaches something, a documentation page that read it.
  The `AGENTS.md` of that repository says what a dataset ships, how to make
  one and how a release is uploaded.
- A download URL names a commit of the `artifacts` branch of that repository,
  `…/resolve/<commit>/<name>.tar.gz`, never the branch: a URL through the
  branch would serve another tarball after the next dataset release and fail
  the hash check of every installed version.
- Wannier.jl and WannierIO.jl bind the same version of a dataset: when a
  binding changes here, change it in `test/Artifacts.toml` of WannierIO.jl too.

## Naming
Name verbosity scales with distance from context: the closer a name sits to
the user-facing API, the more of its meaning it must carry itself; the deeper
it sits inside a mathematical kernel, the shorter it should be, so that the
structure of the mathematics stays visible. Three tiers:

1. **Exported API** (functions, types, keyword arguments): full words, no
   abbreviations, no Unicode — users must be able to guess, type, and grep
   them. Examples: `reconstruct_gauges`, `SymmetricModel`,
   `clean_littlegroup_reps!`, `atol_degeneracy`. Types are nouns. A
   function is named by the noun it returns when that noun says what comes
   back (`spread`, `bloch_irreps`, `site_irreps`, `standard_setting`, as
   `eigvals` in LinearAlgebra); otherwise by a verb acting on its input
   (`decompose_band_representation` returns combinations, not a band
   representation; `reconstruct_gauges`, `localize`), with `!` for mutation.
2. **Internal structure** (unexported helpers, struct fields, cross-file
   plumbing): concise domain abbreviations are welcome when they are either
   community-standard (`mmn`, `amn`, `kpb`, `ibz`, `fbz`, `nnkp`) or defined
   in the glossary below / the file-header comment of the module that owns
   them (`sc`, `ws`, `Lmat`, `ikpb_fbz`). An abbreviation that is neither is a
   bug: spell it out or add it to the glossary.
3. **Mathematical kernels** (function bodies, hot loops, derivation-heavy
   code): very short names, including Unicode, are preferred when they
   mirror a citable derivation — the IBZ SAWF paper and its supplemental
   material (SM), cited as "SM Eq. (…)" (TODO: cite the paper once
   published) — so the code reads like the equations (`Ω`, `ε`, `q`, `𝒦`,
   `M̃` as `Mt`). Anchor rule: the surrounding comment or docstring must
   point to the equation or document section that fixes the notation.
   Unicode never appears in exported names or file names.

Bridge rule: when one object crosses tiers, record the correspondence once,
in the header comment of the owning file (e.g. "`ws.Mt` = M̃, the
Wannier-gauge overlap of SM Eq. (S21) = what the user-facing docs call the
projected overlap matrix"). Renames of public names require prior approval.

Values carry notation; calls carry words. A result type is named after the
function that returns it (`spread` → `Spread`, `symmetry_cost` →
`SymmetryCost`, as `eigen` → `Eigen` in LinearAlgebra). A field or variable
holding a quantity that has a standard symbol in a cited formula uses that
symbol, under the anchor rule (`Spread.Ω`, `ΩI`, `ω`, as `SVD.U`, `S`); a
quantity without one uses a word (`force`, `gain`, `step`). Every function
name is ASCII and spells a symbol out (`_omega_grad`, `_omega_updn`), since
call sites must be typed and grepped. So the Marzari-Vanderbilt spread is
`spread` in the API and in prose, `Ω` as a value, and `omega` in a function
name. `spread` is the API; the `_omega*` functions are the kernels behind
`fg!` and `evaluate`, underscored so that nobody mistakes them for a second
way to get the spread.

Abstract types take the bare noun (`Objective`, `Layout`, `Solver`,
`Observable`, `SmearingFunction`); the `Abstract` prefix is reserved for when
a concrete type already owns that noun (`AbstractSpread` beside `Spread`),
as in Base (`AbstractArray` beside `Array`). Nor does an abstract type repeat
the subsystem it lives in: `Solver`, not `LocalizationSolver`, while it is the
package's only solver hierarchy.

### Glossary of blessed abbreviations
- `sc`  — `SymmetryConstraint`
- `ws`  — workspace struct of the current kernel
- `sb`  — `SchurBasis`
- `ibz` / `fbz` — irreducible / full Brillouin zone
- `kpb` — k+b neighbor bookkeeping (w90 convention)
- link / neighbor / Hermiticity pair — the three terms for the stencil's
  objects, in the code, the docs and the papers alike. A **link** `(k, b)` is
  a kpoint with one b-vector, the directed step from `k` to its **neighbor**
  `k + b` and the object an overlap `M^{(k,b)}` indexes (a *mesh link* on the
  full mesh, an *IBZ link* `(ki, bi)` at an irreducible kpoint); a link
  `(k, b)` and its reverse `(k+b, −b)`, whose overlaps are adjoints, form a
  **Hermiticity pair**. Never "pair", "edge" or "bond" for a link: a bond is
  a real-space bond between atoms, and "pair" is kept for Kramers pairs,
  neighbor-pair matrices (`uHu`), ±R pairs and Hermiticity pairs
- `kstencil` / `kneighbors` — a `KSpaceStencil` (b-vectors and weights, no
  kpoint index) and a `KpointNeighbors` (that stencil applied to a kpoint
  list, with its `kpb` tables). The `k` prefix marks k-space objects, as in
  `kpoints` and `kgrid`; a bare `neighbors` would read as the atomic
  neighbors of `find_neighbors`
- `Mt`, `Dt` — M̃ = U(k)†·M·U(k+b) (Wannier-gauge overlaps), D̃
  (phase-dressed orbital rep). A `t` suffix always means tilde, never
  adjoint or transpose
- `Lmat`, `Rmat` — the star expansion matrices of the SM: the expansion
  matrix 𝓛 of Eq. (C2), `U(kf) = 𝒦_f[U(ki) 𝓛(kf)]`, and the composite
  expansion matrix 𝓡 of Eq. (Rdef) for the link
- `trev` — time-reversal (antiunitary) flag; `trev_x` is the conjugation
  flag of table `x`, i.e. `𝒦_x[A] = conj(A)` when it is set
- `wf` — Wannier function (`n_wann`, `mrwf`, `write_realspace_wf`)
- Wannier representation — the representation of the space group carried by
  the Wannier functions a symmetry constraint enforces: the orbital
  representation D̃ with the centers, stored as a `WannierSymmetry`
  (also the type of the symmetry of tight-binding basis orbitals), whose
  irrep multiplicities are the `m^w` of
  `wannier_feasibility`. Prefer it over a bare "target", which stays plain
  English (the `16c` target, target centers of a center penalty)
- `fg` — fused value+gradient in the Optim.jl `fg!(F, G, …)` convention:
  one sweep produces both, `nothing` in either slot skips it
- `MU` — the M·U product that every spread kernel shares with `Mt`
- `bvec` — one finite-difference **b**-vector of the k-space stencil
  (`bvec_cart`, `bweights`, `n_bvectors`)
- `n_*` — counts. The function is spelled out (`n_wannier`, `n_kpoints`,
  `n_bvectors`, `n_Rvectors`, `n_components`); a local holding the count
  takes the short form (`n_wann`, `n_kpts`, `n_bvecs`, `n_Rvecs`, `n_comps`),
  so it never shadows the function, and never `number_*` or `nkpts`.
  `n_bands` is both: in a scope that calls `n_bands(…)`, read the count
  from the array
  (`n_bands, n_kpts = size(eigenvalues)`)
- `cart` / `frac` — Cartesian (Å, Å⁻¹) / fractional (lattice-relative)
  coordinates; every position-like name says which it is
- `up` / `dn` / `updn` — spin-up channel, spin-down channel, and the
  cross-channel ↑↓ quantity (`overlaps_updn`, `_omega_updn`)
- `symop` — one Seitz symmetry operation `{W|v}` (`WannierIO.SymOp`)
- `ig` / `ih` / `jh` — operation indices: `ig` is the position of ĝ in
  `symops` (`symops[ig].ig == ig`, also the `ig` field of `LittleGroupRep`),
  `ih` that of a little-group element ĥ in the same index space, and `jh` the
  position of ĥ within the little group of one kpoint. A bare lowercase
  `isym` is never an index: it is the parsed `.isym` file
  (`isym = read_isym(...)`), named after its stem like `win` and `nnkp`
- element / label / species — the three words of atom identity, as fixed
  in the "Naming" section of CrystalBase's AGENTS.md. The **element** is
  stored as its atomic number (`atom_numbers`) and written as its symbol
  (`atom_symbols`: `"Fe"`); "symbol" applied to an atom means only that.
  A **label** is the per-site string (`Fe1`, `X1`); per-site data is always
  `atom_labels` (`labels` locally), in `Crystal` and `StandardSetting`
  alike. A **species** is one distinct label as a member of the set of
  them (`unique_species`); use it only at that level, for indices, counts
  and keys (the `orbitals` preferences are keyed per species). `name`
  never refers to atoms
- `L` (and `L_bi`, `L_h`, ...) — an expansion matrix 𝓛_g(k) ≡ D̃(g⁻¹, k)
  (SM Eq. (momentum_transport), `_expansion_matrix`), the n_wann × n_wann
  matrix with `U(gk) = 𝒦_g[U(k) · 𝓛_g(k)]`. `A` is never an expansion
  matrix: it is the `.amn` projection matrix (`read_amn(...).A`, `A_ibz`)
- `dmat`, `d` — the little-group band-space representation
  `d(ĥ, k) = ⟨ψ_m|ĥ ψ_n⟩` (`littlegroup_reps`)
- `a2b` — a mapping from index space `a` to index space `b`, indexed by
  `a` (`fbz2ibz`, `ibz2fbz`, `b2b`, `ikig2rep`); read it as "a to b". Only
  a `wannier` file-conversion command takes the style for formats instead
  (`tb2hr`, `ibz2fbz`); in Julia code it is always an index map
- `tb` — a `TightBindingModel`: persistent Wannier operators on one
  common R-space domain (also the w90 `_tb.dat` stem it is read from and
  written to)
- `Rspace` / `Rvector` / real space — two spaces, told apart by case
  (`docs/src/theory/fourier.md`, "Dual spaces"). A capital `R` is R-space,
  the Bravais translations, Fourier dual of k-space (`KSpaceStencil`):
  `RSpaceDomain` (the finite set of R-vectors in `tb.Rspace`),
  `RSpaceScheme` (the `Rspace_scheme` keyword), `n_Rvectors`; an `Rvector`
  is one point of it. Real space, the continuous positions r dual to the
  plane waves G, is always spelled out (`RealSpaceGrid`, `realspace_wf`;
  `rgrid` is a `RealSpaceGrid`). Lowercase `rspace` is never used, and
  "lattice" alone means the cell basis (`real_lattice`), never a set of
  R-vectors. A symop matrix acting on fractional positions is `direct`, its
  inverse transpose acting on kpoints `reciprocal`
- `WannierOperator` — O(R) = ⟨0m|Ô|Rn⟩ on an `RSpaceDomain`, the R-space
  partner of the k-space `BlochOperator` O(k). "Wannier" names the basis,
  not the gauge: an O(k) in the Wannier gauge is still a `BlochOperator`.
  Helpers acting on O(R) say `wannier` (`_evaluate_wannier_operator`,
  `_zero_wannier_matrix`)
- `WS` / `MDRS` — Wigner--Seitz and minimum-distance replica selection,
  exposed as the `WignerSeitz()` and `MinimumDistance()` R-space schemes
- `residual` / `mismatch` — the two diagnostic suffixes. A `residual` says
  how far one object is from satisfying a constraint or equation, and is 0
  exactly when it holds (`covariance_residual`, `frozen_eigenvalue_residual`);
  a `mismatch` compares two independently obtained objects that should agree,
  symmetric in its two inputs (`eigenvalue_mismatch`,
  `orbital_reps_mismatch`). Do not coin other words (`defect`, `error`,
  `deviation`) for either
- `reconstruct` — map IBZ quantities to the full mesh through the symmetry
  operations (`reconstruct_overlaps`, `reconstruct_gauges`,
  `reconstruct_fbz_files`). The full-mesh states ψ(k) = ĝ₀(k) ψ(ki) it
  assumes are the *reconstructed* states, in the reconstructed gauge. Never
  "unfold", which means supercell band unfolding
- superset — the trial projections a basis is selected from
  (`select_basis`): the orbitals of one projection run, the columns of the
  model's `gauges`, from which every candidate basis is recombined by
  `SymmetricModel(sm, projections, candidates)`. In code the list is
  `projections`, as in that constructor; "superset" names its role in prose,
  docstrings and the report. Never "pool"
- `setting` — an ITA crystallographic setting: cell basis and origin,
  related to the input setting by `x_std = P x + p` (`standard_setting`,
  `StandardSetting`). Never configuration; a configurable value is an
  *option* (`_show_option`)
- w90 file stems (`mmn`, `amn`, `eig`, `nnkp`, `chk`, `spn`, `uHu`) and
  their IBZ variants (`immn`, `iamn`, `ieig`, `isym`)

The w90 file-format vocabulary above is an exception to the tier-1 rule
that exported names spell everything out: `read_mmn`, `write_amn`,
`read_w90_tb` and friends are named after the files the user already has
on disk. It is the users' own vocabulary, so spelling it out ("overlap
matrix file") would make the API harder to guess, not easier. The
exception covers file-format names only — it does not license new
abbreviations elsewhere in the exported surface.

## Tools and the `wannier` command line
`Wannier.Tools` (`src/tools/`) holds the file-to-file workflows: each reads
input files, writes output files and returns its result, so the common tasks
need no knowledge of the core API. Everything else belongs in the core layers;
a Tools function only reads, calls the core, and writes.

- **Commands.** A Tools method marked `@command` is also a subcommand of the
  `wannier` Pkg app in `cli/`. The launcher delegates to `Wannier.Tools.main`.
  Load the symmetry dependencies when executing a command that requires
  their extension methods. Positional arguments are paths, prefixes or the
  few numbers the task needs;
  every argument and keyword carries a type the command line can parse
  (string, `Bool`, integer, real, integer list), with no `kwargs...`. The
  macro reads the types and defaults from the signature, so there is no table
  to keep in sync, and `--help` prints the method's docstring. The first
  paragraph of that docstring is a one-line summary of at most 60 characters,
  which `wannier --help` lists beside the command; a test enforces it.
- **One function per quantity.** When the core already has a function for the
  quantity, the file method is a method of it (`band_structure`,
  `fermi_energy`, `localize`, `extract_bands`), not a second name.
- **Command names.** A command that produces a quantity is named by its noun
  (`band-structure`, `fermi-surface`, `fermi-energy`); one that acts on its
  input files by a verb (`localize`, `extract-bands`, `remix-manifolds`); a
  file conversion by the formats it maps, in the `a2b` style of `w90chk2chk`
  (`tb2hr`); and a command whose job is a wannier90 file for the next program
  by the stem of that file (`nnkp`, `tb`). The command is the function name
  with dashes. `@command "name"` overrides it only where that name already
  means something else in the code: `nnkp` (`generate_nnkp`) and `tb`
  (`tight_binding_model`) are the glossary's variables for a parsed file and a
  `TightBindingModel`, and `ibz2fbz` (`reconstruct_fbz_files`) its index map.
- **`--symmetric`.** A command with an IBZ form takes `symmetric::Bool`: it
  reads the IBZ files with `read_w90_ibz` and gauges of the irreducible
  kpoints, `prefix_u_ibz.mat`. An explicit flag, never the presence of a
  `.isym` next to the inputs, so that a stray file cannot change a result.
- **Keywords** follow the tier-1 rule and mean the same thing in every command:
  `out_prefix` and `out_dir` for outputs, `kgrid` for a uniform mesh,
  `fermi_energy`, and `nothing` for an option that is off, never a sentinel
  value. Outputs default to `out_prefix = "wjl"`, so that they never overwrite
  the wannier90 files of the input prefix; the exception is a file the next
  program finds by that prefix, which defaults to it (`nnkp`, read by
  `pw2wannier90.x`). A command that takes a gauge checks its size and kpoints
  against the model, so that a gauge of another mesh fails with a message.
- **Errors.** Reject invalid input with an `ArgumentError`; the command line
  reports it in one line with exit code 1, and keeps the stack trace of any
  other exception.
- **Gauges** are written as one `prefix_u.mat`, the whole `n_bands × n_wann`
  `U(k)` in DFT band order, as the datasets store them; wannier90's split into
  `u_dis.mat` and `u.mat`, and its band order inside the outer window, belong
  to `write_chk` only.

## Code Style
- Use 4 spaces for indentation.
- Keep implementations small and type-stable where practical.
- Prefer explicit, readable linear algebra.
- Update docstrings and docs pages when changing public APIs in `src/`.
- Document struct fields with DocStringExtensions.jl (loaded in
  `src/Wannier.jl`): put a `"""…"""` docstring directly above each field,
  and `$(FIELDS)` under a `# Fields` heading of the struct's docstring,
  which renders them in the API docs (see `Model`, `KpointNeighbors`). Do
  not describe fields in `#` comments, which the docs never show, or in a
  hand-written `# Fields` list, which drifts from the struct. Field
  docstrings are ordinary string literals, so LaTeX backslashes are doubled
  (``` ``\\mathbf{b}`` ```). Julia drops the docstring of a `const` field of a
  mutable struct, so describe such fields in the struct's prose instead.
- Add or update tests for behavior changes, including edge cases for dimensions/units/conventions.
- If a local variable has the same name as a keyword argument, Julia lets you omit the keyword name in the call, for example `foo(x; y)`.
- An optional argument that has a natural value takes it as its default, when that value is a short expression of the earlier arguments that reads as what it means (`frozen_ibz = sm.frozen_states`, `keep_wfs = 1:n_wannier(model)`); a longer derivation stays in the body. `nothing` is the default only for a genuinely absent input or an option that is off, written `Union{Nothing, X}`, `Nothing` first, without an alias. A required keyword has no default (`law::OperatorLaw`), not a `nothing` that throws.

## Argument order
One rule for every function, exported or not: **caller-owned outputs first,
scratch last, and in between from longest-lived to most frequently varying**
— the subject (`model`, `tb`, `prob`), then configuration in the order it is
resolved (`obj`, `layout`, `evaluation`, `solver`, observables), then the
point of evaluation (`U`, `x`, `kpoints`), then `ws`.

```julia
fg!(F, GU, model, obj, U, ws)
assemble_gauge!(model, layout, x, ws)
pullback_gradient!(g, model, layout, ws)
default_layout(model, obj)
default_evaluation(model, obj, layout)
allocate_workspace(model, obj, layout, evaluation)
Problem(model, obj, layout; evaluation)
localize(model, obj, layout)
interpolate(tb, observables, kpoints)
solve(prob, solver)
```

Why: optional positional arguments must be trailing in Julia, and a default
may reference the arguments before it, so each resolution trait becomes the
default of the next slot (`layout = default_layout(model, obj)`). It also
matches the ecosystem (`solve(prob, alg)`, `ForwardDiff.gradient!(out, f, x,
cfg)`) and the optimizer callback, which closes over everything but `x`.

- **Positional vs keyword.** Positional when the argument is only meaningful
  once the preceding ones are fixed and methods dispatch on it (`obj`,
  `layout`); keyword when a caller would set it on its own while leaving an
  earlier optional at its default (`evaluation`). Internal traits that dispatch
  on such an option take it positionally.
- **`ws` is scratch even when mutated.** A `!` may refer to mutating `ws`
  alone; that does not move `ws` to the front. The exception is a function
  whose whole job is filling it (`_prepare_*_workspace!`): there `ws` is the
  output and goes first.
- **Numbers.** A number that parameterizes an objective or observable travels
  inside it (`evaluate(sm, CoupledSpins(MarzariVanderbilt(), λ), (U_up, U_dn))`, not
  `spread(sm, U_up, U_dn, λ)`). Other required numbers count as
  configuration and precede the point of evaluation
  (`compute_fermi_energy(tb, n_electrons, kBT, smearing, kgrid)`); tuning
  thresholds are keywords.
- **Array operands.** A function that reads or transforms an array (a gauge,
  an operator) takes that array first, and its in-place `!` form keeps the
  same order (`sort`/`sort!`, `permutedims(A, perm)`):
  `project_covariant(U, sc)`, `project_covariant!(U, sc)`,
  `transform_gauge(O, U)` (transforms `O` by `U`),
  `initial_variables(U_ibz, sb)`.
- **Exceptions.** Function arguments go first (do-block syntax); IO streams
  and filenames go first (`write(io, x)`, `read_mmn(filename)`); `a2b`-style
  names take arguments in name order (`_map_fbz_to_ibz(kpoints_fbz,
  kpoints_ibz, symops, kgrid)`); mathematical kernels may follow the order of the
  equation they implement, under the anchor rule above.

## PR checklist
- Recommended PR title format: `<short summary>`
