# # Band representations: constructive test, silicon

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial reproduces the silicon rows of the constructive
band-representation table of the paper on symmetry-adapted Wannier functions
(SAWF) optimized on the irreducible Brillouin zone. Every number printed below
is compared with the value shipped in the `reference/` folder of the dataset.

Topological quantum chemistry classifies a set of bands by whether its
little-group irreps at the maximal k-points are those induced from
localized orbitals at some Wyckoff position. The SAWF machinery turns that
classification into a *constructive* test: choose a target (Wyckoff position,
site irrep), and either the constrained localization produces the Wannier
functions or it fails, in one of two ways. The pointwise feasibility
condition ``m_f \le m_w \le m_b`` (frozen, target and band multiplicity of an
irrep; for an isolated band set every state is frozen, ``m_f = m_b``, so it
reads ``m_w = m_b``) can be violated at a sampled k-point, which is
eigenvalue-detectable; or it can hold everywhere on the mesh while the
constrained spread refuses to converge with mesh refinement, which is
eigenvalue-invisible.

The four valence bands of silicon are an obstructed atomic insulator: their
charge centers sit at the bond midpoints (Wyckoff `16c`), not on the atoms
(`8a`). Three four-dimensional targets on meshes from ``4^3`` to ``10^3``:

| target | orbital | expectation |
|---|---|---|
| `16c` | ``A_{1g}`` at the four bond midpoints | feasible everywhere, spread converges |
| `8a` | ``E`` on the two atoms | infeasible at Γ |
| `16d` | ``A_{1g}`` at the four empty ``\bar 3m`` sites | infeasible at L; passes on odd meshes, which miss L |
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles

root = dataset"Si2_wyckoff"
reference_dir = joinpath(root, "reference")
readdir(root)

#=
## Layout of the dataset

The eigenvalues and overlaps on the irreducible mesh (`kN/Si2.ieig`,
`kN/Si2.immn`) do not depend on the target; only the projections and the
representation data do (`kN/<target>/Si2.{iamn,isym,nnkp,win}`). Each
target folder links the shared files (`kN/<target>/Si2.ieig ->
../Si2.ieig`, likewise `.immn`), so [`read_w90_ibz`](@ref) reads a target
from one prefix.
=#
build(mesh, target) = read_w90_ibz(
    joinpath(root, "k$mesh", target, "Si2")
)
sm = build(6, "16c")

#=
## Feasibility at every irreducible k-point

[`wannier_feasibility`](@ref) lists, per irreducible k-point and irrep, the
multiplicities in the frozen space, the Wannier representation and the band
space. The `16c` target passes everywhere. The `8a` target fails at Γ: the
band irreps ``\Gamma_1^+ \oplus \Gamma_5^+`` contain a three-dimensional
irrep that no four-dimensional representation induced from `8a` provides.
=#
wannier_feasibility(build(6, "8a"))

#=
The `16c`- and `16d`-induced band representations differ only at L
(``L_3^-`` against ``L_3^+``). Even meshes contain L and reject `16d` there;
odd meshes sample Γ but neither X nor L, and `16d` passes the pointwise test
on them.
=#
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
#=
The offending kpoints are named by the band-representation extension, which
loading `Crystalline` and `Spglib` activates: given the standard setting of
the crystal ([`standard_setting`](@ref), more below), the report labels every
kpoint with its kpoint locus ([`kpoint_locus`](@ref), the set of kpoints
sharing one little group), with its free parameters off the special points,
e.g. `Σ(0.75)` for the end point K of the Σ line.
=#
import Crystalline, Spglib
win = read_win(joinpath(root, "k8", "16c", "Si2.win"))
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
@printf("%-5s %-6s %-9s %-12s %s\n", "mesh", "target", "feasible", "infeasible at", "reference")
for mesh in 4:10, target in ("16c", "8a", "16d")
    local s = build(mesh, target)
    report = wannier_feasibility(s; setting)
    labels = unique(report.klabels[infeasible_kpoints(report)])
    ## print the special kpoints among the offenders; the 8a target also fails on lines and planes
    special = filter(l -> !occursin('(', l), labels)
    n_other = length(labels) - length(special)
    row = findfirst(i -> feasibility.mesh[i] == mesh && feasibility.target[i] == target, eachindex(feasibility.mesh))
    @printf(
        "%-5d %-6s %-9s %-12s %s\n", mesh, target, isfeasible(report),
        join(special, ",") * (n_other > 0 ? " +$n_other on lines/planes" : ""),
        feasibility.feasible[row]
    )
end

# With `setting`, every entry of the report also carries the BCS label of its
# irrep (coreps under time reversal). The `16d` target fails at L because its
# ``L_3^+`` has no copy in the bands, which carry the ``L_3^-`` of `16c`:
report_16d = wannier_feasibility(build(8, "16d"); setting)
report_16d[findfirst(==("L"), report_16d.klabels)]

#=
## Irrep labels and the band representation from the DFT data

The pointwise test above compares representation matrices without naming
them. The band-representation extension, loaded above, names them in the labels of the Bilbao Crystallographic
Server and runs the inverse problem: from the irreps of the DFT bands to
the band representations that can host them, and to trial orbitals that
realize one.

Labels are defined in the standard setting of the space group.
[`standard_setting`](@ref) finds it; among the settings related by the
Euclidean normalizer of Fd-3m (which swaps 8a ↔ 8b and 16c ↔ 16d) it picks
the one with the atoms on the lowest Wyckoff letters, so the Si atoms are on
8a and the bond centers on 16c, as in the tables above.
=#
setting

# The four valence bands on the ``8^3`` mesh, which contains every maximal
# kpoint, multiplet by multiplet:
bands = bloch_irreps(build(8, "16c"), setting)

# The three targets induce, without any mesh, ``L_3^-`` for `16c` and
# ``L_3^+`` for `16d`; `8a` differs already at Γ:
for target in ("16c", "16d", "8a")
    projections = read_nnkp(joinpath(root, "k8", target, "Si2.nnkp")).projections
    println(target, ": ", induced_irreps(projections, setting))
end

# The bands are exactly one band representation, `A₁g` induced from the bond
# centers:
combinations = decompose_band_representation(bands)

# and [`suggest_projections`](@ref) turns it into the `16c` projections of
# this dataset, the s orbitals on the bond centers:
print(format_projections(suggest_projections(only(combinations), setting)))

# [`decompose_site_orbitals`](@ref) asks the question per site: which site
# irreps the orbitals of one shell carry, and which real harmonics span them.
# At the bond centers (site symmetry -3m) the d shell splits into A₁g + 2Eg,
# each a set of harmonics with the local z along the bond:
decompose_site_orbitals(setting, "16c", 2)

#=
### Site irreps and what they induce

An orbital shell carries only some site irreps. [`site_irreps`](@ref) lists
all of them, each with the lowest angular momentum whose harmonics carry it.
At the atoms (site symmetry ``\bar 43m``), A₂ first occurs at ``l = 6``: no
w90 projection spans it, and no shell up to f shows it.
=#
site_irreps(setting, "8a")

#=
[`induced_irreps`](@ref) also induces from site irreps directly, from the
whole list at once or from `site => site irrep` pairs, the labels as printed
or in ASCII (`"8a" => "A2"`). At Γ this proves the failure of the `8a` target
above: the bands carry the three-dimensional ``\Gamma_5^+``, which only
``T_2`` provides among the 8a irreps, with six bands. Four bands from 8a are
two of A₁, A₂ or one E, none of which induces a three-dimensional irrep at Γ.
=#
for (label, r) in zip(site_irreps(setting, "8a").labels, induced_irreps(site_irreps(setting, "8a"), setting))
    println(rpad(label, 3), r.dimension, " bands, Γ: ", join(first.(r.irreps[findfirst(==("Γ"), r.klabels)]), " + "))
end

# A four-band candidate from 8a, typed as pairs, misses the bands already at Γ
# (and at X and L):
irreps_mismatch(bands, induced_irreps(["8a" => "A1", "8a" => "A2"], setting))

#=
### A mesh that misses maximal kpoints

The ``5^3`` mesh samples Γ but neither X, W nor L. Its bands are under-determined:
[`decompose_band_representation`](@ref) with `allow_missing_kpoints = true`
returns both `16c` and `16d`, which agree at Γ.
=#
bands5 = bloch_irreps(build(5, "16c"), setting)
candidates = decompose_band_representation(bands5; allow_missing_kpoints = true)

#=
[`induced_irreps`](@ref) of a combination gives its content at every maximal
kpoint, so it says where the candidates differ and which kpoints to compute.
Against the ``8^3`` bands, [`irreps_mismatch`](@ref) keeps `16c` and rejects
`16d` at L alone: the bands at L, a non-self-consistent run on one kpoint,
would settle the question that the false pass on the odd meshes leaves open.
=#
for c in candidates
    mismatches = irreps_mismatch(induced_irreps(c, setting), bands)
    println(c, ": ", isempty(mismatches) ? "agrees at every maximal kpoint" : join(string.(mismatches), "; "))
end

#=
## Converged spreads

For the feasible cases the constrained localization (Schur layout, gradient
tolerance ``10^{-8}``) is run on every mesh. The shipped gauges make this
page fast; set `WANNIER_TUTORIAL_OPTIMIZE=1` to re-optimize (a few minutes
in total).

The `16c` spread converges from below, 6.43 to 8.49 Å², with increments that
shrink from 0.69 to 0.13 Å², all four spreads equal and the centers at the
bond midpoints. On the odd meshes the `16d` localization fails: it stops at
the first iteration on a vanishing diagonal overlap
(`termination_reason = :vanishing_overlap`), so the spreads listed for it are
those of the stopped gauges, not minima. The false pass of the pointwise test
is exposed by the localization itself: no smooth gauge realizes the target.
=#
spreads = read_table(joinpath(reference_dir, "spreads.csv"))
optimize = get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
function sawf_gauge(mesh, target, sm)
    U_ibz = optimize ? localize(sm; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1, show_every = 0) :
        read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_u_ibz.mat")).U
    return reconstruct_gauges(U_ibz, sm.constraint), U_ibz
end
results = Dict{Tuple{Int, String}, Any}()
@printf("%-5s %-6s %12s %12s %12s %12s\n", "mesh", "target", "Ω (Å²)", "reference", "min ω_n", "max ω_n")
for i in eachindex(spreads.mesh)
    mesh, target = Int(spreads.mesh[i]), String(spreads.target[i])
    local s = build(mesh, target)
    U_fbz, U_ibz = sawf_gauge(mesh, target, s)
    full = Wannier.Model(s)
    sp = spread(full, U_fbz)
    results[(mesh, target)] = (; sm = s, U_fbz, U_ibz, sp)
    @printf("%-5d %-6s %12.6f %12.6f %12.6f %12.6f\n", mesh, target, sp.Ω, spreads.omega_sawf_A2[i], minimum(sp.ω), maximum(sp.ω))
end

# The `16c` centers sit at the bond midpoints, ``\tfrac18(1,1,1)`` and its
# partners in fractional coordinates, on every mesh:
sm10 = results[(10, "16c")].sm
inv_lattice = inv(real_lattice(sm10))
[round.(inv_lattice * r; digits = 8) for r in results[(10, "16c")].sp.r]

#=
## R-space hopping decay

The symmetrized R-space Hamiltonian on the ``9^3`` mesh makes the
difference between a converged and an obstructed target explicit. The
largest hopping per distance shell decays faster for `16c` than for `16d`
(whose Hamiltonian comes from the stopped gauge): at 20–25 Å it is about
twenty times smaller.
=#
decay = read_table(joinpath(reference_dir, "hopping_decay_k9.csv"))
@printf("%-6s %-10s %14s %14s\n", "target", "shell (Å)", "max |H| (meV)", "reference")
for target in ("16c", "16d")
    r = results[(9, target)]
    tb = TightBindingModel(r.sm, r.U_ibz; centers = :target)
    H = tb.operators.hamiltonian.coefficients
    R = norm.(tb.Rspace.vectors_cart)
    for (lo, hi) in ((0, 5), (5, 10), (10, 15), (15, 20), (20, 25))
        idx = findall(x -> lo <= x < hi, R)
        isempty(idx) && continue
        value = 1000 * maximum(maximum(abs, view(H, :, :, i)) for i in idx)
        row = findfirst(i -> decay.target[i] == target && decay.shell_min_A[i] == lo, eachindex(decay.target))
        @printf("%-6s %2d–%-7d %14.4f %14.4f\n", target, lo, hi, value, 1000 * decay.max_hopping_eV[row])
    end
end

#=
## Figure

Spread against mesh size for the two feasible targets, and the hopping decay
on the ``9^3`` mesh.
=#
using CairoMakie

fig = Figure(; size = (900, 380))
ax = Axis(fig[1, 1]; xlabel = "mesh N (N³ k-points)", ylabel = "Ω (Å²)", title = "constrained spread")
for (target, color, marker) in (("16c", :seagreen, :circle), ("16d", :firebrick, :utriangle))
    rows = spreads.target .== target
    scatterlines!(ax, Int.(spreads.mesh[rows]), Float64.(spreads.omega_sawf_A2[rows]); color, marker, markersize = 12, label = "$target target")
end
axislegend(ax; position = :lt)
bx = Axis(fig[1, 2]; xlabel = "|R| shell (Å)", ylabel = "max |H(R)| (meV)", yscale = log10, title = "hopping decay, 9³ mesh")
for (target, color) in (("16c", :seagreen), ("16d", :firebrick))
    rows = decay.target .== target
    shell_centers = (Float64.(decay.shell_min_A[rows]) .+ Float64.(decay.shell_max_A[rows])) ./ 2
    scatterlines!(bx, shell_centers, 1000 .* Float64.(decay.max_hopping_eV[rows]); color, label = target)
end
axislegend(bx; position = :rt)
fig

#=
## Irrep labels along a band path

The labels of the DFT bands above exist only at the maximal kpoints of the
mesh. The symmetry-adapted tight-binding model carries its orbital
representation, so [`kpath_irreps`](@ref) labels its bands at every kpoint
of a path: maximal kpoints, lines (Δ, Λ, …) and planes, each with the irreps
of its little group. The `16c` model is closed under the space group, so the
labels are exact, and at the maximal kpoints they are those of the DFT bands
on the ``8^3`` mesh.

The path goes through the BCS corners of the fcc zone, given in the
conventional reciprocal basis of the standard setting and mapped to the
input basis by ``k = P^T k_\mathrm{std}``.
=#
r8 = results[(8, "16c")]
tb8 = TightBindingModel(r8.sm, r8.U_ibz; centers = :target)
corner(k_std) = transpose(setting.transformation) * k_std
kpath = resample(
    KPath(
        reciprocal_lattice(real_lattice(r8.sm)),
        [Subpath(corner.([[0, 0, 0], [0, 1, 0], [1 / 2, 1, 0], [1 / 2, 1 / 2, 1 / 2], [0, 0, 0]]), ["Γ", "X", "W", "L", "Γ"])],
    );
    n_points_first_segment = 40,
)
kpath_labels = kpath_irreps(tb8, setting, kpath)

# At the maximal kpoints the multiplets and their labels agree with the DFT
# `.isym` data:
multiplet_labels(multiplets) = [join(first.(m.irreps), "+") for m in multiplets]
for (name, dft_multiplets) in zip(bands.klabels, bands.multiplets)
    ik = findfirst(==(name), kpath_labels.klabels)
    println(rpad(name, 3), multiplet_labels(kpath_labels.multiplets[ik]), "  DFT: ", multiplet_labels(dft_multiplets))
end

# Along the lines, the labels obey the compatibility relations with their
# endpoints, which [`compatibility_relations`](@ref) lists, e.g.
# ``\Gamma_5^+ \to \Delta_3 + \Delta_5`` along Γ–X:
compatibility_relations(setting, "Γ", "Δ")

# Without the line, every line through the point; without the point either,
# the whole table between the special points and the lines, here with
# ``L_3^- \to \Lambda_3`` along L–Γ:
compatibility_relations(setting)

# A [`CompatibilityViolation`](@ref) would flag a broken symmetry, a
# degeneracy tolerance that splits multiplets, or bands crossing between two
# sparse path points.
kpath_labels.violations

# The labels at the special kpoints can be drawn on the band structure with
# the `irreps` option of the band plot:
energies = band_structure(tb8, kpath).band_energy
fig, ax, plt = Wannier.get_bandplot(kpath, energies; irreps = kpath_labels)
fig

#=
## What to take away

- A target whose induced band representation differs from the bands at a
  maximal k-point is rejected there, provided the mesh samples that point.
- On meshes that miss the decisive point the pointwise test passes, but the
  constrained spread grows with refinement and the R-space Hamiltonian
  decays slowly: the mesh-refinement test catches what the eigenvalues cannot.
- On such a mesh, inducing each candidate of the decomposition names the
  kpoints where they differ, here L, before any localization is run.
=#
