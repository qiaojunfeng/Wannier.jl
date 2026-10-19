# # Symmetry-adapted Wannier functions: ZrSiS with spin–orbit coupling

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial reproduces the ZrSiS example of the paper on symmetry-adapted
Wannier functions (SAWF) optimized on the irreducible Brillouin zone (IBZ):
the nonsymmorphic, fully relativistic case. Every number printed below is
compared with the value shipped in the `reference/` folder of the dataset.

ZrSiS (space group P4/nmm) has band crossings along the Brillouin-zone
boundary that the nonsymmorphic symmetry protects: at X, M, R and A the
spin–orbit-coupled bands come in fourfold degenerate quartets. None of these
points lies on the coarse mesh the Wannier functions are built on, so their
degeneracy tests the interpolant off the mesh. An ordinary MLWF interpolant
splits the quartets by tens to hundreds of meV. The symmetry-adapted gauge
alone keeps them degenerate to ``10^{-7}`` meV: with minimum-distance
replicas, a covariant gauge gives a covariant interpolant, and what is left is
the covariance residual of the optimizer. The operator symmetrization (OS),
one little-group average of the IBZ inputs before the Fourier sum, removes
that residual (SAWF + OS). Off-mesh *symmetry* is thus set by the gauge,
while off-mesh *accuracy*, the RMS error against DFT, is set by the mesh
density and is comparable for MLWF and SAWF.

The dataset is the 5 × 5 × 3 comparison mesh of the Supplementary Material
(75 full-mesh, 12 irreducible k-points). The 7 × 7 × 5 mesh of the main-text
figure (245 / 30 k-points) is in the reproduction archive of the paper; its
numbers are quoted at the end.

We will

1. read the spinor IBZ files and check feasibility
2. load the shipped gauges and compare spreads and residuals
3. interpolate along Γ–X–M–Γ–Z–R–A–Z and compare with DFT
4. measure the quartet widths at X, M, R, A and the doublets at Z
5. repeat the interpolation with Wigner–Seitz replicas, a realization that
   is not covariant, and apply OS to an MLWF gauge, which is not covariant
6. draw the bands and the quartet widths
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
using TOML

dataset_dir = dataset"ZrSiS_soc"
prefix = joinpath(dataset_dir, "ZrSiS")
reference_dir = joinpath(dataset_dir, "reference")
gauges_dir = joinpath(dataset_dir, "gauges")
readdir(dataset_dir)

#=
## The spinor IBZ files

The IBZ files (`.iamn`, `.immn`, `.ieig`, `.isym`) exclude the 16 Zr semicore
spinor bands, keep 80 bands and target 56 spinor Wannier functions: Zr s and
d, Si s and p, S s and p, each with both spin components. The five decimals of
the `.nnkp` file do not preserve the ``z`` parameters of the 2c sites, so
[`read_w90_ibz`](@ref) snaps each center to the full-precision atom position
of the `.win` file (see [`snap_centers`](@ref)).
=#
sm = read_w90_ibz(prefix)

#=
The frozen window comes from `dis_froz_max` in the `.win` file: every state
up to ``E_F + 2`` eV is frozen, 28 to 40 states per k-point. The symmetric
problem is feasible everywhere. The frozen counts are those of the 12 IBZ
k-points, which the symmetry copies to the rest of the mesh.
=#
frozen_counts = vec(sum(sm.frozen_states; dims = 1))
(extrema(frozen_counts), isfeasible(wannier_feasibility(sm)))

#=
## Optimized gauges

Two gauges are shipped, named after the method keys of the paper's
reproduction archive: the ordinary MLWF optimized on the reconstructed full
mesh (`mlwf_reconstructed`), and the SAWF gauge on the irreducible
representatives (`sawf_schur`). The paper also optimizes an MLWF directly
from a full-mesh Wannier90 run (`mlwf`, the *direct MLWF*); its input files
are 130 MB (420 MB on the dense mesh), so its result enters this page only
through the reference numbers in `reference/`.

The page reads the stored gauges; set `WANNIER_EXAMPLES_RECOMPUTE=1` to rerun
the optimizations (about
20 minutes for the MLWF, under a minute for the SAWF, on eight cores). Both
stop on the gradient alone. The SAWF converges. The capped MLWF run does not,
and its landscape has a discrete set of nearby minima, so the start decides
which one it reaches. The shipped MLWF gauge is the lowest of ten restarts,
from the plain projection start and from nine seeded perturbations of size
``10^{-2}`` of it (`perturbation` and `seed` of
[`OptimLBFGS`](@ref Wannier.OptimLBFGS)); `reference/mlwf_restarts.csv`
lists every run. With these restarts the direct and the reconstructed MLWF
reach the same minimum, while the plain start alone, the single run below,
ends about 0.5 Å² higher.
=#
## a long run returns its stored result, unless the environment sets
## WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
read_gauge(name) = read_u_mat(joinpath(gauges_dir, name)).U
# the full mesh reconstructed from the IBZ files, for the MLWF
model = Wannier.Model(sm)

solver = (; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0, spread_tol = 0, show_every = 0)
U_recon = stored(() -> localize(model; solver...), read_gauge("mlwf_reconstructed_u.mat"))
U_sawf_ibz = stored(() -> localize(sm; solver...), read_gauge("sawf_schur_u_ibz.mat"))
U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)
size(U_recon), size(U_sawf_ibz)

#=
The SAWF spread is ``10`` Å² larger than the MLWF one: with 56 functions and
a window that freezes up to 40 states per k-point, the symmetry constraint
costs real localization here. The paper's point is what it buys. The
reference is the sum of the per-function spreads of the shipped gauge in
`wannier_functions_<method>.csv`, which is also the final objective of the
optimizer run in `method_metrics.csv`.
=#
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
## one row of a reference table, by its `method` column
reference_row(table, method) = map(column -> column[findfirst(==(method), table.method)], table)
Ω_reference(method) = sum(read_table(joinpath(reference_dir, "wannier_functions_$method.csv")).spread_A2)
for (name, key, U) in (
        ("reconstructed MLWF", "mlwf_reconstructed", U_recon),
        ("SAWF", "sawf_schur", U_sawf),
    )
    @printf("%-20s Ω = %.9f Å²   reference %.9f\n", name, spread(model, U).Ω, Ω_reference(key))
end
@printf("%-20s Ω = %.9f Å²   (reference, full-mesh files not shipped)\n", "direct MLWF", Ω_reference("mlwf"))

# The MLWF gauge is far from covariant; the SAWF gauge is covariant to the
# noise of the spinor representation matrices.
symmetry_residual(U_recon, sm)

#
(covariance_residual(U_sawf_ibz, sm), reconstruction_residual(U_sawf, U_sawf_ibz, sm))

#=
## Interpolants and frozen states

Three tight-binding models with the default minimum-distance (MD) replicas:
the Fourier interpolant of the MLWF gauge, the raw Fourier interpolant of the
reconstructed SAWF gauge, and SAWF + OS: [`TightBindingModel`](@ref) of a
`SymmetricModel` takes the symmetry from the constraint and symmetrizes the
operators once, around the Wannier centers computed from the gauge, so it
shares the replica selection of the raw one. For a covariant gauge the MD
realization is already closed under the symmetry: the symmetrization adds no
lattice vector.
=#
interpolants(scheme) = (;
    mlwf_reconstructed = TightBindingModel(model, U_recon; Rspace_scheme = scheme),
    sawf_raw = TightBindingModel(model, U_sawf; Rspace_scheme = scheme),
    sawf_os = TightBindingModel(sm, U_sawf_ibz; Rspace_scheme = scheme, atol = 1.0e-6),
)
tb_md = interpolants(MinimumDistance())
(n_Rvectors(tb_md.sawf_raw), n_Rvectors(tb_md.sawf_os))

# Frozen states survive in the SAWF subspace: through the gauge, its Fourier
# interpolant on the mesh, and SAWF + OS.
mesh_validation = reference_row(read_table(joinpath(reference_dir, "mesh_validation.csv")), "sawf_schur")
@printf(
    "frozen-eigenvalue residual: gauge %.3e, raw Fourier %.3e, SAWF + OS %.3e eV (reference %.3e, %.3e, %.3e)\n",
    frozen_eigenvalue_residual(model, U_sawf), frozen_eigenvalue_residual(model, tb_md.sawf_raw),
    frozen_eigenvalue_residual(model, tb_md.sawf_os), mesh_validation.projected_frozen_max_error_eV,
    mesh_validation.raw_fourier_frozen_max_error_eV, mesh_validation.os_fourier_frozen_max_error_eV
)

#=
## Interpolation along Γ–X–M–Γ–Z–R–A–Z

The path has 40 points on the first segment, 292 in total, and the DFT
reference bands (Quantum ESPRESSO `bands.x`) were computed on exactly these
points.
=#
win = read_win("$prefix.win")
generated = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"]; n_points_first_segment = 40)
points = [Wannier.Vec3(round.(k; digits = 14)) for k in kpoints(generated)]
kpath = KPath(reciprocal_lattice(generated), points, ticks(generated)...)
x = cumulative_distances(kpath)
tick_index = Dict(zip(ticks(kpath).labels, ticks(kpath).indices))

# The DFT bands, 96 per k-point, from the gnuplot output of `bands.x`.
gnu = read(joinpath(reference_dir, "ZrSiS_bands.dat.gnu"), String)
blocks = [readdlm(IOBuffer(block)) for block in split(strip(gnu), "\n\n")]
E_dft = permutedims(reduce(hcat, [block[:, 2] for block in blocks]))   # 96 × 292
size(E_dft)

# The Fermi energy, the excluded semicore bands and the frozen window are
# those of the `.win` file. The direct MLWF bands come from the reference
# table, as `n_wannier × n_kpoints` like the interpolated ones.
E_F = win["fermi_energy"]
excluded = length(win["exclude_bands"])
interpolated_bands(tbs) = map(tb -> interpolate(tb, BandEnergy(), points).band_energy, tbs)
## the columns <method>_band<i>_eV of one method in `dir`/bands.csv
function reference_energies(dir, method)
    table = read_table(joinpath(dir, "bands.csv"))
    return permutedims(reduce(hcat, [getproperty(table, Symbol("$(method)_band$(i)_eV")) for i in 1:n_wannier(model)]))
end
bands_md = merge((; mlwf = reference_energies(reference_dir, "mlwf")), interpolated_bands(tb_md))
maximum(abs, bands_md.sawf_os - reference_energies(reference_dir, "sawf_os"))

#=
The interpolation error is measured as the RMS over every DFT state below
the frozen-window cutoff, [`band_energy_residual`](@ref), comparing
energy-ordered eigenvalues by index: the lowest Wannier band belongs to the
lowest DFT band above the excluded ones. On this coarse mesh the SAWF is a
few meV worse than the MLWF; on the 7 × 7 × 5 mesh of the paper it is
slightly better (10.29 against 11.50 meV for the direct MLWF). The RMS is
set by the off-mesh truncation of the mesh, not by the symmetry, and its
difference between gauges has no systematic sign.
=#
labels = (;
    mlwf = "direct MLWF", mlwf_reconstructed = "reconstructed MLWF",
    sawf_raw = "SAWF", sawf_os = "SAWF + OS",
)
frozen_rms_meV(E) = 1000 * band_energy_residual(
    E, E_dft; bands = (excluded + 1):size(E_dft, 1), window = (-Inf, win["dis_froz_max"])
).rms
## the RMS of the four interpolants against the reference table of `dir`
function print_rms(bands, dir)
    table = read_table(joinpath(dir, "table_interpolation.csv"))
    for key in keys(labels)
        @printf(
            "%-20s frozen-window RMS = %.4f meV   reference %.4f\n", labels[key],
            frozen_rms_meV(bands[key]), reference_row(table, String(key)).frozen_rms_meV
        )
    end
    return nothing
end
print_rms(bands_md, reference_dir)

#=
## Protected quartets at X, M, R, A

The reference states are DFT bands 37–48, three quartets around the Fermi
level at each of the four boundary points. To compare, the twelve DFT states
at a k-point are matched to Wannier eigenvalues by an order-preserving
minimum-squared-error matching, the same rule as the paper: the contiguous
block of twelve Wannier bands of least squared error
(`band_energy_residual` with `block_search = true`); the width of a matched
quartet is then the largest minus the smallest of its four Wannier energies.
=#
function matched_bands(E, ik, selected)
    residual = band_energy_residual(view(E, :, ik:ik), view(E_dft, :, ik:ik); bands = selected, block_search = true)
    return only(residual.first_band) .+ (0:(length(selected) - 1))
end

selected = 37:48     # the DFT bands of the three quartets
quartets = [(point, quartet) for point in ("X", "M", "R", "A") for quartet in (37:40, 41:44, 45:48)]
width(E, ik, idx) = 1000 * (maximum(E[idx, ik]) - minimum(E[idx, ik]))
## the width (meV) of every quartet in the matched Wannier spectrum `E`
function quartet_widths(E)
    return map(quartets) do (point, quartet)
        ik = tick_index[point]
        matched = matched_bands(E, ik, selected)
        width(E, ik, matched[indexin(quartet, selected)])
    end
end
## the widths of the four interpolants against the reference table of `dir`
function print_widths(bands, dir)
    degeneracies = read_table(joinpath(dir, "table_degeneracies.csv"))
    widths = map(quartet_widths, bands)
    @printf("%-3s %-6s %10s %12s %12s %12s %12s\n", "k", "bands", "DFT", values(labels)...)
    for (i, (point, quartet)) in enumerate(quartets)
        @printf(
            "%-3s %-6s %10.3e %12.3e %12.3e %12.3e %12.3e\n", point, "$(first(quartet))-$(last(quartet))",
            width(E_dft, tick_index[point], quartet), (widths[key][i] for key in keys(labels))...
        )
    end
    for key in keys(labels)
        reference = getproperty(degeneracies, Symbol("$(key)_gap_meV"))
        @printf("%-20s max width %.3e meV (reference %.3e)\n", labels[key], maximum(widths[key]), maximum(reference))
    end
    return widths
end
widths_md = print_widths(bands_md, reference_dir);

# The smallest and largest quartet width (meV) of the two MLWF interpolants:
extrema(vcat(widths_md.mlwf, widths_md.mlwf_reconstructed))

#=
The SAWF + OS widths are roundoff, which changes with the BLAS threading and
summation order, so they agree with the reference only in magnitude.
Both MLWF interpolants split the protected quartets by tens to hundreds of
meV, the range above. The raw interpolant of the SAWF gauge keeps them
degenerate to ``10^{-7}`` meV: the symmetry comes from the gauge, and what
remains is its covariance residual, at the optimizer tolerance. SAWF + OS
removes that residual and reaches roundoff, ``10^{-11}`` meV. The
symmetrization changes the SAWF interpolant by no more than it changes it on
the mesh, a few ``10^{-9}`` eV:
=#
md_summary = TOML.parsefile(joinpath(reference_dir, "summary.toml"))
@printf(
    "max |raw SAWF − SAWF + OS| along the path: %.3e eV (reference %.3e)\n",
    maximum(abs, bands_md.sawf_raw - bands_md.sawf_os), md_summary["max_raw_to_os_sawf_difference_eV"]
)

#=
### Doublets at Z

At Z the DFT bands 45–48 form two distinct Kramers doublets 16 meV apart.
The splitting *within* a doublet tests the symmetry, the separation of the
two doublet means tests the accuracy of the energies. The MLWFs split the
doublets by several meV and SAWF + OS does not; on this coarse mesh
every interpolant misplaces the upper doublet by 80 meV or more, so neither
reproduces the separation: exact degeneracies and accurate doublet energies
are distinct properties.
=#
iz = tick_index["Z"]
doublets = read_table(joinpath(reference_dir, "table_Z_doublets.csv"))
@printf("%-20s %16s %16s %16s\n", "interpolant", "45-46 split", "47-48 split", "separation (meV)")
@printf("%-20s %16.3e %16.3e %16.3f\n", "DFT", width(E_dft, iz, 45:46), width(E_dft, iz, 47:48), 1000 * (sum(E_dft[47:48, iz]) - sum(E_dft[45:46, iz])) / 2)
for key in (:mlwf, :mlwf_reconstructed, :sawf_os)
    E = bands_md[key]
    matched = matched_bands(E, iz, selected)
    low, high = matched[indexin(45:46, selected)], matched[indexin(47:48, selected)]
    reference = reference_row(doublets, String(key))   # the first row of `key`, doublet 45-46
    @printf(
        "%-20s %16.3e %16.3e %16.3f   (reference separation %.3f)\n", labels[key], width(E, iz, low),
        width(E, iz, high), 1000 * (sum(E[high, iz]) - sum(E[low, iz])) / 2, reference.doublet_separation_meV
    )
end

#=
## A realization that is not covariant: Wigner–Seitz replicas

The MD scheme selects the lattice vectors of each hopping by distance between
Wannier centers alone, so a covariant gauge gives a covariant realization.
The Wigner–Seitz (WS) scheme without replica selection puts every hopping on
the Wigner–Seitz supercell of the home cell, whatever the centers; for a cell
with several sites, as here, it is not covariant. The same gauges with
`Rspace_scheme = WignerSeitz()`: the symmetrization now has to complete the
stars of R-vectors that the realization cut,
=#
wigner_seitz_dir = joinpath(reference_dir, "wigner_seitz")
tb_ws = interpolants(WignerSeitz())
(n_Rvectors(tb_ws.sawf_raw), n_Rvectors(tb_ws.sawf_os))

# and the raw SAWF interpolant splits the quartets as the MLWFs do, while
# SAWF + OS keeps them degenerate in this realization too.
bands_ws = merge((; mlwf = reference_energies(wigner_seitz_dir, "mlwf")), interpolated_bands(tb_ws))
widths_ws = print_widths(bands_ws, wigner_seitz_dir);

# The enforced degeneracies of SAWF + OS do not depend on the realization;
# its off-mesh energies still do, through the truncation error:
print_rms(bands_ws, wigner_seitz_dir)

#=
## OS requires a covariant gauge

The symmetrization averages the Wannier-gauge operators with the SAWF orbital
representations. For a covariant gauge it is the identity on the mesh, up to
the residual it removes. The MLWF gauge does not transform under those
representations: the same average applied to it destroys the reproduction of
the input eigenvalues on the mesh, by eV. [`TightBindingModel`](@ref) of a
`Model` takes the symmetry as the `symmetry` keyword.
=#
mesh = kpoints(model)
mesh_shift(a, b) = maximum(abs, interpolate(a, BandEnergy(), mesh).band_energy - interpolate(b, BandEnergy(), mesh).band_energy)
tb_recon_os = TightBindingModel(model, U_recon; symmetry = sm.constraint.wannier_symmetry)
@printf(
    "on-mesh eigenvalue shift by OS: MLWF %.3f eV (reference %.3f), SAWF %.3e eV (reference %.3e)\n",
    mesh_shift(tb_recon_os, tb_md.mlwf_reconstructed), md_summary["mlwf_symmetrization_mesh_shift_eV"],
    mesh_shift(tb_md.sawf_os, tb_md.sawf_raw), md_summary["sawf_symmetrization_mesh_shift_eV"]
)

#=
## Figure

Left: bands along the path around the Fermi level, DFT against SAWF + OS.
Right: the quartet widths on a logarithmic scale, with MD replicas (filled)
and for the raw SAWF also with WS replicas (open); zero widths are drawn at
``10^{-12}`` meV.
=#
using CairoMakie

fig = Figure(; size = (1000, 420))
ax = Axis(fig[1, 1]; ylabel = "E − E_F (eV)", title = "ZrSiS with SOC, $(join(kgrid(model), "×")) mesh")
Wannier.bandplot!(ax, kpath, E_dft .- E_F; linecolor = :black, label = "DFT")
Wannier.bandplot!(ax, kpath, bands_md.sawf_os .- E_F; linecolor = :red, linestyle = :dash, label = "SAWF + OS")
ax.xticks = (x[ticks(kpath).indices], unicode_kpoint_labels(ticks(kpath).labels))
xlims!(ax, extrema(x)...)
ylims!(ax, -0.5, 1.5)
axislegend(ax; position = :rt)

wax = Axis(fig[1, 2]; yscale = log10, ylabel = "quartet width (meV)", xticks = (1:12, ["$p $(first(q))–$(last(q))" for (p, q) in quartets]), xticklabelrotation = π / 3)
for (values, label, color, marker) in (
        (widths_md.mlwf, "direct MLWF", :steelblue, :circle),
        (widths_md.mlwf_reconstructed, "reconstructed MLWF", :seagreen, :utriangle),
        (widths_md.sawf_raw, "SAWF", :darkorange, :diamond),
        (widths_md.sawf_os, "SAWF + OS", :red, :rect),
    )
    scatter!(wax, 1:12, max.(values, 1.0e-12); color, marker, markersize = 11, label)
end
scatter!(
    wax, 1:12, widths_ws.sawf_raw; color = :transparent, strokecolor = :darkorange, strokewidth = 1.5,
    marker = :diamond, markersize = 11, label = "SAWF, WS replicas"
)
axislegend(wax; position = :rc)
fig

#=
## What to take away

- The spinor IBZ files (12 of 75 k-points) reconstruct the full
  mesh; the symmetric problem is feasible with 28 to 40 frozen states per
  k-point.
- The SAWF gauge costs about 10 Å² of spread. Its RMS error against DFT is
  comparable to that of the MLWF: a few meV worse on this mesh, slightly
  better on the 7 × 7 × 5 mesh of the paper.
- Off-mesh symmetry is set by the gauge: with minimum-distance replicas the
  SAWF interpolant keeps every quartet degenerate to ``10^{-7}`` meV, against
  tens to hundreds of meV for either MLWF, and SAWF + OS to roundoff. On the
  7 × 7 × 5 mesh the numbers are 27 meV for the direct MLWF, ``4 \times
  10^{-7}`` meV for the SAWF and below ``5 \times 10^{-11}`` meV for SAWF + OS.
- Wigner–Seitz replicas break the symmetry of every raw interpolant; SAWF +
  OS keeps the quartets degenerate in either realization. OS needs a
  covariant gauge: applied to the MLWF gauge it shifts the mesh eigenvalues
  by eV.
=#
