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
spin–orbit-coupled bands come in fourfold degenerate quartets. A Wannier
interpolation from an ordinary MLWF gauge splits them by tens of meV, because
none of these points lies on the coarse mesh the Wannier functions are built
on. The symmetry-adapted gauge with one-shot real-space closure keeps every
quartet exactly degenerate.

The dataset used by default is the 5 × 5 × 3 comparison mesh of the
Supplementary Material (75 full-mesh, 12 irreducible k-points). Set
`WANNIER_ZRSIS_DATASET=ZrSiS_soc_7x7x5` to run the same page on the
7 × 7 × 5 mesh of the main-text figure (245 / 30 k-points, a larger
download).

We will

1. read the spinor irreducible interface and check feasibility
2. load the published gauges and compare spreads and residuals
3. interpolate along Γ–X–M–Γ–Z–R–A–Z and compare with DFT
4. measure the quartet widths at X, M, R, A and the doublets at Z
5. draw the bands and the quartet widths
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using WannierIO: WannierIO   # only for `WannierIO.read_u_mat`; Wannier re-exports the rest
using LinearAlgebra
using Printf
using DelimitedFiles
using TOML

println(
    "Wannier.jl ", pkgversion(Wannier), ", WannierIO.jl ", pkgversion(WannierIO),
    ", Julia ", VERSION
)

dataset_name = get(ENV, "WANNIER_ZRSIS_DATASET", "ZrSiS_soc")
dataset_dir = dataset_name == "ZrSiS_soc_7x7x5" ? dataset"ZrSiS_soc_7x7x5" : dataset"ZrSiS_soc"
prefix = joinpath(dataset_dir, "ZrSiS")
reference_dir = joinpath(dataset_dir, "reference")
gauges_dir = joinpath(dataset_dir, "gauges")
readdir(dataset_dir)

#=
## The spinor irreducible interface

The interface excludes the 16 Zr semicore spinor bands, keeps 80 bands and
targets 56 spinor Wannier functions: Zr s and d, Si s and p, S s and p, each
with both spin components. The Wannier centers must be the exact Wyckoff
coordinates, because the finite precision of the `.nnkp` file does not
preserve the ``z`` parameters of the 2c sites.
=#
zr1 = Wannier.vec3([0.5, 0.0, 0.231736154976]); zr2 = Wannier.vec3([0.0, 0.5, 0.768263845024])
si1 = Wannier.vec3([0.5, 0.5, 0.5]); si2 = Wannier.vec3([0.0, 0.0, 0.5])
s1 = Wannier.vec3([0.0, 0.5, 0.122376153197]); s2 = Wannier.vec3([0.5, 0.0, 0.877623846803])
sites = vcat(fill(zr1, 6), fill(zr2, 6), fill(si1, 4), fill(si2, 4), fill(s1, 4), fill(s2, 4))
centers = repeat(sites; inner = 2)   # each spatial orbital carries two spin components
sm = read_w90_ibz(prefix; centers)

#=
The frozen window comes from `dis_froz_max` in the `.win` file: every state
up to ``E_F + 2`` eV is frozen, 28 to 40 states per k-point. The symmetric
problem is feasible everywhere.
=#
model = sm.model
frozen_counts = vec(sum(model.frozen_bands; dims = 1))
(extrema(frozen_counts), isfeasible(feasibility_report(sm)))

#=
## Published gauges

Two gauges are shipped: the ordinary MLWF optimized on the reconstructed
full mesh, and the SAWF gauge on the irreducible representatives. The paper
also optimizes an MLWF directly from a full-mesh Wannier90 run; that
interface is 130 MB (420 MB on the dense mesh), so its result enters this
page only through the published numbers in `reference/`.

Set `WANNIER_TUTORIAL_OPTIMIZE=1` to re-optimize instead of loading (about
20 minutes for the MLWF, half a minute for the SAWF, on eight cores).
=#
read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U

U_recon, U_sawf_ibz = if get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
    solver = (; max_iter = 2000, f_tol = 1.0e-12, g_tol = 1.0e-8)
    localize(model; solver...), localize(sm; solver...)[2]
else
    read_gauge("reconstructed_mlwf_u.mat"), read_gauge("sawf_u_ibz.mat")
end
U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)
size(U_recon), size(U_sawf_ibz)

#=
The SAWF spread is ``10`` Å² larger than the MLWF one: with 56 functions and
a window that freezes up to 40 states per k-point, the symmetry constraint
costs real localization here. The paper's point is what it buys.
=#
metrics = readdlm(joinpath(reference_dir, "method_metrics.csv"), ','; skipstart = 1)
reference_row(name) = metrics[findfirst(==(name), String.(metrics[:, 1])), :]
for (name, key, U) in (
        ("reconstructed MLWF", "ibz_reconstructed_mlwf", U_recon),
        ("SAWF", "ibz_sawf", U_sawf),
    )
    @printf("%-20s Ω = %.9f Å²   reference %.9f\n", name, spread(model, U).Ω, reference_row(key)[2])
end
@printf(
    "%-20s Ω = %.9f Å²   (published, full-mesh interface not shipped)\n",
    "direct MLWF", reference_row("direct_fbz_mlwf")[2]
)

# The MLWF gauge is far from covariant; the SAWF gauge is covariant to the
# noise of the spinor representation matrices.
constraint_residual(U_recon, sm)

#
(covariance_residual(U_sawf_ibz, sm), reconstruction_residual(U_sawf, U_sawf_ibz, sm))

# Frozen states survive in the SAWF subspace: through the gauge, its Fourier
# interpolant on the mesh, and the symmetry-closed interpolant.
tb_recon = TightBindingModel(model, U_recon)
tb_raw = TightBindingModel(model, U_sawf)
tb_sawf = TightBindingModel(sm, U_sawf_ibz; atol = 1.0e-6)
mesh_validation = readdlm(joinpath(reference_dir, "mesh_validation.csv"), ','; skipstart = 1)
@printf(
    "frozen-eigenvalue defect: gauge %.3e, raw Fourier %.3e, closed %.3e eV (reference %.3e, %.3e, %.3e)\n",
    frozen_eigenvalue_defect(model, U_sawf), frozen_eigenvalue_defect(model, tb_raw),
    frozen_eigenvalue_defect(model, tb_sawf), mesh_validation[1, 2], mesh_validation[1, 3], mesh_validation[1, 4]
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
kpath = KPath(reciprocal_lattice(generated), points, tick_indices(generated), tick_labels(generated))
x = axis(kpath)
ticks = Dict(zip(tick_labels(kpath), tick_indices(kpath)))

# The DFT bands, 96 per k-point, from the gnuplot output of `bands.x`.
gnu = read(joinpath(reference_dir, "ZrSiS_bands.dat.gnu"), String)
blocks = [readdlm(IOBuffer(block)) for block in split(strip(gnu), "\n\n")]
E_dft = permutedims(reduce(hcat, [block[:, 2] for block in blocks]))   # 96 × 292
size(E_dft)

#
paper = TOML.parsefile(joinpath(reference_dir, "paper_config.toml"))
E_F = paper["bands"]["fermi_energy_eV"]
excluded = length(paper["wannier"]["excluded_bands"])
bands = (;
    reconstructed = interpolate(tb_recon, points, BandEnergy()).band_energy,
    raw_sawf = interpolate(tb_raw, points, BandEnergy()).band_energy,
    sawf = interpolate(tb_sawf, points, BandEnergy()).band_energy,
)
# the direct MLWF bands, from the published table
table, header = readdlm(joinpath(reference_dir, "bands.csv"), ','; header = true)
column(name) = findfirst(==(name), vec(header))
E_direct = permutedims(table[:, [column("direct_band$(i)_eV") for i in 1:n_wannier(model)]])
reference_sawf = permutedims(table[:, [column("sawf_band$(i)_eV") for i in 1:n_wannier(model)]])
maximum(abs, bands.sawf - reference_sawf)

#=
The interpolation error is measured as the RMS over every DFT state below
the frozen-window cutoff, comparing energy-ordered eigenvalues directly,
without any matching. The SAWF interpolant is slightly *worse* by this
metric, as the paper reports: the constraint costs a few meV of RMS.
=#
function frozen_rms_meV(E, E_dft, excluded, energy_max)
    reference = E_dft[(excluded + 1):end, :]
    n = min(size(E, 1), size(reference, 1))
    mask = reference[1:n, :] .<= energy_max
    return 1000 * sqrt(sum(abs2, (E[1:n, :] - reference[1:n, :])[mask]) / count(mask))
end
interpolation = readdlm(joinpath(reference_dir, "table_interpolation.csv"), ','; skipstart = 1)
rms_reference(name) = interpolation[findfirst(==(name), String.(interpolation[:, 1])), 3]
for (label, E, key) in (
        ("direct MLWF", E_direct, "direct_fbz_mlwf"),
        ("reconstructed MLWF", bands.reconstructed, "ibz_reconstructed_mlwf"),
        ("SAWF, closed", bands.sawf, "ibz_sawf"),
        ("SAWF, raw Fourier", bands.raw_sawf, "ibz_sawf_no_closure"),
    )
    @printf(
        "%-20s frozen-window RMS = %.4f meV   reference %.4f\n", label,
        frozen_rms_meV(E, E_dft, excluded, paper["wannier"]["frozen_energy_max_eV"]), rms_reference(key)
    )
end

#=
## Protected quartets at X, M, R, A

The reference states are DFT bands 37–48, three quartets around the Fermi
level at each of the four boundary points. To compare, the twelve DFT states
at a k-point are assigned to Wannier eigenvalues by an order-preserving
minimum-squared-error matching, the same rule as the paper; the width of a
matched quartet is then the largest minus the smallest of its four Wannier
energies.
=#
function ordered_assignment(values, reference)
    n, m = length(reference), length(values)
    cost = fill(Inf, n + 1, m + 1)
    take = falses(n + 1, m + 1)
    cost[1, :] .= 0
    for i in 2:(n + 1), j in 2:(m + 1)
        candidate = cost[i - 1, j - 1] + (reference[i - 1] - values[j - 1])^2
        if candidate < cost[i, j - 1]
            cost[i, j], take[i, j] = candidate, true
        else
            cost[i, j] = cost[i, j - 1]
        end
    end
    indices = Int[]
    i, j = n + 1, m + 1
    while i > 1
        j > 1 || error("not enough Wannier states for a unique assignment")
        if take[i, j]
            pushfirst!(indices, j - 1)
            i -= 1
        end
        j -= 1
    end
    return indices
end

selected = paper["bands"]["reference_bands"]     # DFT bands 37–48
quartets = [37:40, 41:44, 45:48]
degeneracies = readdlm(joinpath(reference_dir, "table_degeneracies.csv"), ','; skipstart = 1)
width(E, ik, idx) = 1000 * (maximum(E[idx, ik]) - minimum(E[idx, ik]))
@printf("%-3s %-6s %12s %12s %12s %12s %14s\n", "k", "bands", "DFT", "direct", "recon.", "SAWF raw", "SAWF closed")
for point in ("X", "M", "R", "A"), quartet in quartets
    ik = ticks[point]
    row = findfirst(i -> degeneracies[i, 1] == point && degeneracies[i, 2] == "$(first(quartet))-$(last(quartet))", axes(degeneracies, 1))
    local widths = map((E_direct, bands.reconstructed, bands.raw_sawf, bands.sawf)) do E
        matched = ordered_assignment(E[:, ik], E_dft[selected, ik])
        width(E, ik, matched[indexin(quartet, selected)])
    end
    @printf(
        "%-3s %-6s %12.3e %12.3e %12.3e %12.3e %14.3e   (reference SAWF %.3e meV)\n", point,
        "$(first(quartet))-$(last(quartet))", width(E_dft, ik, quartet), widths..., degeneracies[row, 10]
    )
end

#=
The MLWF interpolants split the protected quartets by 10 to 230 meV. The
closed SAWF interpolant keeps them degenerate to ``10^{-11}`` meV; the raw
Fourier interpolant of the same gauge is off by up to a few µeV, so the
exactness is a property of the real-space closure, not of the gauge alone.

## Figure

Bands along the path around the Fermi level, DFT against the closed SAWF
interpolant, and the quartet widths of the three workflows on a logarithmic
scale.
=#
using WGLMakie

to_vectors(E) = [E[:, ik] .- E_F for ik in axes(E, 2)]
fig = Figure(; size = (1000, 420))
ax = Axis(fig[1, 1]; ylabel = "E − E_F (eV)", title = "ZrSiS with SOC, $(join(kgrid(model), "×")) mesh")
Wannier.bandplot!(ax, kpath, to_vectors(E_dft); linecolor = :black, label = "DFT")
Wannier.bandplot!(ax, kpath, to_vectors(bands.sawf); linecolor = :red, linestyle = :dash, label = "SAWF, closed")
ax.xticks = (x[tick_indices(kpath)], unicode_kpoint_labels(tick_labels(kpath)))
xlims!(ax, extrema(x)...)
ylims!(ax, -0.5, 1.5)
axislegend(ax; position = :rt)

wax = Axis(fig[1, 2]; yscale = log10, ylabel = "quartet width (meV)", xticks = (1:12, ["$p $(first(q))–$(last(q))" for p in ("X", "M", "R", "A") for q in quartets]), xticklabelrotation = π / 3)
for (E, label, color, marker) in (
        (E_direct, "direct MLWF", :steelblue, :circle),
        (bands.reconstructed, "reconstructed MLWF", :seagreen, :utriangle),
        (bands.sawf, "SAWF, closed", :red, :rect),
    )
    values = [
        begin
            ik = ticks[point]
            matched = ordered_assignment(E[:, ik], E_dft[selected, ik])
            max(width(E, ik, matched[indexin(quartet, selected)]), 1.0e-12)
        end for point in ("X", "M", "R", "A") for quartet in quartets
    ]
    scatter!(wax, 1:12, values; color, marker, markersize = 11, label)
end
axislegend(wax; position = :rb)
fig

#=
## What to take away

- The spinor irreducible interface (12 of 75 k-points) reconstructs the full
  mesh; the symmetric problem is feasible with 28 to 40 frozen states per
  k-point.
- The SAWF gauge costs about 10 Å² of spread and a few meV of RMS against
  DFT.
- It buys exact nonsymmorphic degeneracies off the mesh: quartet widths of
  ``10^{-11}`` meV against tens of meV for either MLWF, once the interpolant
  is closed under the symmetry in real space.
=#
