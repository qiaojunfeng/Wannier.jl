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
on. The symmetry-adapted gauge with one-shot R-space closure keeps every
quartet exactly degenerate.

The dataset is the 5 × 5 × 3 comparison mesh of the Supplementary Material
(75 full-mesh, 12 irreducible k-points). The 7 × 7 × 5 mesh of the main-text
figure (245 / 30 k-points) is in the reproduction archive of the paper.

We will

1. read the spinor IBZ files and check feasibility
2. load the shipped gauges and compare spreads and residuals
3. interpolate along Γ–X–M–Γ–Z–R–A–Z and compare with DFT
4. measure the quartet widths at X, M, R, A and the doublets at Z
5. draw the bands and the quartet widths
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles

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

Two gauges are shipped: the ordinary MLWF optimized on the reconstructed
full mesh, and the SAWF gauge on the irreducible representatives. The paper
also optimizes an MLWF directly from a full-mesh Wannier90 run; its input
files are 130 MB (420 MB on the dense mesh), so its result enters this
page only through the reference numbers in `reference/`.

Set `WANNIER_TUTORIAL_OPTIMIZE=1` to re-optimize instead of loading (about
20 minutes for the MLWF, under a minute for the SAWF, on eight cores). Both
stop on the gradient alone. The capped MLWF run does not converge and its
landscape has several minima; the shipped MLWF gauge is the lowest of three
seeded restarts, so a single run can end in another minimum.
=#
read_gauge(name) = read_u_mat(joinpath(gauges_dir, name)).U
# the full mesh reconstructed from the IBZ files, for the MLWF
model = Wannier.Model(sm)

U_recon, U_sawf_ibz = if get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
    solver = (; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0, spread_tol = 0, show_every = 0)
    localize(model; solver...), localize(sm; solver...)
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
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
metrics = read_table(joinpath(reference_dir, "method_metrics.csv"))
reference_row(name) = map(column -> column[findfirst(==(name), metrics.method)], metrics)
for (name, key, U) in (
        ("reconstructed MLWF", "ibz_reconstructed_mlwf", U_recon),
        ("SAWF", "ibz_sawf", U_sawf),
    )
    @printf("%-20s Ω = %.9f Å²   reference %.9f\n", name, spread(model, U).Ω, reference_row(key).omega_A2)
end
@printf(
    "%-20s Ω = %.9f Å²   (reference, full-mesh files not shipped)\n",
    "direct MLWF", reference_row("direct_fbz_mlwf").omega_A2
)

# The MLWF gauge is far from covariant; the SAWF gauge is covariant to the
# noise of the spinor representation matrices.
symmetry_residual(U_recon, sm)

#
(covariance_residual(U_sawf_ibz, sm), reconstruction_residual(U_sawf, U_sawf_ibz, sm))

# Frozen states survive in the SAWF subspace: through the gauge, its Fourier
# interpolant on the mesh, and the symmetry-closed interpolant.
tb_recon = TightBindingModel(model, U_recon)
tb_raw = TightBindingModel(model, U_sawf)
tb_sawf = TightBindingModel(sm, U_sawf_ibz; atol = 1.0e-6)
mesh_validation = read_table(joinpath(reference_dir, "mesh_validation.csv"))
validation = map(column -> column[findfirst(==("sawf"), mesh_validation.method)], mesh_validation)
@printf(
    "frozen-eigenvalue residual: gauge %.3e, raw Fourier %.3e, closed %.3e eV (reference %.3e, %.3e, %.3e)\n",
    frozen_eigenvalue_residual(model, U_sawf), frozen_eigenvalue_residual(model, tb_raw),
    frozen_eigenvalue_residual(model, tb_sawf), validation.projected_frozen_max_error_eV,
    validation.raw_fourier_frozen_max_error_eV, validation.closed_fourier_frozen_max_error_eV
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
# those of the `.win` file.
E_F = win["fermi_energy"]
excluded = length(win["exclude_bands"])
bands = (;
    reconstructed = interpolate(tb_recon, BandEnergy(), points).band_energy,
    raw_sawf = interpolate(tb_raw, BandEnergy(), points).band_energy,
    sawf = interpolate(tb_sawf, BandEnergy(), points).band_energy,
)
# the direct MLWF bands, from the reference table
table = read_table(joinpath(reference_dir, "bands.csv"))
## the columns <method>_band<i>_eV of one method, as n_wannier × n_kpoints
reference_energies(method) = permutedims(reduce(hcat, [getproperty(table, Symbol("$(method)_band$(i)_eV")) for i in 1:n_wannier(model)]))
E_direct = reference_energies("direct")
reference_sawf = reference_energies("sawf")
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
interpolation = read_table(joinpath(reference_dir, "table_interpolation.csv"))
rms_reference(name) = interpolation.frozen_rms_meV[findfirst(==(name), interpolation.method)]
for (label, E, key) in (
        ("direct MLWF", E_direct, "direct_fbz_mlwf"),
        ("reconstructed MLWF", bands.reconstructed, "ibz_reconstructed_mlwf"),
        ("SAWF, closed", bands.sawf, "ibz_sawf"),
        ("SAWF, raw Fourier", bands.raw_sawf, "ibz_sawf_no_closure"),
    )
    @printf(
        "%-20s frozen-window RMS = %.4f meV   reference %.4f\n", label,
        frozen_rms_meV(E, E_dft, excluded, win["dis_froz_max"]), rms_reference(key)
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

selected = 37:48     # the DFT bands of the three quartets
quartets = [37:40, 41:44, 45:48]
degeneracies = read_table(joinpath(reference_dir, "table_degeneracies.csv"))
width(E, ik, idx) = 1000 * (maximum(E[idx, ik]) - minimum(E[idx, ik]))
@printf("%-3s %-6s %12s %12s %12s %12s %14s\n", "k", "bands", "DFT", "direct", "recon.", "SAWF raw", "SAWF closed")
for point in ("X", "M", "R", "A"), quartet in quartets
    ik = tick_index[point]
    row = findfirst(i -> degeneracies.point[i] == point && degeneracies.bands[i] == "$(first(quartet))-$(last(quartet))", eachindex(degeneracies.point))
    local widths = map((E_direct, bands.reconstructed, bands.raw_sawf, bands.sawf)) do E
        matched = ordered_assignment(E[:, ik], E_dft[selected, ik])
        width(E, ik, matched[indexin(quartet, selected)])
    end
    @printf(
        "%-3s %-6s %12.3e %12.3e %12.3e %12.3e %14.3e   (reference SAWF %.3e meV)\n", point,
        "$(first(quartet))-$(last(quartet))", width(E_dft, ik, quartet), widths..., degeneracies.sawf_gap_meV[row]
    )
end

#=
The MLWF interpolants split the protected quartets by 10 to 230 meV. The
closed SAWF interpolant keeps them degenerate to ``10^{-11}`` meV; the raw
Fourier interpolant of the same gauge is off by up to a few µeV, so the
exactness is a property of the R-space closure, not of the gauge alone.

## Figure

Bands along the path around the Fermi level, DFT against the closed SAWF
interpolant, and the quartet widths of the three workflows on a logarithmic
scale.
=#
using CairoMakie

fig = Figure(; size = (1000, 420))
ax = Axis(fig[1, 1]; ylabel = "E − E_F (eV)", title = "ZrSiS with SOC, $(join(kgrid(model), "×")) mesh")
Wannier.bandplot!(ax, kpath, E_dft .- E_F; linecolor = :black, label = "DFT")
Wannier.bandplot!(ax, kpath, bands.sawf .- E_F; linecolor = :red, linestyle = :dash, label = "SAWF, closed")
ax.xticks = (x[ticks(kpath).indices], unicode_kpoint_labels(ticks(kpath).labels))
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
            ik = tick_index[point]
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

- The spinor IBZ files (12 of 75 k-points) reconstruct the full
  mesh; the symmetric problem is feasible with 28 to 40 frozen states per
  k-point.
- The SAWF gauge costs about 10 Å² of spread and a few meV of RMS against
  DFT.
- It buys exact nonsymmorphic degeneracies off the mesh: quartet widths of
  ``10^{-11}`` meV against tens of meV for either MLWF, once the interpolant
  is closed under the symmetry in R-space.
=#
