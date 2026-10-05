# # Symmetry-adapted Wannier functions: graphene

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial reproduces the graphene example of the paper on
symmetry-adapted Wannier functions (SAWF) optimized on the irreducible
Brillouin zone (IBZ): Supplementary Material figure
`figure_graphene_interpolation` and the graphene row of the benchmark table.
Every number printed below is compared with the value shipped in the
`reference/` folder of the dataset, so the page doubles as a reproducibility
record.

Graphene has a Dirac point at K. On a 7 × 7 × 1 mesh K is *not* a mesh point,
so an ordinary MLWF interpolation is free to open a small gap there. The
symmetry-constrained gauge, together with a one-shot R-space symmetry
closure of the interpolant, keeps the degeneracy exact.

We will

1. read the same Bloch data twice: from the full-mesh Wannier90 interface and
   from the 8-point irreducible interface, and check they agree
2. inspect the pointwise feasibility of the symmetry constraint
3. load the shipped gauges (or re-optimize them) and compare spreads and
   covariance residuals
4. interpolate the bands along Γ–M–K–Γ with a dense zoom around K, measure
   the Dirac gap of each method, and compare with DFT
5. draw the figure
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
using TOML

# All files of the example live in one artifact.
prefix = dataset"graphene_sawf/graphene_sawf"
reference_dir = dataset"graphene_sawf/reference"
gauges_dir = dataset"graphene_sawf/gauges"
readdir(dataset"graphene_sawf")

#=
## The same Bloch data from two interfaces

The full-mesh files (`.amn`, `.mmn`, `.eig`) give an ordinary [`Model`](@ref).
The `.win` file carries no disentanglement window, so we freeze the four
occupied bands by hand, as the paper does.
=#
model = read_w90(prefix)
model.frozen_states[1:4, :] .= true
model

#=
The irreducible files (`.isym`, `.iamn`, `.immn`, `.ieig`) hold the same
calculation on the 8 IBZ points plus the little-group representations.
[`read_w90_ibz`](@ref) keeps the Bloch data on those 8 points, in a
[`SymmetricModel`](@ref) that carries the [`SymmetryConstraint`](@ref)
relating them to the full mesh.

The `.nnkp` file prints the Wannier centers with five decimals;
[`read_w90_ibz`](@ref) restores them to the atom positions of the `.win` file
(see [`snap_centers`](@ref)), so the symmetry constraint recognises
``(1/3, 2/3, 0)`` as a Wyckoff position.
=#
sm = read_w90_ibz(prefix)
sm.frozen_states[1:4, :] .= true
sm.constraint.wannier_symmetry.centers

# The symmetric problem needs nothing else. To compare with the ordinary MLWF,
# [`Model`](@ref) reconstructs the full mesh from the 8 points.
reconstructed = Wannier.Model(sm)

# The two full-mesh models order their kpoints identically here, but
# [`eigenvalue_mismatch`](@ref) matches kpoints modulo reciprocal lattice
# vectors anyway, so it also works when they do not.
eigenvalue_mismatch(reconstructed, model)

#=
## Feasibility of the constraint

At every IBZ kpoint and every irrep, the frozen states must fit inside the
target Wannier representation, which must fit inside the band space
(``m_f \le m_w \le m_b``). [`wannier_feasibility`](@ref) lists the counts.
=#
report = wannier_feasibility(sm)

#
isfeasible(report)

#=
## Optimized gauges

The optimized gauges are shipped as Wannier90 `_u.mat` files. Each carries
the kpoints it refers to, so the ordering is self-describing. Set
`WANNIER_TUTORIAL_OPTIMIZE=1` in the environment to re-optimize them here
instead; a full run takes a few seconds for graphene.
=#
read_gauge(name) = read_u_mat(joinpath(gauges_dir, name)).U

if get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
    ## stop on the gradient alone, as for the shipped gauges
    solver = (; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0, spread_tol = 0, show_every = 0)
    U_mlwf = localize(model; solver...)
    U_recon = localize(reconstructed; solver...)
    U_sawf_ibz = localize(sm; solver...)
    U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)
else
    U_mlwf = read_gauge("mlwf_u.mat")
    U_recon = read_gauge("reconstructed_mlwf_u.mat")
    U_sawf = read_gauge("sawf_u.mat")
    U_sawf_ibz = read_gauge("sawf_u_ibz.mat")
end
size(U_sawf), size(U_sawf_ibz)

#=
The three optimizations are: the MLWF from the full-mesh files, the MLWF from
the reconstructed full mesh, and the SAWF. The SAWF variables live on the 8
IBZ points only: [`localize`](@ref) on a `SymmetricModel` returns the
covariant gauge on those points, and [`reconstruct_gauges`](@ref) expands it
to the full mesh.

To see the optimizer at work without waiting, run a handful of iterations of
the symmetric problem from the projection start. The default layout is
[`SchurLayout`](@ref), whose real variables enforce the little-group
covariance exactly.
=#
Ω0 = spread(sm).Ω
U5_ibz = localize(sm; max_iter = 5)
@printf(
    "spread after 5 iterations: %.6f Å² (start %.6f, shipped %.6f)\n",
    spread(sm, U5_ibz).Ω, Ω0, spread(sm, U_sawf_ibz).Ω
)

# Spreads of the three shipped gauges on the full mesh, in Å². The
# reference value of the SAWF row is the optimizer objective evaluated on the
# IBZ, which differs from the full-mesh spread by the noise of the
# representation matrices, here ``3 \times 10^{-8}`` Å². The last line is the
# spread of the `SymmetricModel` itself, evaluated on the IBZ.
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
metrics = read_table(joinpath(reference_dir, "method_metrics.csv"))
Ω_ref = Dict(String(metrics.method[i]) => metrics.omega_A2[i] for i in eachindex(metrics.method))
for (name, key, m, U) in (
        ("direct MLWF", "direct_fbz_mlwf", model, U_mlwf),
        ("reconstructed MLWF", "ibz_reconstructed_mlwf", reconstructed, U_recon),
        ("SAWF", "ibz_sawf", reconstructed, U_sawf),
    )
    @printf("%-20s Ω = %.9f Å²   reference %.9f\n", name, spread(m, U).Ω, Ω_ref[key])
end
@printf("%-20s Ω = %.9f Å²   reference %.9f\n", "SAWF on the IBZ", spread(sm, U_sawf_ibz).Ω, Ω_ref["ibz_sawf"])

#=
## How far is each gauge from the symmetry constraint?

[`symmetry_residual`](@ref) measures two things for a full-mesh gauge: how
far its IBZ representatives are from being little-group covariant, and how
far the gauge on the star members is from the covariant reconstruction of its
representatives. Nothing in an ordinary MLWF optimization enforces either,
yet for graphene both are at the ``10^{-7}`` level: the unconstrained optimum
happens to be nearly symmetric, on the representatives and across the stars
alike. This is not guaranteed; the [Ge₄Ru₄ example](@ref "Symmetry-adapted Wannier functions: Ge₄Ru₄") shows
an MLWF gauge that is far from symmetric.
=#
symmetry_residual(U_recon, sm)

# The SAWF gauge is covariant to the noise of the representation matrices,
# and its full-mesh form is exactly the reconstruction of its IBZ part.
(covariance_residual(U_sawf_ibz, sm), reconstruction_residual(U_sawf, U_sawf_ibz, sm))

#=
## Band interpolation with a dense zoom around K

The path is Γ–M–K–Γ with 100 points on the first segment (274 points in
total, the wannier90 rule), refined by 160 extra points on each side of K
within ±0.008 Å⁻¹. The DFT reference bands were computed on exactly this set
of 594 points, so the two can be compared point by point. Coordinates are
rounded to 14 digits to make that pairing exact.
=#
win = read_win("$prefix.win")
base = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"]; n_points_first_segment = 100)
base_x = cumulative_distances(base)
base_k = kpoints(base)
base_ticks = ticks(base).indices
base_labels = ticks(base).labels

k_tick = findfirst(==("K"), base_labels)
x_K = base_x[base_ticks[k_tick]]
offsets = range(0.008 / 160, 0.008; length = 160)
x = sort!(unique(vcat(base_x, x_K .- offsets, x_K .+ offsets)))
points = map(x) do xi
    left = min(searchsortedlast(base_x, xi), length(base_x) - 1)
    t = (xi - base_x[left]) / (base_x[left + 1] - base_x[left])
    Wannier.Vec3(round.((1 - t) * base_k[left] + t * base_k[left + 1]; digits = 14))
end
tick_iks = [searchsortedfirst(x, base_x[i]) for i in base_ticks]
on_base_path = [xi in base_x for xi in x]
kpath = KPath(reciprocal_lattice(base), points, tick_iks, base_labels)
length(points), ticks(kpath).labels

#=
Four tight-binding models. The first two are ordinary Fourier interpolants
of the two MLWF gauges. The third is the raw Fourier interpolant of the SAWF
gauge, and the fourth closes it under the crystal symmetry in R-space:
[`TightBindingModel`](@ref) of a `SymmetricModel` takes the symmetry from the
constraint and, by default, builds the R-space domain around the
computed Wannier centers (`centers = :gauge`), so the closed and unclosed
interpolants share one replica selection.
=#
tb_direct = TightBindingModel(model, U_mlwf)
tb_recon = TightBindingModel(reconstructed, U_recon)
tb_raw = TightBindingModel(reconstructed, U_sawf)
tb_sawf = TightBindingModel(sm, U_sawf_ibz; atol = 1.0e-6)
(n_Rvectors(tb_raw), n_Rvectors(tb_sawf))

# Interpolated band energies, `n_wannier × n_kpoints`, in eV:
bands = (;
    direct = interpolate(tb_direct, BandEnergy(), points).band_energy,
    reconstructed = interpolate(tb_recon, BandEnergy(), points).band_energy,
    raw_sawf = interpolate(tb_raw, BandEnergy(), points).band_energy,
    sawf = interpolate(tb_sawf, BandEnergy(), points).band_energy,
)
size(bands.sawf)

#=
The Dirac gap is the splitting of bands 4 and 5 at K. The closed SAWF
interpolant reproduces the degeneracy to floating-point precision; the raw
Fourier interpolant of the very same gauge does not, and neither MLWF does.
=#
iK = tick_iks[k_tick]
reference_summary = TOML.parsefile(joinpath(reference_dir, "summary.toml"))
gap(E) = E[5, iK] - E[4, iK]
gap_reference(method) = metrics.dirac_gap_eV[findfirst(==(method), metrics.method)]
@printf("%-20s %14s %14s\n", "method", "gap (eV)", "reference")
@printf("%-20s %14.6e %14.6e\n", "direct MLWF", gap(bands.direct), gap_reference("direct_fbz_mlwf"))
@printf("%-20s %14.6e %14.6e\n", "reconstructed MLWF", gap(bands.reconstructed), gap_reference("ibz_reconstructed_mlwf"))
@printf("%-20s %14.6e %14.6e\n", "raw SAWF", gap(bands.raw_sawf), reference_summary["raw_sawf_fourier_dirac_gap_eV"])
@printf("%-20s %14.6e %14.6e\n", "closed SAWF", gap(bands.sawf), reference_summary["Rspace_projected_sawf_dirac_gap_eV"])

# The interpolated bands themselves agree with the reference table to
# floating-point precision:
reference_bands = read_table(joinpath(reference_dir, "bands.csv"))
reference_sawf = permutedims(reduce(hcat, [getproperty(reference_bands, Symbol("Rspace_sawf_band$(i)_eV")) for i in 1:5]))
maximum(abs, bands.sawf - reference_sawf)

#=
## Comparison with DFT

The DFT bands along the same 594 points come from Quantum ESPRESSO
(`bands.x`). The RMS error over the four frozen bands is evaluated on the 274
points of the plain path, so that the dense K zoom does not dominate it.
=#
using QuantumEspressoIO
qe = QuantumEspressoIO.read_pw_xml(joinpath(reference_dir, "graphene_bands.xml"))
E_dft = qe.eigenvalues
size(E_dft)

#
rms_meV(E) = 1000 * sqrt(sum(abs2, E[1:4, on_base_path] - E_dft[1:4, on_base_path]) / (4 * count(on_base_path)))
table = read_table(joinpath(reference_dir, "table_interpolation.csv"))
rms_reference(method) = table.rms_frozen_meV[findfirst(==(method), table.method)]
for (name, E, method) in (
        ("direct MLWF", bands.direct, "direct_fbz_mlwf"),
        ("reconstructed MLWF", bands.reconstructed, "ibz_reconstructed_mlwf"),
        ("closed SAWF", bands.sawf, "Rspace_sawf"),
    )
    @printf("%-20s frozen-band RMS = %.4f meV   reference %.4f\n", name, rms_meV(E), rms_reference(method))
end

#=
## Figure

Left: the SAWF bands on top of DFT along the whole path. Right: the zoom
around K, where the ordinary interpolants split the Dirac point and the
closed SAWF interpolant does not. Energies are measured from the Dirac
point of the closed SAWF bands.
=#
using CairoMakie

E_dirac = (bands.sawf[4, iK] + bands.sawf[5, iK]) / 2

fig = Figure(; size = (900, 400))
ax = Axis(fig[1, 1]; ylabel = "E − E_Dirac (eV)")
Wannier.bandplot!(ax, kpath, E_dft[1:5, :] .- E_dirac; linecolor = :black, label = "DFT")
Wannier.bandplot!(ax, kpath, bands.sawf .- E_dirac; linecolor = :red, linestyle = :dash, label = "SAWF, closed")
ax.xticks = (cumulative_distances(kpath)[ticks(kpath).indices], unicode_kpoint_labels(ticks(kpath).labels))
xlims!(ax, extrema(cumulative_distances(kpath))...)
axislegend(ax; position = :lt)

zoom = Axis(fig[1, 2]; xlabel = "k − K (Å⁻¹)", ylabel = "E − E_Dirac (meV)", title = "Dirac point")
window = abs.(x .- x_K) .<= 0.008
for (E, color, label) in (
        (bands.direct, :steelblue, "direct MLWF"),
        (bands.reconstructed, :seagreen, "reconstructed MLWF"),
        (bands.raw_sawf, :darkorange, "SAWF, raw Fourier"),
        (bands.sawf, :red, "SAWF, closed"),
    )
    for band in 4:5
        lines!(
            zoom, x[window] .- x_K, 1000 .* (E[band, window] .- E_dirac);
            color, label = band == 4 ? label : nothing
        )
    end
end
for band in 4:5
    scatter!(
        zoom, x[window] .- x_K, 1000 .* (E_dft[band, window] .- E_dirac);
        color = :black, markersize = 4, label = band == 4 ? "DFT" : nothing
    )
end
axislegend(zoom; position = :ct, framevisible = false)
fig

#=
The `figure_graphene_interpolation.pdf` in `reference/` is the
same comparison drawn for the paper.

## What to take away

- The irreducible interface carries the whole calculation: the reconstructed
  full-mesh eigenvalues match the direct ones to ``10^{-10}`` eV.
- Optimizing on the IBZ costs nothing in spread: all three gauges reach the
  same Ω to ``10^{-7}`` Å².
- Only the symmetry-closed interpolant of the covariant gauge preserves the
  off-mesh degeneracy; the raw Fourier interpolant of the same gauge is as
  fallible as an ordinary MLWF there.
=#
