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
`figure_graphene_interpolation` and the graphene benchmark table.
Every number printed below is compared with the value shipped in the
`reference/` folder of the dataset, so the page doubles as a reproducibility
record.

Graphene has a Dirac point at K, which is *not* a point of the 7 × 7 × 1
mesh. Whether a Wannier interpolant keeps the two bands degenerate there
depends on two things. The first is the *realization* of the interpolant, the
set of lattice vectors that carries each hopping. The minimum-distance (MD)
scheme, Wannier.jl's default, selects them by distance alone, so a gauge with
covariant Wannier centers gives a covariant realization: here every
interpolant keeps K degenerate, the ordinary MLWF included, since its gauge is
nearly symmetric for graphene. The Wigner–Seitz (WS) scheme without replica
selection is not covariant, and the same gauges split K by a few meV. The
second is the covariance of the sampled matrices. The SAWF gauge is covariant
up to the residual of the optimizer, and the operator symmetrization (OS), one
little-group average of the IBZ inputs before the Fourier sum, removes that
residual: SAWF + OS keeps K degenerate in either realization.

We will

1. read the same Bloch data twice: from the full-mesh Wannier90 files and
   from the IBZ files on 8 kpoints, and check they agree
2. inspect the pointwise feasibility of the symmetry constraint
3. load the shipped gauges (or re-optimize them) and compare spreads and
   covariance residuals
4. interpolate the bands along Γ–M–K–Γ with a dense zoom around K and measure
   the K splitting of each interpolant, first with MD and then with WS
   replicas
5. compare with DFT and draw the figure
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
## The same Bloch data from two sets of files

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
Wannier representation, which must fit inside the band space
(``m_f \le m_w \le m_b``). [`wannier_feasibility`](@ref) lists the counts.
=#
report = wannier_feasibility(sm)

#
isfeasible(report)

#=
## Optimized gauges

The optimized gauges are shipped as Wannier90 `_u.mat` files, named after the
method keys of the paper's reproduction archive. Each carries the kpoints it
refers to, so the ordering is self-describing. Set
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
else
    U_mlwf = read_gauge("mlwf_u.mat")
    U_recon = read_gauge("mlwf_reconstructed_u.mat")
    U_sawf_ibz = read_gauge("sawf_schur_u_ibz.mat")
end
U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)
size(U_sawf), size(U_sawf_ibz)

#=
The three optimizations are: the MLWF from the full-mesh files (the *direct
MLWF*), the MLWF from the reconstructed full mesh (the *reconstructed MLWF*,
the same input as the SAWF), and the SAWF. The SAWF variables live on the 8
IBZ points only: [`localize`](@ref) on a `SymmetricModel` returns the
covariant gauge on those points, and [`reconstruct_gauges`](@ref) expands it
to the full mesh.

To see the optimizer at work without waiting, run a handful of iterations of
the symmetric problem from the projection start. The default layout is
[`SchurLayout`](@ref), whose real variables enforce the little-group
covariance exactly. [`localize`](@ref) warns about a run that stops at
`max_iter`, since it returns only the gauge; for a run that is short on
purpose, [`solve`](@ref) returns the whole [`LocalizationResult`](@ref),
which records that it did not converge.
=#
result5 = solve(Problem(sm, Variance()), OptimLBFGS(; max_iter = 5))
@printf(
    "spread after %d iterations: %.6f Å² (start %.6f, shipped %.6f), converged = %s\n",
    result5.iterations, result5.objective_value, spread(sm).Ω, spread(sm, U_sawf_ibz).Ω, result5.converged
)

# Spreads of the three shipped gauges on the full mesh, in Å², against the
# optimizer objective recorded in `reference/`. The SAWF objective is
# evaluated on the IBZ (last line); the full-mesh spread of its
# reconstruction is the same number.
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
metrics = read_table(joinpath(reference_dir, "method_metrics.csv"))
Ω_ref = Dict(String(metrics.method[i]) => metrics.omega_A2[i] for i in eachindex(metrics.method))
for (name, key, m, U) in (
        ("direct MLWF", "mlwf", model, U_mlwf),
        ("reconstructed MLWF", "mlwf_reconstructed", reconstructed, U_recon),
        ("SAWF", "sawf_schur", reconstructed, U_sawf),
    )
    @printf("%-20s Ω = %.9f Å²   reference %.9f\n", name, spread(m, U).Ω, Ω_ref[key])
end
@printf("%-20s Ω = %.9f Å²   reference %.9f\n", "SAWF on the IBZ", spread(sm, U_sawf_ibz).Ω, Ω_ref["sawf_schur"])

#=
## How far is each gauge from the symmetry constraint?

[`symmetry_residual`](@ref) measures two things for a full-mesh gauge: how
far its IBZ representatives are from being little-group covariant, and how
far the gauge on the star members is from the covariant reconstruction of its
representatives. Nothing in an ordinary MLWF optimization enforces either,
yet for graphene both are below ``10^{-7}``: the unconstrained optimum
happens to be nearly symmetric, on the representatives and across the stars
alike. This is not guaranteed; the [Ge₄Ru₄ example](@ref "Symmetry-adapted Wannier functions: Ge₄Ru₄") shows
an MLWF gauge that is far from symmetric, and the
[ZrSiS example](@ref "Symmetry-adapted Wannier functions: ZrSiS with spin–orbit coupling")
one whose interpolant splits protected degeneracies.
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
### Minimum-distance replicas

Four tight-binding models, all with the default `Rspace_scheme =
MinimumDistance()`. The first two are ordinary Fourier interpolants of the
two MLWF gauges, the third the raw Fourier interpolant of the reconstructed
SAWF gauge. The fourth is SAWF + OS: [`TightBindingModel`](@ref) of a
`SymmetricModel` takes the symmetry from the constraint and symmetrizes the
operators once, around the Wannier centers computed from the gauge
(`centers = :gauge`), so it shares the replica selection of the raw one.
=#
interpolants(scheme) = (;
    mlwf = TightBindingModel(model, U_mlwf; Rspace_scheme = scheme),
    mlwf_reconstructed = TightBindingModel(reconstructed, U_recon; Rspace_scheme = scheme),
    sawf_raw = TightBindingModel(reconstructed, U_sawf; Rspace_scheme = scheme),
    sawf_closed = TightBindingModel(sm, U_sawf_ibz; Rspace_scheme = scheme, atol = 1.0e-6),
)
tb_md = interpolants(MinimumDistance())
## interpolated band energies, `n_wannier × n_kpoints`, in eV
interpolated_bands(tbs) = map(tb -> interpolate(tb, BandEnergy(), points).band_energy, tbs)
bands_md = interpolated_bands(tb_md)
size(bands_md.sawf_closed)

#=
For a covariant gauge the MD realization is already closed under the
symmetry: every image of a stored hopping lands on a stored lattice vector,
so the symmetrization adds none, and it changes the raw coefficients only by
the covariance residual of the gauge, in eV:
=#
(
    n_Rvectors(tb_md.sawf_raw), n_Rvectors(tb_md.sawf_closed),
    covariance_residual(tb_md.sawf_raw, tb_md.sawf_closed.symmetry).hamiltonian,
)

#=
The K splitting is that of bands 4 and 5 at K. With MD replicas every
interpolant keeps the crossing. The SAWF splittings, raw or symmetrized, sit
at a floor of ``2 \times 10^{-11}`` eV that the band path sets, not the
interpolant: the `.win` lists K with twelve decimals, ``3 \times 10^{-13}``
off the exact point, where the Dirac cone is already open by this amount. The
MLWF splittings are not protected by symmetry and move with the last digits
of their gauges.
=#
iK = tick_iks[k_tick]
splitting(E) = E[5, iK] - E[4, iK]
labels = (;
    mlwf = "direct MLWF", mlwf_reconstructed = "reconstructed MLWF",
    sawf_raw = "SAWF", sawf_closed = "SAWF + OS",
)
## the K splittings of the four interpolants against the reference tables of `dir`
function print_splittings(bands, dir)
    table = read_table(joinpath(dir, "table_interpolation.csv"))
    @printf("%-20s %16s %16s\n", "interpolant", "K splitting (eV)", "reference")
    for key in keys(labels)
        reference = table.dirac_gap_meV[findfirst(==(String(key)), table.method)] / 1000
        @printf("%-20s %16.6e %16.6e\n", labels[key], splitting(bands[key]), reference)
    end
    return nothing
end
print_splittings(bands_md, reference_dir)

# The interpolated bands themselves agree with the reference table to
# floating-point precision:
reference_bands = read_table(joinpath(reference_dir, "bands.csv"))
reference_sawf = permutedims(reduce(hcat, [getproperty(reference_bands, Symbol("sawf_closed_band$(i)_eV")) for i in 1:5]))
maximum(abs, bands_md.sawf_closed - reference_sawf)

#=
### Wigner–Seitz replicas

The same gauges with `Rspace_scheme = WignerSeitz()`: every hopping sits on
the lattice vectors of the Wigner–Seitz supercell around the home cell, with
no selection by the Wannier centers. For a cell with more than one Wannier
center this realization is not covariant, whatever the gauge. The raw SAWF
interpolant is now as far from the symmetry as the MLWF ones, and the
symmetrization has to add the images of the stored hoppings that the
realization never held:
=#
wigner_seitz_dir = joinpath(reference_dir, "wigner_seitz")
tb_ws = interpolants(WignerSeitz())
(
    n_Rvectors(tb_ws.sawf_raw), n_Rvectors(tb_ws.sawf_closed),
    covariance_residual(tb_ws.sawf_raw, tb_ws.sawf_closed.symmetry).hamiltonian,
)

# The MLWFs and the raw SAWF interpolant now split K by about 4 meV, while
# SAWF + OS stays at the floor of the band path:
bands_ws = interpolated_bands(tb_ws)
print_splittings(bands_ws, wigner_seitz_dir)

#=
The splitting at K does not even mark the smallest gap of the WS MLWF
interpolant: scanning the line from K toward Γ in steps of ``10^{-6}``
Å⁻¹, its nearly gapless point lies a few ``10^{-4}`` Å⁻¹ off K, an off-mesh
symmetry breaking that the symmetrization removes.
=#
K = points[iK]
toward_Γ = -K / norm(reciprocal_lattice(sm) * K)   # fractional, per Å⁻¹
line_distance = range(0, 2.0e-3; step = 1.0e-6)
line = [K + t * toward_Γ for t in line_distance]
function gapless_point(tb)
    E = interpolate(tb, BandEnergy(), line).band_energy
    return line_distance[argmin(E[5, :] - E[4, :])]
end
ws_summary = TOML.parsefile(joinpath(wigner_seitz_dir, "summary.toml"))
@printf(
    "distance of the nearly gapless point from K: WS MLWF %.2e Å⁻¹ (reference %.2e), WS SAWF + OS %.2e Å⁻¹\n",
    gapless_point(tb_ws.mlwf), ws_summary["mlwf_dirac_point_displacement_Ainv"], gapless_point(tb_ws.sawf_closed)
)

#=
## Comparison with DFT

The DFT bands along the same 594 points come from Quantum ESPRESSO
(`bands.x`). The RMS error over the four frozen bands is evaluated on the 274
points of the plain path, so that the dense K zoom does not dominate it. It
is set by the off-mesh truncation of the coarse mesh, which all gauges share:
with MD replicas every interpolant has the same RMS, and the WS realization
changes it by a fraction of a meV.
=#
using QuantumEspressoIO
qe = QuantumEspressoIO.read_pw_xml(joinpath(reference_dir, "graphene_bands.xml"))
E_dft = qe.eigenvalues
size(E_dft)

#
rms_meV(E) = 1000 * band_energy_residual(E[:, on_base_path], E_dft[:, on_base_path]; bands = 1:4).rms
function rms_reference(dir, key)
    table = read_table(joinpath(dir, "table_interpolation.csv"))
    return table.rms_frozen_meV[findfirst(==(String(key)), table.method)]
end
@printf("%-20s %20s %20s\n", "interpolant", "MD RMS (reference)", "WS RMS (reference)")
for key in keys(labels)
    @printf(
        "%-20s %8.4f (%8.4f) %8.4f (%8.4f) meV\n", labels[key], rms_meV(bands_md[key]),
        rms_reference(reference_dir, key), rms_meV(bands_ws[key]), rms_reference(wigner_seitz_dir, key)
    )
end

#=
## Figure

Left: the SAWF + OS bands on top of DFT along the whole path. Right: the zoom
around K, where the WS interpolants of the direct MLWF and of the raw SAWF
open a gap and SAWF + OS does not; with MD replicas every interpolant
follows the crossing, as the direct MLWF shown here. Energies are measured
from the Dirac point of the SAWF + OS bands.
=#
using CairoMakie

E_dirac = (bands_md.sawf_closed[4, iK] + bands_md.sawf_closed[5, iK]) / 2

fig = Figure(; size = (900, 400))
ax = Axis(fig[1, 1]; ylabel = "E − E_Dirac (eV)")
Wannier.bandplot!(ax, kpath, E_dft[1:5, :] .- E_dirac; linecolor = :black, label = "DFT")
Wannier.bandplot!(ax, kpath, bands_md.sawf_closed .- E_dirac; linecolor = :red, linestyle = :dash, label = "SAWF + OS")
ax.xticks = (cumulative_distances(kpath)[ticks(kpath).indices], unicode_kpoint_labels(ticks(kpath).labels))
xlims!(ax, extrema(cumulative_distances(kpath))...)
axislegend(ax; position = :lt)

zoom = Axis(fig[1, 2]; xlabel = "k − K (Å⁻¹)", ylabel = "E − E_Dirac (meV)", title = "Dirac point")
window = abs.(x .- x_K) .<= 0.008
for (E, color, linestyle, label) in (
        (bands_md.mlwf, :steelblue, :solid, "direct MLWF, MD"),
        (bands_ws.mlwf, :steelblue, :dash, "direct MLWF, WS"),
        (bands_ws.sawf_raw, :darkorange, :dash, "SAWF, WS"),
        (bands_ws.sawf_closed, :red, :dot, "SAWF + OS, WS"),
    )
    for band in 4:5
        lines!(
            zoom, x[window] .- x_K, 1000 .* (E[band, window] .- E_dirac);
            color, linestyle, label = band == 4 ? label : nothing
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

- The IBZ files carry the whole calculation: the reconstructed
  full-mesh eigenvalues match the direct ones to ``10^{-10}`` eV.
- Optimizing on the IBZ costs nothing in spread: all three gauges reach the
  same Ω to ``10^{-8}`` Å².
- Off-mesh symmetry is set by the gauge and the realization. With
  minimum-distance replicas a covariant gauge gives a covariant interpolant,
  and for graphene even the nearly symmetric MLWF keeps K degenerate; the
  Wigner–Seitz realization splits K for every gauge.
- Operator symmetrization removes what is left of the symmetry breaking in
  either realization: SAWF + OS keeps the degeneracy at the floor set by the
  band path itself.
=#
