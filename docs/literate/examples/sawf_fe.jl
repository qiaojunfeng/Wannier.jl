# # Symmetry-adapted Wannier functions: Berry curvature of bcc Fe

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial reproduces the iron example of the paper on symmetry-adapted
Wannier functions (SAWF) optimized on the irreducible Brillouin zone (IBZ):
the band-structure and Berry-curvature figures of the Supplementary Material.
Every number printed below is compared with the value shipped in the
`reference/` folder of the dataset.

Ferromagnetic bcc Fe with spin–orbit coupling, magnetized along ``z``, keeps
16 of the 96 operations of the paramagnetic double group, half of them
antiunitary (a rotation combined with time reversal). The Berry curvature
``\Omega(\mathbf k)`` is an axial vector field that must transform covariantly
under every one of them: ``\Omega(g\mathbf k) = \pm R_g\,\Omega(\mathbf k)``,
with the minus sign for the antiunitary operations. An ordinary MLWF
interpolation violates this by O(1) at generic k-points; the symmetry-adapted
gauge with one-shot real-space closure restores it to ``10^{-11}`` Å².

We will

1. read the spinor irreducible interface on the 8 × 8 × 8 mesh
2. load the published gauges and compare spreads and residuals
3. interpolate the bands along the DFT path and measure the RMS error
4. test the covariance of the Berry curvature at random k-points
5. draw the curvature and its covariance defect on a plane through Γ
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using WannierIO: WannierIO   # only for `WannierIO.read_u_mat`; Wannier re-exports the rest
using LinearAlgebra
using Printf
using Random
using Statistics
using DelimitedFiles
using TOML

println(
    "Wannier.jl ", pkgversion(Wannier), ", WannierIO.jl ", pkgversion(WannierIO),
    ", Julia ", VERSION
)

prefix = dataset"Fe_soc_sawf/Fe"
reference_dir = dataset"Fe_soc_sawf/reference"
gauges_dir = dataset"Fe_soc_sawf/gauges"
paper = TOML.parsefile(joinpath(reference_dir, "paper_config.toml"))
readdir(dataset"Fe_soc_sawf")

#=
## The spinor irreducible interface

40 bands after excluding the eight lowest, 18 spinor Wannier functions of
``s``, ``p`` and ``d`` character, all centered on the single Fe atom at the
origin. The frozen window reaches 2 eV above the Fermi level, as in the
paper; it is applied here explicitly because the `.win` file carries none.
=#
E_F = paper["wannier"]["fermi_energy_eV"]
sm = read_w90_ibz(prefix; centers = fill(Wannier.vec3([0.0, 0.0, 0.0]), paper["wannier"]["num_wann"]))
model = sm.model
model.frozen_bands .= Wannier.get_frozen_bands(model.eigenvalues, paper["wannier"]["frozen_max_eV"])
(
    n_kpoints(model), Wannier.n_kpoints_ibz(sm), length(sm.constraint.wannier_symmetry.symops),
    count(op -> op.time_reversal, sm.constraint.wannier_symmetry.symops),
)

#
(extrema(vec(sum(model.frozen_bands; dims = 1))), isfeasible(feasibility_report(sm)))

#=
## Published gauges

The MLWF gauge optimized on the reconstructed full mesh and the SAWF gauge
on the 59 irreducible representatives. The paper's MLWF from an independent
full-mesh Wannier90 run (370 MB of interface files) enters this page through
the published numbers only. The MLWF runs stopped at 600 iterations without
reaching the gradient tolerance; the paper keeps the best evaluated point.
=#
read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U
U_recon = read_gauge("reconstructed_mlwf_u.mat")
U_sawf_ibz = read_gauge("sawf_u_ibz.mat")
U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)

optimization = readdlm(joinpath(reference_dir, "optimization.csv"), ','; skipstart = 1)
row(name) = optimization[findfirst(==(name), String.(optimization[:, 1])), :]
@printf(
    "%-20s Ω = %.9f Å²   reference %.9f (%d iterations)\n", "reconstructed MLWF",
    spread(model, U_recon).Ω, row("ibz_reconstructed_mlwf")[2], row("ibz_reconstructed_mlwf")[3]
)
@printf(
    "%-20s Ω = %.9f Å²   reference %.9f (%d iterations)\n", "SAWF",
    spread(model, U_sawf).Ω, row("ibz_sawf")[2], row("ibz_sawf")[3]
)
@printf("%-20s Ω = %.9f Å²   (published, interface not shipped)\n", "direct MLWF", row("direct_fbz_mlwf")[2])

# The SAWF gauge is covariant to the noise of the spinor representations.
metrics = readdlm(joinpath(reference_dir, "gauge_and_input_metrics.csv"), ','; skipstart = 1)
metric(name) = metrics[findfirst(==(name), String.(metrics[:, 1])), 2]
@printf(
    "SAWF little-group residual %.4e (reference %.4e), reconstruction %.1e\n",
    covariance_residual(U_sawf_ibz, sm), metric("sawf_little_group_residual"),
    reconstruction_residual(U_sawf, U_sawf_ibz, sm)
)
constraint_residual(U_recon, sm)

#=
## Tight-binding models with the Berry connection

Besides the Hamiltonian, the Berry curvature needs the position operator in
the Wannier basis. The models below carry it as an extra real-space operator
(`BerryConnection`); the SAWF closure symmetrizes it together with the
Hamiltonian, around the prescribed centers (`centers = :target`, all at the
origin here).
=#
operators = (; berry_connection = BerryConnection(imlog_diag = false))
tb_recon = TightBindingModel(model, U_recon; operators)
tb_raw = TightBindingModel(model, U_sawf; operators)
tb_sawf = TightBindingModel(sm, U_sawf_ibz; operators, centers = :target)
map(n_Rvectors, (; tb_recon, tb_raw, tb_sawf))

#=
## Bands along the DFT path

The path Γ–H–N–Γ–P–H|P–N has 374 points; the DFT bands were computed on
exactly these points. The RMS is taken over every DFT state below a cutoff,
comparing energy-ordered eigenvalues directly, once up to the Fermi level and
once up to the frozen-window edge.
=#
using QuantumEspressoIO
path = readdlm(joinpath(reference_dir, "path.csv"), ','; skipstart = 1)
points = [Wannier.Vec3(path[i, 3], path[i, 4], path[i, 5]) for i in axes(path, 1)]
distance = path[:, 2]
qe = QuantumEspressoIO.read_pw_xml(joinpath(reference_dir, "dft.xml"))
E_dft = reduce(hcat, qe.eigenvalues)
size(E_dft)

#
bands = (;
    reconstructed_mlwf = interpolate(tb_recon, points, BandEnergy()).band_energy,
    sawf_raw = interpolate(tb_raw, points, BandEnergy()).band_energy,
    sawf_closed = interpolate(tb_sawf, points, BandEnergy()).band_energy,
)
excluded = length(paper["bands"]["excluded_bands"])
function rms_meV(E, cutoff)
    reference = E_dft[(excluded + 1):end, :]
    n = min(size(E, 1), size(reference, 1))
    mask = reference[1:n, :] .<= cutoff
    return 1000 * sqrt(sum(abs2, (E[1:n, :] - reference[1:n, :])[mask]) / count(mask)), count(mask)
end
rms = readdlm(joinpath(reference_dir, "bands", "rms.csv"), ','; skipstart = 1)
rms_reference(name, cutoff) = rms[findfirst(i -> rms[i, 1] == name && rms[i, 2] == cutoff, axes(rms, 1)), 3]
for cutoff in (E_F, paper["wannier"]["frozen_max_eV"]), key in keys(bands)
    value, n = rms_meV(getproperty(bands, key), cutoff)
    @printf(
        "%-20s cutoff %.4f eV: RMS = %7.4f meV over %d states   reference %7.4f\n",
        key, cutoff, value, n, rms_reference(String(key), cutoff)
    )
end

#=
## Covariance of the Berry curvature at random k-points

32 random k-points, the same as the paper (seeded). For each symmetry
operation ``g = \{W|v\}`` the curvature at ``g\mathbf k`` is compared with
``\pm R_g\,\Omega(\mathbf k)\,R_g^{T}``, ``R_g`` being the Cartesian rotation
and the sign ``-1`` for antiunitary operations. The defect is summarised as
its maximum, RMS and global relative size over all points and operations.
=#
observable = BerryCurvature(E_F; formulation = LVTS12())
rng = MersenneTwister(paper["run"]["random_seed"])
test_kpoints = [Wannier.vec3(rand(rng, 3) .- 0.5) for _ in 1:paper["berry"]["test_points"]]
lattice = real_lattice(model)
cartesian_rotation(op) = real.(lattice * op.W * inv(lattice))

function covariance_defects(tb, kpoints)
    source = interpolate(tb, kpoints, observable).berry_curvature
    absolute = Float64[]
    scale = Float64[]
    for op in sm.constraint.wannier_symmetry.symops
        target = interpolate(tb, [Wannier.rotate_kpoint(k, op) for k in kpoints], observable).berry_curvature
        R = cartesian_rotation(op)
        parity = op.time_reversal ? -1.0 : 1.0
        for ik in eachindex(kpoints)
            expected = parity .* R * source[:, :, ik] * R'
            push!(absolute, norm(target[:, :, ik] - expected))
            push!(scale, max(norm(source[:, :, ik]), norm(target[:, :, ik])))
        end
    end
    return (;
        maximum = maximum(absolute), rms = sqrt(mean(abs2, absolute)),
        global_relative = sqrt(sum(abs2, absolute) / sum(abs2, scale)),
    )
end
summary_reference = readdlm(joinpath(reference_dir, "berry_covariance_summary.csv"), ','; skipstart = 1)
reference_defect(name) = summary_reference[findfirst(==(name), String.(summary_reference[:, 1])), :]
@printf("%-20s %12s %12s %12s   %s\n", "model", "max (Å²)", "RMS (Å²)", "relative", "reference max / relative")
for (name, tb) in (("reconstructed_mlwf", tb_recon), ("sawf_raw", tb_raw), ("sawf_closed", tb_sawf))
    d = covariance_defects(tb, test_kpoints)
    r = reference_defect(name)
    @printf("%-20s %12.3e %12.3e %12.3e   %.3e / %.3e\n", name, d.maximum, d.rms, d.global_relative, r[2], r[4])
end
@printf("%-20s %12.3e %12s %12.3e   (published)\n", "direct_mlwf", reference_defect("direct_mlwf")[2], "", reference_defect("direct_mlwf")[4])

#=
The raw Fourier interpolant of the SAWF gauge is already covariant to
``10^{-7}`` Å², because the gauge itself is covariant on the mesh; the
real-space closure removes the remaining off-mesh defect down to
``10^{-11}`` Å². Both MLWF interpolants break the symmetry at the level of
the curvature itself.

## The curvature on a plane through Γ

A 200 × 200 slice spanned by ``(\tfrac12, -\tfrac12, -\tfrac12)`` and
``(\tfrac12, \tfrac12, \tfrac12)``, sampled at half-cell offsets so that no
point of the 8 × 8 × 8 input mesh is hit. The covariance defect is evaluated
for the operation that the paper's analysis singled out as the worst for the
reconstructed MLWF.
=#
N = paper["berry"]["slice_size"]
first_vector, second_vector = Wannier.vec3([0.5, -0.5, -0.5]), Wannier.vec3([0.5, 0.5, 0.5])
uv = [((i + 0.5) / N, (j + 0.5) / N) for j in 0:(N - 1) for i in 0:(N - 1)]
slice_kpoints = [u * first_vector + v * second_vector for (u, v) in uv]
slice_reference = readdlm(joinpath(reference_dir, "berry_slice.csv"), ','; skipstart = 1)
berry_summary = TOML.parsefile(joinpath(reference_dir, "berry_summary.toml"))
worst = sm.constraint.wannier_symmetry.symops[berry_summary["slice_operation_index"]]
worst.comment

#
R_worst = cartesian_rotation(worst)
parity_worst = worst.time_reversal ? -1.0 : 1.0
rotated_kpoints = [Wannier.rotate_kpoint(k, worst) for k in slice_kpoints]
slices = map((; reconstructed_mlwf = tb_recon, sawf_raw = tb_raw, sawf_closed = tb_sawf)) do tb
    source = interpolate(tb, slice_kpoints, observable).berry_curvature
    target = interpolate(tb, rotated_kpoints, observable).berry_curvature
    axial = [Wannier.antisymmetrictensor_to_axialvector(source[:, :, i]) for i in eachindex(slice_kpoints)]
    defect = [norm(target[:, :, i] - parity_worst .* R_worst * source[:, :, i] * R_worst') for i in eachindex(slice_kpoints)]
    (; axial, defect)
end
# agreement with the published slice, for the closed SAWF model
rows = findall(==("sawf_closed"), String.(slice_reference[:, 1]))
maximum(
    abs, [norm(slices.sawf_closed.axial[i]) for i in eachindex(slice_kpoints)] .-
        [norm(slice_reference[r, 9:11]) for r in rows]
)

#=
## Figure

Top row: ``|\Omega|`` on the slice, logarithmic. Bottom row: the covariance
defect for the worst operation, logarithmic, on one shared color scale. The
MLWF defect is of the size of the curvature; the closed SAWF defect is at
floating-point precision.
=#
using CairoMakie

grid(values) = reshape(values, N, N)
fig = Figure(; size = (1050, 640))
titles = ("reconstructed MLWF", "SAWF, raw Fourier", "SAWF, closed")
for (col, (key, title)) in enumerate(zip(keys(slices), titles))
    s = getproperty(slices, key)
    ax1 = Axis(fig[1, col]; title, aspect = 1, xlabel = "u", ylabel = col == 1 ? "v" : "")
    hm1 = heatmap!(
        ax1, range(0, 1; length = N), range(0, 1; length = N), grid(log10.(norm.(s.axial) .+ 1.0e-16));
        colormap = :viridis, colorrange = (-1, 3)
    )
    ax2 = Axis(fig[2, col]; aspect = 1, xlabel = "u", ylabel = col == 1 ? "v" : "")
    hm2 = heatmap!(
        ax2, range(0, 1; length = N), range(0, 1; length = N), grid(log10.(s.defect .+ 1.0e-16));
        colormap = :magma, colorrange = (-14, 3)
    )
    col == 3 && Colorbar(fig[1, 4], hm1; label = "log₁₀ |Ω| (Å²)")
    col == 3 && Colorbar(fig[2, 4], hm2; label = "log₁₀ covariance defect (Å²)")
end
fig

#=
## What to take away

- The spinor irreducible interface (59 of 512 k-points) reproduces the direct
  full-mesh eigenvalues to ``6 \times 10^{-8}`` eV (published metric).
- The SAWF gauge costs 6.5 Å² of spread against the MLWF and about 1.5 meV of
  RMS below the Fermi level.
- The Berry curvature of the closed SAWF interpolant is covariant under all
  16 magnetic operations to ``10^{-11}`` Å²; the MLWF interpolants violate
  the covariance at the scale of the curvature itself.
=#
