using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
using TOML

prefix = dataset"graphene_sawf/graphene_sawf"
reference_dir = dataset"graphene_sawf/reference"
readdir(dataset"graphene_sawf")

model = read_w90(prefix)
model.frozen_states[1:4, :] .= true
model

sm = read_w90_ibz(prefix)
sm.frozen_states[1:4, :] .= true
sm.constraint.wannier_symmetry.centers

reconstructed = Wannier.Model(sm)

eigenvalue_mismatch(reconstructed, model)

report = wannier_feasibility(sm)

isfeasible(report)

solver = (; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0, spread_tol = 0, show_every = 0)
U_mlwf = localize(model; solver...)
U_recon = localize(reconstructed; solver...)
U_sawf_ibz = localize(sm; solver...)
U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)
size(U_sawf), size(U_sawf_ibz)

result5 = solve(Problem(sm, MarzariVanderbilt()), OptimLBFGS(; max_iter = 5))
@printf(
    "spread after %d iterations: %.6f Å² (start %.6f, minimum %.6f), converged = %s\n",
    result5.iterations, result5.objective_value, spread(sm).Ω, spread(sm, U_sawf_ibz).Ω, result5.converged
)

# a reference table as a named tuple of its columns, keyed by the CSV header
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

symmetry_residual(U_recon, sm)

(covariance_residual(U_sawf_ibz, sm), reconstruction_residual(U_sawf, U_sawf_ibz, sm))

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

interpolants(scheme) = (;
    mlwf = TightBindingModel(model, U_mlwf; Rspace_scheme = scheme),
    mlwf_reconstructed = TightBindingModel(reconstructed, U_recon; Rspace_scheme = scheme),
    sawf_raw = TightBindingModel(reconstructed, U_sawf; Rspace_scheme = scheme),
    sawf_os = TightBindingModel(sm, U_sawf_ibz; Rspace_scheme = scheme, atol = 1.0e-6),
)
tb_md = interpolants(MinimumDistance())
# interpolated band energies, `n_wannier × n_kpoints`, in eV
interpolated_bands(tbs) = map(tb -> interpolate(tb, BandEnergy(), points).band_energy, tbs)
bands_md = interpolated_bands(tb_md)
size(bands_md.sawf_os)

(
    n_Rvectors(tb_md.sawf_raw), n_Rvectors(tb_md.sawf_os),
    covariance_residual(tb_md.sawf_raw, tb_md.sawf_os.symmetry).hamiltonian,
)

iK = tick_iks[k_tick]
splitting(E) = E[5, iK] - E[4, iK]
labels = (;
    mlwf = "direct MLWF", mlwf_reconstructed = "reconstructed MLWF",
    sawf_raw = "SAWF", sawf_os = "SAWF + OS",
)
# the K splittings of the four interpolants against the reference tables of `dir`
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

reference_bands = read_table(joinpath(reference_dir, "bands.csv"))
reference_sawf = permutedims(reduce(hcat, [getproperty(reference_bands, Symbol("sawf_os_band$(i)_eV")) for i in 1:5]))
maximum(abs, bands_md.sawf_os - reference_sawf)

wigner_seitz_dir = joinpath(reference_dir, "wigner_seitz")
tb_ws = interpolants(WignerSeitz())
(
    n_Rvectors(tb_ws.sawf_raw), n_Rvectors(tb_ws.sawf_os),
    covariance_residual(tb_ws.sawf_raw, tb_ws.sawf_os.symmetry).hamiltonian,
)

bands_ws = interpolated_bands(tb_ws)
print_splittings(bands_ws, wigner_seitz_dir)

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
    gapless_point(tb_ws.mlwf), ws_summary["mlwf_dirac_point_displacement_Ainv"], gapless_point(tb_ws.sawf_os)
)

using QuantumEspressoIO
qe = QuantumEspressoIO.read_pw_xml(joinpath(reference_dir, "graphene_bands.xml"))
E_dft = qe.eigenvalues
size(E_dft)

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

using CairoMakie

E_dirac = (bands_md.sawf_os[4, iK] + bands_md.sawf_os[5, iK]) / 2

fig = Figure(; size = (900, 400))
ax = Axis(fig[1, 1]; ylabel = "E − E_Dirac (eV)")
Wannier.bandplot!(ax, kpath, E_dft[1:5, :] .- E_dirac; linecolor = :black, label = "DFT")
Wannier.bandplot!(ax, kpath, bands_md.sawf_os .- E_dirac; linecolor = :red, linestyle = :dash, label = "SAWF + OS")
ax.xticks = (cumulative_distances(kpath)[ticks(kpath).indices], unicode_kpoint_labels(ticks(kpath).labels))
xlims!(ax, extrema(cumulative_distances(kpath))...)
axislegend(ax; position = :lt)

zoom = Axis(fig[1, 2]; xlabel = "k − K (Å⁻¹)", ylabel = "E − E_Dirac (meV)", title = "Dirac point")
window = abs.(x .- x_K) .<= 0.008
for (E, color, linestyle, label) in (
        (bands_md.mlwf, :steelblue, :solid, "direct MLWF, MD"),
        (bands_ws.mlwf, :steelblue, :dash, "direct MLWF, WS"),
        (bands_ws.sawf_raw, :darkorange, :dash, "SAWF, WS"),
        (bands_ws.sawf_os, :red, :dot, "SAWF + OS, WS"),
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

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
