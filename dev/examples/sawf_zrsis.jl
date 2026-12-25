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

sm = read_w90_ibz(prefix)

frozen_counts = vec(sum(sm.frozen_states; dims = 1))
(extrema(frozen_counts), isfeasible(wannier_feasibility(sm)))

# a long run returns its stored result, unless the environment sets
# WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
read_gauge(name) = read_u_mat(joinpath(gauges_dir, name)).U

model = Wannier.Model(sm)

solver = (; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0, spread_tol = 0, show_every = 0)
U_recon = stored(() -> localize(model; solver...), read_gauge("mlwf_reconstructed_u.mat"))
U_sawf_ibz = stored(() -> localize(sm; solver...), read_gauge("sawf_schur_u_ibz.mat"))
U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)
size(U_recon), size(U_sawf_ibz)

# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
# one row of a reference table, by its `method` column
reference_row(table, method) = map(column -> column[findfirst(==(method), table.method)], table)
Ω_reference(method) = sum(read_table(joinpath(reference_dir, "wannier_functions_$method.csv")).spread_A2)
for (name, key, U) in (
        ("reconstructed MLWF", "mlwf_reconstructed", U_recon),
        ("SAWF", "sawf_schur", U_sawf),
    )
    @printf("%-20s Ω = %.9f Å²   reference %.9f\n", name, spread(model, U).Ω, Ω_reference(key))
end

symmetry_residual(U_recon, sm)

(covariance_residual(U_sawf_ibz, sm), reconstruction_residual(U_sawf, U_sawf_ibz, sm))

interpolants(scheme) = (;
    mlwf_reconstructed = TightBindingModel(model, U_recon; Rspace_scheme = scheme),
    sawf_raw = TightBindingModel(model, U_sawf; Rspace_scheme = scheme),
    sawf_os = TightBindingModel(sm, U_sawf_ibz; Rspace_scheme = scheme, atol = 1.0e-6),
)
tb_md = interpolants(MinimumDistance())
(n_Rvectors(tb_md.sawf_raw), n_Rvectors(tb_md.sawf_os))

mesh_validation = reference_row(read_table(joinpath(reference_dir, "mesh_validation.csv")), "sawf_schur")
@printf(
    "frozen-eigenvalue residual: gauge %.3e, raw Fourier %.3e, SAWF + OS %.3e eV (reference %.3e, %.3e, %.3e)\n",
    frozen_eigenvalue_residual(model, U_sawf), frozen_eigenvalue_residual(model, tb_md.sawf_raw),
    frozen_eigenvalue_residual(model, tb_md.sawf_os), mesh_validation.projected_frozen_max_error_eV,
    mesh_validation.raw_fourier_frozen_max_error_eV, mesh_validation.os_fourier_frozen_max_error_eV
)

win = read_win("$prefix.win")
generated = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"]; n_points_first_segment = 40)
points = [Wannier.Vec3(round.(k; digits = 14)) for k in kpoints(generated)]
kpath = KPath(reciprocal_lattice(generated), points, ticks(generated)...)
x = cumulative_distances(kpath)
tick_index = Dict(zip(ticks(kpath).labels, ticks(kpath).indices))

gnu = read(joinpath(reference_dir, "ZrSiS_bands.dat.gnu"), String)
blocks = [readdlm(IOBuffer(block)) for block in split(strip(gnu), "\n\n")]
E_dft = permutedims(reduce(hcat, [block[:, 2] for block in blocks]))   # 96 × 292
size(E_dft)

E_F = win["fermi_energy"]
excluded = length(win["exclude_bands"])
interpolated_bands(tbs) = map(tb -> interpolate(tb, BandEnergy(), points).band_energy, tbs)
# the columns <method>_band<i>_eV of one method in `dir`/bands.csv
function reference_energies(dir, method)
    table = read_table(joinpath(dir, "bands.csv"))
    return permutedims(reduce(hcat, [getproperty(table, Symbol("$(method)_band$(i)_eV")) for i in 1:n_wannier(model)]))
end
bands_md = interpolated_bands(tb_md)
maximum(abs, bands_md.sawf_os - reference_energies(reference_dir, "sawf_os"))

labels = (; mlwf_reconstructed = "reconstructed MLWF", sawf_raw = "SAWF", sawf_os = "SAWF + OS")
frozen_rms_meV(E) = 1000 * band_energy_residual(
    E, E_dft; bands = (excluded + 1):size(E_dft, 1), window = (-Inf, win["dis_froz_max"])
).rms
# the RMS of the three interpolants against the reference table of `dir`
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

function matched_bands(E, ik, selected)
    residual = band_energy_residual(view(E, :, ik:ik), view(E_dft, :, ik:ik); bands = selected, block_search = true)
    return only(residual.first_band) .+ (0:(length(selected) - 1))
end

selected = 37:48     # the DFT bands of the three quartets
quartets = [(point, quartet) for point in ("X", "M", "R", "A") for quartet in (37:40, 41:44, 45:48)]
width(E, ik, idx) = 1000 * (maximum(E[idx, ik]) - minimum(E[idx, ik]))
# the width (meV) of every quartet in the matched Wannier spectrum `E`
function quartet_widths(E)
    return map(quartets) do (point, quartet)
        ik = tick_index[point]
        matched = matched_bands(E, ik, selected)
        width(E, ik, matched[indexin(quartet, selected)])
    end
end
# the widths of the three interpolants against the reference table of `dir`
function print_widths(bands, dir)
    degeneracies = read_table(joinpath(dir, "table_degeneracies.csv"))
    widths = map(quartet_widths, bands)
    @printf("%-3s %-6s %10s %20s %12s %12s\n", "k", "bands", "DFT", values(labels)...)
    for (i, (point, quartet)) in enumerate(quartets)
        @printf(
            "%-3s %-6s %10.3e %20.3e %12.3e %12.3e\n", point, "$(first(quartet))-$(last(quartet))",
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

extrema(widths_md.mlwf_reconstructed)

md_summary = TOML.parsefile(joinpath(reference_dir, "summary.toml"))
@printf(
    "max |raw SAWF − SAWF + OS| along the path: %.3e eV (reference %.3e)\n",
    maximum(abs, bands_md.sawf_raw - bands_md.sawf_os), md_summary["max_raw_to_os_sawf_difference_eV"]
)

iz = tick_index["Z"]
doublets = read_table(joinpath(reference_dir, "table_Z_doublets.csv"))
@printf("%-20s %16s %16s %16s\n", "interpolant", "45-46 split", "47-48 split", "separation (meV)")
@printf("%-20s %16.3e %16.3e %16.3f\n", "DFT", width(E_dft, iz, 45:46), width(E_dft, iz, 47:48), 1000 * (sum(E_dft[47:48, iz]) - sum(E_dft[45:46, iz])) / 2)
for key in (:mlwf_reconstructed, :sawf_os)
    E = bands_md[key]
    matched = matched_bands(E, iz, selected)
    low, high = matched[indexin(45:46, selected)], matched[indexin(47:48, selected)]
    reference = reference_row(doublets, String(key))   # the first row of `key`, doublet 45-46
    @printf(
        "%-20s %16.3e %16.3e %16.3f   (reference separation %.3f)\n", labels[key], width(E, iz, low),
        width(E, iz, high), 1000 * (sum(E[high, iz]) - sum(E[low, iz])) / 2, reference.doublet_separation_meV
    )
end

wigner_seitz_dir = joinpath(reference_dir, "wigner_seitz")
tb_ws = interpolants(WignerSeitz())
(n_Rvectors(tb_ws.sawf_raw), n_Rvectors(tb_ws.sawf_os))

bands_ws = interpolated_bands(tb_ws)
widths_ws = print_widths(bands_ws, wigner_seitz_dir);

print_rms(bands_ws, wigner_seitz_dir)

mesh = kpoints(model)
mesh_shift(a, b) = maximum(abs, interpolate(a, BandEnergy(), mesh).band_energy - interpolate(b, BandEnergy(), mesh).band_energy)
tb_recon_os = TightBindingModel(model, U_recon; symmetry = sm.constraint.wannier_symmetry)
@printf(
    "on-mesh eigenvalue shift by OS: MLWF %.3f eV (reference %.3f), SAWF %.3e eV (reference %.3e)\n",
    mesh_shift(tb_recon_os, tb_md.mlwf_reconstructed), md_summary["mlwf_os_mesh_shift_eV"],
    mesh_shift(tb_md.sawf_os, tb_md.sawf_raw), md_summary["sawf_os_mesh_shift_eV"]
)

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

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
