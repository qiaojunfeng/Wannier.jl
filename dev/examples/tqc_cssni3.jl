using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
import Crystalline, Spglib

root = dataset"CsSnI3"
reference_dir = joinpath(root, "reference")
readdir(root)

prefix(mesh) = joinpath(root, "k$mesh", "CsSnI3")
superset(mesh) = read_w90_ibz(prefix(mesh); orthonormalize_projections = false)
sm = superset(4)

# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end

win = read_win(prefix(4) * ".win")
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))

WINDOW = (-6.0, 9.0)
bands = bloch_irreps(sm, setting; window = WINDOW)

using QuantumEspressoIO
using CairoMakie
qe = QuantumEspressoIO.read_pw_xml(joinpath(root, "outputs", "qe_bands.xml"))
E_dft = qe.eigenvalues[13:end, :]   # the semicore bands excluded, as in the window
kpath = KPath(
    reciprocal_lattice(real_lattice(sm)), map(Vector{Float64}, qe.kpoints),
    [1, 41, 81, 137, 206, 262, 263, 303], ["Γ", "X", "M", "Γ", "R", "X", "M", "R"],
)
continuous = 1:262   # Γ–X–M–Γ–R–X, without the X|M jump
kpath_plot = KPath(
    reciprocal_lattice(real_lattice(sm)), map(Vector{Float64}, qe.kpoints[continuous]),
    [1, 41, 81, 137, 206, 262], ["Γ", "X", "M", "Γ", "R", "X"],
)
x = Wannier.CrystalBase.cumulative_distances(kpath_plot)
groups = [(1:1, :darkorange, "band 1: Sn 5s–I 5p bonding"), (2:10, :grey30, "bands 2–10: I 5p"), (11:13, :firebrick, "bands 11–13: Sn 5p at R, Cs 5d at Γ"), (14:28, :grey70, "bands 14–28")]
fig_dft, ax = Wannier.get_bandplot(kpath_plot, E_dft[1:1, continuous]; label = groups[1][3], linecolor = groups[1][2], fermi_energy = qe.fermi_energy)
for (range, color, label) in groups[2:end], (i, n) in enumerate(range)
    lines!(ax, x, E_dft[n, continuous]; color, label = i == 1 ? label : nothing)
end
hlines!(ax, collect(WINDOW); color = :black, linestyle = :dot, label = "energy window")
# multiplet labels at Γ (conduction only, the valence ones crowd) and at R,
# pushed at least 0.5 eV apart
for (klabel, ik, align, keep) in (("Γ", 137, (:right, :center), m -> first(m.bands) >= 11), ("R", 206, (:left, :center), m -> true))
    i = findfirst(==(klabel), bands.klabels)
    multiplets = filter(keep, bands.multiplets[i])
    ys = [m.energy for m in multiplets]
    for j in 2:length(ys)
        ys[j] = max(ys[j], ys[j - 1] + 0.5)
    end
    for (m, y) in zip(multiplets, ys)
        label = (length(m.bands) == 1 ? "$(first(m.bands))" : "$(first(m.bands))–$(last(m.bands))") * " " * irrep_string(m.irreps)
        text!(ax, x[ik] + (align[1] == :left ? 0.03 : -0.03), y; text = label, align, fontsize = 11)
    end
end
Legend(fig_dft[2, 1], ax; orientation = :horizontal, nbanks = 3, merge = true, framevisible = false)
ylims!(ax, -5, 10)
fig_dft

valence = bloch_irreps(sm, setting; bands = 1:10)
decompose_band_representation(valence)

println(decompose_band_representation(bloch_irreps(sm, setting; bands = 1:13)))

decompose_band_representation(bands; frozen = (3.0, 5.6))

decompose_band_representation(bands; frozen = (-6.0, 5.6))

decompose_band_representation(bands; frozen = (-1.0, 5.6), dimension = 12)

decomposition_reference = read_table(joinpath(reference_dir, "decomposition.csv"))
all_combinations = decompose_band_representation(bands; frozen = (3.0, 5.6), dimension = 4:13, max_solutions = 1000)
rows = (decomposition_reference.mesh .== 4) .& (decomposition_reference.candidate .== "gap_edges_4_13")
println(length(all_combinations), " combinations, reference ", count(rows))
for c in all_combinations
    println(c)
end

CANDIDATES = [
    (name = "Sn_sp", frozen = (3.0, 5.6), dimension = nothing),
    (name = "Ip_Snp", frozen = (-1.0, 5.6), dimension = 12),
    (name = "Sn_sp_Ip", frozen = (-6.0, 5.6), dimension = nothing),
]
combination(bands, c) = only(decompose_band_representation(bands; c.frozen, c.dimension))

orbitals = Dict(c.name => suggest_projections(combination(bands, c), setting) for c in CANDIDATES)
print(format_projections(orbitals["Sn_sp"]))

print(format_projections(orbitals["Ip_Snp"]))

projections = read_nnkp(prefix(4) * ".nnkp").projections
function candidate_model(mesh, c)
    model = SymmetricModel(superset(mesh), projections, orbitals[c.name])
    set_disentanglement_states!(
        model; dis_win_min = WINDOW[1], dis_win_max = WINDOW[2], dis_froz_min = c.frozen[1], dis_froz_max = c.frozen[2],
    )
    return model
end
sm_sp = candidate_model(4, CANDIDATES[1])

sm_sp_p2w = read_w90_ibz(joinpath(root, "k4", "Sn_sp", "CsSnI3"))
set_disentanglement_states!(sm_sp_p2w; dis_win_min = WINDOW[1], dis_win_max = WINDOW[2], dis_froz_min = 3.0, dis_froz_max = 5.6)
maximum(abs, sm_sp.gauges - sm_sp_p2w.gauges)

feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
@printf("%-5s %-9s %-4s %-6s %-9s %s\n", "mesh", "basis", "WFs", "frozen", "feasible", "reference")
for i in eachindex(feasibility.mesh)
    mesh, name = Int(feasibility.mesh[i]), String(feasibility.candidate[i])
    local c = CANDIDATES[findfirst(c -> c.name == name, CANDIDATES)]
    local report = wannier_feasibility(candidate_model(mesh, c))
    frozen = "$(Int(feasibility.frozen_min[i]))-$(Int(feasibility.frozen_max[i]))"
    @printf("%-5d %-9s %-4d %-6s %-9s %s\n", mesh, name, Int(feasibility.n_wann[i]), frozen, isfeasible(report), feasibility.feasible[i])
end

spreads = read_table(joinpath(reference_dir, "spreads.csv"))
# a long run returns its stored result, unless the environment sets
# WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
results = Dict{Tuple{Int, String}, Any}()
@printf("%-5s %-9s %-4s %10s %10s %8s %8s %10s %10s\n", "mesh", "basis", "WFs", "Ω (Å²)", "reference", "min ω", "max ω", "rms (meV)", "max (meV)")
for i in eachindex(spreads.mesh)
    mesh, name = Int(spreads.mesh[i]), String(spreads.candidate[i])
    local c = CANDIDATES[findfirst(c -> c.name == name, CANDIDATES)]
    local model = candidate_model(mesh, c)
    U_ibz = stored(read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(name)_u_ibz.mat")).U) do
        localize(model; max_iter = 3000, g_tol = 1.0e-8, show_every = 0)
    end
    sp = spread(model, U_ibz)   # evaluated on the IBZ
    tb = TightBindingModel(model, U_ibz; centers = :target)
    E_tb = band_structure(tb, kpath).band_energy
    err = band_energy_residual(E_tb, E_dft; window = c.frozen, block_search = true)
    results[(mesh, name)] = (; model, U_ibz, sp, E_tb, err)
    @printf(
        "%-5d %-9s %-4d %10.4f %10.4f %8.3f %8.3f %10.1f %10.1f\n", mesh, name, Wannier.n_wannier(model), sp.Ω,
        spreads.omega_sawf_A2[i], minimum(sp.ω), maximum(sp.ω), 1000 * err.rms, 1000 * err.max
    )
end

using Markdown
meshes = sort(unique(Int.(spreads.mesh)))
columns = ["`$(c.name)` ($(length(orbitals[c.name])) WFs)" for c in CANDIDATES]
function pivot(title, cell)
    lines = ["**$title**", "", "| mesh | " * join(columns, " | ") * " |", "|---|" * "---|"^length(CANDIDATES)]
    for mesh in meshes
        push!(lines, "| $(mesh)³ | " * join([cell(results[(mesh, c.name)]) for c in CANDIDATES], " | ") * " |")
    end
    return join(lines, "\n") * "\n\n"
end
Markdown.parse(
    pivot("Interpolation error inside the frozen window, rms / max (meV)", r -> @sprintf("%.1f / %.1f", 1000 * r.err.rms, 1000 * r.err.max)) *
        pivot("Spread per function, smallest – largest (Å²)", r -> @sprintf("%.2f – %.2f", minimum(r.sp.ω), maximum(r.sp.ω)))
)

mesh_plot = maximum(Int.(spreads.mesh))
fig, ax, plt = Wannier.get_bandplot(
    kpath_plot, E_dft[:, continuous]; label = "QE DFT", linecolor = :grey, fermi_energy = qe.fermi_energy,
)
for (name, color, label) in (("Sn_sp_Ip", :royalblue, "Sn sp + I p (13)"), ("Sn_sp", :firebrick, "Sn s + Sn p (4)"))
    E = results[(mesh_plot, name)].E_tb
    for n in axes(E, 1)
        lines!(ax, x, E[n, continuous]; color, linestyle = :dash, label = "$label, $(mesh_plot)³")
    end
end
hlines!(ax, [3.0, 5.6]; color = :black, linestyle = :dot, label = "frozen window of Sn s + Sn p")
Legend(fig[2, 1], ax; orientation = :horizontal, nbanks = 2, merge = true, framevisible = false)
ylims!(ax, -6, 10)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
