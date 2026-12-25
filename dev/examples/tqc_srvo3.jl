using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles

root = dataset"SrVO3"
reference_dir = joinpath(root, "reference")
readdir(root)

prefix(mesh, target) = joinpath(root, "k$mesh", target, "SrVO3")
build(mesh, target) = read_w90_ibz(prefix(mesh, target))

import Crystalline, Spglib
win = read_win(prefix(4, "t2g") * ".win")
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))

V = findfirst(==("V"), setting.atom_labels)
O = findfirst(==("O"), setting.atom_labels)
decompose_site_orbitals(setting, V, 2)

decompose_site_orbitals(setting, O, 1)

decompose_site_orbitals(setting, O, 2)

decompose_site_orbitals(setting, V, 3)

# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
irreps_reference = read_table(joinpath(reference_dir, "irreps.csv"))
function reference_irreps(mesh, source, klabel)
    t = irreps_reference
    i = findfirst(i -> t.mesh[i] == mesh && t.source[i] == source && t.klabel[i] == klabel, eachindex(t.mesh))
    return t.irreps[i]
end
t2g_bands(mesh) = bloch_irreps(build(mesh, "t2g"), setting)
bands = t2g_bands(6)

for mesh in (4, 6)
    r = t2g_bands(mesh)
    for (klabel, irreps) in zip(r.klabels, r.irreps)
        @printf("%d³ %-2s %-10s reference %s\n", mesh, klabel, irrep_string(irreps), reference_irreps(mesh, "bands_t2g", klabel))
    end
end

decomposition_reference = read_table(joinpath(reference_dir, "decomposition.csv"))
combinations = decompose_band_representation(bands)

rows = decomposition_reference.group .== "bands_t2g"
[decomposition_reference.mesh[rows] decomposition_reference.combination[rows]]

projections = suggest_projections(only(combinations), setting)
print(format_projections(projections))

nnkp_projections = read_nnkp(prefix(6, "t2g") * ".nnkp").projections
[(p.center, p.l, p.m) for p in projections] == [(p.center, p.l, p.m) for p in nnkp_projections]

dp_isym, dp_eig = read_isym(prefix(6, "dp") * ".isym"), read_eig(prefix(6, "dp") * ".ieig")
for n in (9, 12)
    r = bloch_irreps(BlochSymmetry(dp_isym), dp_eig, setting; bands = 1:n)
    println(n, " bands: ", join(string.(decompose_band_representation(r)), " | "))
end
rows = decomposition_reference.mesh .== 6
[decomposition_reference.group[rows] decomposition_reference.combination[rows]]

try
    bloch_irreps(BlochSymmetry(dp_isym), dp_eig, setting; bands = 1:14)
catch e
    println(sprint(showerror, e))
end

v_origin = StandardSetting(
    setting.spacegroup_number, setting.international_symbol, setting.transformation,
    zero(setting.origin_shift), setting.lattice, setting.atom_positions, setting.atom_labels,
    ["1a", "1b", "3d", "3d", "3d"], setting.symprec,
)
bands_v_origin = bloch_irreps(build(6, "t2g"), v_origin)
println(bands_v_origin)
decompose_band_representation(bands_v_origin)

sm = build(6, "t2g")
candidate_report = wannier_feasibility(sm, projections)
isfeasible(candidate_report)

feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
@printf("%-5s %-6s %-9s %s\n", "mesh", "target", "feasible", "reference")
for i in eachindex(feasibility.mesh)
    mesh, target = Int(feasibility.mesh[i]), String(feasibility.target[i])
    @printf("%-5d %-6s %-9s %s\n", mesh, target, isfeasible(wannier_feasibility(build(mesh, target))), feasibility.feasible[i])
end

wannier_feasibility(sm)

spreads = read_table(joinpath(reference_dir, "spreads.csv"))
function sawf_gauge(sm)
    U_ibz = localize(sm; max_iter = 2000, g_tol = 1.0e-8, show_every = 0)
    return reconstruct_gauges(U_ibz, sm.constraint), U_ibz
end
results = Dict{Tuple{Int, String}, Any}()
@printf("%-5s %-6s %12s %12s %10s %10s\n", "mesh", "target", "Ω (Å²)", "reference", "min ω_n", "max ω_n")
for i in eachindex(spreads.mesh)
    mesh, target = Int(spreads.mesh[i]), String(spreads.target[i])
    local s = build(mesh, target)
    U_fbz, U_ibz = sawf_gauge(s)
    full = Wannier.Model(s)
    sp = spread(full, U_fbz)
    results[(mesh, target)] = (; sm = s, U_ibz, sp)
    @printf("%-5d %-6s %12.6f %12.6f %10.4f %10.4f\n", mesh, target, sp.Ω, spreads.omega_sawf_A2[i], minimum(sp.ω), maximum(sp.ω))
end

sp_dp = results[(6, "dp")].sp
[round.(inv(real_lattice(sm)) * r; digits = 6) .+ 0.0 for r in sp_dp.r]   # `.+ 0.0`: no -0.0

using QuantumEspressoIO
qe = QuantumEspressoIO.read_pw_xml(joinpath(root, "outputs", "qe_bands.xml"))
kpath = KPath(
    reciprocal_lattice(real_lattice(sm)), map(Vector{Float64}, qe.kpoints),
    [1, 41, 81, 137, 206, 262, 263, 303], ["Γ", "X", "M", "Γ", "R", "X", "M", "R"],
)

r6 = results[(6, "t2g")]
tb = TightBindingModel(r6.sm, r6.U_ibz; centers = :target)
kpath_labels = kpath_irreps(tb, setting, kpath)

multiplet_labels(multiplets) = [irrep_string(m.irreps) for m in multiplets]
for (klabel, dft_multiplets) in zip(bands.klabels, bands.multiplets)
    ik = findfirst(==(klabel), kpath_labels.klabels)
    println(rpad(klabel, 3), multiplet_labels(kpath_labels.multiplets[ik]), "  DFT: ", multiplet_labels(dft_multiplets))
end

E_tb = band_structure(tb, kpath).band_energy
E_dft = qe.eigenvalues
residual = band_energy_residual(E_tb, E_dft; bands = 21:23)   # the t2g bands of DFT
@printf("RMS %.2f meV, max %.2f meV\n", 1000 * residual.rms, 1000 * residual.max)

using CairoMakie

continuous = 1:262
kpath_plot = KPath(
    reciprocal_lattice(real_lattice(sm)), map(Vector{Float64}, qe.kpoints[continuous]),
    [1, 41, 81, 137, 206, 262], ["Γ", "X", "M", "Γ", "R", "X"],
)
fig, ax, plt = Wannier.get_bandplot(
    kpath_plot, E_dft[12:28, continuous], E_tb[:, continuous];
    kwargs1 = (label = "QE DFT", linecolor = :grey),
    kwargs2 = (
        label = "SAWF t₂g, 6³", linecolor = :firebrick, linestyle = :dash,
        irreps = kpath_irreps(tb, setting, kpath_plot),
    ),
    fermi_energy = qe.fermi_energy,
)
ylims!(ax, 9.5, 16.5)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
