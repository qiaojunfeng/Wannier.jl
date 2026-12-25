using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
import Crystalline, Spglib   # the band-representation extension

root = dataset"Ge4Ru4_bandrep"
reference_dir = joinpath(root, "reference")
readdir(root)

build(mesh, target) = read_w90_ibz(
    joinpath(root, "k$mesh", target, "Ge4Ru4")
)
win = read_win(joinpath(root, "k4", "s_pperp", "Ge4Ru4.win"))
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))

# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
irreps_reference = read_table(joinpath(reference_dir, "irreps.csv"))
isym(mesh) = read_isym(joinpath(root, "k$mesh", "s_pperp", "Ge4Ru4.isym"))
band_irreps(mesh) = bloch_irreps(build(mesh, "s_pperp"), setting)
for mesh in (4, 6)
    r = band_irreps(mesh)
    for (klabel, irreps) in zip(r.klabels, r.irreps)
        t = irreps_reference
        row = findfirst(i -> t.mesh[i] == mesh && t.source[i] == "bands" && t.klabel[i] == klabel, eachindex(t.mesh))
        @printf("%d³ %-2s %-16s reference %s\n", mesh, klabel, irrep_string(irreps), t.irreps[row])
    end
end

bands = band_irreps(4)
decomposition = read_table(joinpath(reference_dir, "decomposition.csv"))
combination = only(decompose_band_representation(bands))

[decomposition.mesh decomposition.combination]

Ru = findfirst(==("Ru"), setting.atom_labels)
decompose_site_orbitals(setting, Ru, 2)

options = projection_options(combination, setting; max_options = 1000)
length(options)

const HARMONICS = (("s",), ("pz", "px", "py"), ("dz2", "dxz", "dyz", "dx2-y2", "dxy"))
function species_of(center)
    distances = [norm((center - x) .- round.(center - x)) for x in setting.atom_positions]
    return setting.atom_labels[argmin(distances)]
end
function describe(projections)
    orbitals = Dict{String, Vector{String}}()
    for p in projections
        push!(get!(orbitals, species_of(p.center), String[]), HARMONICS[p.l + 1][p.m])
    end
    return join(["$species " * join(unique(orbitals[species]), ",") for species in sort(collect(keys(orbitals)))], " + ")
end
describe(first(options))

chemical_options = projection_options(combination, setting; orbitals = Dict("Ru" => [2], "Ge" => [0, 1]))
describe.(chemical_options)

targets = ("sp_dx2y2dxy", "s_dd", "sp_dxzdyz", "s_pperp")
target_projections = Dict(t => read_nnkp(joinpath(root, "k4", t, "Ge4Ru4.nnkp")).projections for t in targets)
for t in targets
    d = describe(target_projections[t])
    @printf(
        "%-12s %-32s option %3s of 225, %s of 9\n", t, d, string(findfirst(o -> describe(o) == d, options)),
        something(findfirst(o -> describe(o) == d, chemical_options), "none")
    )
end

sm4 = build(4, "s_pperp")
count(p -> isfeasible(wannier_feasibility(sm4, p)), options)

feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
for i in eachindex(feasibility.mesh)
    mesh, target = Int(feasibility.mesh[i]), String(feasibility.target[i])
    @printf("%d³ %-12s feasible %-5s reference %s\n", mesh, target, isfeasible(wannier_feasibility(build(mesh, target))), feasibility.feasible[i])
end

function smallest_diagonal_overlap(model, U)
    kpb_k = model.kneighbors.kpb_k
    smallest = Inf
    for ik in axes(U, 3), ib in axes(kpb_k, 1)
        N = view(U, :, :, ik)' * view(model.overlaps, :, :, ib, ik) * view(U, :, :, kpb_k[ib, ik])
        smallest = min(smallest, minimum(abs, diag(N)))
    end
    return smallest
end
spreads = read_table(joinpath(reference_dir, "spreads.csv"))
# a long run returns its stored result, unless the environment sets
# WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
function sawf_gauge(mesh, target, sm)
    U_ibz = stored(read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_u_ibz.mat")).U) do
        localize(sm; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1, show_every = 0)
    end
    return reconstruct_gauges(U_ibz, sm.constraint), U_ibz
end
results = Dict{Tuple{Int, String}, Any}()
@printf(
    "%-5s %-12s %10s %10s %8s %8s %10s %-18s\n", "mesh", "target", "Ω (Å²)", "reference", "min ω_n", "max ω_n", "min |M_nn|", "stop (reference)"
)
for mesh in (4, 6), target in targets
    row = findfirst(i -> spreads.mesh[i] == mesh && spreads.target[i] == target, eachindex(spreads.mesh))
    local s = build(mesh, target)
    U_fbz, U_ibz = sawf_gauge(mesh, target, s)
    full = Wannier.Model(s)
    sp = spread(full, U_fbz)
    results[(mesh, target)] = (; sm = s, U_fbz, U_ibz, sp, stopped = spreads.termination_reason[row] == "vanishing_overlap")
    @printf(
        "%-5d %-12s %10.4f %10.4f %8.2f %8.2f %10.2e %s, %d it.\n", mesh, target, sp.Ω, spreads.omega_sawf_A2[row],
        minimum(sp.ω), maximum(sp.ω), smallest_diagonal_overlap(full, U_fbz), spreads.termination_reason[row], spreads.iterations[row]
    )
end

result = solve(Problem(sm4, MarzariVanderbilt()), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1))
@printf(
    "termination %s, %d iterations, Ω = %.4f Å², |g| = %.1f\n", result.termination_reason, result.iterations,
    spread(Wannier.Model(sm4), reconstruct_gauges(result.solution, sm4.constraint)).Ω, result.gradient_norm
)

best = results[(6, "sp_dx2y2dxy")]
function orbital_label(p)
    species = species_of(p.center)
    p.l == 0 && return "$species s"
    p.l == 1 && return p.m == 1 ? "$species p along the axis" : "$species p⊥"
    return "$species d"
end
labels = orbital_label.(target_projections["sp_dx2y2dxy"])
for label in unique(labels)
    ω = best.sp.ω[labels .== label]
    @printf("%-22s %2d functions  ω = %.2f – %.2f Å²\n", label, length(ω), extrema(ω)...)
end

mlwf = read_table(joinpath(reference_dir, "mlwf.csv"))
Ω_mlwf = Dict{Int, Float64}()
@printf("%-5s %-18s %10s %s\n", "mesh", "start", "Ω (Å²)", "stop")
for i in eachindex(mlwf.mesh)
    mesh, start = Int(mlwf.mesh[i]), String(mlwf.initial_gauge[i])
    mlwf.termination_reason[i] == "spread_tolerance" && (Ω_mlwf[mesh] = mlwf.omega_mlwf_A2[i])
    @printf("%-5d %-18s %10.4f %s, %d it.\n", mesh, start, mlwf.omega_mlwf_A2[i], mlwf.termination_reason[i], mlwf.iterations[i])
end

best4 = results[(4, "sp_dx2y2dxy")]
mlwf_model = Wannier.Model(best4.sm)
mlwf_model.gauges .= best4.U_fbz
mlwf_result = solve(Problem(mlwf_model, MarzariVanderbilt()), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1))
@printf(
    "4³: Ω_MLWF = %.4f Å² (reference %.4f), %d iterations, %s\n", spread(mlwf_model, mlwf_result.solution).Ω, Ω_mlwf[4],
    mlwf_result.iterations, mlwf_result.termination_reason
)

for mesh in (4, 6)
    Ω = results[(mesh, "sp_dx2y2dxy")].sp.Ω
    @printf("%d³: Ω_SAWF − Ω_MLWF = %.2f Å² (%.1f %%)\n", mesh, Ω - Ω_mlwf[mesh], 100 * (Ω - Ω_mlwf[mesh]) / Ω_mlwf[mesh])
end

using CairoMakie

fig = Figure(; size = (720, 400))
ax = Axis(
    fig[1, 1]; xticks = (1:4, ["Ge s, p\nRu (dx²−y², dxy)", "Ge s\nRu s, d", "Ge s, p\nRu (dxz, dyz)", "Ge s, p⊥\nRu s, p⊥"]),
    ylabel = "Ω (Å²)", title = "24 bands of Ge₄Ru₄, one band representation",
)
for (mesh, color, dx) in ((4, :steelblue, -0.1), (6, :firebrick, 0.1))
    xs = collect(1:4) .+ dx
    ys = [results[(mesh, t)].sp.Ω for t in targets]
    stopped = [results[(mesh, t)].stopped for t in targets]
    scatter!(ax, xs[.!stopped], ys[.!stopped]; color, markersize = 14, label = "SAWF $(mesh)³")
    scatter!(ax, xs[stopped], ys[stopped]; color, marker = :xcross, markersize = 16)
    hlines!(ax, [Ω_mlwf[mesh]]; color, linestyle = :dash, label = "MLWF $(mesh)³")
end
axislegend(ax; position = :lt)
fig

using QuantumEspressoIO
qe = QuantumEspressoIO.read_pw_xml(joinpath(dataset"Ge4Ru4", "outputs", "qe_bands.xml"))
E_dft = qe.eigenvalues
@printf("gap from band 60 to 61 along the path: %.3f eV\n", minimum(E_dft[61, :]) - maximum(E_dft[60, :]))

tb_best = TightBindingModel(best.sm, best.U_ibz; centers = :target)
continuous = 1:656
kpath = KPath(
    reciprocal_lattice(real_lattice(best.sm)), map(Vector{Float64}, qe.kpoints[continuous]),
    [1, 101, 201, 342, 515, 656], ["Γ", "X", "M", "Γ", "R", "X"],
)
E_tb = band_structure(tb_best, kpath).band_energy
residual = band_energy_residual(E_tb, E_dft[:, continuous]; bands = 37:60)
@printf("RMS %.1f meV, max %.1f meV\n", 1000 * residual.rms, 1000 * residual.max)

fig, ax, plt = Wannier.get_bandplot(
    kpath, E_dft[37:64, continuous], E_tb;
    kwargs1 = (label = "QE DFT", linecolor = :grey),
    kwargs2 = (label = "SAWF sp_dx2y2dxy, 6³", linecolor = :firebrick, linestyle = :dash),
    fermi_energy = qe.fermi_energy,
)
ylims!(ax, 5.5, 23)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
