using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
import Crystalline, Spglib   # the band-representation extension

root = dataset"GaAs_wyckoff"
reference_dir = joinpath(root, "reference")
readdir(root)

si_root = dataset"Si2_wyckoff"
si_win = read_win(joinpath(si_root, "k8", "16c", "Si2.win"))
si_setting = standard_setting(Crystal(si_win["unit_cell_cart"], si_win["atoms_frac"]))
si_bands = bloch_irreps(
    BlochSymmetry(read_isym(joinpath(si_root, "k8", "16c", "Si2.isym"))), read_eig(joinpath(si_root, "k8", "Si2.ieig")), si_setting
)
println(si_bands)
decompose_band_representation(si_bands)

build(mesh, target) = read_w90_ibz(
    joinpath(root, "k$mesh", target, "GaAs")
)
win = read_win(joinpath(root, "k4", "4c", "GaAs.win"))
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))

valence(mesh) = bloch_irreps(build(mesh, "4c"), setting)
bands = valence(4)

# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
decomposition = read_table(joinpath(reference_dir, "decomposition.csv"))
combinations = decompose_band_representation(bands)

decomposition.combination[decomposition.mesh .== 4]

bands6 = valence(6)
try
    decompose_band_representation(bands6)
catch e
    println(sprint(showerror, e))
end

candidates6 = decompose_band_representation(bands6; allow_missing_kpoints = true)

for c in candidates6
    r = induced_irreps(c, setting)
    W = irrep_string(r.irreps[findfirst(==("W"), r.klabels)])
    println(rpad(string(c), 32), " W: ", rpad(W, 22), isempty(irreps_mismatch(r, bands)) ? "kept" : "rejected")
end

decompose_site_orbitals(setting, "4d", 1)

for c in combinations
    println(c, " → centers ", unique([p.center for p in suggest_projections(c, setting)]))
end

targets = ("4c", "4a", "4b", "4d", "4a_s_4c_p", "4d_s_4c_p")
irreps_reference = read_table(joinpath(reference_dir, "irreps.csv"))
@printf("%-10s %-4s %-22s %-22s %s\n", "target", "k", "target irreps", "valence bands", "reference")
for target in targets
    projections = read_nnkp(joinpath(root, "k4", target, "GaAs.nnkp")).projections
    r = induced_irreps(projections, setting)
    for (klabel, irreps) in zip(r.klabels, r.irreps)
        row = findfirst(
            i -> irreps_reference.mesh[i] == 4 && irreps_reference.source[i] == target && irreps_reference.klabel[i] == klabel,
            eachindex(irreps_reference.mesh)
        )
        valence_irreps = bands.irreps[findfirst(==(klabel), bands.klabels)]
        @printf(
            "%-10s %-4s %-22s %-22s %s\n", target, klabel, irrep_string(irreps),
            irreps == valence_irreps ? "same" : irrep_string(valence_irreps), irreps_reference.irreps[row]
        )
    end
end

# BCS label of the kpoint locus, with its free parameters off the special points: Σ(0.75)
klabel(k) = string(kpoint_locus(setting, k))
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
@printf("%-5s %-10s %-9s %-34s %s\n", "mesh", "target", "feasible", "violations (d: m_f, m_w, m_b)", "reference")
for i in eachindex(feasibility.mesh)
    mesh, target = Int(feasibility.mesh[i]), String(feasibility.target[i])
    local s = build(mesh, target)
    report = wannier_feasibility(s)
    violations = join(["$(klabel(report.kpoints_ibz[iki])) d=$(c.dim)($(c.mf),$(c.mw),$(c.mb))" for iki in infeasible_kpoints(report) for c in report[iki] if !c.feasible], "; ")
    @printf("%-5d %-10s %-9s %-34s %s\n", mesh, target, isfeasible(report), violations, feasibility.feasible[i])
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
function sawf_gauge(sm)
    U_ibz = localize(sm; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1, show_every = 0)
    return reconstruct_gauges(U_ibz, sm.constraint), U_ibz
end
results = Dict{Tuple{Int, String}, Any}()
@printf("%-5s %-10s %11s %11s %9s %9s %10s %10s\n", "mesh", "target", "Ω (Å²)", "reference", "min ω_n", "max ω_n", "min |M_nn|", "reference")
for i in eachindex(spreads.mesh)
    mesh, target = Int(spreads.mesh[i]), String(spreads.target[i])
    local s = build(mesh, target)
    U_fbz, U_ibz = sawf_gauge(s)
    full = Wannier.Model(s)
    sp = spread(full, U_fbz)
    results[(mesh, target)] = (; sm = s, sp)
    @printf(
        "%-5d %-10s %11.4f %11.4f %9.4f %9.4f %10.2e %10.2e\n", mesh, target, sp.Ω, spreads.omega_sawf_A2[i],
        minimum(sp.ω), maximum(sp.ω), smallest_diagonal_overlap(full, U_fbz), spreads.min_diagonal_overlap[i]
    )
end

lattice = real_lattice(results[(6, "4c")].sm)
Ga, As = setting.atom_positions
distance(x, y) = minimum(norm(lattice * (x - y + [i, j, k])) for i in -1:1, j in -1:1, k in -1:1)
for (site, x) in (("4b", [0.5, 0.5, 0.5]), ("4d", [0.75, 0.75, 0.75]))
    @printf("%s: nearest Ga %.3f Å, nearest As %.3f Å\n", site, distance(x, Ga), distance(x, As))
end

inv_lattice = inv(lattice)
# `.+ 0.0` turns the -0.0 of a rounded coordinate into 0.0, so that `unique` sees one site
[target => unique(round.(inv_lattice * r; digits = 4) .+ 0.0 for r in results[(6, target)].sp.r) for target in ("4c", "4a", "4b", "4d")]

sm_4d = build(4, "4d")
result_4d = solve(Problem(sm_4d, MarzariVanderbilt()), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1))

row_4d = findfirst(i -> spreads.mesh[i] == 4 && spreads.target[i] == "4d", eachindex(spreads.mesh))
sp_4d = spread(sm_4d, result_4d.solution)
@printf(
    "termination %s (reference %s), %d iterations (reference %d), Ω = %.4f Å² (reference %.4f), |g| = %.1f\n",
    result_4d.termination_reason, spreads.termination_reason[row_4d], result_4d.iterations, spreads.iterations[row_4d],
    sp_4d.Ω, spreads.omega_sawf_A2[row_4d], result_4d.gradient_norm
)

centers_4d = read_table(joinpath(reference_dir, "centers_k4_4d.csv"))
for (n, (r, ω)) in enumerate(zip(sp_4d.r, sp_4d.ω))
    x = inv(lattice) * r
    @printf(
        "WF %d  center %8.5f %8.5f %8.5f  ω = %6.2f Å²   reference %8.5f %8.5f %8.5f  %6.2f\n", n, x..., ω,
        centers_4d.x_frac[n], centers_4d.y_frac[n], centers_4d.z_frac[n], centers_4d.spread_A2[n]
    )
end

sp_mixed = results[(6, "4d_s_4c_p")].sp
[(round.(inv_lattice * r; digits = 4), round(ω; digits = 3)) for (r, ω) in zip(sp_mixed.r, sp_mixed.ω)]

centers_mixed = read_table(joinpath(reference_dir, "centers_k6_4d_s_4c_p.csv"))
hcat(centers_mixed.x_frac, centers_mixed.y_frac, centers_mixed.z_frac, centers_mixed.spread_A2)

# the model with its projection gauge rotated into the four As sp³ hybrids
function sp3_start(model)
    # orbital order of the `4c` projections: s, pz, px, py
    directions = [(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)]
    T = hcat([[1, d[3], d[1], d[2]] ./ 2 for d in directions]...)
    gauges = similar(model.gauges)
    for ik in axes(gauges, 3)
        gauges[:, :, ik] = model.gauges[:, :, ik] * T
    end
    return Wannier.Model(model; gauges)
end
mlwf = read_table(joinpath(reference_dir, "mlwf.csv"))
mlwf_results = Dict{Tuple{Int, String}, Any}()
@printf("%-5s %-8s %11s %11s %9s %9s %s\n", "mesh", "start", "Ω (Å²)", "reference", "min ω_n", "max ω_n", "stop")
for i in eachindex(mlwf.mesh)
    mesh, start = Int(mlwf.mesh[i]), String(mlwf.initial_gauge[i])
    model = Wannier.Model(build(mesh, "4c"))
    start == "4c_sp3" && (model = sp3_start(model))
    result = solve(Problem(model, MarzariVanderbilt()), OptimLBFGS(; max_iter = 4000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1))
    sp = spread(model, result.solution)
    mlwf_results[(mesh, start)] = sp
    @printf("%-5d %-8s %11.4f %11.4f %9.4f %9.4f %s\n", mesh, start, sp.Ω, mlwf.omega_mlwf_A2[i], minimum(sp.ω), maximum(sp.ω), result.termination_reason)
end

sp_bond = mlwf_results[(4, "4c_sp3")]
bond_centers = [inv(lattice) * r for r in sp_bond.r]
bond_length = distance(As, Ga)
[(round.(x; digits = 4), round(distance(x, Ga) / bond_length; digits = 4), round(distance(x, As); digits = 4)) for x in bond_centers]

bond_orbitals = [
    WannierIO.HydrogenOrbital(; center = x, n = 1, l = 0, m = 1, α = 1.0, zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0])
        for x in bond_centers
]
println(induced_irreps(bond_orbitals, setting))
println("valence bands: ", bands)
sm_4c = results[(4, "4c")].sm
isfeasible(wannier_feasibility(sm_4c, bond_orbitals))

using CairoMakie

fig = Figure(; size = (860, 400))
ax = Axis(
    fig[1, 1]; xticks = (1:5, ["4c (As)", "4a (Ga)", "4b", "4d", "4d s + 4c p"]), ylabel = "Ω (Å²)",
    yscale = log10, yticks = [5, 10, 20, 50, 100, 200], title = "four valence bands of GaAs",
)
for (mesh, color, dx) in ((4, :steelblue, -0.1), (6, :firebrick, 0.1))
    xs, ys, stopped = Float64[], Float64[], Int[]
    for (x, target) in enumerate(("4c", "4a", "4b", "4d", "4d_s_4c_p"))
        haskey(results, (mesh, target)) || continue
        push!(xs, x + dx)
        push!(ys, results[(mesh, target)].sp.Ω)
        (mesh, target) == (4, "4d") && push!(stopped, length(ys))
    end
    scatter!(ax, xs, ys; color, markersize = 14, label = "SAWF $(mesh)³")
    scatter!(ax, xs[stopped], ys[stopped]; color = :black, marker = :xcross, markersize = 18)
    hlines!(ax, [mlwf_results[(mesh, "4c_sp3")].Ω]; color, linestyle = :dash, label = "MLWF bond orbitals $(mesh)³")
end
Legend(fig[1, 2], ax)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
