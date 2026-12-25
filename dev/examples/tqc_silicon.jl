using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles

root = dataset"Si2_wyckoff"
reference_dir = joinpath(root, "reference")
readdir(root)

build(mesh, target) = read_w90_ibz(
    joinpath(root, "k$mesh", target, "Si2")
)
sm = build(6, "16c")

wannier_feasibility(build(6, "8a"))

# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end

import Crystalline, Spglib
win = read_win(joinpath(root, "k8", "16c", "Si2.win"))
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
@printf("%-5s %-6s %-9s %-28s %-12s %s\n", "mesh", "target", "feasible", "infeasible at", "rejecting", "reference")
for mesh in 4:10, target in ("16c", "8a", "16d")
    local s = build(mesh, target)
    report = wannier_feasibility(s; setting)
    labels = unique(report.klabels[infeasible_kpoints(report)])
    # print the special kpoints among the offenders; the 8a target also fails on lines and planes
    special = filter(l -> !occursin('(', l), labels)
    n_other = length(labels) - length(special)
    row = findfirst(i -> feasibility.mesh[i] == mesh && feasibility.target[i] == target, eachindex(feasibility.mesh))
    n_rejecting = length(infeasible_kpoints(report))
    @printf(
        "%-5d %-6s %-9s %-28s %-12s %s, %d\n", mesh, target, isfeasible(report),
        join(special, ",") * (n_other > 0 ? " +$n_other on lines/planes" : ""),
        "$n_rejecting of $(length(report.kpoints_ibz))", feasibility.feasible[row], feasibility.n_infeasible_kpoints[row]
    )
end

report_16d = wannier_feasibility(build(8, "16d"); setting)
report_16d[findfirst(==("L"), report_16d.klabels)]

setting

bands = bloch_irreps(build(8, "16c"), setting)

for target in ("16c", "16d", "8a")
    projections = read_nnkp(joinpath(root, "k8", target, "Si2.nnkp")).projections
    println(target, ": ", induced_irreps(projections, setting))
end

combinations = decompose_band_representation(bands)

print(format_projections(suggest_projections(only(combinations), setting)))

decompose_site_orbitals(setting, "16c", 2)

site_irreps(setting, "8a")

for (label, r) in zip(site_irreps(setting, "8a").labels, induced_irreps(site_irreps(setting, "8a"), setting))
    println(rpad(label, 3), r.dimension, " bands, Γ: ", join(first.(r.irreps[findfirst(==("Γ"), r.klabels)]), " + "))
end

irreps_mismatch(bands, induced_irreps(["8a" => "A1", "8a" => "A2"], setting))

bands5 = bloch_irreps(build(5, "16c"), setting)
candidates = decompose_band_representation(bands5; allow_missing_kpoints = true)

for c in candidates
    mismatches = irreps_mismatch(induced_irreps(c, setting), bands)
    println(c, ": ", isempty(mismatches) ? "agrees at every maximal kpoint" : join(string.(mismatches), "; "))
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
@printf("%-5s %-6s %10s %10s %9s %9s %6s %s\n", "mesh", "target", "Ω (Å²)", "reference", "min ω_n", "max ω_n", "iter.", "stop")
for i in eachindex(spreads.mesh)
    mesh, target = Int(spreads.mesh[i]), String(spreads.target[i])
    local s = build(mesh, target)
    U_fbz, U_ibz = sawf_gauge(mesh, target, s)
    full = Wannier.Model(s)
    sp = spread(full, U_fbz)
    results[(mesh, target)] = (; sm = s, U_fbz, U_ibz, sp)
    @printf(
        "%-5d %-6s %10.4f %10.4f %9.4f %9.4f %6d %s\n", mesh, target, sp.Ω, spreads.omega_sawf_A2[i],
        minimum(sp.ω), maximum(sp.ω), spreads.iterations[i], spreads.termination_reason[i]
    )
end

sm10 = results[(10, "16c")].sm
inv_lattice = inv(real_lattice(sm10))
[round.(inv_lattice * r; digits = 8) for r in results[(10, "16c")].sp.r]

angles_reference = read_table(joinpath(reference_dir, "subspace_angles.csv"))
@printf("%-5s %8s %8s %8s   %s\n", "mesh", "θ_max", "N θ_max", "σ_min", "reference N θ_max, σ_min")
for (i, mesh) in enumerate(Int.(angles_reference.mesh))
    θ_max = maximum(subspace_angles(results[(mesh, "16c")].sm))
    @printf(
        "%-5d %8.4f %8.4f %8.4f   %.4f, %.4f\n", mesh, θ_max, mesh * θ_max, cos(θ_max),
        angles_reference.N_theta_max[i], angles_reference.sigma_min[i]
    )
end

# the smallest diagonal overlap |M̃_nn| of the gauge of `model`, and the link (k, b) where it occurs
function smallest_diagonal_overlap(model)
    U, kpb_k = model.gauges, model.kneighbors.kpb_k
    smallest, ib_min, ik_min = Inf, 0, 0
    for ik in axes(U, 3), ib in axes(kpb_k, 1)
        Mt = view(U, :, :, ik)' * view(model.overlaps, :, :, ib, ik) * view(U, :, :, kpb_k[ib, ik])
        d = minimum(abs, diag(Mt))
        d < smallest && ((smallest, ib_min, ik_min) = (d, ib, ik))
    end
    return smallest, ib_min, ik_min
end
starts = read_table(joinpath(reference_dir, "projection_start_overlaps.csv"))
@printf("%-5s %-6s %10s %-22s %8s   %s\n", "mesh", "target", "min |M̃_nn|", "at k (frac)", "σ_min", "reference")
for i in eachindex(starts.mesh)
    mesh, target = Int(starts.mesh[i]), String(starts.target[i])
    model = Wannier.Model(results[(mesh, target)].sm)
    d, ib, ik = smallest_diagonal_overlap(model)
    σ = cos(maximum(subspace_angles(model).θ[:, ib, ik]))
    @printf(
        "%-5d %-6s %10.2e %-22s %8.4f   %.2e, %.4f\n", mesh, target, d, string(round.(model.kneighbors.kpoints[ik]; digits = 3)), σ,
        starts.min_diagonal_overlap[i], starts.sigma_pair_min[i]
    )
end

decay = read_table(joinpath(reference_dir, "hopping_decay_k9.csv"))
@printf("%-6s %-10s %14s %14s\n", "target", "shell (Å)", "max |H| (meV)", "reference")
for target in ("16c", "16d")
    r = results[(9, target)]
    tb = TightBindingModel(r.sm, r.U_ibz; centers = :target)
    H = tb.operators.hamiltonian.coefficients
    R = norm.(tb.Rspace.vectors_cart)
    for (lo, hi) in ((0, 5), (5, 10), (10, 15), (15, 20), (20, 25))
        idx = findall(x -> lo <= x < hi, R)
        isempty(idx) && continue
        value = 1000 * maximum(maximum(abs, view(H, :, :, i)) for i in idx)
        row = findfirst(i -> decay.target[i] == target && decay.shell_min_A[i] == lo, eachindex(decay.target))
        @printf("%-6s %2d–%-7d %14.4f %14.4f\n", target, lo, hi, value, 1000 * decay.max_hopping_eV[row])
    end
end

using CairoMakie

fig = Figure(; size = (900, 380))
ax = Axis(fig[1, 1]; xlabel = "mesh N (N³ k-points)", ylabel = "Ω (Å²)", yscale = log10, title = "constrained spread")
is16c, is16d = spreads.target .== "16c", spreads.target .== "16d"
scatterlines!(ax, Int.(spreads.mesh[is16c]), Float64.(spreads.omega_sawf_A2[is16c]); color = :seagreen, markersize = 12, label = "16c, converged")
scatter!(
    ax, Int.(spreads.mesh[is16d]), Float64.(spreads.omega_sawf_A2[is16d]);
    color = :firebrick, marker = :xcross, markersize = 16, label = "16d, stopped gauges",
)
axislegend(ax; position = :rc)
bx = Axis(fig[1, 2]; xlabel = "|R| shell (Å)", ylabel = "max |H(R)| (meV)", yscale = log10, title = "hopping decay, 9³ mesh")
for (target, color) in (("16c", :seagreen), ("16d", :firebrick))
    rows = decay.target .== target
    shell_centers = (Float64.(decay.shell_min_A[rows]) .+ Float64.(decay.shell_max_A[rows])) ./ 2
    scatterlines!(bx, shell_centers, 1000 .* Float64.(decay.max_hopping_eV[rows]); color, label = target)
end
axislegend(bx; position = :rt)
fig

r8 = results[(8, "16c")]
tb8 = TightBindingModel(r8.sm, r8.U_ibz; centers = :target)
corner(k_std) = transpose(setting.transformation) * k_std
kpath = resample(
    KPath(
        reciprocal_lattice(real_lattice(r8.sm)),
        [Subpath(corner.([[0, 0, 0], [0, 1, 0], [1 / 2, 1, 0], [1 / 2, 1 / 2, 1 / 2], [0, 0, 0]]), ["Γ", "X", "W", "L", "Γ"])],
    );
    n_points_first_segment = 60,
)
kpath_labels = kpath_irreps(tb8, setting, kpath)

kpath_reference = read_table(joinpath(reference_dir, "kpath_irreps.csv"))
@printf(
    "%d path points, largest residual %.1e eV, %d violations (reference: %d points, %.1e eV, %d)\n",
    length(kpath_labels.klabels), maximum(kpath_labels.residuals), length(kpath_labels.violations),
    kpath_reference.n_path_points[1], kpath_reference.max_residual_eV[1], kpath_reference.compatibility_violations[1]
)

multiplet_labels(multiplets) = [join(first.(m.irreps), "+") for m in multiplets]
for (name, dft_multiplets) in zip(bands.klabels, bands.multiplets)
    ik = findfirst(==(name), kpath_labels.klabels)
    println(rpad(name, 3), multiplet_labels(kpath_labels.multiplets[ik]), "  DFT: ", multiplet_labels(dft_multiplets))
end

compatibility_relations(setting, "Γ", "Δ")

compatibility_relations(setting)

kpath_labels.violations

energies = band_structure(tb8, kpath).band_energy
fig, ax, plt = Wannier.get_bandplot(kpath, energies; irreps = kpath_labels)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
