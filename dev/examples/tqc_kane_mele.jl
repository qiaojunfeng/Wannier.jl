using Wannier
using Wannier.Datasets
using Wannier.AnalyticModels
using LinearAlgebra
using Printf
using Random
using DelimitedFiles

# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
reference_dir = joinpath(dataset"KaneMele_model", "reference")
reference = read_table(joinpath(reference_dir, "tqc_table.csv"))
keys(reference)

kane_mele = KaneMele(; sublattice_potential = 0.5)
sm = SymmetricModel(kane_mele, 6; target = :B)
model = Wannier.Model(sm)
sc = sm.constraint
(n_kpoints(model), n_kpoints(sm), n_symmetry_operations(sm))

direct = Wannier.Model(TightBindingModel(KaneMele(; sublattice_potential = 0.5)), [6, 6, 1]; bands = 1:2, projections = 3:4)
eigenvalue_mismatch(model, direct)

function klabel(k)
    k2 = mod.(k[1:2], 1)
    near(a, b) = all(isapprox.(a, b; atol = 1.0e-6))
    near(k2, [0, 0]) && return "Γ"
    (near(k2, [1 / 3, 1 / 3]) || near(k2, [2 / 3, 2 / 3])) && return "K"
    (near(k2, [0.5, 0]) || near(k2, [0, 0.5]) || near(k2, [0.5, 0.5])) && return "M"
    return string(round.(k2; digits = 4))
end

function mlwf_spread(model)
    Random.seed!(20260916)
    U0 = localize(model, ParallelTransport())
    U = localize(Wannier.Model(model; gauges = U0); max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, perturbation = 1.0e-8, seed = 1, show_every = 0)
    return spread(model, U).Ω
end

# a long run returns its stored result, unless the environment sets
# WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
function row(λ_v, target, group, N)
    t = reference
    i = findfirst(j -> t.lambda_v[j] == λ_v && t.target[j] == string(target) && t.group[j] == string(group) && t.N[j] == N, eachindex(t.N))
    kane_mele = KaneMele(; sublattice_potential = λ_v)
    sm = SymmetricModel(kane_mele, N; target, group)
    model = Wannier.Model(sm)
    report = wannier_feasibility(sm)
    bad = join(unique(klabel.(report.kpoints_ibz[infeasible_kpoints(report)])), ",")
    Ω_sawf = stored(t.omega_sawf[i]) do
        isfeasible(report) || return NaN
        spread(sm, localize(sm; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, perturbation = 1.0e-8, seed = 1, show_every = 0)).Ω
    end
    Ω_mlwf = stored(() -> mlwf_spread(model), t.omega_mlwf[i])
    return (; feasible = isfeasible(report), bad, Ω_sawf, Ω_mlwf, ref_feasible = t.feasible[i], ref_bad = t.infeasible_kpoints[i], ref_sawf = t.omega_sawf[i], ref_mlwf = t.omega_mlwf[i])
end

@printf("%-4s %-6s %-5s %3s  %-14s %10s %10s   %s\n", "λ_v", "target", "group", "N", "feasible", "Ω SAWF", "Ω MLWF", "reference")
for (λ_v, target, group, meshes) in (
            (0.5, :B, :p3m1, (6, 12, 18, 24, 36)),
            (0.5, :A, :p3m1, (6, 12)),
            (0.1, :A, :p3m1, (6, 12)),
            (0.1, :B, :p3m1, (6, 12)),
            (0.0, :center, :p6mm, (6, 12)),
        ), N in meshes
    r = row(λ_v, target, group, N)
    @printf(
        "%-4.1f %-6s %-5s %3d  %-14s %10.4f %10.4f   %s %s / %.4f\n", λ_v, target, group, N,
        r.feasible ? "yes" : "no @ " * r.bad, r.Ω_sawf, r.Ω_mlwf, r.ref_feasible, r.ref_bad, r.ref_sawf
    )
end

for N in (4, 8, 16)
    r = row(0.1, :A, :p3m1, N)
    @printf("N = %2d: feasible = %-5s  Ω SAWF = %.4f  (reference %.4f)\n", N, r.feasible, r.Ω_sawf, r.ref_sawf)
end

@printf("%-4s %-6s %-5s %3s %10s %10s   %s\n", "λ_v", "target", "group", "N", "Ω SAWF", "Ω MLWF", "reference SAWF / MLWF")
for (λ_v, target, group, meshes) in (
            (0.1, :A, :p1, (6, 12, 18, 24, 36)),
            (0.1, :B, :p1, (6, 12, 18, 24, 36)),
            (0.1, :A, :pm, (6, 12, 18, 24, 36)),
            (0.5, :B, :p1, (6, 12, 18, 24, 36)),
        ), N in meshes
    r = row(λ_v, target, group, N)
    @printf("%-4.1f %-6s %-5s %3d %10.4f %10.4f   %.4f / %.4f\n", λ_v, target, group, N, r.Ω_sawf, r.Ω_mlwf, r.ref_sawf, r.ref_mlwf)
end
transfer = read_table(joinpath(reference_dir, "mlwf_transfer.csv"))
@printf("6×6 MLWF from the transferred 12×12 MLWF: Ω = %.4f (%s)\n", only(transfer.omega_mlwf), only(transfer.termination))

function sawf_series(λ_v, target, group)
    t = reference
    rows = sort([i for i in eachindex(t.N) if t.lambda_v[i] == λ_v && t.target[i] == target && t.group[i] == group && t.feasible[i] == true]; by = i -> t.N[i])
    return Float64.(t.N[rows]), Float64.(t.omega_sawf[rows])
end
# Ω ≃ c₁ ln N + c₀ by least squares, with its largest residual
function log_fit(n, Ω)
    c₁, c₀ = [log.(n) ones(length(n))] \ Ω
    return (; c₁, c₀, max_residual = maximum(abs.(Ω .- (c₁ .* log.(n) .+ c₀))))
end
doubling(n, Ω, lo, hi) = Ω[findfirst(==(hi), n)] - Ω[findfirst(==(lo), n)]

log_fits = read_table(joinpath(reference_dir, "log_fit.csv"))
series = (
    (name = "theta_A", λ_v = 0.1, target = "A", group = "p1"),
    (name = "theta_B", λ_v = 0.1, target = "B", group = "p1"),
    (name = "mirror_A", λ_v = 0.1, target = "A", group = "pm"),
    (name = "trivial_B", λ_v = 0.5, target = "B", group = "p1"),
)
@printf("%-10s %7s %7s %9s   %-23s   %s\n", "series", "c₁", "c₀", "max res.", "doubling 6→12, 12→24, 18→36", "reference c₁")
for s in series
    n, Ω = sawf_series(s.λ_v, s.target, s.group)
    fit = log_fit(n, Ω)
    i = findfirst(==(s.name), log_fits.series)
    @printf(
        "%-10s %7.4f %7.4f %9.4f   %.3f, %.3f, %.3f             %.4f\n", s.name, fit.c₁, fit.c₀, fit.max_residual,
        doubling(n, Ω, 6, 12), doubling(n, Ω, 12, 24), doubling(n, Ω, 18, 36), log_fits.slope[i]
    )
end

kramers_reference = read_table(joinpath(reference_dir, "kramers_overlap.csv"))
quartic_reference = read_table(joinpath(reference_dir, "quartic.csv"))
lbfgs(max_iter) = OptimLBFGS(; max_iter, g_tol = 1.0e-8, f_tol = 0.0, perturbation = 1.0e-8, seed = 1)
function theta_only(λ_v, target, N)
    sm = SymmetricModel(KaneMele(; sublattice_potential = λ_v), N; target, group = :p1)
    model = Wannier.Model(sm)
    # the Kramers-paired spread minimum, and the constrained Q4 minimum from it
    r_sawf = solve(Problem(sm, MarzariVanderbilt()), lbfgs(3000))
    r_Q4 = solve(Problem(SymmetricModel(sm; gauges = r_sawf.solution), Quartic()), lbfgs(10000))
    # the unconstrained MLWF from parallel transport, and the free Q4 minimum from it
    Random.seed!(20260916)
    U0 = localize(model, ParallelTransport())
    r_mlwf = solve(Problem(Wannier.Model(model; gauges = U0), MarzariVanderbilt()), lbfgs(3000))
    U_start = r_mlwf.solution
    transferred = joinpath(dataset"KaneMele_model", "gauges", "km_z2_theta_mlwf_N6_u.mat")
    λ_v == 0.1 && N == 6 && (U_start = read_u_mat(transferred).U)
    r_free = solve(Problem(Wannier.Model(model; gauges = U_start), Quartic()), lbfgs(10000))
    Q4_theta, Q4_free = quartic_energy(sm, r_Q4.solution).Q4, quartic_energy(model, r_free.solution).Q4
    return (;
        Ω_sawf = spread(sm, r_sawf.solution).Ω, Ω_mlwf = spread(model, r_mlwf.solution).Ω, mlwf_stop = r_mlwf.termination_reason,
        κ_sawf = first(kramers_overlap(reconstruct_gauges(r_sawf.solution, sm.constraint), sm)),
        κ_mlwf = first(kramers_overlap(r_mlwf.solution, sm)), Q4_theta, Q4_free, ΔQ4 = Q4_theta - Q4_free,
    )
end
function reference_row(t, λ_v, target, N; method = nothing)
    return findfirst(eachindex(t.N)) do i
        t.lambda_v[i] == λ_v && t.target[i] == target && t.group[i] == "p1" && t.N[i] == N && (isnothing(method) || t.method[i] == method)
    end
end

@printf(
    "%-4s %-6s %3s %8s %8s %-18s %7s %7s %8s %8s %8s   %s\n", "λ_v", "target", "N", "Ω SAWF", "Ω MLWF", "MLWF stop",
    "κ SAWF", "κ MLWF", "Q4 Θ", "Q4 free", "ΔQ4", "reference κ MLWF / ΔQ4"
)
for (λ_v, target) in ((0.1, :A), (0.5, :B)), N in (6, 12, 18, 24)
    r = theta_only(λ_v, target, N)
    κ_ref = kramers_reference.kramers_overlap[reference_row(kramers_reference, λ_v, string(target), N; method = "mlwf")]
    ΔQ4_ref = quartic_reference.delta_quartic[reference_row(quartic_reference, λ_v, string(target), N)]
    @printf(
        "%-4.1f %-6s %3d %8.4f %8.4f %-18s %7.4f %7.4f %8.4f %8.4f %8.4f   %.4f / %.4f\n", λ_v, target, N, r.Ω_sawf, r.Ω_mlwf,
        r.mlwf_stop, r.κ_sawf, r.κ_mlwf, r.Q4_theta, r.Q4_free, r.ΔQ4, κ_ref, ΔQ4_ref
    )
end
let i = reference_row(quartic_reference, 0.1, "A", 36), j = reference_row(kramers_reference, 0.1, "A", 36; method = "mlwf")
    @printf("reference N = 36, λ_v = 0.1, A: κ MLWF = %.4f, ΔQ4 = %.4f\n", kramers_reference.kramers_overlap[j], quartic_reference.delta_quartic[i])
end

import Crystalline, Spglib
import Logging
# run f with warnings off: the missing kz = π kpoints are expected for this layer
without_warnings(f) = Logging.with_logger(f, Logging.ConsoleLogger(stderr, Logging.Error))
function constraint_setting(λ_v, target, group)
    sm = SymmetricModel(KaneMele(; sublattice_potential = λ_v), 6; target, group)
    return sm, standard_setting(sm.crystal; symops = symmetry_operations(sm))
end
function band_representations(λ_v, target, group)
    sm, setting = constraint_setting(λ_v, target, group)
    irreps = bloch_irreps(sm, setting)
    combinations = without_warnings(() -> decompose_band_representation(irreps; allow_missing_kpoints = true))
    topology = without_warnings(() -> classify_band_topology(irreps; allow_missing_kpoints = true))
    return setting, irreps, combinations, topology
end
for (λ_v, target, group) in ((0.5, :B, :p3m1), (0.1, :B, :p3m1), (0.0, :center, :p6mm), (0.1, :A, :p1))
    setting, irreps, combinations, topology = band_representations(λ_v, target, group)
    @printf(
        "λ_v = %.1f  %-5s (sg %3d, atoms on %s): %s\n      decompositions: %s\n      %s\n", λ_v, group,
        setting.spacegroup_number, join(setting.atom_wyckoff, ","), irreps, join(string.(combinations), " | "), topology
    )
end

site_irreps(constraint_setting(0.0, :center, :p6mm)[2], "1a"; spinful = true)

for (λ_v, target, group) in ((0.1, :B, :p3m1), (0.0, :center, :p6mm))
    sm_target, setting = constraint_setting(λ_v, target, group)
    topology = classify_band_topology(induced_irreps(sm_target, setting))
    println(group, " (sg ", setting.spacegroup_number, "): ", topology)
end

sites = ("A" => [1 / 3, 2 / 3, 0], "B" => [2 / 3, 1 / 3, 0], "hexagon center" => [0, 0, 0], "bond center" => [1 / 2, 0, 0])
for (λ_v, target, group) in ((0.5, :B, :p3m1), (0.0, :center, :p6mm))
    _, setting = constraint_setting(λ_v, target, group)
    @printf(
        "%-5s → sg %d (%s), origin shift p = %s\n", group, setting.spacegroup_number,
        setting.international_symbol, round.(setting.origin_shift; digits = 4)
    )
    for (name, x) in sites
        @printf("    %-15s %s\n", name, wyckoff_position(setting, x))
    end
end

using CairoMakie

styles = (
    theta_A = (label = "ℤ₂, Θ, pair on A", color = :firebrick, marker = :circle),
    theta_B = (label = "ℤ₂, Θ, pair on B", color = :mediumvioletred, marker = :rect),
    mirror_A = (label = "ℤ₂, mirror × Θ, pair on A", color = :darkorange, marker = :utriangle),
    trivial_B = (label = "trivial, Θ, pair on B", color = :steelblue, marker = :diamond),
)
ticks = ([6, 12, 18, 24, 36], ["6", "12", "18", "24", "36"])
fig = Figure(; size = (900, 480))
ax = Axis(fig[1, 1]; xscale = log10, xticks = ticks, xlabel = "mesh size N (N × N, log axis)", ylabel = "Ω (a²)", title = "(a) spread")
bx = Axis(fig[1, 2]; xscale = log10, xticks = ticks, xlabel = "mesh size N (N × N, log axis)", ylabel = "ΔQ₄ = Q₄(Θ) − Q₄(free) (a⁴)", title = "(b) quartic gradient energy")
for s in series
    style = styles[Symbol(s.name)]
    n, Ω = sawf_series(s.λ_v, s.target, s.group)
    scatter!(ax, n, Ω; style.marker, color = :white, strokecolor = style.color, strokewidth = 1.5, markersize = 10, style.label)
    if s.name == "trivial_B"
        lines!(ax, n, Ω; style.color, linestyle = :dot)
    else
        fit = log_fit(n, Ω)
        grid = exp.(range(log(first(n)), log(last(n)); length = 50))
        lines!(ax, grid, fit.c₁ .* log.(grid) .+ fit.c₀; style.color, linestyle = :dash)
    end
    rows = sort([i for i in eachindex(quartic_reference.N) if quartic_reference.lambda_v[i] == s.λ_v && quartic_reference.target[i] == s.target && quartic_reference.group[i] == s.group]; by = i -> quartic_reference.N[i])
    scatterlines!(
        bx, Float64.(quartic_reference.N[rows]), Float64.(quartic_reference.delta_quartic[rows]); style.marker, style.color,
        markercolor = :white, strokecolor = style.color, strokewidth = 1.5, markersize = 10, linestyle = :dot, style.label
    )
end
# the unconstrained MLWF of the Z2 phase: the transferred start at N = 6, the transport start from N = 12 on
n_mlwf, _ = sawf_series(0.1, "A", "p1")
Ω_mlwf = [Float64(reference.omega_mlwf[reference_row(reference, 0.1, "A", Int(N))]) for N in n_mlwf]
Ω_mlwf[1] = only(transfer.omega_mlwf)
scatterlines!(ax, n_mlwf, Ω_mlwf; color = :gray35, marker = :xcross, markersize = 10, linestyle = :dot, label = "ℤ₂, unconstrained MLWF")
Legend(fig[2, 1], ax; orientation = :horizontal, nbanks = 3, framevisible = false, labelsize = 11, tellwidth = false)
axislegend(bx; position = :lt, framevisible = false, labelsize = 11)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
