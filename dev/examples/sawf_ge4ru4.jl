using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles

prefix = dataset"Ge4Ru4/Ge4Ru4"
reference_dir = dataset"Ge4Ru4/reference"
gauges_dir = dataset"Ge4Ru4/gauges"
readdir(dataset"Ge4Ru4")

sm = read_w90_ibz(prefix)

model = Wannier.Model(sm)

sectors = symmetry_sectors(sm.constraint.wannier_symmetry)
sector_labels = ["Ge s", "Ge p", "Ru s", "Ru d(eg)", "Ru d(t2g)"]
[label => sector for (label, sector) in zip(sector_labels, sectors)]

isfeasible(wannier_feasibility(sm))

problems = (;
    mlwf_reconstructed = Problem(model, MarzariVanderbilt()),
    sawf_full_mesh = Problem(
        sm, MarzariVanderbilt(), SymmetricXYLayout(); evaluation = FBZEvaluation()
    ),
    sawf_factorized = Problem(
        sm, MarzariVanderbilt(), SymmetricXYLayout(); evaluation = IBZEvaluation()
    ),
    sawf_schur = Problem(sm, MarzariVanderbilt(), SchurLayout(sm)),
)
# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
# the row of `method` (a key of `gauges`) in a reference table
method_row(t, method) = findfirst(==(String(method)), t.method)
benchmark = read_table(joinpath(reference_dir, "table_benchmark.csv"))
reference_variables = Dict(String.(benchmark.method) .=> Int.(benchmark.real_variables))
for key in keys(problems)
    @printf(
        "%-18s %8d real variables   reference %8d\n", key,
        n_real_variables(getproperty(problems, key)), reference_variables[String(key)]
    )
end

x = initial_variables(problems.sawf_factorized)
G_full, G_factorized = zero(x), zero(x)
Ω_full = objective_and_gradient!(G_full, problems.sawf_full_mesh, x)
Ω_factorized = objective_and_gradient!(G_factorized, problems.sawf_factorized, x)
equivalence = read_table(joinpath(reference_dir, "evaluation_equivalence.csv"))
equivalence_reference(name) = equivalence.value[findfirst(==(name), equivalence.quantity)]
@printf(
    "|ΔΩ| = %.1e Å²   (reference %.1e)\n", abs(Ω_full - Ω_factorized),
    equivalence_reference("spread_difference_A2")
)
@printf(
    "‖ΔG‖/‖G‖ = %.1e   (reference %.1e)\n", norm(G_full - G_factorized) / norm(G_full),
    equivalence_reference("relative_gradient_residual")
)

# a long run returns its stored result, unless the environment sets
# WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
read_gauge(name) = read_u_mat(joinpath(gauges_dir, name)).U
expand(U_ibz) = reconstruct_gauges(U_ibz, sm.constraint)
# the gauge `solver` reaches on `problem`, stored in the file `name`
gauge(problem, solver, name) = stored(() -> solve(problem, solver).solution, read_gauge(name))

# exactly 100 iterations: every stopping rule disabled
solver = OptimLBFGS(; max_iter = 100, f_tol = 0, g_tol = 0, spread_tol = 0)
converged_solver(max_iter) = OptimLBFGS(; max_iter, f_tol = 0, g_tol = 1.0e-7, spread_tol = 0)
gauges = (;
    mlwf_reconstructed = gauge(problems.mlwf_reconstructed, solver, "mlwf_reconstructed_u.mat"),
    sawf_full_mesh = expand(gauge(problems.sawf_full_mesh, solver, "sawf_full_mesh_u_ibz.mat")),
    sawf_factorized = expand(gauge(problems.sawf_factorized, solver, "sawf_factorized_u_ibz.mat")),
    sawf_schur = expand(gauge(problems.sawf_schur, solver, "sawf_schur_u_ibz.mat")),
    mlwf_reconstructed_converged = gauge(problems.mlwf_reconstructed, converged_solver(1200), "mlwf_reconstructed_converged_u.mat"),
    sawf_schur_converged = expand(gauge(problems.sawf_schur, converged_solver(4000), "sawf_schur_converged_u_ibz.mat")),
)
map(size, gauges)

spreads = map(U -> spread(model, U), gauges)
methods = (:mlwf_reconstructed, :sawf_full_mesh, :sawf_factorized, :sawf_schur)
for key in methods
    @printf("%-18s Ω = %.10f Å²   reference %.10f\n", key, getproperty(spreads, key).Ω, benchmark.omega_A2[method_row(benchmark, key)])
end
Ω_sawf = [getproperty(spreads, key).Ω for key in methods[2:end]]
@printf(
    "SAWF − MLWF: %.1e Å²; the three SAWF methods agree to %.1e Å²\n",
    minimum(Ω_sawf) - spreads.mlwf_reconstructed.Ω, maximum(Ω_sawf) - minimum(Ω_sawf)
)

symmetry_residual(gauges.mlwf_reconstructed, sm)

map(
    U -> covariance_residual(extract_ibz_gauges(U, sm.constraint), sm),
    (; gauges.sawf_full_mesh, gauges.sawf_factorized, gauges.sawf_schur)
)

uniformity = read_table(joinpath(reference_dir, "table_uniformity.csv"))
spread_range(s, sector) = maximum(s.ω[sector]) - minimum(s.ω[sector])
@printf("%-9s %-4s %10s %12s %14s %14s\n", "sector", "size", "ω̄ SAWF", "Δω MLWF", "Δω SAWF Schur", "reference")
for (i, (label, sector)) in enumerate(zip(sector_labels, sectors))
    @printf(
        "%-9s %-4d %10.6f %12.1e %14.1e %14.1e\n", label, length(sector),
        sum(spreads.sawf_schur.ω[sector]) / length(sector),
        spread_range(spreads.mlwf_reconstructed, sector), spread_range(spreads.sawf_schur, sector),
        uniformity.sawf_schur_delta_A2[i]
    )
end
Δω_sawf = [spread_range(spreads.sawf_schur, sector) for sector in sectors]
@printf(
    "MLWF Δω up to %.1e Å²; SAWF Δω from %.1e to %.1e Å²\n",
    maximum(spread_range(spreads.mlwf_reconstructed, sector) for sector in sectors), extrema(Δω_sawf)...
)

geometry = read_table(joinpath(reference_dir, "table_center_geometry.csv"))
lattice = real_lattice(model)
center_residuals = map(s -> center_covariance_residual(s.r, sm.constraint.wannier_symmetry, lattice), spreads)
@printf("%-9s %14s %14s %14s\n", "sector", "Δr MLWF (Å)", "Δr SAWF (Å)", "reference SAWF")
for (label, sector) in zip(sector_labels, sectors)
    any(isnan, center_residuals.sawf_schur[sector]) && continue
    row = findfirst(i -> geometry.method[i] == "sawf_schur" && geometry.sector[i] == label, eachindex(geometry.method))
    @printf(
        "%-9s %14.1e %14.1e %14.1e\n", label,
        maximum(center_residuals.mlwf_reconstructed[sector]), maximum(center_residuals.sawf_schur[sector]),
        geometry.max_center_mismatch_A[row]
    )
end
@printf(
    "largest center mismatch: MLWF %.1e Å, SAWF %.1e Å\n",
    maximum(filter(!isnan, center_residuals.mlwf_reconstructed)), maximum(filter(!isnan, center_residuals.sawf_schur))
)

centroids = read_table(joinpath(reference_dir, "table_center_uniformity.csv"))
centroid_reference(method, label) = centroids.centroid_symmetry_residual_A[
    findfirst(i -> centroids.method[i] == method && centroids.sector[i] == label, eachindex(centroids.method)),
]
wannier_symmetry = sm.constraint.wannier_symmetry
ε_mlwf = centroid_covariance_residual(gauges.mlwf_reconstructed, model, wannier_symmetry)
ε_sawf = centroid_covariance_residual(gauges.sawf_schur, model, wannier_symmetry)
@printf("%-9s %14s %14s %14s\n", "sector", "ε_r MLWF (Å)", "ε_r SAWF (Å)", "reference SAWF")
for (i, label) in enumerate(sector_labels)
    @printf("%-9s %14.1e %14.1e %14.1e\n", label, ε_mlwf[i], ε_sawf[i], centroid_reference("sawf_schur", label))
end

converged = read_table(joinpath(reference_dir, "table_converged.csv"))
for key in (:sawf_schur_converged, :mlwf_reconstructed_converged)
    s, row = getproperty(spreads, key), method_row(converged, key)
    @printf(
        "%-28s Ω = %.9f Å² (reference %.9f)   max sector Δω = %.1e (reference %.1e)\n",
        key, s.Ω, converged.omega_A2[row], maximum(spread_range(s, o) for o in sectors), converged.max_sector_difference_A2[row]
    )
end
constraint_cost = spreads.sawf_schur_converged.Ω - spreads.mlwf_reconstructed_converged.Ω
@printf("constraint cost Ω_SAWF − Ω_MLWF = %.1e Å²\n", constraint_cost)

cost = symmetry_cost(sm, extract_ibz_gauges(gauges.sawf_schur_converged, sm.constraint))

symmetry_costs = read_table(joinpath(reference_dir, "symmetry_cost.csv"))
cost_row = method_row(symmetry_costs, :sawf_schur_converged)
@printf("f_sb = %.3f Å²   (reference %.3f)\n", cost.force, symmetry_costs.force_A2[cost_row])
@printf("ΔΩ₁ = %.1e Å²   (reference %.1e), %.0f%% of the constraint cost\n", cost.gain, symmetry_costs.gain_A2[cost_row], 100 * cost.gain / constraint_cost)

using CairoMakie

Ω_converged = converged.omega_A2[method_row(converged, :mlwf_reconstructed_converged)]
fig = Figure(; size = (700, 420))
ax = Axis(fig[1, 1]; xlabel = "L-BFGS iteration", ylabel = "Ω − Ω_MLWF,conv (Å²)", yscale = log10)
for (file, label, color) in (
        ("trace_mlwf_reconstructed.dat", "full-mesh MLWF", :black),
        ("trace_sawf_full_mesh.dat", "SAWF, X–Y, full-mesh evaluation", :steelblue),
        ("trace_sawf_factorized.dat", "SAWF, X–Y, IBZ-factorized", :seagreen),
        ("trace_sawf_schur.dat", "SAWF, Schur", :red),
    )
    trace = readdlm(joinpath(reference_dir, "traces", file); skipstart = 1)
    lines!(ax, trace[:, 1], trace[:, 2] .- Ω_converged; label, color)
end
axislegend(ax)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
