using Wannier
using Wannier.AnalyticModels
using LinearAlgebra
using Printf
using Random

sm_full = SymmetricModel(QiHughesZhang(; mass = -2.0), 4; group = Symbol("Pm-3m"))
theta = findall(op -> op.W == I && all(iszero, op.v), symmetry_operations(sm_full))
sm_theta = SymmetricModel(sm_full, theta)
report = wannier_feasibility(sm_full)
@printf(
    "O_h × Θ: %d operations, feasible = %s (infeasible at %s)\n", n_symmetry_operations(sm_full),
    isfeasible(report), join(string.(report.kpoints_ibz[infeasible_kpoints(report)]), " ")
)
@printf("{E, Θ}:  %d operations, feasible = %s, %d irreducible kpoints\n", n_symmetry_operations(sm_theta), isfeasible(wannier_feasibility(sm_theta)), n_kpoints(sm_theta))

lbfgs() = OptimLBFGS(; max_iter = 5000, g_tol = 1.0e-8, f_tol = 0.0, perturbation = 1.0e-8, seed = 1)
function quartic_minima(mass, N; free = true)
    sm = SymmetricModel(QiHughesZhang(; mass), N)
    r_Q4 = solve(Problem(sm, Quartic()), lbfgs())
    Q = quartic_energy(sm, r_Q4.solution)
    r_Ω = solve(Problem(sm, MarzariVanderbilt()), lbfgs())
    result = (; N, Q4_theta = Q.Q4, Ω_of_Q4_theta = spread(sm, r_Q4.solution).Ω, ρ_max = maximum(Q.ρ), Ω_theta = spread(sm, r_Ω.solution).Ω)
    free || return (; result..., Q4_free = NaN, Ω_mlwf = NaN, mlwf_stop = :none)
    model = Wannier.Model(sm)
    Random.seed!(20260916)
    U0 = localize(model, ParallelTransport())
    r_mlwf = solve(Problem(Wannier.Model(model; gauges = U0), MarzariVanderbilt()), lbfgs())
    r_free = solve(Problem(Wannier.Model(model; gauges = r_mlwf.solution), Quartic()), lbfgs())
    return (; result..., Q4_free = quartic_energy(model, r_free.solution).Q4, Ω_mlwf = spread(model, r_mlwf.solution).Ω, mlwf_stop = r_mlwf.termination_reason)
end

# the reference run, a⁴ and a²
reference = (
    N = [4, 6, 8, 10, 12, 16],
    Q4_theta = [0.52986664, 0.88296491, 1.30208486, 1.74602651, 2.19830689, 3.11079306],
    Q4_free = [0.41343762, 0.52586516, 0.60167344, 0.64298714, 0.6669672, 0.69138041],
    Ω_theta = [0.43384587, 0.46023134, 0.48211432, 0.49652258, 0.50604806, 0.51945193],
)

function print_row(r)
    i = findfirst(==(r.N), reference.N)
    return @printf(
        "%3d %10.6f %10.6f %10.6f %8.2f %10.6f %10.6f %-18s   %.6f / %.6f / %.6f\n", r.N, r.Q4_theta, r.Q4_free, r.Ω_theta,
        r.ρ_max, r.Ω_of_Q4_theta, r.Ω_mlwf, r.mlwf_stop, reference.Q4_theta[i], reference.Q4_free[i], reference.Ω_theta[i]
    )
end
@printf(
    "%3s %10s %10s %10s %8s %10s %10s %-18s   %s\n", "N", "Q4 Θ", "Q4 free", "Ω Θ", "max ρ Θ", "Ω(Q4 Θ)", "Ω MLWF", "MLWF stop",
    "reference Q4 Θ / Q4 free / Ω Θ"
)
z2 = [quartic_minima(-2.0, N; free = N <= 12) for N in (4, 6, 8, 10, 12, 16)]
foreach(print_row, z2)

n, Q4 = Float64.(getfield.(z2, :N)), getfield.(z2, :Q4_theta)
s, c₀ = [n ones(length(n))] \ Q4
@printf("slope %.4f a⁴, intercept %.4f a⁴, largest residual %.4f a⁴\n", s, c₀, maximum(abs.(Q4 .- (s .* n .+ c₀))))

@printf("%3s %10s %10s %10s\n", "N", "Q4 Θ", "Q4 free", "difference")
trivial = [quartic_minima(-4.0, N) for N in (4, 8, 12)]
for r in trivial
    @printf("%3d %10.6f %10.6f %10.1e\n", r.N, r.Q4_theta, r.Q4_free, r.Q4_theta - r.Q4_free)
end

using CairoMakie

fig = Figure(; size = (650, 420))
ax = Axis(fig[1, 1]; xlabel = "mesh size N (N³ k-points)", ylabel = "Q₄ (a⁴)", xticks = [4, 6, 8, 10, 12, 16])
scatter!(ax, n, Q4; color = :white, strokecolor = :firebrick, strokewidth = 1.5, markersize = 10, label = "ℤ₂, Θ only")
lines!(ax, [first(n), last(n)], s .* [first(n), last(n)] .+ c₀; color = :firebrick, linestyle = :dash)
free_rows = filter(r -> !isnan(r.Q4_free), z2)
scatterlines!(ax, Float64.(getfield.(free_rows, :N)), getfield.(free_rows, :Q4_free); color = :gray35, marker = :xcross, markersize = 10, linestyle = :dot, label = "ℤ₂, unconstrained")
scatterlines!(
    ax, Float64.(getfield.(trivial, :N)), getfield.(trivial, :Q4_theta); color = :steelblue, marker = :diamond,
    markercolor = :white, strokecolor = :steelblue, strokewidth = 1.5, markersize = 10, linestyle = :dot, label = "trivial, Θ only"
)
axislegend(ax; position = :lt, framevisible = false)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
