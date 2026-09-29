# Ge₄Ru₄ localization benchmark of the SAWF-on-the-IBZ paper: objective-and-
# gradient cost and 100 L-BFGS iterations for ordinary MLWF and the three SAWF
# paths (see docs/literate/examples/sawf_ge4ru4.jl for the physics).
#
# Every timing is a BenchmarkTools.jl sample of the full call; `@benchmark`
# runs the call once untimed before sampling, so compilation and other
# first-call costs are excluded. Usage (from the repository root):
#
#     JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=8 \
#         julia --project=benchmark benchmark/paper_ge4ru4.jl [output.csv]

using BenchmarkTools
using LinearAlgebra
using Printf
using Statistics
using Wannier
using Wannier.Datasets

const OUTPUT = get(ARGS, 1, "paper_ge4ru4.csv")
const SOLVE_SAMPLES = 5

# the paper's starting point: covariantly projected trial matrix, no Löwdin step
sm = read_w90_ibz(dataset"Ge4Ru4/Ge4Ru4"; orthonormalize_projections = false)
model = Wannier.Model(sm)

problems = (;
    mlwf = Problem(model, Variance()),
    sawf_reference = Problem(sm, Variance(), SymmetricXYLayout(); evaluation = FullMeshEvaluation()),
    sawf_factorized = Problem(sm, Variance(), SymmetricXYLayout(); evaluation = IBZFactorizedEvaluation()),
    sawf_schur = Problem(sm, Variance(), SchurLayout(sm)),
)

# exactly 100 iterations: the windowed spread criterion is disabled
solver = OptimLBFGS(; max_iter = 100, f_tol = 1.0e-7, g_tol = 1.0e-5, spread_tol = 0)

function fg_trial(problem)
    fg! = Wannier._optimizer_callback(problem)
    x = Wannier.initial_parameters(problem.model, problem.layout)
    G = similar(x)
    return @benchmark $fg!(1.0, $G, $x) evals = 1 seconds = 10
end

solve_trial(problem) = @benchmark solve($problem, $solver) samples = SOLVE_SAMPLES evals = 1 seconds = 1.0e4

@printf("Julia %s, %d BLAS threads, %d Julia threads\n", VERSION, BLAS.get_num_threads(), Threads.nthreads())
rows = map(collect(pairs(problems))) do (key, problem)
    println("benchmarking ", key); flush(stdout)
    fg = fg_trial(problem)
    result = solve(problem, solver)
    opt = solve_trial(problem)
    (;
        key, fg_min_ms = minimum(fg).time / 1.0e6, fg_median_ms = median(fg).time / 1.0e6,
        fg_samples = length(fg.times), solve_min_s = minimum(opt).time / 1.0e9,
        solve_median_s = median(opt).time / 1.0e9, solve_samples = length(opt.times),
        omega_A2 = result.objective_value, iterations = result.iterations,
        real_parameters = n_real_parameters(problem),
    )
end

open(OUTPUT, "w") do io
    println(io, join(keys(first(rows)), ","))
    for row in rows
        println(io, join(values(row), ","))
    end
end
println()
@printf("%-16s %22s %22s %13s %5s %9s\n", "method", "fg min/median (ms)", "100 it min/median (s)", "Ω (Å²)", "iter", "N_var")
for r in rows
    @printf(
        "%-16s %10.2f / %9.2f %10.2f / %9.2f %13.7f %5d %9d\n", r.key, r.fg_min_ms, r.fg_median_ms,
        r.solve_min_s, r.solve_median_s, r.omega_A2, r.iterations, r.real_parameters
    )
end
println("wrote ", OUTPUT)
