@testmodule MaxlocEnv begin
    using Wannier
    using Wannier.Datasets
    export model, prob

    # no disentanglement
    model = read_w90(dataset"Si2_valence_coarse/Si2"; chk = dataset"Si2_valence_coarse/outputs/Si2.chk")

    prob = Wannier.Problem(model, Wannier.MarzariVanderbilt(), Wannier.ULayout())
end

@testitem "maxloc spread gradient" setup = [MaxlocEnv] begin
    using NLSolversBase

    U0 = copy(model.gauges)
    # analytical gradient
    G = similar(U0)
    objective_and_gradient!(G, prob, U0)

    # finite diff gradient
    d = OnceDifferentiable(x -> objective_and_gradient!(nothing, prob, x), U0, zero(eltype(real(U0))))
    G_ref = NLSolversBase.gradient!(d, U0)

    # I am using a looser tolerance here
    @test isapprox(G, G_ref; atol = 1.0e-6)

    # Test 2nd iteration
    U1 = Wannier.localize(model; max_iter = 1, show_every = 0)

    objective_and_gradient!(G, prob, U1)
    d = OnceDifferentiable(x -> objective_and_gradient!(nothing, prob, x), U1, zero(eltype(real(U1))))
    G_ref = NLSolversBase.gradient!(d, U1)
    @test isapprox(G, G_ref; atol = 1.0e-6)
end

@testitem "objective_and_gradient! and the Optim adapter" setup = [MaxlocEnv] begin
    x = initial_variables(prob)
    @test x == model.gauges && x !== model.gauges
    G = similar(x)
    Ω = objective_and_gradient!(G, prob, x)
    @test Ω ≈ Wannier.spread(model).Ω
    @test objective_and_gradient!(nothing, prob, x) ≈ Ω

    # the closure handed to Optim.only_fg!: F === nothing skips the value
    fg! = Wannier._optimizer_callback(prob)
    G_only = similar(x)
    fg!(nothing, G_only, x)
    @test G_only ≈ G
    @test fg!(1.0, nothing, x) ≈ Ω
end

@testitem "maxloc valence" setup = [MaxlocEnv] begin
    using Wannier.Datasets
    # reset initial gauge
    model.gauges .= read_amn_ortho(dataset"Si2_valence_coarse/Si2.amn")

    Umin = localize(model; show_every = 0)
    Ω = spread(model.kneighbors, model.overlaps, Umin)

    @test isapprox(Ω.Ω, 4.086818459; atol = 1.0e-7)
    @test isapprox(Ω.ΩI, 3.706376532; atol = 1.0e-7)
    @test isapprox(Ω.ΩOD, 0.380441928; atol = 1.0e-7)
    @test isapprox(Ω.Ωtilde, 0.3804419269999997; atol = 1.0e-7)
end

@testitem "localization result" setup = [MaxlocEnv] begin
    problem = Wannier.Problem(model, Wannier.MarzariVanderbilt())
    result = solve(
        problem,
        OptimLBFGS(; max_iter = 2, store_trace = true, show_every = 0),
    )

    @test result isa LocalizationResult
    @test size(result.solution) == size(model.gauges)
    @test result.objective_value isa Float64
    @test result.gradient_norm >= 0
    @test result.iterations <= 2
    # at least one evaluation per iteration, and every fused call counts in both
    @test result.objective_calls >= result.iterations
    @test result.gradient_calls >= result.iterations
    @test result.termination_reason in (
        :gradient_tolerance,
        :objective_tolerance,
        :variable_tolerance,
        :iteration_limit,
        :line_search_failure,
        :unknown,
    )
    @test result.elapsed_seconds >= 0
    @test !isempty(result.trace)
    @test all(entry -> entry isa LocalizationTraceEntry, result.trace)
    @test localize(model, Wannier.MarzariVanderbilt(); max_iter = 2, show_every = 0) ≈ result.solution
    @test_throws ArgumentError OptimLBFGS(; show_every = -1)

    rendered = sprint(show, MIME"text/plain"(), result)
    @test occursin("termination_reason", rendered)
    @test occursin("objective_calls", rendered)
end

@testitem "a stalled line search restarts the optimizer" setup = [MaxlocEnv] begin
    problem = Wannier.Problem(model, Wannier.MarzariVanderbilt())
    # a line search that never finds a step: Optim reports no change as
    # convergence, `solve` restarts it `STALL_RESTARTS` times and reports the
    # run as not converged, counting the iterations of all the runs. The
    # gradient tolerance is below the gradient of the starting gauge, and the
    # spread window, which would take five unchanged iterations for a
    # converged spread, is off
    no_step(d, x, s, α, x_new, ϕ_0, dϕ_0) = (zero(α), ϕ_0)
    g_tol, spread_tol = 1.0e-12, 0.0
    result = solve(problem, OptimLBFGS(; linesearch = no_step, g_tol, spread_tol, store_trace = true, show_every = 0))
    @test !result.converged
    @test result.termination_reason in (:objective_tolerance, :variable_tolerance, :line_search_failure)
    @test result.gradient_norm > g_tol
    @test result.solution ≈ Wannier.initial_variables(model, problem.layout)
    @test result.iterations >= Wannier.STALL_RESTARTS + 1
    @test [entry.iteration for entry in result.trace] == 0:result.iterations
    # an objective tolerance asks for that stop: no restart
    once = solve(problem, OptimLBFGS(; linesearch = no_step, g_tol, spread_tol, f_tol = 1.0e-12, show_every = 0))
    @test once.iterations < result.iterations
end

@testitem "solver display" begin
    solver = OptimLBFGS(; max_iter = 4, g_tol = 1.0e-6)
    oneline = sprint(show, solver)
    @test startswith(oneline, "OptimLBFGS(spread_tol = 1.0e-6, ")
    @test occursin("max_iter = 4", oneline)
    @test occursin("linesearch = HagerZhang,", oneline)
    @test !occursin('\n', oneline)

    lines = split(sprint(show, MIME"text/plain"(), solver), '\n')
    @test lines[1] == "OptimLBFGS:"
    @test length(lines) == 1 + fieldcount(typeof(solver))
    @test "  g_tol               =  1.0e-6" in lines

    @test sprint(show, MIME"text/plain"(), ManoptLBFGS()) == """
        ManoptLBFGS:
          g_tol        =  1.0e-5
          max_iter     =  200
          memory_size  =  3
          store_trace  =  false
          show_every   =  0"""
end

@testitem "show_every progress report" setup = [MaxlocEnv] begin
    using Random
    using Wannier.Datasets
    function captured(f)
        return mktemp() do path, io
            redirect_stdout(f, io)
            close(io)
            read(path, String)
        end
    end

    # `localize` reports by default, `show_every = 0` keeps it quiet: a
    # converged run then logs nothing, an unconverged one only warns
    @test startswith(captured(() -> localize(model; max_iter = 2)), "Initial spread:")
    @test isempty(captured(() -> @test_logs localize(model; max_iter = 2, show_every = 0)))

    # no stopping rule but the iteration cap, so every report line is known; a
    # random start keeps the spread changing at each of these iterations (an
    # unchanged objective stops Optim whatever the tolerances, and the
    # projection gauge converges within round-off in two)
    unconverged = let model = read_w90(dataset"Si2_valence_coarse/Si2")
        perturbed = model.gauges .+ 0.5 .* randn(Random.Xoshiro(3), eltype(model.gauges), size(model.gauges))
        Wannier.Model(model; gauges = lowdin_orthonormalize(perturbed))
    end
    @test isempty(
        captured() do
            @test_logs (:warn, r"did not converge.*\(iteration_limit\)") localize(unconverged; max_iter = 2, g_tol = 0, spread_tol = 0, show_every = 0)
        end
    )
    # `solve` is quiet by default
    @test isempty(captured(() -> @test_logs solve(Wannier.Problem(unconverged, Wannier.MarzariVanderbilt()); max_iter = 2, g_tol = 0, spread_tol = 0)))
    result = Ref{Any}()
    out = captured() do
        result[] = solve(Wannier.Problem(unconverged, Wannier.MarzariVanderbilt()); max_iter = 5, g_tol = 0, spread_tol = 0, show_every = 2, store_trace = true)
    end
    @test result[].iterations == 5
    lines = split(out, '\n')
    @test startswith(out, "Initial spread:")
    # nothing is frozen, so the input gauge is the initial one
    @test !occursin("Input gauge", out)
    @test occursin("Stopped after 5 iterations: iteration_limit", out)
    @test occursin("Final spread:", out)
    header = findfirst(l -> startswith(l, " iter"), lines)
    @test split(lines[header]) == ["iter", "Ω", "ΩI", "ΩOD", "ΩD", "Δ", "|g|"]
    block = lines[(header + 1):(findnext(isempty, lines, header) - 1)]
    # every second iteration, then the final one although 5 is not a multiple of 2
    @test [parse(Int, first(split(l))) for l in block] == [0, 2, 4, 5]
    # the iteration-0 line is the starting spread, the trace's first entry
    @test parse(Float64, split(lines[header + 1])[2]) ≈ result[].trace[1].objective_value atol = 1.0e-8
    @test length(result[].trace) == result[].iterations + 1

    # the final iteration is printed once, also when it is a multiple of `show_every`
    out = captured(() -> solve(Wannier.Problem(unconverged, Wannier.MarzariVanderbilt()); max_iter = 4, g_tol = 0, spread_tol = 0, show_every = 2))
    lines = split(out, '\n')
    header = findfirst(l -> startswith(l, " iter"), lines)
    block = lines[(header + 1):(findnext(isempty, lines, header) - 1)]
    @test [parse(Int, first(split(l))) for l in block] == [0, 2, 4]

    # frozen states move the initial gauge away from the input one
    entangled = read_w90(dataset"Si2_coarse/Si2")
    out = captured(() -> solve(Wannier.Problem(entangled, Wannier.MarzariVanderbilt()); max_iter = 1, show_every = 1))
    input = match(r"^Input gauge: Ω = (\S+) \(before imposing the constraints\)\nInitial spread:", out)
    @test !isnothing(input)
    @test parse(Float64, input[1]) ≈ spread(entangled).Ω atol = 1.0e-7

    r0 = [zero(r) for r in spread(model).r]
    out = captured(() -> localize(model, Wannier.ConstrainedCenters(Wannier.MarzariVanderbilt(), r0, 1.0); max_iter = 1, show_every = 1))
    @test occursin(r" iter\s+Ωtotal\s+Ωc\s+Ω\s", out)
end

@testitem "seeded start perturbation" setup = [MaxlocEnv] begin
    using Wannier.Datasets, LinearAlgebra
    @test_throws ArgumentError OptimLBFGS(; perturbation = -1.0)

    # the same seed reproduces the run exactly; another seed reaches the same
    # (unique) minimum of the Si valence bands
    run(seed) = solve(prob, OptimLBFGS(; perturbation = 1.0e-8, seed, g_tol = 1.0e-8))
    a, b, c = run(1), run(1), run(2)
    @test a.solution == b.solution && a.iterations == b.iterations
    @test a.solution != c.solution
    @test a.converged && c.converged
    @test isapprox(spread(model, a.solution).Ω, spread(model, c.solution).Ω; atol = 1.0e-6)
    @test isapprox(spread(model, a.solution).Ω, spread(model, solve(prob, OptimLBFGS(; g_tol = 1.0e-8)).solution).Ω; atol = 1.0e-6)

    # the perturbation stays on the optimization manifold: a Schur run stays covariant
    sm = read_w90_ibz(joinpath(dataset"Si2_wyckoff", "k4", "16c", "Si2"))
    r = solve(Problem(sm, MarzariVanderbilt()), OptimLBFGS(; perturbation = 1.0e-8, max_iter = 3))
    @test covariance_residual(r.solution, sm) < 1.0e-8
end
