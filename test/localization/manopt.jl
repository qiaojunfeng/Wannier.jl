@testitem "ManoptLBFGS matches OptimLBFGS on MarzariVanderbilt+ULayout" begin
    using Wannier.Datasets
    using Manopt, Manifolds

    model = read_w90(dataset"Si2_valence/Si2_valence")

    U_optim = localize(model, Wannier.MarzariVanderbilt(); g_tol = 1.0e-8, max_iter = 500, show_every = 0)
    prob = Wannier.Problem(model, Wannier.MarzariVanderbilt())
    result = solve(
        prob,
        ManoptLBFGS(; g_tol = 1.0e-8, max_iter = 500, store_trace = true),
    )
    U_manopt = result.solution

    Ω_optim = spread(model, U_optim).Ω
    Ω_manopt = spread(model, U_manopt).Ω

    # both backends should converge to the same local minimum to high precision
    @test isapprox(Ω_optim, Ω_manopt; atol = 1.0e-6)
    @test result isa LocalizationResult
    @test result.converged
    @test result.termination_reason == :gradient_tolerance
    @test !isempty(result.trace)
    @test result.objective_calls >= result.iterations
    @test result.gradient_calls >= result.iterations
end

@testitem "ManoptLBFGS errors on unsupported variants" begin
    using Wannier.Datasets
    using Manopt, Manifolds

    # XYLayout path (entangled) is not yet ported
    model = read_w90(dataset"Si2/Si2")
    prob = Wannier.Problem(model, Wannier.MarzariVanderbilt())
    @test_throws ErrorException solve(prob, ManoptLBFGS())
end
