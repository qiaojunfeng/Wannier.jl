@testitem "SubspaceWeight: value and gradient on a SymmetricModel" begin
    using Wannier.Datasets, WannierIO, Random

    prefix = joinpath(dataset"CsSnI3", "k4", "CsSnI3")
    superset = read_w90_ibz(prefix; orthonormalize_projections = false)
    projections = read_nnkp(prefix * ".nnkp").projections
    E = superset.eigenvalues
    (; frozen, included) = Wannier._selection_states(E, (3.0, 5.6), (-6.0, 9.0), 0.0; atol_degeneracy = 1.0e-4)
    orbitals = projections[8:19]
    sm = SymmetricModel(superset, projections, orbitals; frozen_states = frozen, included_states = included)
    weights = Wannier._candidate_projectability(superset, projections, orbitals) .* (included .& .!frozen)
    μ = 5.0
    for inner in (Wannier.Frechet(), Wannier.MarzariVanderbilt())
        obj = Wannier.SubspaceWeight(inner, weights, μ)
        @test Wannier._stops_on_vanishing_overlap(obj) == Wannier._stops_on_vanishing_overlap(inner)
        prob = Wannier.Problem(sm, obj, Wannier.default_layout(sm, obj))
        Random.seed!(1)
        x = Wannier.initial_variables(prob)
        x = x .+ 0.01 .* randn(length(x))
        G = similar(x)
        F = objective_and_gradient!(G, prob, x)
        value(y) = objective_and_gradient!(nothing, prob, y)
        for i in rand(1:length(x), 5)
            e = zeros(length(x))
            e[i] = 1.0e-5
            @test G[i] ≈ (value(x .+ e) - value(x .- e)) / 2.0e-5 atol = 1.0e-5
        end
        # the value: the inner objective plus μ times the weighted states left out
        inner_prob = Wannier.Problem(sm, inner, Wannier.default_layout(sm, inner))
        F_inner = objective_and_gradient!(nothing, inner_prob, x)
        @test 0 < F - F_inner <= μ * sum(maximum(weights; dims = 2))
    end
    # the penalty pulls the weighted states into the subspace
    leakage(obj) = Wannier.subspace_leakage(sm, weights, solve(Wannier.Problem(sm, obj, Wannier.default_layout(sm, obj)), OptimLBFGS(; show_every = 0)).solution)
    @test leakage(Wannier.SubspaceWeight(Wannier.Frechet(), weights, 50.0)) < leakage(Wannier.Frechet())
end
