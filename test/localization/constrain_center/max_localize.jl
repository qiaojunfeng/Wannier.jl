@testmodule MaxlocCenterEnv begin
    using Wannier
    using Wannier: Vec3
    using Wannier.Datasets
    export model, prob, obj

    model = read_w90(dataset"Si2_valence_coarse/Si2")
    r0 = [Vec3(0.0, 0.0, 0.0) for i in 1:n_wannier(model)]
    λ = 10.0
    obj = Wannier.ConstrainedCenters(Wannier.MarzariVanderbilt(), r0, λ)
    prob = Wannier.Problem(model, obj, Wannier.ULayout())
end

@testitem "constraint center maxloc spread gradient" setup = [MaxlocCenterEnv] begin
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
    U1 = Wannier.localize(model, obj; max_iter = 1, show_every = 0)

    objective_and_gradient!(G, prob, U1)
    d = OnceDifferentiable(x -> objective_and_gradient!(nothing, prob, x), U1, zero(eltype(real(U1))))
    G_ref = NLSolversBase.gradient!(d, U1)
    @test isapprox(G, G_ref; atol = 1.0e-6)
end

@testitem "constraint center maxloc valence" setup = [MaxlocCenterEnv] begin
    using LinearAlgebra
    Umin = Wannier.localize(model, obj; show_every = 0)
    Ω = Wannier.evaluate(model, obj, Umin)

    # Compare the converged minimum, not a trajectory: a fixed low-iteration
    # snapshot is not reproducible across Julia versions. The 4-iteration Ωtotal
    # was 44.83 on Julia 1.12 and 43.96 on 1.13 (LAPACK rounding), while both
    # converge to the same Ωtotal within 1e-5. The four WFs are symmetry
    # equivalent and the minimum is flat along their exchange, so per-WF values
    # differ at the 5e-3 level between versions; only the totals are pinned.
    @test Ω.spread.Ω ≈ Ω.spread.ΩI + Ω.spread.Ωtilde
    @test Ω.spread.Ωtilde ≈ Ω.spread.ΩOD + Ω.spread.ΩD
    @test Ω.Ωtotal ≈ Ω.spread.Ω + Ω.Ωc
    @test isapprox(Ω.spread.ΩI, 3.706376531801815; atol = 1.0e-10)   # gauge invariant
    @test isapprox(Ω.spread.Ω, 6.95233; atol = 1.0e-4)
    @test isapprox(Ω.Ωtotal, 6.95376; atol = 1.0e-4)
    @test isapprox(Ω.Ωc, 0.00143; atol = 1.0e-4)
    @test all(isapprox.(Ω.spread.ω, Ω.spread.Ω / 4; atol = 1.0e-2))
    # the λ = 10 penalty pulls every center to within 0.01 Å of the target r0 = 0
    @test all(norm(r) < 1.0e-2 for r in Ω.spread.r)
end
