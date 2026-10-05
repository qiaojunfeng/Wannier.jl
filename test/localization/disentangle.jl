@testmodule DisentangleEnv begin
    # This code runs once and the module is cached
    using Wannier
    using Wannier.Datasets
    export model, prob

    model = read_w90(dataset"Si2_coarse/Si2")
    prob = Wannier.Problem(model, Wannier.Variance(), Wannier.XYLayout())
end

@testitem "disentangle spread gradient" setup = [DisentangleEnv] begin
    using NLSolversBase

    # analytical gradient
    layout = Wannier.XYLayout()
    XY = Wannier.initial_parameters(model, layout)
    G = similar(XY)
    objective_and_gradient!(G, prob, XY)

    # finite diff gradient
    d = OnceDifferentiable(x -> objective_and_gradient!(nothing, prob, x), XY, zero(eltype(real(XY))))
    G_ref = NLSolversBase.gradient!(d, XY)

    @test isapprox(G, G_ref; atol = 1.0e-6)

    # Test 2nd iteration
    U1 = Wannier.localize(model; max_iter = 1, show_every = 0)
    model1 = deepcopy(model)
    model1.gauges .= U1
    XY = Wannier.initial_parameters(model1, layout)

    objective_and_gradient!(G, prob, XY)
    d = OnceDifferentiable(x -> objective_and_gradient!(nothing, prob, x), XY, zero(eltype(real(XY))))
    G_ref = NLSolversBase.gradient!(d, XY)
    @test isapprox(G, G_ref; atol = 1.0e-6)
end

@testitem "disentangle" setup = [DisentangleEnv] begin
    Umin = Wannier.localize(model; max_iter = 4, show_every = 0)
    Ω = Wannier.spread(model.kneighbors, model.overlaps, Umin)

    # display(Ω)
    @test Ω.Ω ≈ Ω.ΩI + Ω.Ωtilde
    @test Ω.Ωtilde ≈ Ω.ΩOD + Ω.ΩD
    @test isapprox(Ω.Ω, 12.362335109447647; atol = 1.0e-7)
    @test isapprox(Ω.ΩI, 7.212573765139664; atol = 1.0e-7)
    @test isapprox(Ω.ΩOD, 4.929849448152594; atol = 1.0e-7)
    @test isapprox(Ω.ΩD, 0.2199118961553884; atol = 1.0e-7)

    @test isapprox(
        Ω.ω,
        [
            1.2145730431631943,
            1.655531487632798,
            1.655531511083343,
            1.6555315112860653,
            1.2145730436877367,
            1.6555314861440165,
            1.6555315134652924,
            1.6555315129852053,
        ];
        atol = 1.0e-7,
    )
    @test isapprox(
        Ω.r,
        [
            [9.386119783477958e-9, -4.499475172965251e-8, 2.4981053542113326e-8],
            [-4.567961841769885e-8, 1.3926293592272931e-8, -4.076140836146991e-8],
            [-6.90776277038549e-8, -3.595155572896913e-8, -5.210872698786784e-8],
            [6.506912168541962e-8, 1.564160769284076e-7, 3.341713422557596e-8],
            [1.3576325402117597, 1.3576324575774867, 1.3576324919985168],
            [1.3576325378090364, 1.357632474151124, 1.357632542136112],
            [1.357632344302077, 1.3576324993020412, 1.3576325171624346],
            [1.3576324580526173, 1.3576326584763287, 1.3576324408622935],
        ];
        atol = 1.0e-7,
    )
end

@testitem "outer window" begin
    using LinearAlgebra
    using NLSolversBase
    using Wannier.Datasets

    model = read_w90(dataset"graphene_coarse/graphene")
    # dis_win_max = 19 eV of the win file includes every state
    @test all(model.included_states)

    # Wannier90 (lwindow of the chk) with dis_win_max = 8 eV on the same inputs
    _, included = Wannier.disentanglement_states(model.eigenvalues; dis_win_max = 8.0)
    model.included_states .= included
    @test vec(count(model.included_states; dims = 1)) == [10, 8, 5, 8, 5, 8, 8, 8, 8]
    @test all(model.included_states .| .!model.frozen_states)

    layout = Wannier.XYLayout()
    prob = Wannier.Problem(model, Wannier.Variance(), layout)
    x = Wannier.initial_parameters(model, layout)
    G = similar(x)
    objective_and_gradient!(G, prob, x)
    d = OnceDifferentiable(z -> objective_and_gradient!(nothing, prob, z), x, zero(real(eltype(x))))
    @test isapprox(G, NLSolversBase.gradient!(d, x); atol = 1.0e-6)

    U = localize(model; max_iter = 50, show_every = 0)
    @test isunitary(U; atol = 1.0e-8)
    for ik in 1:n_kpoints(model)
        @test all(iszero, U[.!model.included_states[:, ik], :, ik])
        f = model.frozen_states[:, ik]
        @test U[f, :, ik] * U[f, :, ik]' ≈ I
    end

    # truncation keeps the mask of the kept bands
    truncated = Wannier.truncate(model, 1:12)
    @test truncated.included_states == model.included_states[1:12, :]
end
