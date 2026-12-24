@testmodule DisentangleEnv begin
    # This code runs once and the module is cached
    using Wannier
    using Wannier.Datasets
    export model, prob

    model = read_w90(dataset"Si2_coarse/Si2")
    prob = Wannier.Problem(model, Wannier.MarzariVanderbilt(), Wannier.XYLayout())
end

@testitem "disentangle spread gradient" setup = [DisentangleEnv] begin
    using NLSolversBase

    # analytical gradient
    layout = Wannier.XYLayout()
    XY = Wannier.initial_variables(model, layout)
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
    XY = Wannier.initial_variables(model1, layout)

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
    prob = Wannier.Problem(model, Wannier.MarzariVanderbilt(), layout)
    x = Wannier.initial_variables(model, layout)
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

    # extracting bands keeps the mask of the kept bands
    extracted = extract_bands(model, 1:12)
    @test extracted.included_states == model.included_states[1:12, :]
end

@testitem "Laplacian preconditioner of the XY layout" setup = [DisentangleEnv] begin
    using LinearAlgebra
    layout = Wannier.XYLayout()
    x0 = Wannier.initial_variables(model, layout)
    P = Wannier.XYLaplacianPreconditioner(model, 10 * spread(model).Ω / Wannier.n_wannier(model))
    g, h = randn(ComplexF64, size(x0)), randn(ComplexF64, size(x0))
    # symmetric and positive, and P \ is the inverse of the metric it defines
    @test isapprox(dot(g, P, h), dot(h, P, g); rtol = 1.0e-12)
    @test dot(g, P, g) > 0
    @test isapprox(dot(g, P, ldiv!(similar(h), P, h)), real(dot(g, h)); rtol = 1.0e-10)
    # the subspace blocks Y(k) pass unchanged; the rotations X(k) are filtered
    xmask = falses(length(x0))
    foreach(r -> xmask[r] .= true, P.x_ranges)
    pg = ldiv!(similar(g), P, g)
    @test pg[.!xmask] == g[.!xmask]
    @test !(pg[xmask] ≈ g[xmask])
    # no screening (α → ∞) is the identity
    Pid = Wannier.XYLaplacianPreconditioner(model, Inf)
    @test ldiv!(similar(g), Pid, g) ≈ g
    @test dot(g, Pid, h) ≈ real(dot(g, h))
    # a preconditioned run keeps the frozen states and lowers the spread; its
    # minimum need not be the unpreconditioned one, as the landscape of
    # entangled bands has several. 20 iterations: on this coarse mesh the
    # preconditioned descent goes on, from 12.6 to about 10 Å² near iteration
    # 30, to where the phase of an overlap crosses its branch cut, and the
    # spread jumps up by 1.7 Å² there
    r = solve(prob, OptimLBFGS(; max_iter = 20, precondition = :laplacian))
    U = r.solution
    for ik in axes(U, 3)
        @test U[:, :, ik]' * U[:, :, ik] ≈ I
        f = model.frozen_states[:, ik]
        @test U[f, :, ik] * U[f, :, ik]' ≈ I
    end
    @test r.objective_value < objective_and_gradient!(nothing, prob, x0)
    # layouts without a uniform k-mesh of variables have none
    @test_throws ArgumentError Wannier._laplacian_preconditioner(model, Wannier.WLayout(), 1.0)
end
