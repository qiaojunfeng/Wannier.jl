@testmodule CooptEnv begin
    # This code runs once and the module is cached
    using Wannier
    using Wannier.Datasets
    export model, f, g!, λ

    model_up = read_w90(dataset"Fe_collinear_coarse/Fe_up")
    model_dn = read_w90(dataset"Fe_collinear_coarse/Fe_dn")
    Mupdn = read_amn(dataset"Fe_collinear_coarse/Fe_updn.mud").A
    model = Wannier.SpinModel(model_up, model_dn, Mupdn)
    # if λ=0, equivalent to two independent Wannierizations of up and down
    # λ = 0
    λ = 1.0
    fg! = Wannier._optimizer_callback(Wannier.Problem(model, Wannier.SpinCoupledVariance(λ)))
    f(XY) = fg!(1.0, nothing, XY)
    function g!(G, XY)
        fg!(nothing, G, XY)
        return nothing
    end
end

@testitem "coopt spread" setup = [CooptEnv] begin
    Ω = Wannier.spread(model, Wannier.SpinCoupledVariance(λ))
    @test isapprox(Ω.up.Ω, 5.962059896476422; atol = 1.0e-10)
    @test isapprox(Ω.dn.Ω, 6.361552430790301; atol = 1.0e-10)
    @test isapprox(Ω.Ωupdn, 0.6214634458453414; atol = 1.0e-10)
    @test isapprox(Ω.Ωt, 12.945075773112064; atol = 1.0e-10)

    M = [
        0.99979691600997 1.0804427231765106e-20 6.709979456174779e-20 1.4172867197472119e-19 5.4562115775280394e-21 3.447623847355787e-22 3.679953459008748e-22 5.755890238894293e-22 6.411200210202371e-22
        2.0718940894181966e-20 0.78044159382794 0.0038141762881387445 0.007810835232019771 2.4199220522653525e-14 1.6699747842546642e-15 1.798502108153958e-15 3.6159201532174775e-11 5.037130854559965e-13
        8.167412067350954e-20 0.0003740146127939681 0.7845515562818077 0.0007498142653320732 2.3975988575521443e-13 6.8367652205297344e-15 8.084806895439038e-15 4.271521555890511e-10 3.633135931098627e-14
        2.2503786034881527e-19 0.008998430059967972 0.0019555181347221183 0.8140158111574739 4.1229951307567996e-17 1.5203647588094592e-16 1.456275022849239e-16 5.087478797265483e-13 3.6218213924869516e-13
        5.862479936630014e-21 2.5927331055586313e-12 8.499979391385873e-14 2.0126733063220623e-12 0.9999488253401912 2.5931543120781252e-24 1.2582785101267568e-23 3.919172407780589e-24 3.9700965960696657e-23
        4.263249118993395e-22 2.185145338738584e-15 5.475650500018344e-15 1.910726135685062e-15 3.1211905651685806e-22 0.9999443420611075 2.962119335348447e-23 9.355076486527723e-23 6.3688155469348456e-24
        2.2537602988733836e-22 2.196793623239565e-15 1.1475610598914752e-14 2.413207819924146e-15 4.547996184750753e-24 5.937108011375737e-24 0.9999443420597673 4.419035431651825e-25 6.209456477418765e-23
        4.5195847621531553e-23 1.1930744532518502e-12 3.1372910651089115e-14 9.301697510058695e-13 2.6089707342721644e-23 4.538841507408542e-24 1.1418418775586505e-24 0.9999488252974881 8.581365868804793e-24
        2.2401277849582583e-22 6.808579760244394e-15 9.892324401437166e-15 4.285861909579054e-15 1.443019694963365e-22 1.7005975766179996e-23 5.073760340439049e-24 2.0913947642096764e-23 0.9999443421189137
    ]
    @test isapprox(Ω.M, M; atol = 1.0e-10)
end

@testitem "coopt overlap gradient" setup = [CooptEnv] begin
    using NLSolversBase

    function fup(Uup)
        return Wannier.omega_updn(model, Uup, model.dn.gauges)
    end
    function fdn(Udn)
        return Wannier.omega_updn(model, model.up.gauges, Udn)
    end

    # analytical gradient
    Gup, Gdn = Wannier.omega_updn_grad(model, model.up.gauges, model.dn.gauges)
    Gup *= λ
    Gdn *= λ

    # finite diff gradient
    u_up0 = copy(model.up.gauges)
    d = OnceDifferentiable(fup, u_up0)
    Gup_ref = NLSolversBase.gradient!(d, u_up0)
    u_dn0 = copy(model.dn.gauges)
    d = OnceDifferentiable(fdn, u_dn0)
    Gdn_ref = NLSolversBase.gradient!(d, u_dn0)

    # I am using a looser tolerance here
    @test isapprox(Gup, Gup_ref; atol = 1.0e-6)
    @test isapprox(Gdn, Gdn_ref; atol = 1.0e-6)
end

@testitem "coopt spread gradient" setup = [CooptEnv] begin
    using NLSolversBase

    layout = Wannier.ProductLayout(Wannier.XYLayout(), Wannier.XYLayout())
    XY0 = Wannier.initial_parameters(model, layout)

    # analytical gradient
    G = similar(XY0)
    g!(G, XY0)

    # finite diff gradient
    d = OnceDifferentiable(f, XY0, zero(real(eltype(XY0))))
    G_ref = NLSolversBase.gradient!(d, XY0)
    # I am using a looser tolerance here
    @test isapprox(G, G_ref; atol = 1.0e-6)

    # Test 2nd iteration
    Uup, Udn = Wannier.localize(model; λ_spin = λ, max_iter = 1)
    model1 = deepcopy(model)
    model1.up.gauges .= Uup
    model1.dn.gauges .= Udn
    XY0 = Wannier.initial_parameters(model1, layout)

    g!(G, XY0)
    d = OnceDifferentiable(f, XY0, zero(real(eltype(XY0))))
    G_ref = NLSolversBase.gradient!(d, XY0)
    # I am using a looser tolerance here
    @test isapprox(G, G_ref; atol = 1.0e-6)
end

@testitem "SpinModel forwards every model accessor" setup = [CooptEnv] begin
    using Wannier
    @test model isa Wannier.SpinModel{Wannier.Model{Float64}, Float64}
    @test Wannier.channels(model) === (model.up, model.dn)
    for f in Wannier.MODEL_ACCESSORS
        acc = eval(f)
        @test acc(model) == acc(model.up)
    end
    @test_throws ErrorException Wannier.SpinModel(model.up, model.dn, model.overlaps_updn[:, :, 1:2])

    shown = sprint(show, MIME"text/plain"(), model)
    nested(x) = sprint(io -> Wannier.show_nested(io, x; indent = "    "))
    @test shown == "SpinModel{Wannier.Model{Float64}}: spin up and spin down\n" *
        "  spin up:\n" * nested(model.up) * "\n  spin down:\n" * nested(model.dn)
    @test repr(model) == "SpinModel(up = " * repr(model.up) * ", dn = " * repr(model.dn) * ")"
end

@testitem "ProductLayout is the generic product of its factors" setup = [CooptEnv] begin
    using Wannier, Random
    const Optim = Wannier.Optim
    layout = Wannier.ProductLayout(Wannier.XYLayout(), Wannier.XYLayout())
    x = Wannier.initial_parameters(model, layout)
    nup = length(Wannier.initial_parameters(model.up, Wannier.XYLayout()))
    @test length(x) == nup + length(Wannier.initial_parameters(model.dn, Wannier.XYLayout()))

    prob = Wannier.Problem(model, Wannier.SpinCoupledVariance(λ), layout)
    @test prob.workspace.nparameters_up == nup
    @test Wannier.n_real_parameters(prob) == 2 * length(x)
    @test Wannier.n_real_parameters(model.up, Wannier.ULayout()) ==
        2 * n_bands(model.up) * n_wannier(model.up) * n_kpoints(model.up)
    Uup, Udn = Wannier.assemble_gauge!(model, layout, x, prob.workspace)
    @test Uup ≈ Wannier.assemble_gauge!(model.up, Wannier.XYLayout(), x[1:nup], prob.workspace.up)
    @test Udn ≈ Wannier.assemble_gauge!(model.dn, Wannier.XYLayout(), x[(nup + 1):end], prob.workspace.dn)
    @test Wannier.finalize_result(model, layout, x) == (
        Wannier.finalize_result(model.up, Wannier.XYLayout(), x[1:nup]),
        Wannier.finalize_result(model.dn, Wannier.XYLayout(), x[(nup + 1):end]),
    )

    # product manifold agrees with the two-structure XYManifold it replaces
    M = Wannier.manifold(model, layout)
    @test M isa Wannier.ProductManifold
    up = Wannier._xy_structure(model.up.frozen_states, n_wannier(model.up))
    dn = Wannier._xy_structure(model.dn.frozen_states, n_wannier(model.dn))
    Mxy = Wannier.XYManifold(up, dn)
    rng = MersenneTwister(1234)
    y = x .+ 0.1 .* randn(rng, ComplexF64, length(x))
    @test Optim.retract!(M, copy(y)) ≈ Optim.retract!(Mxy, copy(y))
    g = randn(rng, ComplexF64, length(x))
    xr = Optim.retract!(M, copy(y))
    @test Optim.project_tangent!(M, copy(g), xr) ≈ Optim.project_tangent!(Mxy, copy(g), xr)
end

@testitem "coopt show_every progress report" setup = [CooptEnv] begin
    out = mktemp() do path, io
        redirect_stdout(io) do
            localize(model; λ_spin = λ, max_iter = 1, show_every = 1)
        end
        close(io)
        read(path, String)
    end
    @test occursin(r" iter\s+Ωt\s+Ω↑\s+Ω↓\s+Ω↑↓\s+Δ", out)
    @test occursin("Stopped after", out)
end
