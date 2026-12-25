@testmodule DisCenterEnv begin
    # This code runs once and the module is cached
    using Wannier
    using Wannier: Vec3
    using Wannier.Datasets
    export model, prob, obj

    model = read_w90(dataset"Si2_coarse/Si2")
    # Note I shift a little bit to avoid the center constraint being zero
    δ = 0.1
    # In Cartesian coordinates
    a1, a2 = atom_positions_cart(model.crystal)
    r0 = [
        [Vec3(a1 .+ δ) for i in 1:(n_wannier(model) / 2)]
        [Vec3(a2) for i in 1:(n_wannier(model) / 2)]
    ]
    λ = 10.0
    obj = Wannier.ConstrainedCenters(Wannier.MarzariVanderbilt(), r0, λ)
    prob = Wannier.Problem(model, obj, Wannier.XYLayout())
end

@testitem "constraint center disentangle spread gradient" setup = [DisCenterEnv] begin
    using NLSolversBase

    # analytical gradient
    XY = Wannier.initial_variables(model, Wannier.XYLayout())
    G = similar(XY)
    objective_and_gradient!(G, prob, XY)

    # finite diff gradient
    d = OnceDifferentiable(x -> objective_and_gradient!(nothing, prob, x), XY, zero(eltype(real(XY))))
    G_ref = NLSolversBase.gradient!(d, XY)

    @test isapprox(G, G_ref; atol = 1.0e-6)

    # Test 2nd iteration
    U1 = Wannier.localize(model, obj; max_iter = 1, show_every = 0)
    model1 = deepcopy(model)
    model1.gauges .= U1
    XY = Wannier.initial_variables(model1, Wannier.XYLayout())

    objective_and_gradient!(G, prob, XY)
    d = OnceDifferentiable(x -> objective_and_gradient!(nothing, prob, x), XY, zero(eltype(real(XY))))
    G_ref = NLSolversBase.gradient!(d, XY)
    @test isapprox(G, G_ref; atol = 1.0e-6)
end

@testitem "constraint center disentangle" setup = [DisCenterEnv] begin
    using Wannier: Vec3

    Umin = Wannier.localize(model, obj; max_iter = 4, show_every = 0)
    Ω = Wannier.evaluate(model, obj, Umin)

    @test Ω.spread.Ω ≈ Ω.spread.ΩI + Ω.spread.Ωtilde
    @test Ω.spread.Ωtilde ≈ Ω.spread.ΩOD + Ω.spread.ΩD
    @test isapprox(Ω.spread.Ω, 12.546262141962776; atol = 1.0e-7)
    @test isapprox(Ω.spread.ΩI, 7.264808757956887; atol = 1.0e-7)
    @test isapprox(Ω.spread.ΩOD, 5.045000963623837; atol = 1.0e-7)
    @test isapprox(Ω.spread.ΩD, 0.23645242038205277; atol = 1.0e-7)

    @test isapprox(
        Ω.spread.ω,
        [1.2252988280455157, 1.6909774576850285, 1.6909775023465425, 1.6909774653220322, 1.2310605089699207, 1.6723234123126947, 1.6723234796851658, 1.6723234875958761];
        atol = 1.0e-7,
    )
    @test isapprox(
        Ω.spread.r,
        [[0.08531987825313757, 0.08531989189225671, 0.08531986374949097], [0.07822700532284246, 0.07822700957399428, 0.07418198163643226], [0.07418198271677096, 0.07822700777043978, 0.07822702354506898], [0.07822701431300819, 0.07418198414277401, 0.07822702037317976], [1.3816449596476725, 1.381644985109114, 1.381644977929282], [1.3771573375480861, 1.3771573236630261, 1.3685661228653654], [1.3685661023827693, 1.3771573223722167, 1.3771573218247917], [1.3771573323638207, 1.3685661121391055, 1.3771573169048956]];
        atol = 1.0e-7,
    )

    @test Ω.Ωtotal ≈ Ω.spread.Ω + Ω.Ωc
    @test isapprox(Ω.Ωc, 0.09866346962046264; atol = 1.0e-7)
    @test isapprox(Ω.Ωtotal, 12.644925611583238; atol = 1.0e-7)
    @test isapprox(
        Ω.ωc,
        [0.006465179488912436, 0.01614696481523989, 0.016146957107725846, 0.01614695490359853, 0.017297967557507767, 0.00881982129313457, 0.008819810170209705, 0.008819814284133896];
        atol = 1.0e-7,
    )
    @test isapprox(
        Ω.spread.ω .+ Ω.ωc,
        [1.231764007534428, 1.7071244225002684, 1.7071244594542683, 1.7071244202256308, 1.2483584765274285, 1.6811432336058292, 1.6811432898553755, 1.68114330188001];
        atol = 1.0e-7,
    )
end
