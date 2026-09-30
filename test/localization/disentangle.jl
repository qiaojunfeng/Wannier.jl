@testmodule DisentangleEnv begin
    # This code runs once and the module is cached
    using Wannier
    using Wannier.Datasets
    export model, fg!

    model = read_w90(dataset"Si2_coarse/Si2")
    fg! = Wannier._optimizer_callback(Wannier.Problem(model, Wannier.Variance(), Wannier.XYLayout()))
end

@testitem "compact XY layout" setup = [DisentangleEnv] begin
    layout = Wannier.XYLayout()
    @test Wannier.Problem(model, Wannier.Variance(), layout).evaluation === nothing
    x = Wannier.initial_parameters(model, layout)
    U0 = Wannier.finalize_result(model, layout, x)

    # Initialization is stable at the canonical-gauge interface even though
    # the internal X/Y factorization is nonunique.
    model1 = deepcopy(model)
    model1.gauges .= U0
    x1 = Wannier.initial_parameters(model1, layout)
    U1 = Wannier.finalize_result(model1, layout, x1)
    @test isapprox(U0, U1; atol = 1.0e-6)

    expected = sum(1:n_kpoints(model)) do ik
        nf = count(view(model.frozen_states, :, ik))
        n_wannier(model)^2 + (n_bands(model) - nf) * (n_wannier(model) - nf)
    end
    @test length(x) == expected
end

@testitem "compact XY with arbitrary frozen rows" begin
    using LinearAlgebra
    using Random

    rng = MersenneTwister(1234)
    nbands, nwann, nkpts = 6, 3, 4
    frozen = falses(nbands, nkpts)
    frozen[2, 2] = true
    frozen[[1, 3, 5], 3] .= true
    frozen[1:3, 4] .= true
    xy = Wannier._xy_structure(frozen, nwann)

    x = zeros(ComplexF64, xy.nparameters)
    for block in xy.blocks
        X = reshape(view(x, block.x_range), nwann, nwann)
        X .= Matrix(qr(randn(rng, ComplexF64, nwann, nwann)).Q)
        nfrozen = length(block.frozen)
        nactive = nwann - nfrozen
        if nactive > 0
            Y = reshape(view(x, block.y_range), length(block.nonfrozen), nactive)
            Y .= Matrix(
                qr(randn(rng, ComplexF64, length(block.nonfrozen), nactive)).Q
            )[:, 1:nactive]
        end
    end

    X = zeros(ComplexF64, nwann, nwann, nkpts)
    Y = zeros(ComplexF64, nbands, nwann, nkpts)
    U = similar(Y)
    Wannier._initialize_compact_y!(Y, xy)
    Wannier.assemble_gauge!(U, X, Y, xy, x)
    @test_throws DimensionMismatch Wannier.assemble_gauge!(U, X, Y, xy, x[1:(end - 1)])

    for (ik, block) in enumerate(xy.blocks)
        nfrozen = length(block.frozen)
        nactive = nwann - nfrozen
        Xk = reshape(view(x, block.x_range), nwann, nwann)
        @test U[block.frozen, :, ik] ≈ Xk[1:nfrozen, :]
        if nactive > 0
            Yk = reshape(view(x, block.y_range), length(block.nonfrozen), nactive)
            @test U[block.nonfrozen, :, ik] ≈ Yk * Xk[(nfrozen + 1):nwann, :]
        end
    end

    GU = randn(rng, ComplexF64, size(U))
    g = similar(x)
    Wannier.pullback_gradient!(g, xy, X, Y, GU)
    dx = randn(rng, ComplexF64, length(x))
    dx ./= norm(dx)
    function linear_form(z)
        Xz = similar(X)
        Yz = similar(Y)
        Uz = similar(U)
        Wannier._initialize_compact_y!(Yz, xy)
        Wannier.assemble_gauge!(Uz, Xz, Yz, xy, z)
        return 2 * real(sum(conj.(GU) .* Uz))
    end
    ε = 1.0e-6
    fd = (linear_form(x .+ ε .* dx) - linear_form(x .- ε .* dx)) / (2ε)
    analytical = 2 * real(sum(conj.(g) .* dx))
    @test isapprox(fd, analytical; rtol = 1.0e-8)

    manifold = Wannier.XYManifold(xy)
    xtrial = x + 0.1 * randn(rng, ComplexF64, length(x))
    Wannier.Optim.retract!(manifold, xtrial)
    for block in manifold.blocks
        Xk = reshape(view(xtrial, block.x_range), block.nwann, block.nwann)
        @test Xk' * Xk ≈ I
        if !isempty(block.y_range)
            Yk = reshape(view(xtrial, block.y_range), block.ynrows, block.yncols)
            @test Yk' * Yk ≈ I
        end
    end
end

@testitem "disentangle spread gradient" setup = [DisentangleEnv] begin
    using NLSolversBase

    # analytical gradient
    layout = Wannier.XYLayout()
    XY = Wannier.initial_parameters(model, layout)
    G = similar(XY)
    fg!(nothing, G, XY)

    # finite diff gradient
    d = OnceDifferentiable(x -> fg!(1.0, nothing, x), XY, zero(eltype(real(XY))))
    G_ref = NLSolversBase.gradient!(d, XY)

    @test isapprox(G, G_ref; atol = 1.0e-6)

    # Test 2nd iteration
    U1 = Wannier.localize(model; max_iter = 1)
    model1 = deepcopy(model)
    model1.gauges .= U1
    XY = Wannier.initial_parameters(model1, layout)

    fg!(nothing, G, XY)
    d = OnceDifferentiable(x -> fg!(1.0, nothing, x), XY, zero(eltype(real(XY))))
    G_ref = NLSolversBase.gradient!(d, XY)
    @test isapprox(G, G_ref; atol = 1.0e-6)
end

@testitem "disentangle" setup = [DisentangleEnv] begin
    Umin = Wannier.localize(model; max_iter = 4)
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

@testitem "compact XY with excluded states" begin
    using LinearAlgebra
    using Random

    rng = MersenneTwister(4321)
    nbands, nwann, nkpts = 7, 3, 3
    frozen = falses(nbands, nkpts)
    included = trues(nbands, nkpts)
    frozen[1, 1] = true
    included[[4, 7], 1] .= false           # excluded in the middle and at the top
    frozen[[2, 5], 2] .= true
    included[[1, 6], 2] .= false
    frozen[1:2, 3] .= true                   # nothing excluded: contiguous fast path
    xy = Wannier._xy_structure(frozen, nwann, included)

    @test [b.frozen_first for b in xy.blocks] == [false, false, true]
    for (ik, block) in enumerate(xy.blocks)
        @test block.nonfrozen == findall(included[:, ik] .& .!frozen[:, ik])
    end
    @test xy.nparameters == sum(
        nwann^2 + count(included[:, ik] .& .!frozen[:, ik]) * (nwann - count(frozen[:, ik]))
            for ik in 1:nkpts
    )

    x = zeros(ComplexF64, xy.nparameters)
    for block in xy.blocks
        X = reshape(view(x, block.x_range), nwann, nwann)
        X .= Matrix(qr(randn(rng, ComplexF64, nwann, nwann)).Q)
        nactive = nwann - length(block.frozen)
        Y = reshape(view(x, block.y_range), length(block.nonfrozen), nactive)
        Y .= Matrix(qr(randn(rng, ComplexF64, length(block.nonfrozen), nactive)).Q)[:, 1:nactive]
    end

    X = zeros(ComplexF64, nwann, nwann, nkpts)
    Y = zeros(ComplexF64, nbands, nwann, nkpts)
    U = fill(ComplexF64(NaN), nbands, nwann, nkpts)   # stale values must be overwritten
    Wannier._initialize_compact_y!(Y, xy)
    Wannier.assemble_gauge!(U, X, Y, xy, x)
    for ik in 1:nkpts
        @test all(iszero, U[.!included[:, ik], :, ik])
        @test U[:, :, ik]' * U[:, :, ik] ≈ I
    end

    GU = randn(rng, ComplexF64, size(U))
    g = similar(x)
    Wannier.pullback_gradient!(g, xy, X, Y, GU)
    dx = randn(rng, ComplexF64, length(x))
    dx ./= norm(dx)
    function linear_form(z)
        Xz, Yz, Uz = similar(X), similar(Y), similar(U)
        Wannier._initialize_compact_y!(Yz, xy)
        Wannier.assemble_gauge!(Uz, Xz, Yz, xy, z)
        return 2 * real(sum(conj.(GU) .* Uz))
    end
    ε = 1.0e-6
    fd = (linear_form(x .+ ε .* dx) - linear_form(x .- ε .* dx)) / (2ε)
    @test isapprox(fd, 2 * real(sum(conj.(g) .* dx)); rtol = 1.0e-8)

    # the initial factorization projects the excluded states out
    U0 = randn(rng, ComplexF64, nbands, nwann, nkpts)
    x0 = Wannier._initial_xy_parameters(U0, frozen, xy)
    Wannier.assemble_gauge!(U, X, Y, xy, x0)
    for ik in 1:nkpts
        @test all(iszero, U[.!included[:, ik], :, ik])
        f = frozen[:, ik]
        @test U[f, :, ik] * U[f, :, ik]' ≈ I
    end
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
    fg! = Wannier._optimizer_callback(Wannier.Problem(model, Wannier.Variance(), layout))
    x = Wannier.initial_parameters(model, layout)
    G = similar(x)
    fg!(nothing, G, x)
    d = OnceDifferentiable(z -> fg!(1.0, nothing, z), x, zero(real(eltype(x))))
    @test isapprox(G, NLSolversBase.gradient!(d, x); atol = 1.0e-6)

    U = localize(model; max_iter = 50)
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

@testitem "included states validation" begin
    using Wannier.Datasets

    model = read_w90(dataset"graphene_coarse/graphene")
    nb, nk, nw = n_bands(model), n_kpoints(model), n_wannier(model)
    frozen = model.frozen_states

    # frozen states must be included
    included = trues(nb, nk)
    included[findfirst(frozen[:, 1]), 1] = false
    @test_throws ArgumentError Wannier.check_included_states(included, frozen, nw)
    @test_throws ArgumentError Wannier.Model(
        model, model.kneighbors, model.overlaps, model.gauges, model.eigenvalues, frozen, included,
    )
    # at least n_wann states per kpoint
    included = trues(nb, nk)
    included[(nw):end, 2] .= false
    @test_throws ArgumentError Wannier.check_included_states(included, falses(nb, nk), nw)
    @test_throws DimensionMismatch Wannier.check_included_states(trues(nb, nk - 1), frozen, nw)

    # masks edited in place are checked when localization builds its parametrization
    edited = deepcopy(model)
    edited.included_states[findfirst(frozen[:, 1]), 1] = false
    @test_throws ArgumentError Wannier.initial_parameters(edited, Wannier.XYLayout())
    edited = deepcopy(model)
    edited.frozen_states[:, 1] .= true
    @test_throws ErrorException Wannier.initial_parameters(edited, Wannier.XYLayout())

    # an outer window below the frozen states is rejected, and leaves the model intact
    @test_throws ArgumentError Wannier.set_disentanglement_states!(
        model; dis_win_max = -10.0
    )
    @test all(model.included_states)
    # frozen states between 8.01 and 10 eV lie outside the outer window
    @test_throws ArgumentError Wannier.set_disentanglement_states!(
        model; dis_win_max = 8.0, dis_froz_min = 8.01, dis_froz_max = 10.0
    )

    # projectability selection of the included states alone
    p = Wannier.total_projectability(model.gauges)
    _, included = Wannier.disentanglement_states(model.eigenvalues, p; dis_proj_min = 0.1)
    @test included == (p .>= 0.1)
end

@testitem "compact XY with every state frozen" begin
    using Wannier.Datasets
    using LinearAlgebra

    # an isolated manifold has every state frozen: the X blocks are the whole
    # gauge, so XYLayout reproduces ULayout exactly
    model = read_w90(dataset"Si2_valence/Si2_valence")
    @test Wannier.isisolated(model)
    @test all(model.frozen_states)
    frozen_model = model

    U0 = model.gauges[:, :, 1]
    @test Wannier.orthonormalize_frozen(U0, trues(size(U0, 1))) ≈ Wannier.lowdin_orthonormalize(U0)

    u, xy = Wannier.ULayout(), Wannier.XYLayout()
    xu = Wannier.initial_parameters(model, u)
    xx = Wannier.initial_parameters(frozen_model, xy)
    @test length(xx) == length(xu)
    @test Wannier.finalize_result(frozen_model, xy, xx) ≈ Wannier.finalize_result(model, u, xu)

    fg_u = Wannier._optimizer_callback(Wannier.Problem(model, Wannier.Variance(), u))
    fg_xy = Wannier._optimizer_callback(Wannier.Problem(frozen_model, Wannier.Variance(), xy))
    gu, gx = similar(xu), similar(xx)
    @test fg_xy(1.0, gx, xx) ≈ fg_u(1.0, gu, xu)
    @test gx ≈ vec(gu)
end

@testitem "every state of an isolated manifold is frozen" begin
    using Wannier.Datasets

    model = read_w90(dataset"Si2_valence/Si2_valence")
    # the constructor overrides any given mask
    partial = falses(size(model.frozen_states))
    partial[1, :] .= true
    rebuilt = Wannier.Model(
        model.crystal, model.kneighbors, model.overlaps, model.gauges, model.eigenvalues, partial
    )
    @test all(rebuilt.frozen_states)
    # and so does the setter
    Wannier.set_disentanglement_states!(rebuilt; dis_froz_max = -100.0)
    @test all(rebuilt.frozen_states)

    # an entangled model keeps its mask
    entangled = read_w90(dataset"Si2/Si2")
    @test Wannier.isentangled(entangled)
    @test !all(entangled.frozen_states)
end
