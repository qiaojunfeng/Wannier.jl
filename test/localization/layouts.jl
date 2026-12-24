@testitem "ProductLayout is the generic product of its factors" setup = [CooptEnv] begin
    using Wannier, Random
    const Optim = Wannier.Optim
    layout = Wannier.ProductLayout(Wannier.XYLayout(), Wannier.XYLayout())
    x = Wannier.initial_variables(model, layout)
    nup = length(Wannier.initial_variables(model.up, Wannier.XYLayout()))
    @test length(x) == nup + length(Wannier.initial_variables(model.dn, Wannier.XYLayout()))

    prob = Wannier.Problem(model, Wannier.CoupledSpins(Wannier.MarzariVanderbilt(), λ), layout)
    @test prob.workspace.nvariables_up == nup
    @test Wannier.n_real_variables(prob) == 2 * length(x)
    @test Wannier.n_real_variables(model.up, Wannier.ULayout()) ==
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

@testitem "ULayout manifold" begin
    using LinearAlgebra, Random
    const Optim = Wannier.Optim
    rng = Xoshiro(11)
    for (n_bands, n_wann, n_kpts) in ((4, 4, 9), (7, 3, 5))
        M = Wannier.UManifold{ComplexF64}(n_bands, n_wann, n_kpts)
        reference = Optim.PowerManifold(Optim.Stiefel_SVD(), (n_bands, n_wann), (n_kpts,))
        U = cat([Matrix(qr(randn(rng, ComplexF64, n_bands, n_wann)).Q) for _ in 1:n_kpts]...; dims = 3)
        x = U .+ 1.0e-2 .* randn(rng, ComplexF64, size(U))
        x[:, :, 2] .*= 3   # far from the manifold at one kpoint: SVD fallback
        @test Optim.retract!(M, copy(x)) ≈ Optim.retract!(reference, copy(x)) atol = 1.0e-12
        g = randn(rng, ComplexF64, size(U))
        @test Optim.project_tangent!(M, copy(g), U) ≈ Optim.project_tangent!(reference, copy(g), U)
    end
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence/Si2_valence")
    @test Wannier.manifold(model, Wannier.ULayout()) isa Wannier.UManifold{ComplexF64}
end

@testitem "compact XY layout" setup = [DisentangleEnv] begin
    layout = Wannier.XYLayout()
    @test Wannier.Problem(model, Wannier.MarzariVanderbilt(), layout).evaluation === nothing
    x = Wannier.initial_variables(model, layout)
    U0 = Wannier.finalize_result(model, layout, x)

    # Initialization is stable at the canonical-gauge interface even though
    # the internal X/Y factorization is nonunique.
    model1 = deepcopy(model)
    model1.gauges .= U0
    x1 = Wannier.initial_variables(model1, layout)
    U1 = Wannier.finalize_result(model1, layout, x1)
    @test isapprox(U0, U1; atol = 1.0e-6)

    # X(k) is N_W × N_W and Y(k) is (N_i − N_f) × (N_W − N_f), both complex
    expected = sum(1:n_kpoints(model)) do ik
        nf = count(view(model.frozen_states, :, ik))
        ni = count(view(model.included_states, :, ik))
        n_wannier(model)^2 + (ni - nf) * (n_wannier(model) - nf)
    end
    @test length(unique(count.(eachcol(model.frozen_states)))) > 1
    @test length(x) == expected
    @test Wannier.n_real_variables(model, layout) == 2 * expected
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

    x = zeros(ComplexF64, xy.nvariables)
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
    @test xy.nvariables == sum(
        nwann^2 + count(included[:, ik] .& .!frozen[:, ik]) * (nwann - count(frozen[:, ik]))
            for ik in 1:nkpts
    )

    x = zeros(ComplexF64, xy.nvariables)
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
    @test isapprox(fd, 2 * real(sum(conj.(g) .* dx)); rtol = 1.0e-6)

    # the initial factorization projects the excluded states out
    U0 = randn(rng, ComplexF64, nbands, nwann, nkpts)
    x0 = Wannier._initial_xy_variables(U0, frozen, xy)
    Wannier.assemble_gauge!(U, X, Y, xy, x0)
    for ik in 1:nkpts
        @test all(iszero, U[.!included[:, ik], :, ik])
        f = frozen[:, ik]
        @test U[f, :, ik] * U[f, :, ik]' ≈ I
    end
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
    xu = Wannier.initial_variables(model, u)
    xx = Wannier.initial_variables(frozen_model, xy)
    @test length(xx) == length(xu)
    @test Wannier.finalize_result(frozen_model, xy, xx) ≈ Wannier.finalize_result(model, u, xu)

    prob_u = Wannier.Problem(model, Wannier.MarzariVanderbilt(), u)
    prob_xy = Wannier.Problem(frozen_model, Wannier.MarzariVanderbilt(), xy)
    gu, gx = similar(xu), similar(xx)
    @test objective_and_gradient!(gx, prob_xy, xx) ≈ objective_and_gradient!(gu, prob_u, xu)
    @test gx ≈ vec(gu)
end
