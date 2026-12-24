# The quartic gradient energy Q4 (src/localization/quartic.jl): its
# continuum normalization, its gradient in every centering, its invariances,
# and the mesh-refinement test on the 3D lattice Dirac model.

# Φ(k) = exp[i a (sin kx + sin ky + sin kz)] has ρ₀ = a² Σ cos² k_j and
# Q₄ = 21/8 a⁴ (the directional variant would give 9/8 a⁴); its centers vanish,
# so raw and actual centering agree. The six-neighbor mesh converges at second
# order (relative error 5.6e-5 at N = 512 in the Q4 note's harness).
@testitem "quartic energy of an analytic scalar frame" begin
    using LinearAlgebra
    a = 0.7
    function q4_scalar(N; centering)
        kgrid = [N, N, N]
        kpts = Wannier.uniform_kpoints(kgrid)
        h = 2π / N
        # the cubic six-neighbor stencil by hand: the shell search is not the point here
        bvecs = [Wannier.Vec3(s * h .* (j .== (1, 2, 3))...) for j in 1:3 for s in (-1, 1)]
        kstencil = Wannier.KSpaceStencil(Wannier.Mat3(2π * I), kgrid, bvecs, fill(1 / (2h^2), 6))
        kn = Wannier.KpointNeighbors(kstencil, kpts)
        ϕ(k) = cis(a * sum(sin, 2π .* k))
        nb = n_bvectors(kn)
        M = zeros(ComplexF64, 1, 1, nb, length(kpts))
        bfrac = Wannier.bvectors(kn; fractional = true)
        for ik in eachindex(kpts), ib in 1:nb
            M[1, 1, ib, ik] = conj(ϕ(kpts[ik])) * ϕ(kpts[ik] + bfrac[ib])
        end
        U = ones(ComplexF64, 1, 1, length(kpts))
        return Wannier.quartic_energy(kn, M, U; centering)
    end
    exact = 21 / 8 * a^4
    Q8 = q4_scalar(8; centering = :raw)
    Q16 = q4_scalar(16; centering = :raw)
    @test Q8 isa QuarticEnergy
    @test length(Q16.ρ) == 16^3
    @test abs(Q16.Q4 - exact) / exact < 0.1
    # second order: the error drops by about 4 per mesh doubling
    @test 3.0 < (Q8.Q4 - exact) / (Q16.Q4 - exact) < 5.0
    # ⟨ρ⟩ → ⟨ρ₀⟩ = 3a²/2
    @test isapprox(sum(Q16.ρ) / length(Q16.ρ), 1.5 * a^2; rtol = 0.05)
    # zero centers: the actual centering is the raw one
    Q16c = q4_scalar(16; centering = :actual)
    @test Q16c.centering == :actual
    @test all(norm.(Q16c.r) .< 1.0e-10)
    @test Q16c.Q4 ≈ Q16.Q4

    rendered = sprint(show, MIME"text/plain"(), Q16)
    @test occursin("Q4", rendered) && occursin("raw", rendered)
    @test !endswith(rendered, "\n")
end

@testitem "Quartic objective constructor" begin
    @test Quartic().centering == :actual
    @test Quartic(; centering = :raw).references === nothing
    refs = [Wannier.Vec3(0.0, 0.0, 0.0)]
    @test Quartic(; centering = :fixed, references = refs).references === refs
    @test_throws ArgumentError Quartic(; centering = :mean)
    @test_throws ArgumentError Quartic(; centering = :fixed)
    @test_throws ArgumentError Quartic(; centering = :raw, references = refs)
end

# The canonical gradient against finite differences of the same value, for
# every centering, and the two controls the Q4 note asks for: without the
# derivative through the moving centers, and with the bra-only doubled
# assembly, the gradient is wrong.
@testitem "quartic energy gradient" begin
    using LinearAlgebra, NLSolversBase, Random
    using Wannier.Datasets
    model = read_w90(dataset"Si2_coarse/Si2"; chk = dataset"Si2_coarse/outputs/Si2.chk")
    # a generic gauge: the MLWF gauge rotated at random at every kpoint, so
    # that the density varies over the mesh and the centers move
    Random.seed!(20261009)
    U = copy(model.gauges)
    for ik in axes(U, 3)
        U[:, :, ik] .= U[:, :, ik] * Matrix(qr(randn(ComplexF64, size(U, 2), size(U, 2))).Q)
    end
    r0 = spread(model, U).r .+ Ref(Wannier.Vec3(0.1, -0.2, 0.05))
    fd_gradient(prob, U) = NLSolversBase.gradient!(
        NLSolversBase.OnceDifferentiable(x -> objective_and_gradient!(nothing, prob, x), copy(U), 0.0), U
    )
    for obj in (Quartic(), Quartic(; centering = :raw), Quartic(; centering = :fixed, references = r0))
        prob = Wannier.Problem(model, obj, Wannier.ULayout())
        G = zero(U)
        Q4 = objective_and_gradient!(G, prob, U)
        @test Q4 ≈ evaluate(model, obj, U).Q4
        G_ref = fd_gradient(prob, U)
        @test isapprox(G, G_ref; atol = 1.0e-6 * max(1, norm(G_ref)))
    end

    # negative control: without the derivative through the moving centers the
    # actual-center gradient no longer matches the finite differences
    prob = Wannier.Problem(model, Quartic(), Wannier.ULayout())
    G_ref = fd_gradient(prob, U)
    ws = Wannier.FullMeshWorkspace(model)
    Wannier.compute_MU_Mt!(ws, model.kneighbors, model.overlaps, U)
    G_full, G_nochain = zero(U), zero(U)
    Wannier.quartic_fg!(G_full, ws.r, model.kneighbors, model.overlaps, U, ws.Mt, ws.MU)
    Wannier.quartic_fg!(G_nochain, ws.r, model.kneighbors, model.overlaps, U, ws.Mt, ws.MU; chain = false)
    @test norm(G_nochain - G_ref) > 100 * norm(G_full - G_ref)
    @test norm(G_nochain - G_full) > 1.0e-3 * norm(G_full)

    # a vanishing diagonal overlap is refused in the actual centering
    Uz = copy(model.gauges)
    Uz[:, 1, 1] .= 0
    Wannier.compute_MU_Mt!(ws, model.kneighbors, model.overlaps, Uz)
    @test_throws DomainError Wannier.quartic_fg!(zero(Uz), ws.r, model.kneighbors, model.overlaps, Uz, ws.Mt, ws.MU)
end

# Relabeling WF n by a lattice vector, u_n → e^{−ik·R} u_n, moves its center by
# R and leaves the actual-center energy invariant; the raw energy changes.
@testitem "quartic energy is invariant under cell relabeling" begin
    using LinearAlgebra
    using Wannier.Datasets
    # a 6³ mesh: |b·R| < π for a lattice vector R, so the principal branch of
    # the center estimator follows the shift (on the 2³ mesh it sits on the cut)
    model = read_w90(dataset"Si2_valence/Si2_valence")
    U = copy(model.gauges)
    R = [1, 0, 0]
    V = copy(U)
    for (ik, k) in enumerate(kpoints(model))
        V[:, 1, ik] .*= cis(-2π * dot(k, R))
    end
    Q, Qr = quartic_energy(model, U), quartic_energy(model, V)
    @test isapprox(Qr.Q4, Q.Q4; rtol = 1.0e-8)
    @test Qr.r[1] ≈ Q.r[1] + real_lattice(model) * R
    @test Qr.r[2:end] ≈ Q.r[2:end]
    @test !isapprox(quartic_energy(model, V; centering = :raw).Q4, quartic_energy(model, U; centering = :raw).Q4; rtol = 1.0e-3)
end

@testitem "quartic energy minimization on a Model" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_coarse/Si2"; chk = dataset"Si2_coarse/outputs/Si2.chk")
    Q0 = quartic_energy(model).Q4
    # guiding centers keep the Im-log branch of the centers continuous: on the
    # principal branch the minimization stalls at a jump of Q4 (|g| ≈ 0.6),
    # where round-off decides how it stops
    obj = Quartic(; guiding_centers = spread(model).r)
    prob = Problem(model, obj)
    result = solve(prob, OptimLBFGS(; max_iter = 200, g_tol = 1.0e-7))
    @test result.converged
    @test result.gradient_norm < 1.0e-3
    @test result.objective_value < Q0
    # the guided objective at the solution, as the optimizer evaluates it
    # (`evaluate` reports the principal branch)
    @test Wannier.fg!(true, nothing, model, obj, result.solution, prob.workspace) ≈ result.objective_value
    @test evaluate(model, obj, result.solution) isa QuarticEnergy
    # the progress report prints the quartic columns
    out = mktemp() do path, io
        redirect_stdout(() -> localize(model, Quartic(); max_iter = 2, show_every = 1), io)
        close(io)
        read(path, String)
    end
    @test occursin("Q4", out) && occursin("max ρ", out)
end

# The 3D lattice Dirac model: under time reversal alone every Kramers pair
# passes the pointwise test and the constrained spread converges, but the
# constrained quartic energy grows like the inverse mesh spacing in the strong
# Z₂ phase and converges in the trivial one.
@testitem "quartic energy on a SymmetricModel" begin
    using LinearAlgebra, Random
    using Wannier.AnalyticModels

    function directional_check(sm, obj; seed = 1)
        prob = Problem(sm, obj, SchurLayout(sm); evaluation = FBZEvaluation())
        Random.seed!(seed)
        x = initial_variables(prob) .+ 0.3 .* randn(n_real_variables(prob))
        d = randn(length(x)); d ./= norm(d)
        G = similar(x)
        objective_and_gradient!(G, prob, x)
        an = dot(G, d)
        f(y) = objective_and_gradient!(nothing, prob, y)
        ε = 1.0e-4
        fd = (f(x .+ ε .* d) - f(x .- ε .* d)) / (2ε)
        return abs(fd - an) / max(abs(fd), abs(an))
    end
    # the two evaluations agree on value and Schur-coordinate gradient at a
    # generic covariant gauge: the IBZ-factorized seeds are symmetrized over
    # Hermiticity pairs before the bra-only assembly
    function evaluations_agree(sm, obj; seed = 2)
        probs = [Problem(sm, obj, SchurLayout(sm); evaluation) for evaluation in (FBZEvaluation(), IBZEvaluation())]
        Random.seed!(seed)
        x = initial_variables(probs[1]) .+ 0.3 .* randn(n_real_variables(probs[1]))
        G = [similar(x) for _ in probs]
        Q = [objective_and_gradient!(G[i], probs[i], x) for i in eachindex(probs)]
        return abs(Q[1] - Q[2]) / abs(Q[1]), norm(G[1] - G[2]) / norm(G[1])
    end
    sm = SymmetricModel(QiHughesZhang(), 4)
    @test Wannier.default_evaluation(sm, Quartic(), SchurLayout(sm)) == IBZEvaluation()
    for obj in (Quartic(), Quartic(; centering = :raw))
        @test directional_check(sm, obj) < 1.0e-6
        @test all(evaluations_agree(sm, obj) .< 1.0e-10)
    end
    # the full O_h × Θ group exercises proper, improper and antiunitary stars
    sm_oh = SymmetricModel(QiHughesZhang(; mass = -4.0), 4; group = Symbol("Pm-3m"))
    @test directional_check(sm_oh, Quartic()) < 1.0e-6
    @test all(evaluations_agree(sm_oh, Quartic()) .< 1.0e-10)
    # evaluate on the IBZ gauge agrees with the full-mesh value
    U_ibz = Wannier._initial_U_ibz(sm)
    Q = evaluate(sm, Quartic(), U_ibz)
    Qf = quartic_energy(Wannier.Model(sm), reconstruct_gauges(U_ibz, sm.constraint))
    @test Q.Q4 ≈ Qf.Q4
    @test Q.ρ ≈ Qf.ρ
    @test Q.r ≈ Qf.r

    function minimized(mass, N)
        sm = SymmetricModel(QiHughesZhang(; mass), N)
        result = solve(Problem(sm, Quartic()), OptimLBFGS(; max_iter = 500, g_tol = 1.0e-7))
        @test result.converged
        return (; Q4 = result.objective_value, Ω = spread(sm, result.solution).Ω)
    end
    topo4, topo8 = minimized(-2.0, 4), minimized(-2.0, 8)
    triv4, triv8 = minimized(-4.0, 4), minimized(-4.0, 8)
    # strong Z₂ phase: Q4 grows about linearly with N (reference 0.530, 1.302
    # for N = 4, 8, then 2.198 and 3.111 for 12 and 16) while the spread
    # stays bounded (0.458, 0.507)
    @test 2.0 < topo8.Q4 / topo4.Q4 < 3.0
    @test topo8.Q4 > 1.0
    @test topo8.Ω < 0.6
    # trivial phase: Q4 converges to about 0.01
    @test triv8.Q4 < 0.02
    @test triv8.Q4 - triv4.Q4 < 0.01
end

# Real .isym data: the two evaluations agree to the symmetry noise of the
# little-group representations, as the spread does.
@testitem "quartic energy on Si2_hse" setup = [Si2HSE] begin
    using LinearAlgebra, Random, WannierIO
    using Wannier.Datasets
    (; kneighbors, centers, sc) = Si2HSE
    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    win = read_win(dataset"Si2_hse/Si2.win")
    Ef = Wannier.reconstruct_eigenvalues(Ei, sc)
    frozen = first(Wannier.disentanglement_states(Ef; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    model = Wannier.Model(
        Crystal(win["unit_cell_cart"], win["atoms_frac"]), kneighbors,
        Wannier.reconstruct_overlaps(mmn_i.M, sc),
        Wannier.reconstruct_gauges(Wannier.project_covariant(Ai, sc), sc), Ef, frozen,
    )
    sm = SymmetricModel(model, sc)
    probs = [Problem(sm, Quartic(), SchurLayout(sm); evaluation) for evaluation in (FBZEvaluation(), IBZEvaluation())]
    Random.seed!(3)
    x = initial_variables(probs[1]) .+ 0.1 .* randn(n_real_variables(probs[1]))
    G = [similar(x) for _ in probs]
    Q = [objective_and_gradient!(G[i], probs[i], x) for i in eachindex(probs)]
    @test isapprox(Q[1], Q[2]; rtol = 1.0e-5)
    @test norm(G[1] - G[2]) < 1.0e-4 * norm(G[1])
    # and a few factorized iterations lower the energy
    result = solve(probs[2], OptimLBFGS(; max_iter = 5))
    @test result.objective_value < quartic_energy(sm).Q4
end
