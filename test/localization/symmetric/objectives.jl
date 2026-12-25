@testitem "localize on SymmetricModel" setup = [Si2HSE] begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    (; nnkp, kneighbors, centers) = Si2HSE
    isym, sc = Si2HSE.isym, Si2HSE.sc

    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    Mf = Wannier.reconstruct_overlaps(mmn_i.M, sc)
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    win = read_win(dataset"Si2_hse/Si2.win")
    Ef = Wannier.reconstruct_eigenvalues(Ei, sc)
    frozen = first(Wannier.disentanglement_states(Ef; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    model = Wannier.Model(
        Crystal(win["unit_cell_cart"], win["atoms_frac"]),
        kneighbors, Mf, Wannier.reconstruct_gauges(Wannier.project_covariant(Ai, sc), sc), Ef, frozen,
    )

    sm = SymmetricModel(model, sc)
    @test Wannier.n_bands(sm) == Wannier.n_bands(model)
    @test Wannier.n_wannier(sm) == Wannier.n_wannier(model)
    @test Wannier.n_kpoints(sm) == Wannier.n_kpoints(sc)
    @test Wannier.kpoints(sm) == kneighbors.kpoints[sc.kpoint_stars.ibz2fbz]
    @test Wannier.kgrid(sm) == Wannier.kgrid(model)
    @test Wannier.bvectors(sm) ≈ Wannier.bvectors(model)
    @test Wannier.bvectors(sm; fractional = true) ≈ Wannier.bvectors(model; fractional = true)
    @test !applicable(Wannier.kpb_k, sm)
    @test default_layout(sm, MarzariVanderbilt()) isa SchurLayout
    @test fieldcount(SymmetricXYLayout) == 0
    @test_throws ArgumentError SymmetricXYLayout(:fullmesh)
    @test default_evaluation(sm, MarzariVanderbilt(), SymmetricXYLayout()) ==
        IBZEvaluation()
    @test Problem(sm, MarzariVanderbilt()).evaluation == IBZEvaluation()

    # framework path (Problem + solve under the hood), a few LBFGS iterations,
    # through the covariance projector
    niter = 5
    U_ibz = localize(sm, MarzariVanderbilt(), SymmetricXYLayout(); max_iter = niter, show_every = 0)
    # the optimized gauge is covariant to the data floor
    @test Wannier.covariance_residual(U_ibz, sc) < 1.0e-3
    U_fbz = Wannier.reconstruct_gauges(U_ibz, sc)

    # hard-coded 5-iteration regression anchor
    # (SymmetricXYLayout + IBZEvaluation)
    Ω = Wannier.spread(model.kneighbors, model.overlaps, U_fbz).Ω
    @test isapprox(Ω, 22.630502219000753; atol = 1.0e-7)

    # residuals of the optimized pair and of an ordinary (non-covariant) gauge
    @test Wannier.reconstruction_residual(U_fbz, U_ibz, sc) < 1.0e-10
    @test Wannier.reconstruction_residual(U_fbz, U_ibz, sm) < 1.0e-10
    res = Wannier.symmetry_residual(U_fbz, sc)
    @test res.covariance < 1.0e-3 && res.reconstruction < 1.0e-3
    @test Wannier.symmetry_residual(U_fbz, sm) == res
    @test Wannier.covariance_residual(U_ibz, sm) == Wannier.covariance_residual(U_ibz, sc)
    U_plain = Wannier.localize(model; max_iter = 5, show_every = 0)
    res_plain = Wannier.symmetry_residual(U_plain, sc)
    @test res_plain.reconstruction > 1.0e-2
    @test res_plain.reconstruction >= res_plain.covariance
    @test_throws DimensionMismatch Wannier.symmetry_residual(U_ibz, sc)
    @test_throws DimensionMismatch Wannier.reconstruction_residual(U_ibz, U_fbz, sc)
    report = Wannier.wannier_feasibility(sm)
    @test Wannier.isfeasible(report)
    @test report.kpoints_ibz == Wannier.kpoints(model)[sc.kpoint_stars.ibz2fbz]

    # frozen states survive in the SAWF subspace, through the gauge and through
    # the interpolation models built from it
    @test Wannier.frozen_eigenvalue_residual(model, U_fbz) < 1.0e-8
    tb_raw = TightBindingModel(model, U_fbz; Rspace_scheme = WignerSeitz())
    @test Wannier.frozen_eigenvalue_residual(model, tb_raw) < 1.0e-8
    tb_closed = TightBindingModel(sm, U_ibz; Rspace_scheme = WignerSeitz(), atol = 1.0e-3)
    @test Wannier.frozen_eigenvalue_residual(model, tb_closed) < 1.0e-2
    @test_throws DimensionMismatch Wannier.frozen_eigenvalue_residual(model, U_ibz)
    # a random gauge does not keep the frozen states
    @test Wannier.frozen_eigenvalue_residual(
        model, Wannier.lowdin_orthonormalize(randn(ComplexF64, size(U_fbz)))
    ) > 1.0e-2
    # mesh eigenvalue comparison, invariant to kpoint ordering
    @test Wannier.eigenvalue_mismatch(model, model) == 0
    nk = n_kpoints(model)
    shuffled = Wannier.Model(
        model.crystal,
        Wannier.KpointNeighbors(
            reciprocal_lattice(model), reverse(Wannier.kpoints(model)),
            (nk + 1) .- model.kneighbors.kpb_k[:, end:-1:1], model.kneighbors.kpb_G[:, end:-1:1],
        ),
        model.overlaps[:, :, :, end:-1:1], model.gauges[:, :, end:-1:1],
        model.eigenvalues[:, end:-1:1] .+ 0.25, model.frozen_states[:, end:-1:1],
    )
    @test Wannier.eigenvalue_mismatch(model, shuffled) ≈ 0.25
    # real variable counts of the two layouts
    schur = SchurLayout(sm)
    @test Wannier.n_real_variables(sm, schur) == length(Wannier.initial_variables(sm, schur))
    xy = Wannier.SymmetricXYLayout()
    # one X-Y block per IBZ kpoint, as on the full mesh (SI Eq. eq:XYcount)
    nw = Wannier.n_wannier(sm)
    nf_ibz = count.(eachcol(sm.frozen_states))
    ni_ibz = count.(eachcol(sm.included_states))
    @test length(unique(nf_ibz)) > 1
    @test Wannier.n_real_variables(sm, xy) ==
        sum(2 * (nw^2 + (ni - nf) * (nw - nf)) for (nf, ni) in zip(nf_ibz, ni_ibz))
    @test Wannier.n_real_variables(sm, schur) < Wannier.n_real_variables(sm, xy)
    @test Wannier.n_real_variables(Problem(sm, MarzariVanderbilt())) == Wannier.n_real_variables(sm, schur)

    # SAWF improves on covariance-projected input and stays a semi-unitary gauge
    @test Ω < Wannier.spread(model.kneighbors, model.overlaps, model.gauges).Ω
    @test maximum(
        opnorm(U_ibz[:, :, k]' * U_ibz[:, :, k] - I) for k in 1:Wannier.n_kpoints(sc)
    ) < 1.0e-4

    # Schur layout (the default) through the explicit Problem + solve route
    prob = Problem(sm, MarzariVanderbilt())
    @test prob.layout isa SchurLayout
    schur_result = solve(prob, OptimLBFGS(; max_iter = niter, store_trace = true))
    Us_ibz = schur_result.solution
    Us_fbz = Wannier.reconstruct_gauges(Us_ibz, sc)
    @test schur_result.iterations == niter
    @test !isempty(schur_result.trace)
    @test Wannier.covariance_residual(Us_ibz, sc) < 1.0e-3
    # hard-coded 5-iteration regression anchor (SchurLayout)
    Ωs = Wannier.spread(model.kneighbors, model.overlaps, Us_fbz).Ω
    @test isapprox(Ωs, 22.165266966719408; atol = 1.0e-7)
    # and the same through the no-layout `localize`
    Ud_fbz = Wannier.reconstruct_gauges(localize(sm; max_iter = niter, show_every = 0), sc)
    @test isapprox(Wannier.spread(model.kneighbors, model.overlaps, Ud_fbz).Ω, Ωs; atol = 1.0e-7)

    # Full-mesh evaluation with the same layout: same variables and optimum as
    # the default IBZ-factorized evaluation.
    U1_ibz = localize(
        sm, MarzariVanderbilt(), SymmetricXYLayout();
        evaluation = FBZEvaluation(), max_iter = niter, show_every = 0,
    )
    U1_fbz = Wannier.reconstruct_gauges(U1_ibz, sc)
    Ω1 = Wannier.spread(model.kneighbors, model.overlaps, U1_fbz).Ω
    @test isapprox(Ω1, 22.630502219526875; atol = 1.0e-7)
    @test isapprox(Ω1, Ω; atol = 1.0e-5)
end

@testitem "ConstrainedCenters on SymmetricModel" setup = [Si2HSE] begin
    using WannierIO, LinearAlgebra, Random
    using Wannier.Datasets

    (; nnkp, kneighbors, centers) = Si2HSE
    isym, sc = Si2HSE.isym, Si2HSE.sc

    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    Mf = Wannier.reconstruct_overlaps(mmn_i.M, sc)
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    win = read_win(dataset"Si2_hse/Si2.win")
    Ef = Wannier.reconstruct_eigenvalues(Ei, sc)
    frozen = first(Wannier.disentanglement_states(Ef; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    model = Wannier.Model(
        Crystal(win["unit_cell_cart"], win["atoms_frac"]),
        kneighbors, Mf, Wannier.reconstruct_gauges(Wannier.project_covariant(Ai, sc), sc), Ef, frozen,
    )
    sm = SymmetricModel(model, sc)

    # target centers: those of the starting covariant gauge, shifted so the
    # penalty gradient is nonzero
    r0 = Wannier.spread(model.kneighbors, model.overlaps, model.gauges).r
    r0 = [r + Wannier.Vec3(0.05, -0.03, 0.02) for r in r0]
    λ = 1.0
    obj = ConstrainedCenters(MarzariVanderbilt(), r0, λ)

    # same (complex XY) parameterization, the two evaluation strategies
    prob2 = Problem(sm, obj, SymmetricXYLayout()) # default evaluation: IBZ-factorized
    prob1 = Problem(
        sm, obj, SymmetricXYLayout(); evaluation = FBZEvaluation()
    )
    x = Wannier.initial_variables(sm, prob2.layout)
    g1, g2 = zero(x), zero(x)
    Ω1 = objective_and_gradient!(g1, prob1, x)
    Ω2 = objective_and_gradient!(g2, prob2, x)

    # the full-mesh path equals the full-mesh penalized spread of the expanded covariant
    # gauge exactly; IBZ-factorized evaluation agrees to the `.isym` data noise
    # (as for MarzariVanderbilt)
    Uf = Wannier.reconstruct_gauges(Wannier.finalize_result(sm, prob2.layout, x), sc)
    Ωt_ref = evaluate(model, ConstrainedCenters(MarzariVanderbilt(), r0, λ), Uf).Ωtotal
    @test isapprox(Ω1, Ωt_ref; atol = 1.0e-10)
    @test isapprox(Ω2, Ω1; atol = 1.0e-6)
    @test norm(g1 - g2) / norm(g1) < 1.0e-4

    # directional FD of the penalized IBZ-factorized objective (rtol limited by
    # this dataset's overlap inconsistency from loosely converged empty bands,
    # see the "fullmesh symmetric fg" item, which the center penalty
    # amplifies; cf. the 1e-3 of the Schur FD test)
    rng = MersenneTwister(1234)
    for _ in 1:2
        dx = randn(rng, ComplexF64, size(x))
        dx ./= norm(dx)
        ε = 1.0e-4
        fd = (objective_and_gradient!(nothing, prob2, x .+ ε .* dx) - objective_and_gradient!(nothing, prob2, x .- ε .* dx)) / (2ε)
        an = real(sum(conj.(g2) .* dx))
        @test isapprox(fd, an; rtol = 1.0e-3)
    end

    # a few localize iterations stay covariant and beat the starting value
    Uc_ibz = localize(sm, obj; max_iter = 3, show_every = 0)
    Uc_fbz = Wannier.reconstruct_gauges(Uc_ibz, sc)
    @test Wannier.covariance_residual(Uc_ibz, sc) < 1.0e-3
    Ωc = evaluate(model, ConstrainedCenters(MarzariVanderbilt(), r0, λ), Uc_fbz).Ωtotal
    @test Ωc < Ωt_ref
end

# Exact data: the two evaluations agree to roundoff and the gradients match
# finite differences, through proper, improper and antiunitary stars.
@testitem "Stengel–Spaldin and Fréchet spreads on a SymmetricModel" begin
    using LinearAlgebra, Random
    using Wannier.AnalyticModels

    function probes(sm, obj; seed = 2)
        probs = [Problem(sm, obj, SchurLayout(sm); evaluation) for evaluation in (FBZEvaluation(), IBZEvaluation())]
        Random.seed!(seed)
        x = initial_variables(probs[1]) .+ 0.3 .* randn(n_real_variables(probs[1]))
        d = normalize(randn(length(x)))
        G = [similar(x) for _ in probs]
        Ω = [objective_and_gradient!(G[i], probs[i], x) for i in eachindex(probs)]
        fd = map(probs) do prob
            f(y) = objective_and_gradient!(nothing, prob, y)
            ε = 1.0e-5
            (f(x .+ ε .* d) - f(x .- ε .* d)) / (2ε)
        end
        directional = maximum(abs(fd[i] - dot(G[i], d)) / abs(fd[i]) for i in eachindex(probs))
        return (; value = abs(Ω[1] - Ω[2]) / abs(Ω[1]), gradient = norm(G[1] - G[2]) / norm(G[1]), directional)
    end
    for sm in (
            SymmetricModel(QiHughesZhang(), 4),
            SymmetricModel(QiHughesZhang(; mass = -4.0), 4; group = Symbol("Pm-3m")),
        )
        U_ibz = Wannier._initial_U_ibz(sm)
        Uf = reconstruct_gauges(U_ibz, sm.constraint)
        for obj in (StengelSpaldin(), Frechet())
            @test default_layout(sm, obj) isa SchurLayout
            @test Wannier.default_evaluation(sm, obj, SchurLayout(sm)) == IBZEvaluation()
            p = probes(sm, obj)
            @test p.value < 1.0e-12
            @test p.gradient < 1.0e-12
            @test p.directional < 1.0e-6
            # evaluated on the IBZ as on the full mesh
            Ω, Ωf = evaluate(sm, obj, U_ibz), evaluate(Wannier.Model(sm), obj, Uf)
            @test Ω.Ω ≈ Ωf.Ω
            @test Ω.z ≈ Ωf.z
            @test Ω.r ≈ Ωf.r atol = 1.0e-12
            @test evaluate(sm, obj).Ω == Ω.Ω
        end
        result = solve(Problem(sm, Frechet()), OptimLBFGS(; max_iter = 200, g_tol = 1.0e-8))
        @test result.converged
        # not above the start, which can already be the minimum to round-off
        @test result.objective_value <= evaluate(sm, Frechet()).Ω * (1 + 1.0e-10)
    end
end

# Si2_hse with the little-group matrices cleaned: the full-mesh overlaps
# reconstructed from the `.immn` data are covariant only to about 1e-6
# (loosely converged empty bands), which bounds the agreement of the two
# evaluations, of the spreads on an orbit and of the centers. The 8 s and p
# functions on the two Si sites form two orbits, so the Fréchet centers are
# solved twice and mapped six times.
@testitem "Fréchet centers on a SymmetricModel are equivariant" setup = [Si2HSE] begin
    using LinearAlgebra, Random, WannierIO
    using Wannier.Datasets
    kneighbors, sc = Si2HSE.kneighbors, Si2HSE.sc_cleaned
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
    symmetry = sc.wannier_symmetry

    images = Wannier._center_images(symmetry, Wannier._center_groups(Frechet(), symmetry))
    @test count(i -> last(i) == 0, images) == 2
    for (n, (m, ig)) in enumerate(images)
        ig == 0 && continue
        D = symmetry.orbital_reps[ig].D
        @test abs(D[n, m]) ≈ 1 && count(x -> abs(x) > 1.0e-6, D[:, m]) == 1
    end

    # mapped centers: equivariant, and those the solver finds for every WF
    U_ibz = Wannier._initial_U_ibz(sm)
    Ω = evaluate(sm, Frechet(), U_ibz)
    Ωf = evaluate(model, Frechet(), reconstruct_gauges(U_ibz, sc))
    @test Ω.Ω ≈ Ωf.Ω rtol = 1.0e-12
    @test maximum(norm, Ω.r .- Ωf.r) < 1.0e-6
    @test maximum(Wannier.center_covariance_residual(Ω.r, symmetry, real_lattice(model))) < 1.0e-6
    @test all(>(0), Ω.center_margin)
    # equal spreads on each orbit
    @test all(n -> isapprox(Ω.ω[n], Ω.ω[first(images[n])]; rtol = 1.0e-5), eachindex(images))

    for obj in (StengelSpaldin(), Frechet())
        probs = [Problem(sm, obj, SchurLayout(sm); evaluation) for evaluation in (FBZEvaluation(), IBZEvaluation())]
        Random.seed!(3)
        x = initial_variables(probs[1]) .+ 0.1 .* randn(n_real_variables(probs[1]))
        G = [similar(x) for _ in probs]
        values = [objective_and_gradient!(G[i], probs[i], x) for i in eachindex(probs)]
        @test isapprox(values[1], values[2]; rtol = 1.0e-8)
        @test norm(G[1] - G[2]) < 2.0e-5 * norm(G[1])
        # a few factorized iterations lower the spread and keep the gauge covariant
        result = solve(probs[2], OptimLBFGS(; max_iter = 5))
        @test result.objective_value < evaluate(sm, obj).Ω
    end
end

# Ge4Ru4 (P2₁3): the Ru e_g pairs on the threefold sites are mixed by the
# site symmetry, so their individual centers are not symmetry objects; with
# `multiplets = :common` each pair shares the center of its summed spread,
# mapped between the four sites like any other center.
@testitem "Fréchet spread with common multiplet centers" begin
    using LinearAlgebra, Random, WannierIO
    using Wannier.Datasets
    sm = read_w90_ibz(dataset"Ge4Ru4/Ge4Ru4")
    sc = sm.constraint
    symmetry = sc.wannier_symmetry
    ks = sc.neighbor_stars.kstencil
    U_ibz = WannierIO.read_u_mat(joinpath(dataset"Ge4Ru4/gauges", "sawf_schur_converged_u_ibz.mat")).U

    groups = Wannier._multiplets(symmetry)
    multiplets = filter(g -> length(g) > 1, groups)
    @test multiplets == [[18, 21], [24, 27], [30, 33], [36, 39]]
    @test length(groups) == 36
    @test Wannier._center_groups(Frechet(; multiplets = :separate), symmetry) == [[n] for n in 1:40]
    # five orbits: Ge s, Ge p, Ru s, Ru t2g, Ru e_g
    @test count(i -> last(i) == 0, Wannier._center_images(symmetry, groups)) == 5
    @test_throws ArgumentError Frechet(; multiplets = :shared)

    common = evaluate(sm, Frechet(), U_ibz)
    separate = evaluate(sm, Frechet(; multiplets = :separate), U_ibz)
    # the members share the minimizer of their summed spread, which costs the
    # spread of their own centers about it
    for g in multiplets
        @test common.r[g[1]] == common.r[g[2]]
        c = Wannier._frechet_centers(ks, sum(common.z[g, :]; dims = 1), [common.r[g[1]]])[1]
        @test norm(common.r[g[1]] - c) < 1.0e-8
        @test norm(separate.r[g[1]] - separate.r[g[2]]) > 1.0e-2
    end
    @test common.Ω > separate.Ω
    @test common.Ω - separate.Ω ≈ sum(sum(n -> norm(separate.r[n] - common.r[n])^2, g) for g in multiplets) rtol = 0.1
    # equivariant under every operation, not only those that map the orbits
    lattice = real_lattice(sm)
    residual = maximum(Iterators.product(eachindex(groups), eachindex(symmetry.symops))) do (a, ig)
        op, D = symmetry.symops[ig], symmetry.orbital_reps[ig].D
        rows = sort(unique(reduce(vcat, (findall(x -> abs(x) > 1.0e-6, D[:, m]) for m in groups[a]))))
        image = lattice * (op.W * (lattice \ common.r[groups[a][1]]) + op.v - symmetry.translations[ig][groups[a][1]])
        norm(image - common.r[first(rows)])
    end
    @test residual < 1.0e-8

    # both evaluations, against each other and finite differences
    probs = [Problem(sm, Frechet(), SchurLayout(sm); evaluation) for evaluation in (FBZEvaluation(), IBZEvaluation())]
    Random.seed!(3)
    x = initial_variables(probs[1]) .+ 0.05 .* randn(n_real_variables(probs[1]))
    d = normalize(randn(length(x)))
    G = [similar(x) for _ in probs]
    Ω = [objective_and_gradient!(G[i], probs[i], x) for i in eachindex(probs)]
    @test Ω[1] ≈ Ω[2] rtol = 1.0e-12
    @test norm(G[1] - G[2]) < 1.0e-7 * norm(G[1])
    f(y) = objective_and_gradient!(nothing, probs[2], y)
    fd = (f(x .+ 1.0e-5 .* d) - f(x .- 1.0e-5 .* d)) / 2.0e-5
    @test abs(fd - dot(G[2], d)) < 1.0e-6 * abs(fd)
end

# ConstrainedCenters on the chord functionals: for the Fréchet spread the
# derivative of the centers is implicit (F = 0), on single Wannier functions
# and on common multiplet centers; the Stengel–Spaldin centers are explicit
@testitem "ConstrainedCenters of the chord functionals" begin
    using LinearAlgebra, Random, WannierIO
    using Wannier.Datasets, Wannier.AnalyticModels
    function directional(prob; amp = 0.2)
        Random.seed!(2)
        x0 = initial_variables(prob)
        x = x0 .+ amp .* randn(eltype(x0), size(x0))
        d = randn(eltype(x0), size(x0))
        d ./= norm(d)
        G = similar(x)
        objective_and_gradient!(G, prob, x)
        f(y) = objective_and_gradient!(nothing, prob, y)
        fd = (f(x .+ 1.0e-5 .* d) - f(x .- 1.0e-5 .* d)) / 2.0e-5
        return abs(fd - real(sum(conj.(G) .* d))) / abs(fd)
    end
    sm = SymmetricModel(QiHughesZhang(), 4)
    targets = [Wannier.Vec3(0.3, -0.2, 0.1) for _ in 1:Wannier.n_wannier(sm)]
    obj = ConstrainedCenters(Frechet(), targets, 2.0)
    for evaluation in (FBZEvaluation(), IBZEvaluation())
        @test directional(Problem(sm, obj, SchurLayout(sm); evaluation)) < 1.0e-7
    end
    model = Wannier.Model(sm)
    @test directional(Problem(model, obj)) < 1.0e-7
    Ω = evaluate(sm, obj)
    @test Ω.Ωtotal ≈ evaluate(model, obj).Ωtotal
    @test Ω.Ωtotal ≈ Ω.spread.Ω + Ω.Ωc
    @test Ω.Ωc ≈ 2.0 * sum(n -> norm(Ω.spread.r[n] - targets[n])^2, eachindex(targets))
    # the Stengel–Spaldin centers: explicit in the phases of z
    ss = ConstrainedCenters(StengelSpaldin(), targets, 2.0)
    for evaluation in (FBZEvaluation(), IBZEvaluation())
        @test directional(Problem(sm, ss, SchurLayout(sm); evaluation)) < 1.0e-7
    end
    @test directional(Problem(model, ss)) < 1.0e-7
    Ωss = evaluate(sm, ss)
    @test Ωss.Ωtotal ≈ evaluate(model, ss).Ωtotal
    @test Ωss.Ωc ≈ 2.0 * sum(n -> norm(Ωss.spread.r[n] - targets[n])^2, eachindex(targets))
    @test_throws ArgumentError Problem(sm, ConstrainedCenters(Quartic(), targets, 1.0))

    ge = read_w90_ibz(dataset"Ge4Ru4/Ge4Ru4")
    zero_targets = [Wannier.Vec3(0.0, 0.0, 0.0) for _ in 1:40]
    for evaluation in (FBZEvaluation(), IBZEvaluation())
        prob = Problem(ge, ConstrainedCenters(Frechet(), zero_targets, 0.5), SchurLayout(ge); evaluation)
        @test directional(prob; amp = 0.02) < 1.0e-6
    end
end
