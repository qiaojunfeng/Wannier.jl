@testitem "localize on SymmetricModel" begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, BlochSymmetry(isym), WannierSymmetry(isym, centers))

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
    @test default_layout(sm, Variance()) isa SchurLayout
    @test fieldcount(SymmetricXYLayout) == 0
    @test_throws ArgumentError SymmetricXYLayout(:fullmesh)
    @test default_evaluation(sm, Variance(), SymmetricXYLayout()) ==
        IBZFactorizedEvaluation()
    @test Problem(sm, Variance()).evaluation == IBZFactorizedEvaluation()

    # framework path (Problem + solve under the hood), a few LBFGS iterations,
    # through the covariance projector
    niter = 5
    U_ibz = localize(sm, Variance(), SymmetricXYLayout(); max_iter = niter, show_every = 0)
    # the optimized gauge is covariant to the data floor
    @test Wannier.covariance_residual(U_ibz, sc) < 1.0e-3
    U_fbz = Wannier.reconstruct_gauges(U_ibz, sc)

    # hard-coded 5-iteration regression anchor
    # (SymmetricXYLayout + IBZFactorizedEvaluation)
    Ω = Wannier.spread(model.kneighbors, model.overlaps, U_fbz).Ω
    @test isapprox(Ω, 22.43757274472156; atol = 1.0e-7)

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
    @test Wannier.n_real_variables(Problem(sm, Variance())) == Wannier.n_real_variables(sm, schur)

    # SAWF improves on covariance-projected input and stays a semi-unitary gauge
    @test Ω < Wannier.spread(model.kneighbors, model.overlaps, model.gauges).Ω
    @test maximum(
        opnorm(U_ibz[:, :, k]' * U_ibz[:, :, k] - I) for k in 1:Wannier.n_kpoints(sc)
    ) < 1.0e-4

    # Schur layout (the default) through the explicit Problem + solve route
    prob = Problem(sm, Variance())
    @test prob.layout isa SchurLayout
    schur_result = solve(prob, OptimLBFGS(; max_iter = niter, store_trace = true))
    Us_ibz = schur_result.solution
    Us_fbz = Wannier.reconstruct_gauges(Us_ibz, sc)
    @test schur_result.iterations == niter
    @test !isempty(schur_result.trace)
    @test Wannier.covariance_residual(Us_ibz, sc) < 1.0e-3
    # hard-coded 5-iteration regression anchor (SchurLayout)
    Ωs = Wannier.spread(model.kneighbors, model.overlaps, Us_fbz).Ω
    @test isapprox(Ωs, 22.07929818239718; atol = 1.0e-7)
    # and the same through the no-layout `localize`
    Ud_fbz = Wannier.reconstruct_gauges(localize(sm; max_iter = niter, show_every = 0), sc)
    @test isapprox(Wannier.spread(model.kneighbors, model.overlaps, Ud_fbz).Ω, Ωs; atol = 1.0e-7)

    # Full-mesh evaluation with the same layout: same variables and optimum as
    # the default IBZ-factorized evaluation.
    U1_ibz = localize(
        sm, Variance(), SymmetricXYLayout();
        evaluation = FullMeshEvaluation(), max_iter = niter, show_every = 0,
    )
    U1_fbz = Wannier.reconstruct_gauges(U1_ibz, sc)
    Ω1 = Wannier.spread(model.kneighbors, model.overlaps, U1_fbz).Ω
    @test isapprox(Ω1, 22.43757275126563; atol = 1.0e-7)
    @test isapprox(Ω1, Ω; atol = 1.0e-5)
end

@testitem "CenteredVariance on SymmetricModel" begin
    using WannierIO, LinearAlgebra, Random
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, BlochSymmetry(isym), WannierSymmetry(isym, centers))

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
    obj = CenteredVariance(r0, λ)

    # same (complex XY) parameterization, the two evaluation strategies
    prob2 = Problem(sm, obj, SymmetricXYLayout()) # default evaluation: IBZ-factorized
    prob1 = Problem(
        sm, obj, SymmetricXYLayout(); evaluation = FullMeshEvaluation()
    )
    x = Wannier.initial_variables(sm, prob2.layout)
    g1, g2 = zero(x), zero(x)
    Ω1 = objective_and_gradient!(g1, prob1, x)
    Ω2 = objective_and_gradient!(g2, prob2, x)

    # the full-mesh path equals the full-mesh penalized spread of the expanded covariant
    # gauge exactly; IBZ-factorized evaluation agrees to the `.isym` data noise
    # (as for Variance)
    Uf = Wannier.reconstruct_gauges(Wannier.finalize_result(sm, prob2.layout, x), sc)
    Ωt_ref = spread(model, CenteredVariance(r0, λ), Uf).Ωtotal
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
    Ωc = spread(model, CenteredVariance(r0, λ), Uc_fbz).Ωtotal
    @test Ωc < Ωt_ref
end
