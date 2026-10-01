@testitem "fullmesh symmetric fg" begin
    using WannierIO, LinearAlgebra, Random
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, isym, centers)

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

    sm = Wannier.SymmetricModel(model, sc)
    # the IBZ overlaps are the full-mesh slice at the star representatives
    @test sm.overlaps ≈ mmn_i.M
    prob = Wannier.Problem(
        sm, Wannier.Variance(), Wannier.SymmetricXYLayout();
        evaluation = Wannier.FullMeshEvaluation(),
    )
    fg! = Wannier._optimizer_callback(prob)
    x = Wannier.initial_parameters(sm, prob.layout)
    G = zero(x)
    Ω = fg!(1.0, G, x)

    # value consistency with the plain full-mesh spread of the reconstructed gauge
    Ufull = Wannier.reconstruct_gauges(Wannier.finalize_result(sm, prob.layout, x), sc)
    @test Ω ≈ Wannier.spread(model.kneighbors, model.overlaps, Ufull).Ω

    # Directional finite-difference gradient check. The compact XY layout does
    # not store the entries fixed by the frozen subspace. The rtol is limited
    # by the data, not by FD truncation (the error does not shrink with ε):
    # the empty bands 15-16 of the Si2_hse scf are loosely converged, so its
    # reconstructed overlaps violate M(k+b, -b) = M(k, b)', which the gradient
    # assumes, by up to 4e-3. With diago_full_acc = .true. the same check
    # passes at ~1e-8; on Ge4Ru4 at 1e-9.
    f = x -> fg!(1.0, nothing, x)
    rng = MersenneTwister(1234)
    for _ in 1:2
        dx = randn(rng, ComplexF64, size(x))
        dx ./= norm(dx)
        ε = 1.0e-4
        fd = (f(x .+ ε .* dx) - f(x .- ε .* dx)) / (2ε)
        an = real(sum(conj.(G) .* dx))
        @test isapprox(fd, an; rtol = 1.0e-4)
    end
end

@testitem "factorized equals fullmesh" begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    clean_littlegroup_reps!(isym.littlegroup_reps, Ei)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, isym, centers)

    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    Mf = Wannier.reconstruct_overlaps(mmn_i.M, sc)
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    win = read_win(dataset"Si2_hse/Si2.win")
    Ef = Wannier.reconstruct_eigenvalues(Ei, sc)
    frozen = first(Wannier.disentanglement_states(Ef; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    model = Wannier.Model(
        Crystal(win["unit_cell_cart"], win["atoms_frac"]),
        kneighbors, Mf, Wannier.reconstruct_gauges(Wannier.project_covariant(Ai, sc), sc), Ef, frozen,
    )

    sm = Wannier.SymmetricModel(model, sc)
    # the IBZ overlaps are the full-mesh slice at the star representatives
    @test sm.overlaps ≈ mmn_i.M
    prob1 = Wannier.Problem(
        sm, Wannier.Variance(), Wannier.SymmetricXYLayout();
        evaluation = Wannier.FullMeshEvaluation(),
    )
    prob2 = Wannier.Problem(
        sm, Wannier.Variance(), Wannier.SymmetricXYLayout();
        evaluation = Wannier.IBZFactorizedEvaluation(),
    )
    fg1! = Wannier._optimizer_callback(prob1)
    fg2! = Wannier._optimizer_callback(prob2)
    x = Wannier.initial_parameters(sm, prob2.layout)
    G1, G2 = zero(x), zero(x)
    Ω1 = fg1!(1.0, G1, x)
    Ω2 = fg2!(1.0, G2, x)

    # The factorization identity is exact for a covariant gauge; the agreement is
    # limited only by the projector's data-precision fixed point. With
    # `clean_littlegroup_reps!` the d matrices are exact (raw Si2_hse noise
    # ~1e-5 would floor the agreement at ~1e-7 / ~1e-8).
    @test isapprox(Ω1, Ω2; atol = 1.0e-10)
    @test norm(G1 - G2) / norm(G1) < 1.0e-11

    # Evaluation and parameterization are independent: the same comparison
    # also works with the exact Schur parameterization.
    schur_layout = Wannier.SchurLayout(sm)
    schur1 = Wannier.Problem(
        sm, Wannier.Variance(), schur_layout;
        evaluation = Wannier.FullMeshEvaluation(),
    )
    schur2 = Wannier.Problem(
        sm, Wannier.Variance(), schur_layout;
        evaluation = Wannier.IBZFactorizedEvaluation(),
    )
    xs = Wannier.initial_parameters(sm, schur2.layout)
    GS1, GS2 = zero(xs), zero(xs)
    ΩS1 = Wannier._optimizer_callback(schur1)(1.0, GS1, xs)
    ΩS2 = Wannier._optimizer_callback(schur2)(1.0, GS2, xs)
    # The comparison is limited by the numerical Schur-basis construction,
    # whose reconstructed gauge is covariant to about this data floor.
    @test isapprox(ΩS1, ΩS2; atol = 2.0e-7)
    @test norm(GS1 - GS2) / norm(GS1) < 3.0e-8

    # factorization identity for the Wannier-gauge overlaps themselves:
    # M̃(kf, bf) = phase · K_f[L† M̃_i R] versus the full-mesh product
    U_ibz = Wannier.finalize_result(sm, prob2.layout, x)
    U_fbz = Wannier.reconstruct_gauges(U_ibz, sc)
    ikf = sc.kpoint_stars.members[2][end]   # a star member away from its IBZ representative
    iki = sc.kpoint_stars.fbz2ibz[ikf][1]
    for ibf in 1:Wannier.n_bvectors(sc)
        ikpb = kneighbors.kpb_k[ibf, ikf]
        Mt_direct = U_fbz[:, :, ikf]' * Mf[:, :, ibf, ikf] * U_fbz[:, :, ikpb]
        ibi = sc.neighbor_stars.ibi_of[ibf, ikf]
        ikpb = sc.neighbor_stars.ikpb_fbz[ibi, iki]
        ikb = first(sc.kpoint_stars.fbz2ibz[ikpb])
        Ukb = Wannier._kconj(U_ibz[:, :, ikb] * sc.kpoint_star_reps.Lmat[ikpb], sc.kpoint_star_reps.trev[ikpb])
        Mt_i = U_ibz[:, :, iki]' * mmn_i.M[:, :, ibi, iki] * Ukb
        Mt_trans = sc.neighbor_star_reps.phase[ibf, ikf] .*
            Wannier._kconj(Matrix(sc.kpoint_star_reps.Lmat[ikf])' * Mt_i * Matrix(sc.neighbor_star_reps.Rmat[ibf, ikf]), sc.kpoint_star_reps.trev[ikf])
        @test norm(Mt_trans - Mt_direct) < 1.0e-5
    end
end

@testitem "energy masking and breaking force" begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    centers = [p.center for p in nnkp.projections]
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")

    sc0 = Wannier.SymmetryConstraint(kneighbors, isym, centers)
    sc = Wannier.SymmetryConstraint(kneighbors, isym, centers; eig_ibz = Ei)
    # energy-based masking can only extend the d-norm-based mask, and it
    # masks whole degenerate clusters
    for iki in 1:Wannier.n_kpoints(sc)
        @test all(sc.projector.covariant_bands[iki] .<= sc0.projector.covariant_bands[iki])
        E = Ei[:, iki]
        for n in 1:(Wannier.n_bands(sc) - 1)
            if E[n + 1] - E[n] <= 1.0e-4
                @test sc.projector.covariant_bands[iki][n] == sc.projector.covariant_bands[iki][n + 1]
            end
        end
    end

    # breaking force: finite, in (0, 1], and ~0 for the projected gradient
    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    win = read_win(dataset"Si2_hse/Si2.win")
    Ef = Wannier.reconstruct_eigenvalues(Ei, sc)
    frozen = first(Wannier.disentanglement_states(Ef; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    ws2 = Wannier.IBZFactorizedWorkspace(frozen[:, sc.kpoint_stars.ibz2fbz], sc)
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    U0 = Wannier.project_covariant(Wannier.lowdin_orthonormalize(Ai), sc)
    fb = Wannier.symmetry_breaking_force!(mmn_i.M, sc, U0, ws2)
    @test 0 <= fb <= 1
end
