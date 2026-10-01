# Shared setup for the SymmetryConstraint tests: Si2_hse has a 16-band window
# that cuts degenerate multiplets at several IBZ kpoints (nonsymmorphic group
# with time-reversal), which exercises the band-masking path of the projector.
@testitem "SymmetryConstraint tables" begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, isym, centers)

    @test sc.wannier_symmetry isa WannierSymmetry
    @test sc.wannier_symmetry.centers == centers
    @test sc.wannier_symmetry.symops == isym.symops
    @test sc.wannier_symmetry.spinors == isym.spinors == false

    # sizes are read off the tables
    @test Wannier.n_kpoints(sc) == length(isym.kpoints_ibz)
    @test Wannier.n_kpoints_fbz(sc) == length(kneighbors.kpoints)
    @test Wannier.n_bvectors(sc) == Wannier.n_bvectors(kneighbors)
    @test Wannier.n_bands(sc) == size(isym.littlegroup_reps[1].d, 1)
    @test Wannier.n_wannier(sc) == length(centers)
    @test Wannier.kpoints(sc) == sc.kpoint_stars.kpoints_fbz[sc.kpoint_stars.ibz2fbz]
    @test all(Wannier.isequivalent.(Wannier.kpoints(sc), isym.kpoints_ibz))

    # stars partition the FBZ mesh
    @test sort(vcat(sc.kpoint_stars.members...)) == 1:Wannier.n_kpoints_fbz(sc)
    @test all(iki -> sc.kpoint_stars.fbz2ibz[sc.kpoint_stars.ibz2fbz[iki]][1] == iki, 1:Wannier.n_kpoints(sc))

    # table-driven gauge reconstruction reproduces the symop-driven one
    Rs = Wannier.orbital_translations(isym.symops, isym.orbital_reps, centers)
    f2i = map_fbz_to_ibz(kneighbors.kpoints, isym.kpoints_ibz, isym.symops)
    Ai = read_amn(dataset"Si2_hse/outputs/test/symmetrized.iamn").A
    Af_ref = Wannier.reconstruct_gauges(
        Ai, isym.kpoints_ibz, f2i, isym.symops, isym.orbital_reps, Rs
    )
    @test Wannier.reconstruct_gauges(Ai, sc) ≈ Af_ref

    # cached overlap reconstruction reproduces reconstruct_overlaps
    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    bvecs = get_bvectors(kneighbors; fractional = true)
    Mf_ref = Wannier.reconstruct_overlaps(
        mmn_i.M, mmn_i.kpb_k, mmn_i.kpb_G, isym.kpoints_ibz, bvecs,
        kneighbors.kpoints, f2i, isym.spinors, isym.symops, isym.littlegroup_reps,
    )
    @test Wannier.reconstruct_overlaps(mmn_i.M, sc) ≈ Mf_ref

    # pullback is the adjoint of the expansion: Re⟨G, expand(U)⟩ = Re⟨pullback(G), U⟩
    U = randn(ComplexF64, Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints(sc))
    G = randn(ComplexF64, Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints_fbz(sc))
    Gi = similar(U)
    Wannier.pullback_gauges!(Gi, G, sc)
    ip(a, b) = real(sum(conj.(a) .* b))
    @test isapprox(ip(G, Wannier.reconstruct_gauges(U, sc)), ip(Gi, U); rtol = 1.0e-12)
end

@testitem "covariance projector" begin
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

    X = randn(ComplexF64, Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints(sc))
    PX = Wannier.project_covariant(X, sc)
    PPX = Wannier.project_covariant(PX, sc)
    # Idempotence and single-average fixedness are limited by the numerical
    # quality of the d matrices (raw Si2_hse carries ~1e-5 noise; cleaning
    # lowers the floor to ~1e-7, limited by the masked broken multiplets).
    @test norm(PPX - PX) < 1.0e-5
    @test norm(Wannier.group_average!(copy(PX), sc) - PX) < 1.0e-5

    # self-adjointness w.r.t. the real inner product (exact property)
    Y = randn(ComplexF64, size(X))
    PY = Wannier.project_covariant(Y, sc)
    ip(a, b) = real(sum(conj.(a) .* b))
    @test abs(ip(Y, PX) - ip(PY, X)) < 1.0e-10

    # covariant gauges carry no weight on symmetry-broken bands
    @test any(iki -> !all(sc.projector.covariant_bands[iki]), 1:Wannier.n_kpoints(sc))  # Si2_hse has some
    for iki in 1:Wannier.n_kpoints(sc)
        @test norm(PX[.!sc.projector.covariant_bands[iki], :, iki]) < 1.0e-8
    end
end

@testitem "KpointNeighbors of wannier90 tables" begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    # the global order is that of the first kpoint of the tables
    @test get_bvectors(kneighbors) ≈ get_bvectors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    bglob = get_bvectors(kneighbors; fractional = true)
    for ik in 1:length(kneighbors.kpoints), ib in 1:length(bglob)
        b = kneighbors.kpoints[kneighbors.kpb_k[ib, ik]] + kneighbors.kpb_G[ib, ik] - kneighbors.kpoints[ik]
        @test isapprox(b, bglob[ib]; atol = 1.0e-8)
    end
    order = Wannier.bvector_order(kneighbors, nnkp.kpb_k, nnkp.kpb_G)
    @test order[:, 1] == 1:length(bglob)
    @test Wannier.kpb_tables(kneighbors, order) == (nnkp.kpb_k, nnkp.kpb_G)
    # a neighbor outside the stencil is refused
    bad_k = copy(nnkp.kpb_k)
    bad_k[1, 2] = bad_k[1, 2] == 1 ? 2 : 1
    @test_throws ErrorException Wannier.bvector_order(kneighbors, bad_k, nnkp.kpb_G)
end

@testitem "opposite b vectors on a singleton mesh axis" begin
    # Along a singleton mesh axis, +G and -G are equivalent k-point shifts but
    # remain distinct displacement vectors in the finite-difference shell.
    bvecs = [
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
        [1 / 7, 0.0, 0.0],
        [-1 / 7, 0.0, 0.0],
    ]
    minus_b = Wannier._opposite_bvector_indices(bvecs)
    @test minus_b == [2, 1, 4, 3]
    @test minus_b[minus_b] == eachindex(bvecs)
end

@testitem "spinor sign of the factorized seed is carried once" begin
    d = ComplexF64[1 + 2im 3 + 4im; 5 + 6im 7 + 8im]
    factor = -1
    θ1, θ2 = 1 / 8, -1 / 4
    phase_ref = factor * exp(-im * 2π * (θ1 + θ2))

    phase, dmat = Wannier._overlap_factorized_seed(factor, θ1, θ2, d, false)
    @test phase ≈ phase_ref
    @test dmat == d
    @test phase .* dmat ≈ phase_ref .* d

    phase_trev, dmat_trev = Wannier._overlap_factorized_seed(factor, θ1, θ2, d, true)
    @test phase_trev ≈ phase_ref
    @test dmat_trev == conj.(d)
    @test phase_trev .* dmat_trev ≈ phase_ref .* conj.(d)
end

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
        ikb = sc.neighbor_stars.ikb[ibi, iki]
        Ukb = Wannier._kconj(U_ibz[:, :, ikb] * sc.neighbor_star_reps.Aib[ibi, iki], sc.neighbor_star_reps.trev_kb[ibi, iki])
        Mt_i = U_ibz[:, :, iki]' * mmn_i.M[:, :, ibi, iki] * Ukb
        Mt_trans = sc.neighbor_star_reps.phase[ibf, ikf] .*
            Wannier._kconj(Matrix(sc.kpoint_star_reps.Lmat[ikf])' * Mt_i * Matrix(sc.neighbor_star_reps.Rmat[ibf, ikf]), sc.kpoint_star_reps.trev[ikf])
        @test norm(Mt_trans - Mt_direct) < 1.0e-5
    end
end

@testitem "hermiticity-pair identity" begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, isym, centers)

    # table consistency: minus_b is the −b involution, ikpb_fbz points at ki+bi,
    # and the dagger member star-maps to the pass-0 IBZ point kb
    bvecs = get_bvectors(kneighbors; fractional = true)
    @test all(ib -> Wannier.isequivalent(bvecs[sc.neighbor_stars.minus_b[ib]], -bvecs[ib]), 1:Wannier.n_bvectors(sc))
    @test sc.neighbor_stars.minus_b[sc.neighbor_stars.minus_b] == 1:Wannier.n_bvectors(sc)
    for iki in 1:Wannier.n_kpoints(sc), ibi in 1:Wannier.n_bvectors(sc)
        @test Wannier.isequivalent(
            kneighbors.kpoints[sc.neighbor_stars.ikpb_fbz[ibi, iki]], isym.kpoints_ibz[iki] + bvecs[ibi]
        )
        @test sc.kpoint_stars.fbz2ibz[sc.neighbor_stars.ikpb_fbz[ibi, iki]][1] == sc.neighbor_stars.ikb[ibi, iki]
    end

    # Hermiticity-pair identity at a covariant gauge: with p = P(q) the
    # Hermiticity pair of q = (iki, ibi),
    #   M̃_q = conj(phase2) · 𝒦_2[ R2† · M̃_p† · L2 ]
    # (the relation `_fg_factorized_core!` uses in its loop C). For the 2-cycle pairs
    # of P — the only ones the halving derives — the stored overlaps are
    # Hermiticity-consistent and the identity is machine-exact even on this
    # noisy dataset (max ~5e-12; tested at 1e-4 for margin). Along P-chains
    # the two data entries are related only through a little-group rotation
    # and the residual is the data's symmetry noise (up to ~7e-4 here, ~4e-7
    # on clean Ge4Ru4 data); those pairs are computed directly.
    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    U_i = Wannier.project_covariant(Wannier.lowdin_orthonormalize(Ai), sc)
    nw, nbv, nki = Wannier.n_wannier(sc), Wannier.n_bvectors(sc), Wannier.n_kpoints(sc)
    Mt = zeros(ComplexF64, nw, nw, nbv, nki)
    for iki in 1:nki, ibi in 1:nbv
        kb = sc.neighbor_stars.ikb[ibi, iki]
        Ukb = Wannier._kconj(U_i[:, :, kb] * sc.neighbor_star_reps.Aib[ibi, iki], sc.neighbor_star_reps.trev_kb[ibi, iki])
        Mt[:, :, ibi, iki] = U_i[:, :, iki]' * mmn_i.M[:, :, ibi, iki] * Ukb
    end
    partner(iki, ibi) = (sc.neighbor_stars.ikb[ibi, iki], sc.neighbor_stars.ibi_of[sc.neighbor_stars.minus_b[ibi], sc.neighbor_stars.ikpb_fbz[ibi, iki]])
    n2cycle = 0
    for iki in 1:nki, ibi in 1:nbv
        kb, ibi2 = partner(iki, ibi)
        partner(kb, ibi2) == (iki, ibi) || continue  # 2-cycle pairs only
        global n2cycle += 1
        ikpb = sc.neighbor_stars.ikpb_fbz[ibi, iki]
        ib2 = sc.neighbor_stars.minus_b[ibi]
        pred = conj(sc.neighbor_star_reps.phase[ib2, ikpb]) .* Wannier._kconj(
            Matrix(sc.neighbor_star_reps.Rmat[ib2, ikpb])' * Mt[:, :, ibi2, kb]' * Matrix(sc.kpoint_star_reps.Lmat[ikpb]),
            sc.kpoint_star_reps.trev[ikpb],
        )
        @test norm(pred - Mt[:, :, ibi, iki]) < 1.0e-4
    end
    # the halving must actually kick in: Si2_hse has 144 2-cycle pairs of 232
    @test n2cycle > 0.5 * nbv * nki
end

@testitem "schur block parametrization" begin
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

    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    win = read_win(dataset"Si2_hse/Si2.win")
    Ef = Wannier.reconstruct_eigenvalues(Ei, sc)
    frozen = first(Wannier.disentanglement_states(Ef; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    frozen_ibz = frozen[:, sc.kpoint_stars.ibz2fbz]

    sb = Wannier.schur_basis(sc, frozen_ibz)
    # parameter reduction and feasibility (schur_basis errors when infeasible);
    # nx counts REAL parameters, the XY reference is complex
    @test 0 < sb.nx < 2 * (Wannier.n_wannier(sc)^2 + Wannier.n_bands(sc) * Wannier.n_wannier(sc)) * Wannier.n_kpoints(sc)

    # anti-unitary metadata: pairing partner links are symmetric, derived
    # blocks carry no parameters, block shapes match across a pair, and
    # quaternionic blocks have even multiplicities
    for (iki, blks) in enumerate(sb.blocks), (ic, b) in enumerate(blks)
        if b.akind == Wannier.ANTIUNITARY_PAIRING_SOURCE
            p = blks[b.partner]
            @test p.akind == Wannier.ANTIUNITARY_PAIRING_DERIVED && p.partner == ic
            @test (p.dim, p.mb, p.mo, p.mf) == (b.dim, b.mb, b.mo, b.mf)
        elseif b.akind != Wannier.ANTIUNITARY_PAIRING_DERIVED
            @test b.partner == 0
        end
        if b.akind == Wannier.ANTIUNITARY_WIGNER_QUATERNIONIC
            @test iseven(b.mf) && iseven(b.mo) && iseven(b.mb)
        end
    end
    @test sb.nx == sum(
        b.akind == Wannier.ANTIUNITARY_PAIRING_DERIVED ? 0 :
            (
                b.akind == Wannier.ANTIUNITARY_WIGNER_REAL ||
                b.akind == Wannier.ANTIUNITARY_WIGNER_QUATERNIONIC ? 1 : 2
            ) *
            (b.mo^2 + (b.mb - b.mf) * (b.mo - b.mf))
            for blks in sb.blocks for b in blks
    )

    # assembly of the initial parameters: covariant (to the isym data noise),
    # semi-unitary, and consistent with the IBZ-factorized value at the same gauge
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    U0 = Wannier.project_covariant(Ai, sc)
    x0 = Wannier.initial_parameters(U0, sb)
    @test eltype(x0) <: Real   # re/im pairs; real/quaternion components
    Ud = zeros(ComplexF64, Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints(sc))
    Wannier.assemble_gauge!(Ud, sb, x0)
    @test Wannier.covariance_residual(Ud, sc) < 1.0e-3
    # Representation noise limits covariance, but cannot authorize a linear
    # average that leaves the semiunitary/frozen manifold.
    @test maximum(opnorm(Ud[:, :, k]'Ud[:, :, k] - I) for k in 1:Wannier.n_kpoints(sc)) < 1.0e-9
    for k in 1:Wannier.n_kpoints(sc)
        Uf = Ud[frozen_ibz[:, k], :, k]
        @test norm(Uf * Uf' - I) < 1.0e-9
    end

    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    ws2 = Wannier.IBZFactorizedWorkspace(frozen[:, sc.kpoint_stars.ibz2fbz], sc)
    fg! = function (F, G, x)
        Wannier.assemble_gauge!(ws2.U_ibz, sb, x)
        Ω = Wannier._fg_factorized_core!(F, G === nothing ? nothing : ws2.G_ibz, mmn_i.M, sc, ws2)
        G === nothing || Wannier.pullback_gradient!(G, sb, x, ws2.G_ibz)
        return Ω
    end
    g = zero(x0)
    Ω = fg!(1.0, g, x0)
    @test isfinite(Ω)

    # directional FD of the Schur objective (exact chain; tolerance set by
    # FD truncation at this dataset's Im-log conditioning)
    rng = MersenneTwister(1234)
    for _ in 1:2
        dx = randn(rng, length(x0))
        dx ./= norm(dx)
        ε = 1.0e-4
        fd = (fg!(1.0, nothing, x0 .+ ε .* dx) - fg!(1.0, nothing, x0 .- ε .* dx)) / (2ε)
        an = real(sum(conj.(g) .* dx))
        @test isapprox(fd, an; rtol = 1.0e-3)
    end

    # A broken antiunitary action must fail at construction, not silently
    # enable a coset average that invalidates the gauge constraints.
    iki = findfirst(entries -> any(e -> e[3], entries), sc.projector.entries)
    for (d, _, trev) in sc.projector.entries[iki]
        trev && (d .*= 0.5)
    end
    @test_throws r"corepresentation classification failed at IBZ kpoint" Wannier.schur_basis(sc, frozen_ibz)
end

@testitem "irrep-copy decomposition retries accidental eigenvalue collisions" begin
    using LinearAlgebra, Random

    dim = 56
    representation = [Matrix{ComplexF64}(I, dim, dim)]
    copies = Wannier._irrep_copies(representation, MersenneTwister(2370))
    @test length(copies) == dim
    @test all(size(Q, 2) == 1 for (Q, _) in copies)
end

@testitem "irrep alignment does not discard an equivalent copy with zero probe overlap" begin
    using LinearAlgebra

    # Projective two-dimensional irrep of the four-element Pauli quotient.
    # Its commutant consists of scalar matrices: a traceless probe projects
    # to zero even when matching the representation to itself.
    identity = Matrix{ComplexF64}(I, 2, 2)
    x = ComplexF64[0 1; 1 0]
    z = ComplexF64[1 0; 0 -1]
    representation = [identity, x, z, x * z]
    u = Wannier._align_to(representation, representation)
    @test u !== nothing
    if u !== nothing
        @test u' * u ≈ identity
        @test all(a * u ≈ u * a for a in representation)
    end
end

@testitem "deterministic irrep alignment and noisy representation diagnostics" begin
    using LinearAlgebra

    identity = Matrix{ComplexF64}(I, 2, 2)
    x = ComplexF64[0 1; 1 0]
    z = ComplexF64[1 0; 0 -1]
    reference = [identity, x, z, x * z]
    v = ComplexF64[1 im; im 1] / sqrt(2)
    rotated = [v * a * v' for a in reference]
    u = Wannier._align_to(rotated, reference)
    @test u !== nothing
    @test norm(u' * u - I) < 1.0e-12
    @test all(norm(a * u - u * b) < 1.0e-12 for (a, b) in zip(rotated, reference))
    # Same input has no RNG dependence; one arbitrary common phase is allowed.
    @test Wannier._align_to(rotated, reference) ≈ u

    trivial = [ones(ComplexF64, 1, 1), ones(ComplexF64, 1, 1)]
    odd = [ones(ComplexF64, 1, 1), -ones(ComplexF64, 1, 1)]
    @test Wannier._align_to(trivial, odd) === nothing
    @test abs(only(Wannier._align_to(trivial, trivial))) ≈ 1
    @test Wannier._align_to(reference, repeat(trivial, 2)) === nothing
    @test_throws DimensionMismatch Wannier._align_to(reference, reference[1:2])

    noisy = copy(rotated)
    noisy[2] = cis(1.0e-6) * noisy[2]
    un = Wannier._align_to(noisy, reference; rtol = 1.0e-4)
    @test norm(un' * un - I) < 1.0e-12
    @test all(norm(a * un - un * b) < 1.0e-4 for (a, b) in zip(noisy, reference))

    # Characters alone do not certify inconsistent/noisy input matrices.
    broken = copy(rotated)
    broken[2] = cis(0.1) * broken[2]
    @test_throws r"no accurate intertwiner" Wannier._align_to(broken, reference)
    @test_throws r"irreducibility" Wannier._align_to([identity], [identity])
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

@testitem "clean_littlegroup_reps!" begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    normalized = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(normalized.littlegroup_reps)
    normalized_matrices = [copy(Matrix(r.d)) for r in normalized.littlegroup_reps]
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    atol_deg, atol_unit = 1.0e-4, 0.01
    clean_littlegroup_reps!(
        isym.littlegroup_reps, Ei;
        atol_degeneracy = atol_deg, atol_unitary = atol_unit,
    )

    # A single cleaning call reproduces the former normalize-then-clean
    # sequence; Si2_hse is the regression case where omitting normalization
    # changes the result substantially.
    clean_littlegroup_reps!(
        normalized.littlegroup_reps, Ei;
        atol_degeneracy = atol_deg, atol_unitary = atol_unit,
    )
    @test all(
        isapprox(isym.littlegroup_reps[i].d, normalized.littlegroup_reps[i].d)
            for i in eachindex(isym.littlegroup_reps)
    )

    # per rep: exactly block-diagonal over energy multiplets; each block is
    # either exactly unitarized (was near-unitary up to data noise) or a
    # genuinely truncated multiplet kept bit-identical after the baseline
    # diagonal normalization
    n_unitarized, n_kept = let n_unitarized = 0, n_kept = 0
        for (ir, rep) in enumerate(isym.littlegroup_reps)
            E = Ei[:, rep.ik_ibz]
            nb = size(rep.d, 1)
            cluster = zeros(Int, nb)
            lo = 1
            for n in 1:nb
                cluster[n] = lo
                (n == nb || E[n + 1] - E[n] > atol_deg) && (lo = n + 1)
            end
            @test all(
                rep.d[m, n] == 0 for m in 1:nb, n in 1:nb if cluster[m] != cluster[n]
            )
            for blk in (findall(==(c), cluster) for c in unique(cluster))
                B = Matrix(rep.d[blk, blk])
                if opnorm(B' * B - I) <= 1.0e-12
                    n_unitarized += 1
                else
                    @test B == normalized_matrices[ir][blk, blk] # left untouched
                    @test opnorm(B' * B - I) > atol_unit # a true contraction
                    n_kept += 1
                end
            end
        end
        (n_unitarized, n_kept)
    end
    @test n_unitarized > 0
    @test n_kept > 0   # Si2_hse's window truncates some multiplets

    # the symmetry-broken-band masking is unaffected by the cleaning, and
    # still detects Si2_hse's truncated multiplets
    centers = [p.center for p in nnkp.projections]
    isym_raw = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym_raw.littlegroup_reps)
    sc_raw = Wannier.SymmetryConstraint(kneighbors, isym_raw, centers)
    sc = Wannier.SymmetryConstraint(kneighbors, isym, centers)
    @test sc.projector.covariant_bands == sc_raw.projector.covariant_bands
    @test any(iki -> !all(sc.projector.covariant_bands[iki]), 1:Wannier.n_kpoints(sc))

    # cleaning lowers the data-noise floors by ~100x (Si2_hse raw d noise is
    # ~1e-5): projector idempotence and the covariance residual of the
    # projected .iamn drop well below the raw floors
    X = randn(ComplexF64, Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints(sc))
    PX_raw = Wannier.project_covariant(X, sc_raw)
    PX = Wannier.project_covariant(X, sc)
    @test norm(Wannier.project_covariant(PX_raw, sc_raw) - PX_raw) > 1.0e-6
    @test norm(Wannier.project_covariant(PX, sc) - PX) < 1.0e-6

    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    @test Wannier.covariance_residual(Wannier.project_covariant(Ai, sc_raw), sc_raw) > 1.0e-6
    @test Wannier.covariance_residual(Wannier.project_covariant(Ai, sc), sc) < 1.0e-7
end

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

    sm = SymmetricModel(model, sc)
    @test Wannier.n_bands(sm) == Wannier.n_bands(model)
    @test Wannier.n_wannier(sm) == Wannier.n_wannier(model)
    @test Wannier.n_kpoints(sm) == Wannier.n_kpoints(sc)
    @test Wannier.kpoints(sm) == kneighbors.kpoints[sc.kpoint_stars.ibz2fbz]
    @test Wannier.kgrid(sm) == Wannier.kgrid(model)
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
    U_ibz = localize(sm, Variance(), SymmetricXYLayout(); max_iter = niter)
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
    U_plain = Wannier.localize(model; max_iter = 5)
    res_plain = Wannier.symmetry_residual(U_plain, sc)
    @test res_plain.reconstruction > 1.0e-2
    @test res_plain.reconstruction >= res_plain.covariance
    @test_throws DimensionMismatch Wannier.symmetry_residual(U_ibz, sc)
    @test_throws DimensionMismatch Wannier.reconstruction_residual(U_ibz, U_fbz, sc)
    report = Wannier.feasibility_report(sm)
    @test Wannier.isfeasible(report)
    @test report.kpoints_ibz == Wannier.kpoints(model)[sc.kpoint_stars.ibz2fbz]

    # frozen states survive in the SAWF subspace, through the gauge and through
    # the interpolation models built from it
    @test Wannier.frozen_eigenvalue_residual(model, U_fbz) < 1.0e-8
    tb_raw = TightBindingModel(model, U_fbz; real_space = WignerSeitz())
    @test Wannier.frozen_eigenvalue_residual(model, tb_raw) < 1.0e-8
    tb_closed = TightBindingModel(sm, U_ibz; real_space = WignerSeitz(), atol = 1.0e-3)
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
    # real parameter counts of the two layouts
    schur = SchurLayout(sm)
    @test Wannier.n_real_parameters(sm, schur) == length(Wannier.initial_parameters(sm, schur))
    xy = Wannier.SymmetricXYLayout()
    @test Wannier.n_real_parameters(sm, xy) == 2 * length(Wannier.initial_parameters(sm, xy))
    @test Wannier.n_real_parameters(sm, schur) < Wannier.n_real_parameters(sm, xy)
    @test Wannier.n_real_parameters(Problem(sm, Variance())) == Wannier.n_real_parameters(sm, schur)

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
    Ud_fbz = Wannier.reconstruct_gauges(localize(sm; max_iter = niter), sc)
    @test isapprox(Wannier.spread(model.kneighbors, model.overlaps, Ud_fbz).Ω, Ωs; atol = 1.0e-7)

    # Full-mesh evaluation with the same layout: same variables and optimum as
    # the default IBZ-factorized evaluation.
    U1_ibz = localize(
        sm, Variance(), SymmetricXYLayout();
        evaluation = FullMeshEvaluation(), max_iter = niter,
    )
    U1_fbz = Wannier.reconstruct_gauges(U1_ibz, sc)
    Ω1 = Wannier.spread(model.kneighbors, model.overlaps, U1_fbz).Ω
    @test isapprox(Ω1, 22.43757275126563; atol = 1.0e-7)
    @test isapprox(Ω1, Ω; atol = 1.0e-5)
end

@testitem "SymmetricModel: IBZ data and full-mesh reconstruction" begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, isym, centers)

    Mi = read_mmn(dataset"Si2_hse/Si2.immn").M
    Ai = Wannier.lowdin_orthonormalize(Wannier.project_covariant(read_amn(dataset"Si2_hse/Si2.iamn").A, sc))
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    win = read_win(dataset"Si2_hse/Si2.win")
    frozen = first(Wannier.disentanglement_states(Ei; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    crystal = Crystal(win["unit_cell_cart"], win["atoms_frac"])
    sm = SymmetricModel(crystal, sc, Mi, Ai, Ei, frozen, trues(size(frozen)))
    @test sm.constraint.neighbor_stars.kstencil === kneighbors.kstencil
    @test sc.kpoint_stars.kpoints_fbz == kneighbors.kpoints

    # the full-mesh model and its restriction to the IBZ
    model = Wannier.Model(sm)
    @test Wannier.n_kpoints(model) == Wannier.n_kpoints_fbz(sc)
    @test Wannier.n_kpoints_fbz(model) == Wannier.n_kpoints_fbz(sm)
    @test model.overlaps ≈ Wannier.reconstruct_overlaps(Mi, sc)
    @test model.gauges ≈ Wannier.reconstruct_gauges(Ai, sc)
    @test all(model.frozen_states[:, ikf] == frozen[:, first(sc.kpoint_stars.fbz2ibz[ikf])] for ikf in 1:Wannier.n_kpoints_fbz(sc))
    back = SymmetricModel(model, sc)
    for f in (:overlaps, :gauges, :eigenvalues, :frozen_states, :included_states)
        @test getfield(back, f) ≈ getfield(sm, f)
    end
    @test Wannier.kpoints(back) == Wannier.kpoints(sm)
    @test_throws DimensionMismatch SymmetricModel(crystal, sc, Mi, Ai, Ei[:, 1:(end - 1)], frozen, trues(size(frozen)))
    # a model on a stencil the constraint was not built on is refused
    other = KSpaceStencil(reciprocal_lattice(kneighbors), kgrid(kneighbors), kneighbors.kstencil.bvectors[end:-1:1], kneighbors.kstencil.bweights)
    other_model = Wannier.Model(model, KpointNeighbors(other, kneighbors.kpoints), model.overlaps)
    @test_throws ArgumentError SymmetricModel(other_model, sc)

    # the IBZ spread is the full-mesh spread of the reconstructed gauge, up to
    # the representation noise of the isym data (as for the objective, cf.
    # "factorized equals fullmesh")
    U_ibz = Wannier.project_covariant(Ai, sc)
    Ω_ibz = spread(sm, U_ibz)
    Ω_fbz = spread(model, Wannier.reconstruct_gauges(U_ibz, sc))
    for f in (:Ω, :ΩI, :ΩOD, :ΩD, :Ωtilde, :ω)
        @test isapprox(getfield(Ω_ibz, f), getfield(Ω_fbz, f); rtol = 1.0e-6, atol = 1.0e-8)
    end
    @test maximum(norm, Ω_ibz.r - Ω_fbz.r) < 1.0e-6
    @test spread(sm).Ω ≈ Ω_ibz.Ω
    r0 = [c + Wannier.Vec3(0.1, 0.0, 0.0) for c in Ω_fbz.r]
    obj = CenteredVariance(r0, 2.0)
    @test isapprox(
        spread(sm, obj, U_ibz).Ωt, spread(model, obj, Wannier.reconstruct_gauges(U_ibz, sc)).Ωt;
        rtol = 1.0e-6,
    )

    # and it is what `localize` reports
    U_opt = localize(sm; max_iter = 3)
    @test size(U_opt) == (Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints(sc))
    @test isapprox(
        spread(sm, U_opt).Ω, spread(model, Wannier.reconstruct_gauges(U_opt, sc)).Ω; rtol = 1.0e-6
    )

    # disentanglement states selected on the IBZ
    sm2 = SymmetricModel(crystal, sc, Mi, Ai, Ei, falses(size(frozen)), trues(size(frozen)))
    Wannier.set_disentanglement_states!(sm2; dis_froz_max = get(win, "dis_froz_max", -Inf))
    @test sm2.frozen_states == frozen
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
    fg2 = Wannier._optimizer_callback(prob2)
    fg1 = Wannier._optimizer_callback(prob1)
    x = Wannier.initial_parameters(sm, prob2.layout)
    g1, g2 = zero(x), zero(x)
    Ω1 = fg1(1.0, g1, x)
    Ω2 = fg2(1.0, g2, x)

    # the full-mesh path equals the full-mesh penalized spread of the expanded covariant
    # gauge exactly; IBZ-factorized evaluation agrees to the isym data noise
    # (as for Variance)
    Uf = Wannier.reconstruct_gauges(Wannier.finalize_result(sm, prob2.layout, x), sc)
    Ωt_ref = spread(model, CenteredVariance(r0, λ), Uf).Ωt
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
        fd = (fg2(1.0, nothing, x .+ ε .* dx) - fg2(1.0, nothing, x .- ε .* dx)) / (2ε)
        an = real(sum(conj.(g2) .* dx))
        @test isapprox(fd, an; rtol = 1.0e-3)
    end

    # a few localize iterations stay covariant and beat the starting value
    Uc_ibz = localize(sm, obj; max_iter = 3)
    Uc_fbz = Wannier.reconstruct_gauges(Uc_ibz, sc)
    @test Wannier.covariance_residual(Uc_ibz, sc) < 1.0e-3
    Ωc = spread(model, CenteredVariance(r0, λ), Uc_fbz).Ωt
    @test Ωc < Ωt_ref
end

# A window that cuts an accidental degeneracy of inequivalent irreps: the
# retained states need not be aligned with the irreps, so every row of d(s)
# fails the unit-norm test although an invariant direction survives.
@testitem "invariant subspace of a cut accidental degeneracy" begin
    using LinearAlgebra
    using Wannier.Datasets
    using WannierIO

    # full space: d(s) = diag(1, 1, -1); retained: (e1 ± v)/√2, v = (e2 + e3)/√2
    v = [0, 1, 1] / sqrt(2)
    B = hcat(([1, 0, 0] + v) / sqrt(2), ([1, 0, 0] - v) / sqrt(2))
    ds = ComplexF64.(B' * Diagonal([1, 1, -1]) * B)
    @test ds ≈ fill(0.5, 2, 2)
    entries = [(Matrix{ComplexF64}(I, 2, 2), zeros(ComplexF64, 1, 1), false), (ds, zeros(ComplexF64, 1, 1), false)]
    V = Wannier._invariant_subspace(entries, [1, 2])
    @test size(V) == (2, 1)
    @test abs(abs(dot(V[:, 1], [1, 1] / sqrt(2))) - 1) < 1.0e-12
    @test norm(ds * V - V) < 1.0e-12
    # antiunitary entries act on conj(V); a real invariant vector survives them
    entries_trev = [entries[1], (ds, zeros(ComplexF64, 1, 1), true)]
    @test size(Wannier._invariant_subspace(entries_trev, [1, 2])) == (2, 1)

    # a strict contraction (single irrep cut) or an ill-separated spectrum
    # leaves the multiplet masked in full
    @test isnothing(Wannier._invariant_subspace([entries[1], (0.5 * ds, zeros(ComplexF64, 1, 1), false)], [1, 2]))
    R = [1 1; 1 -1] / sqrt(2)
    dambiguous = ComplexF64.(R * Diagonal([1, sqrt(0.9)]) * R')   # Q spectrum {1, 0.95}
    @test isnothing(Wannier._invariant_subspace([entries[1], (dambiguous, zeros(ComplexF64, 1, 1), false)], [1, 2]))

    # both rows are flagged and coupled: one multiplet without eigenvalues
    @test Wannier._coupling_clusters(entries, 2) == [[1, 2]]

    # masking keeps the invariant direction, drops the rest
    U = ComplexF64[1 0; 0 1; 1 1]
    Um = Wannier._mask_bands!(copy(U), BitVector([false, false, true]), [([1, 2], V)])
    @test Um[1:2, :] ≈ V * (V' * U[1:2, :])
    @test Um[3, :] == U[3, :]

    # real data: Si2_hse cuts only irreducible multiplets, so the subspace
    # path is never taken and the band mask is the coordinate mask
    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G)
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    centers = [p.center for p in nnkp.projections]
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    for sc in (
            Wannier.SymmetryConstraint(kneighbors, isym, centers),
            Wannier.SymmetryConstraint(kneighbors, isym, centers; eig_ibz = Ei),
        )
        @test any(iki -> !all(sc.projector.covariant_bands[iki]), 1:Wannier.n_kpoints(sc))
        @test all(isempty, sc.projector.covariant_subspaces)
    end
end

@testitem "symmetry_overlap and kramers_overlap" begin
    using LinearAlgebra, Random

    iθ(sc) = findfirst(op -> op.time_reversal && op.W == I, sc.wannier_symmetry.symops)
    blockmin(O, D) = minimum(minimum(svdvals(O[r, c])) for (r, c) in Wannier._orbital_blocks(D))
    solve_sawf(sm) = reconstruct_gauges(
        solve(Problem(sm, Variance()), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0)).solution,
        sm.constraint,
    )
    function mlwf(model)
        Random.seed!(20260916)
        U0 = localize(model, ParallelTransport())
        return localize(Wannier.Model(model, model.kneighbors, model.overlaps, U0); max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0)
    end

    # trivial phase under C3v × Θ: SAWF maps onto its images under every
    # operation, lattice shifts included; the identity gives the identity
    model, sm, sc, _ = kane_mele_symmetric_model(12; λ_v = 0.5, target = :B, group = :p3m1)
    Us = solve_sawf(sm)
    ws = sc.wannier_symmetry
    @test norm(symmetry_overlap(Us, sc, 1) - I) < 1.0e-12
    @test all(i -> blockmin(symmetry_overlap(Us, sc, i), ws.orbital_reps[i].D) > 1 - 1.0e-9, eachindex(ws.symops))
    # the trivial-phase MLWF is a time-reversal pair although its covariance
    # defect is ~√2 (a phase convention)
    Um = mlwf(model)
    @test symmetry_residual(Um, sc).covariance > 1.3
    @test all(>(1 - 1.0e-9), kramers_overlap(Um, sc))

    # Z2 phase under Θ alone: SAWF is a Kramers pair, the MLWF is not
    model, sm, sc, _ = kane_mele_symmetric_model(12; λ_v = 0.1, target = :A, group = :p1)
    @test all(>(1 - 1.0e-9), kramers_overlap(solve_sawf(sm), sc))
    Um = mlwf(model)
    κ = kramers_overlap(Um, sc)
    @test length(κ) == 2 && κ[1] ≈ κ[2]
    @test 0.4 < κ[1] < 0.6
    # spin-1/2: ⟨w_m|θ w_n⟩ is antisymmetric; phase and pair-rotation invariance
    O = symmetry_overlap(Um, sc, iθ(sc))
    @test norm(O + transpose(O)) < 1.0e-12
    @test kramers_overlap(im .* Um, sc) ≈ κ
    Λ = Diagonal(cis.([0.3, -1.1]))
    @test kramers_overlap(stack(Um[:, :, k] * Λ for k in axes(Um, 3)), sc) ≈ κ
    @test kramers_overlap(Um, sm) == κ
end

@testitem "constraint_release" begin
    using WannierIO, LinearAlgebra, Random
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G)
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    clean_littlegroup_reps!(isym.littlegroup_reps, Ei)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, isym, centers)
    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    win = read_win(dataset"Si2_hse/Si2.win")
    Ef = Wannier.reconstruct_eigenvalues(Ei, sc)
    frozen = first(Wannier.disentanglement_states(Ef; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    model = Wannier.Model(
        Crystal(win["unit_cell_cart"], win["atoms_frac"]),
        kneighbors, Wannier.reconstruct_overlaps(mmn_i.M, sc),
        Wannier.reconstruct_gauges(Wannier.project_covariant(Ai, sc), sc), Ef, frozen,
    )
    sm = Wannier.SymmetricModel(model, sc)
    layout = Wannier.SymmetricXYLayout()
    U0 = Wannier.finalize_result(sm, layout, Wannier.initial_parameters(sm, layout))

    # the symmetric split is the orthogonal projector onto the expansions of
    # covariant tangent vectors, so it fixes them
    rng = MersenneTwister(7)
    X = Wannier.project_covariant(randn(rng, ComplexF64, size(U0)), sc)
    for iki in 1:Wannier.n_kpoints(sc)
        view(X, :, :, iki) .= Wannier._admissible_tangent(
            view(U0, :, :, iki), view(X, :, :, iki), view(sm.frozen_states, :, iki), view(sm.included_states, :, iki)
        )
    end
    EX = Wannier.reconstruct_gauges(X, sc)
    @test norm(Wannier._symmetric_part(EX, U0, sc, sm.frozen_states, sm.included_states) - EX) < 1.0e-8 * norm(EX)

    # the free manifold excludes the bands of cut multiplets, which Si2_hse has
    full = Wannier.Model(sm)
    U = Wannier.reconstruct_gauges(U0, sc)
    nk = size(U, 3)
    covariant_ibz = reduce(hcat, sc.projector.covariant_bands)
    @test !all(covariant_ibz)
    included_ibz = sm.included_states .& covariant_ibz
    included = included_ibz[:, [first(p) for p in sc.kpoint_stars.fbz2ibz]]
    G = Wannier.omega_grad(full.kneighbors, full.overlaps, U)
    g = similar(G)
    for ik in 1:nk
        view(g, :, :, ik) .= nk .* Wannier._admissible_tangent(
            view(U, :, :, ik), view(G, :, :, ik), view(full.frozen_states, :, ik), view(included, :, ik)
        )
    end
    allowed = Wannier._symmetric_part(g, U0, sc, sm.frozen_states, included_ibz)
    escape = g - allowed
    rms(A) = sqrt(sum(abs2, A) / nk)
    # orthogonal up to the representation noise of the projector
    @test abs(real(sum(conj.(allowed) .* escape))) / nk < 1.0e-4 * rms(allowed) * rms(escape)

    # the directional derivative along the allowed direction is −residual:
    # checks the frozen-aware tangent projection, the metric, and the
    # retraction to first order. (The escape direction is checked on the
    # analytic Kane-Mele model below: the loosely converged empty bands of the
    # Si2_hse scf leave its reconstructed overlaps Hermitian only to ~4e-3,
    # which limits a derivative check of the small escape force.)
    xy = Wannier._xy_structure(full.frozen_states, Wannier.n_wannier(full), included)
    Ω(V) = Wannier.spread(full, Wannier._xy_retract(V, full.frozen_states, xy)).Ω
    @test Wannier._xy_retract(U, full.frozen_states, xy) ≈ U
    d = allowed ./ rms(allowed)
    ε = 1.0e-5
    @test isapprox((Ω(U .+ ε .* d) - Ω(U .- ε .* d)) / (2ε), rms(allowed); rtol = 1.0e-4)

    r0 = constraint_release(sm, U0)
    @test r0.force ≈ rms(escape)
    @test r0.residual ≈ rms(allowed)
    @test r0.omega ≈ Wannier.spread(full, U).Ω
    @test occursin("escape force", sprint(show, MIME"text/plain"(), r0))
end

@testitem "constraint_release on Kane-Mele" begin
    # Θ-only constraint on a Kramers pair: D̃(Θ) only swaps the two partners,
    # so the spread is invariant under the symmetry action on the free gauge
    # manifold, and by symmetric criticality its gradient at a covariant gauge
    # is itself covariant. The escape force then vanishes identically, in the
    # trivial phase and also in the Z2 phase, where releasing Θ lowers the
    # spread (tqc_table: 1.0495 constrained, 0.6259 free at N = 12) only
    # through a finite step into another basin.
    using LinearAlgebra
    for (λ_v, target) in ((0.5, :B), (0.1, :A))
        model, sm, sc, _ = kane_mele_symmetric_model(12; λ_v, target, group = :p1)
        U0 = Wannier.finalize_result(sm, SymmetricXYLayout(), Wannier.initial_parameters(sm, SymmetricXYLayout()))
        U_ibz = localize(sm; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0)
        for (U, converged) in ((U0, false), (U_ibz, true))
            r = constraint_release(sm, U)
            @test r.omega ≈ spread(model, reconstruct_gauges(U, sc)).Ω
            @test r.force < 1.0e-10
            @test r.gain == 0
            converged ? (@test r.residual < 1.0e-3) : (@test r.residual > 0.1)
        end
    end
end
