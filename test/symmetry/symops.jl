@testitem "normalize diagonal little-group representations" begin
    using WannierIO: LittleGroupRep

    d = [1.0 0.0; 0.0 1 - 1.0e-4]
    rep = LittleGroupRep(1, 1, d)
    reps = [rep]
    Wannier.normalize_diagonal_littlegroup_reps!(reps)
    ref = [1.0 0.0; 0.0 1.0]

    @test isapprox(only(reps).d, ref)

    # the phase of a diagonal entry survives; a mixed row is left alone;
    # the matrix is normalized in place
    phase = cis(π / 3)
    d = ComplexF64[(1 + 1.0e-4) * phase 0 0; 0 0.6 0.8; 0 0.8 -0.6]
    reps = [LittleGroupRep(1, 1, d)]
    Wannier.normalize_diagonal_littlegroup_reps!(reps)
    @test only(reps).d === d
    @test d[1, 1] ≈ phase
    @test d[2:3, 2:3] == [0.6 0.8; 0.8 -0.6]
end

@testitem "bvector_permutations" begin
    using WannierIO, Wannier.Datasets
    using DelimitedFiles

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    symops = read_isym(dataset"Si2_hse/Si2.isym").symops
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    bvecs = bvectors(kneighbors; fractional = true)

    b2b = Wannier.bvector_permutations(bvecs, symops)
    ref = readdlm(dataset"Si2_hse/outputs/test/b_equivalence.txt", ' ', Int)
    @test b2b == ref
end

@testitem "compose_symops" begin
    using WannierIO, Wannier.Datasets

    isym = read_isym(dataset"Si2_hse/Si2.isym")
    ig_kbi, ig_kf, ig_kbf = 6, 11, 2

    ih, factor, T = Wannier.compose_symops(
        isym.spinors, isym.symops, [ig_kbi, ig_kf, ig_kbf], [true, true, false]
    )

    @test ih == 24
    @test factor == 1
    @test T == [0, 0, 0]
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
    sc_raw = Wannier.SymmetryConstraint(kneighbors, BlochSymmetry(isym_raw), WannierSymmetry(isym_raw, centers))
    sc = Wannier.SymmetryConstraint(kneighbors, BlochSymmetry(isym), WannierSymmetry(isym, centers))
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

@testitem "group law of the little-group matrices" begin
    using WannierIO, Wannier.Datasets
    using LinearAlgebra

    # ZrSiS with spin-orbit coupling: the top Kramers doublet of the exported
    # bands at Γ is unitary per operation after cleaning but violates the
    # group law by ~1e-4; every other block obeys it to roundoff
    prefix = joinpath(dataset"ZrSiS_soc", "ZrSiS")
    isym = read_isym("$prefix.isym")
    eig = read_eig("$prefix.ieig")
    clean_littlegroup_reps!(isym.littlegroup_reps, eig)
    kpoints_ibz = BlochSymmetry(isym).kpoints_ibz
    function group_law_defect(reps)
        worst = 0.0
        for ik in eachindex(kpoints_ibz)
            members = [r for r in reps if r.ik_ibz == ik]
            byig = Dict(r.ig => r.d for r in members)
            for rg in members, rh in members
                ig, ω = Wannier._littlegroup_product(isym.symops, isym.spinors, kpoints_ibz[ik], rg.ig, rh.ig)
                dh = isym.symops[rg.ig].time_reversal ? conj(rh.d) : rh.d
                worst = max(worst, opnorm(rg.d * dh - ω * byig[ig]))
            end
        end
        return worst
    end
    before = deepcopy(isym.littlegroup_reps)
    @test group_law_defect(before) > 1.0e-5
    Wannier._restore_group_law!(isym.littlegroup_reps, eig, isym.symops, kpoints_ibz; isym.spinors)
    @test group_law_defect(isym.littlegroup_reps) < 1.0e-12
    # the matrices move by the size of the noise, and stay unitary
    @test maximum(opnorm(a.d - b.d) for (a, b) in zip(before, isym.littlegroup_reps)) < 1.0e-3
    @test maximum(opnorm(r.d' * r.d - I) for r in isym.littlegroup_reps) < 1.0e-12

    # read_w90_ibz restores it, so the Schur parametrization is exactly
    # covariant under the projector of the same constraint
    sm = read_w90_ibz(prefix)
    layout = SchurLayout(sm)
    U = Wannier.finalize_result(sm, layout, Wannier.initial_variables(sm, layout))
    @test covariance_residual(U, sm.constraint) < 1.0e-10
end

@testitem "littlegroup_unitarity_residual" begin
    using WannierIO, Wannier.Datasets

    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    reps = isym.littlegroup_reps
    before = [copy(rep.d) for rep in reps]
    raw = littlegroup_unitarity_residual(reps, Ei)
    @test [rep.d for rep in reps] == before
    # the loosely converged empty bands of Si2_hse leave noise of order 1e-5
    @test 1.0e-6 < raw < 1.0e-4
    # a looser threshold admits more blocks, never fewer
    @test littlegroup_unitarity_residual(reps, Ei; atol_unitary = 0.05) >= raw
    # cleaning removes exactly what the residual measures
    clean_littlegroup_reps!(reps, Ei)
    @test littlegroup_unitarity_residual(reps, Ei) < 1.0e-12

    @test littlegroup_unitarity_residual(WannierIO.LittleGroupRep[], Ei) == 0
    @test_throws DimensionMismatch littlegroup_unitarity_residual(reps, Ei[1:2, :])
end

@testitem "tabulate_littlegroup_reps" begin
    using WannierIO, Wannier.Datasets
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    ikig2rep = tabulate_littlegroup_reps(isym)

    @test size(ikig2rep) == (isym.n_kpts_ibz,)
    @test all(length(row) == isym.n_symops for row in ikig2rep)
    @test ikig2rep[1][1] === isym.littlegroup_reps[1]
    @test ikig2rep[29][82] === isym.littlegroup_reps[end]
    @test count(!isnothing, Iterators.flatten(ikig2rep)) == length(isym.littlegroup_reps)
    @test all(rep -> ikig2rep[rep.ik_ibz][rep.ig] === rep, isym.littlegroup_reps)
    # the vector form infers the sizes from the largest indices present
    @test tabulate_littlegroup_reps(isym.littlegroup_reps) == ikig2rep

    rep = isym.littlegroup_reps[1]
    @test_throws ArgumentError tabulate_littlegroup_reps([rep, rep])
    @test_throws ArgumentError tabulate_littlegroup_reps([rep]; n_symops = 0)
end
