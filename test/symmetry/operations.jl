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

@testitem "map_fbz_to_ibz" begin
    using WannierIO
    using Wannier.Datasets
    using DelimitedFiles

    win = read_win(dataset"Si2_hse/Si2.win")
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    kpoints_fbz = win["kpoints"]
    f2i = map_fbz_to_ibz(kpoints_fbz, isym.kpoints_ibz, isym.symops)

    ref = readdlm(dataset"Si2_hse/outputs/test/kpt_map.txt", '\t', Int; comments = true)

    @test f2i == eachrow(ref)
end

@testitem "reconstruct_eigenvalues" begin
    using WannierIO
    using Wannier.Datasets

    win = read_win(dataset"Si2_hse/Si2.win")
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    kpoints_fbz = win["kpoints"]
    f2i = map_fbz_to_ibz(kpoints_fbz, isym.kpoints_ibz, isym.symops)

    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    Ef = Wannier.reconstruct_eigenvalues(Ei, f2i)
    ref = read_eig(dataset"Si2_hse/Si2.eig")

    @test isapprox(Ef, ref)
end

@testitem "orbital_translations" begin
    using WannierIO, Wannier.Datasets
    using DelimitedFiles

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    isym = read_isym(dataset"Si2_hse/Si2.isym")

    centers = [p.center for p in nnkp.projections]
    Rs = Wannier.orbital_translations(isym.symops, isym.orbital_reps, centers)

    ref, header = readdlm(
        dataset"Si2_hse/outputs/test/R_translations.txt",
        ' ',
        Int;
        comments = true,
        header = true,
    )
    nsym, nwann = parse.(Int, header[1, 1:2])
    # Reshape ref into ref[isym][iwf][1:3]
    ref = [eachrow(ref[((is - 1) * nwann + 1):(is * nwann), :]) for is in 1:nsym]

    # The reference file stores the translations of the *exact inverse*
    # operations indexed by the forward operation (the historical
    # convention): ref[is] = R(g_is^{-1}). In the standard convention
    # `Rs[j] = R(g_j)` of the operation itself, related by
    # Rs[invs(is)] = ref[is] + L(is), where g_is^{-1} = t_{-L} ∘ g_{invs(is)}.
    for is in 1:nsym
        isinv = isym.symops[is].isym_inv
        L = Wannier.stored_inverse_shift(isym.symops, is)
        @test all(Rs[isinv][iw] == ref[is][iw] + L for iw in 1:nwann)
    end
end

@testitem "WannierSymmetry owns basis-intrinsic data" begin
    using WannierIO, Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    centers = [projection.center for projection in nnkp.projections]
    symmetry = WannierSymmetry(isym, centers)

    @test Wannier.n_wannier(symmetry) == length(centers)
    @test symmetry.centers == centers
    @test symmetry.symops == isym.symops
    @test symmetry.orbital_reps == isym.orbital_reps
    @test symmetry.translations == Wannier.orbital_translations(
        isym.symops, isym.orbital_reps, centers
    )
end

@testitem "symmetrize_gauges" begin
    using WannierIO, Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)

    centers = [p.center for p in nnkp.projections]
    Rs = Wannier.orbital_translations(isym.symops, isym.orbital_reps, centers)

    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    Asymm = Wannier.symmetrize_gauges(
        Ai, isym.kpoints_ibz, isym.symops, isym.littlegroup_reps, isym.orbital_reps, Rs
    )

    ref = read_amn(dataset"Si2_hse/outputs/test/symmetrized.iamn").A

    @test isapprox(Asymm, ref)
end

@testitem "reconstruct_gauges from symmetry operations" begin
    using WannierIO, Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    f2i = map_fbz_to_ibz(kneighbors.kpoints, isym.kpoints_ibz, isym.symops)

    centers = [p.center for p in nnkp.projections]
    Rs = Wannier.orbital_translations(isym.symops, isym.orbital_reps, centers)

    Asymm = read_amn(dataset"Si2_hse/outputs/test/symmetrized.iamn").A
    Af = Wannier.reconstruct_gauges(
        Asymm, isym.kpoints_ibz, f2i, isym.symops, isym.orbital_reps, Rs
    )

    ref = read_amn(dataset"Si2_hse/Si2.amn").A

    @test isapprox(Af, ref; atol = 1.0e-10)
end

@testitem "bvector_permutations" begin
    using WannierIO, Wannier.Datasets
    using DelimitedFiles

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    symops = read_isym(dataset"Si2_hse/Si2.isym").symops
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    bvecs = get_bvectors(kneighbors; fractional = true)

    b2b = Wannier.bvector_permutations(bvecs, symops)
    ref = readdlm(dataset"Si2_hse/outputs/test/b_equivalence.txt", ' ', Int)
    @test b2b == ref
end

@testitem "compose_symops" begin
    using WannierIO, Wannier.Datasets

    isym = read_isym(dataset"Si2_hse/Si2.isym")
    isym_kbi, isym_kf, isym_kbf = 6, 11, 2

    isym_h, factor, T = Wannier.compose_symops(
        isym.spinors, isym.symops, [isym_kbi, isym_kf, isym_kbf], [true, true, false]
    )

    @test isym_h == 24
    @test factor == 1
    @test T == [0, 0, 0]
end

@testitem "reconstruct_overlaps" begin
    using LinearAlgebra
    using WannierIO, Wannier, Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    f2i = map_fbz_to_ibz(kneighbors.kpoints, isym.kpoints_ibz, isym.symops)

    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    Mi = mmn_i.M
    kpb_k_i = mmn_i.kpb_k
    kpb_G_i = mmn_i.kpb_G

    bvectors = get_bvectors(kneighbors; fractional = true)
    Mf = Wannier.reconstruct_overlaps(
        Mi,
        kpb_k_i,
        kpb_G_i,
        isym.kpoints_ibz,
        bvectors,
        kneighbors.kpoints,
        f2i,
        isym.spinors,
        isym.symops,
        isym.littlegroup_reps,
    )

    mmn_ref = read_mmn(dataset"Si2_hse/Si2.mmn")
    order = Wannier.bvector_order(kneighbors, mmn_ref.kpb_k, mmn_ref.kpb_G)
    Mref = Wannier.invpermute_bvectors(mmn_ref.M, order)

    # There is approx 1e-8 differences compared to the reference mmn, because
    # the reference mmn was generated with python code, where the b vectors
    # has slight numerical errors (should be e.g. 0.125 (as in julia) but in
    # python it was 0.1249999962372273), therefore the phase factor was slightly
    # wrong.
    d = map(Mf - Mref) do mk
        map(mk) do mkb
            maximum(norm, mkb)
        end
    end
    dmax = maximum(maximum.(d))
    @test all(isapprox(0; atol = 1.0e-7), dmax)
end
