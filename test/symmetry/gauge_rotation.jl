@testitem "reconstruct_eigenvalues" begin
    using WannierIO
    using Wannier.Datasets

    win = read_win(dataset"Si2_hse/Si2.win")
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    kpoints_fbz = win["kpoints"]
    f2i = IrreducibleKpoints(win["mp_grid"], isym.symops, kpoints_fbz, isym.kpoints_ibz).fbz2ibz

    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    Ef = Wannier.reconstruct_eigenvalues(Ei, f2i)
    ref = read_eig(dataset"Si2_hse/Si2.eig")

    @test isapprox(Ef, ref)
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
    f2i = IrreducibleKpoints(Wannier.kgrid(kneighbors), isym.symops, kneighbors.kpoints, isym.kpoints_ibz).fbz2ibz

    centers = [p.center for p in nnkp.projections]
    Rs = Wannier.orbital_translations(isym.symops, isym.orbital_reps, centers)

    Asymm = read_amn(dataset"Si2_hse/outputs/test/symmetrized.iamn").A
    Af = Wannier.reconstruct_gauges(
        Asymm, isym.kpoints_ibz, f2i, isym.symops, isym.orbital_reps, Rs
    )

    ref = read_amn(dataset"Si2_hse/Si2.amn").A

    @test isapprox(Af, ref; atol = 1.0e-10)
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
    bloch = BlochSymmetry(isym)
    stars = Wannier.KpointStars(kneighbors.kpoints, isym.kpoints_ibz, isym.symops; kgrid = Wannier.kgrid(kneighbors))
    neighbor_stars = Wannier.NeighborStars(kneighbors, stars, bloch)

    # the Wannier basis plays no part: the tables of a constraint give the same
    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    @test mmn_i.kpb_k == [first(stars.fbz2ibz[ikf]) for ikf in neighbor_stars.ikpb_fbz]
    Mf = Wannier.reconstruct_overlaps(mmn_i.M, stars, neighbor_stars, bloch)
    centers = [p.center for p in nnkp.projections]
    sc = SymmetryConstraint(kneighbors, bloch, WannierSymmetry(isym, centers))
    @test Wannier.reconstruct_overlaps(mmn_i.M, sc) == Mf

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

@testitem "perturb_gauges" begin
    using LinearAlgebra, Random
    rng = MersenneTwister(3)
    U = stack([Matrix(qr(randn(rng, ComplexF64, 5, 3)).Q)[:, 1:3] for _ in 1:4])
    V = perturb_gauges(U, 0.1; rng = MersenneTwister(1))
    # semi-unitary, same subspace, size of the kick
    for ik in 1:4
        @test V[:, :, ik]' * V[:, :, ik] ≈ I
        @test V[:, :, ik] * V[:, :, ik]' ≈ U[:, :, ik] * U[:, :, ik]'
        @test 0.05 < norm(V[:, :, ik] - U[:, :, ik]) < 1
    end
    @test perturb_gauges(U, 0.0) == U
    @test perturb_gauges(U, 0.1; rng = MersenneTwister(1)) == V
end
