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
