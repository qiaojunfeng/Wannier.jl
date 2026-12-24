@testitem "generate_nnkp cubic" begin
    using Wannier.Datasets
    using WannierIO: read_nnkp

    # TiO2's default stencil has no cubic nearest neighbors, which is the whole
    # reason the manifold-remixing workflow writes a dedicated `nnkp`
    @test Wannier.has_cubic_neighbors(dataset"TiO2/outputs/TiO2.nnkp") == false

    win = read_win(dataset"TiO2/TiO2.win")
    f = joinpath(mktempdir(), "TiO2_cubic.nnkp")
    write_nnkp(f, generate_nnkp(win, Wannier.CubicNearestKSpaceStencil()))
    @test Wannier.has_cubic_neighbors(f) == true
    # pw2wannier90 must compute the same bands as for the default stencil
    @test read_nnkp(f).exclude_bands == win["exclude_bands"]

    # the b-vectors are incomplete, so the stencil is built with zero weights
    kneighbors = KpointNeighbors(read_nnkp(f), zeros(6))
    @test size(kneighbors.kpb_k, 1) == 6
    @test n_bvectors(kneighbors) == 6
    @test kneighbors.kstencil.kgrid == kgrid(kneighbors)

    # they are exactly ±1 mesh step along each reciprocal axis
    bvecs_frac = bvectors(kneighbors.kstencil; fractional = true)
    n1, n2, n3 = kgrid(kneighbors)
    expected = [
        [1 / n1, 0, 0], [-1 / n1, 0, 0],
        [0, 1 / n2, 0], [0, -1 / n2, 0],
        [0, 0, 1 / n3], [0, 0, -1 / n3],
    ]
    for e in expected
        @test count(b -> isapprox(b, e; atol = 1.0e-8), bvecs_frac) == 1
    end
end

@testitem "Tools.merge_gauge" begin
    using Wannier.Datasets
    using WannierIO: read_amn, read_chk, gauge_matrices
    using LinearAlgebra

    valdir, conddir = dataset"TiO2/val", dataset"TiO2/cond"

    # gauge from the val+cond manifold down to each submanifold ...
    U_v = read_amn(joinpath(valdir, "TiO2_split.amn")).A
    U_c = read_amn(joinpath(conddir, "TiO2_split.amn")).A
    # ... and from each submanifold to its Wannier90 MLWFs
    U_v2 = gauge_matrices(read_chk(joinpath(valdir, "TiO2.chk")))
    U_c2 = gauge_matrices(read_chk(joinpath(conddir, "TiO2.chk")))

    n_bands, n_val, n_kpoints = size(U_v)
    n_cond = size(U_c, 2)
    @test (n_bands, n_val, n_cond, n_kpoints) == (26, 16, 10, 288)

    U_v_tot = merge_gauge(U_v, U_v2)
    U_c_tot = merge_gauge(U_c, U_c2)
    @test size(U_v_tot) == (n_bands, n_val, n_kpoints)
    @test size(U_c_tot) == (n_bands, n_cond, n_kpoints)

    # the two submanifolds stack block-diagonally along the n_wannier index;
    # a `Vector{Matrix}`-style merge would zip scalars instead and misshape this
    # the two-argument form writes `TiO2_mrwf.amn` into the working directory,
    # so name the output explicitly and keep it out of the source tree
    out_amn = joinpath(mktempdir(), "TiO2_mrwf.amn")
    U_tot = Wannier.Tools.merge_gauge(out_amn, "TiO2", [valdir, conddir])
    @test isfile(out_amn)
    @test size(U_tot) == (n_bands, n_val + n_cond, n_kpoints)
    @test U_tot ≈ cat(U_v_tot, U_c_tot; dims = 2)
    @test U_tot[:, 1:n_val, :] ≈ U_v_tot
    @test U_tot[:, (n_val + 1):end, :] ≈ U_c_tot

    # a gauge built from unitary factors stays unitary
    @test maximum(1:n_kpoints) do ik
        U = U_tot[:, :, ik]
        maximum(abs.(U' * U - I))
    end < 1.0e-9

    # `u.mat` and `chk` carry the same Wannier90 gauge
    @test WannierIO.read_u_mat(dataset"TiO2/outputs/val/TiO2_u.mat")[1] ≈
        gauge_matrices(read_chk(dataset"TiO2/outputs/val/TiO2.chk"))
end

@testitem "Tools.remix_manifolds validates the cubic mmn" begin
    using Wannier.Datasets
    using WannierIO: read_mmn

    # `kpb_k` is an `n_bvectors × n_kpoints` matrix
    @test size(read_mmn(dataset"TiO2/TiO2_cubic.mmn").kpb_k, 1) == 6
    @test size(read_mmn(dataset"TiO2/TiO2.mmn").kpb_k, 1) == 10

    indices = [1:16, 17:26]
    outdirs = [mktempdir(), mktempdir()]

    # the default `mmn` has 10 b-vectors, so it must be refused
    @test_throws "number of b-vectors in mmn_cubic must be 6" Wannier.Tools.remix_manifolds(
        dataset"TiO2/TiO2", indices, outdirs, dataset"TiO2/TiO2.mmn"
    )

    #=
    The cubic `mmn` must clear the b-vector check. Pair it with a model on a
    different kmesh: the *kpoint* check is then the one that fires, which it
    can only do if the b-vector count was read along the right dimension --
    reading `kpb_k[1]` instead yields 1 and trips the b-vector check first.
    Both checks run before any parallel transport, so this stays cheap.
    =#
    @test_throws "number of kpoints in mmn_cubic must match" Wannier.Tools.remix_manifolds(
        dataset"Si2/Si2", [1:2, 3:4], outdirs, dataset"TiO2/TiO2_cubic.mmn";
        chk = dataset"Si2/outputs/Si2.chk"
    )
end
