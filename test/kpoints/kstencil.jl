@testitem "KpointNeighbors of wannier90 tables" begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    # the global order is that of the first kpoint of the tables
    @test bvectors(kneighbors) ≈ bvectors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    bglob = bvectors(kneighbors; fractional = true)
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

    # the same tables on the mesh written in another order and with other
    # coordinates (this nnkp wraps them into [-1/2, 1/2), like open_grid.x; here
    # they are moved into [0, 1)): the b-vectors, and so the order, do not change
    perm = reverse(eachindex(nnkp.kpoints))
    shift = [floor.(Int, k) for k in nnkp.kpoints]
    kpoints = [nnkp.kpoints[i] - shift[i] for i in perm]
    position = invperm(perm)
    kpb_k = [position[nnkp.kpb_k[jb, i]] for jb in axes(nnkp.kpb_k, 1), i in perm]
    kpb_G = [nnkp.kpb_G[jb, i] + shift[nnkp.kpb_k[jb, i]] - shift[i] for jb in axes(nnkp.kpb_k, 1), i in perm]
    @test any(!iszero, shift) && kpb_G != nnkp.kpb_G[:, perm]
    @test Wannier.bvector_order(kneighbors, kpoints, kpb_k, kpb_G) == order[:, perm]
    @test_throws ErrorException Wannier.bvector_order(kneighbors, kpoints, kpb_k, map(G -> G .+ 1, kpb_G))

    # kpoints written with 8 decimals differ from the exact mesh by ~1e-8,
    # above the default relative tolerance of `isapprox` for |b| ~ 0.25
    noisy = [k .+ 1.0e-8 * ((ik % 3) - 1) for (ik, k) in enumerate(nnkp.kpoints)]
    @test Wannier.bvector_order(kneighbors, noisy, nnkp.kpb_k, nnkp.kpb_G) == order
    @test Wannier.index_bvector(kneighbors, bglob[2] .+ 1.0e-8) == 2
    @test isnothing(Wannier.index_bvector(kneighbors, bglob[2] .+ 1.0e-3))
end

@testitem "kspace_stencil" begin
    using Wannier.Datasets
    win = read_win(dataset"Si2_valence/Si2_valence.win")
    mmn = read_mmn(dataset"Si2_valence/Si2_valence.mmn")
    kpb_k = mmn.kpb_k
    kpb_G = mmn.kpb_G

    recip_lattice = reciprocal_lattice(win["unit_cell_cart"])
    kstencil = kspace_stencil(recip_lattice, win["mp_grid"], win["kpoints"])

    # copied from wout
    ref_bvectors = vec3.(
        [
            [0.192835, 0.192835, -0.192835],
            [0.192835, -0.192835, 0.192835],
            [-0.192835, 0.192835, 0.192835],
            [0.192835, 0.192835, 0.192835],
            [-0.192835, -0.192835, 0.192835],
            [-0.192835, 0.192835, -0.192835],
            [0.192835, -0.192835, -0.192835],
            [-0.192835, -0.192835, -0.192835],
        ]
    )
    ref_bweights = fill(3.361532, 8)
    ref_kstencil = Wannier.KSpaceStencil(
        recip_lattice, vec3(win["mp_grid"]), ref_bvectors, ref_bweights
    )
    @test isapprox(kstencil, ref_kstencil; atol = 1.0e-6)
    kneighbors = KpointNeighbors(kstencil, win["kpoints"])
    # the per-kpoint order of wannier90 is recovered from the global one
    @test Wannier.kpb_tables(kneighbors, Wannier.w90_bvector_order(kneighbors)) == (kpb_k, kpb_G)
    @test Wannier.bvector_order(kneighbors, kpb_k, kpb_G) == Wannier.w90_bvector_order(kneighbors)
    # global order: the same b-vector at every kpoint
    bfrac = bvectors(kneighbors; fractional = true)
    @test all(
        maximum(abs, kneighbors.kpoints[kneighbors.kpb_k[ib, ik]] + kneighbors.kpb_G[ib, ik] - kneighbors.kpoints[ik] - bfrac[ib]) < 1.0e-6
            for ib in eachindex(bfrac), ik in eachindex(kneighbors.kpoints)
    )
    # the stencil alone gives the same fractional b-vectors up to the rounding
    # of the file's kpoints (the stencil steps exactly on the grid, the
    # neighbor table measures between the 8-digit kpoints of the win file)
    @test isapprox(bvectors(kstencil; fractional = true), bfrac; atol = 1.0e-6)
end

@testitem "higher_order_coefficients" begin
    @test Wannier.higher_order_coefficients(1) == [1.0]
    @test Wannier.higher_order_coefficients(2) ≈ [4 / 3, -1 / 12]
    @test Wannier.higher_order_coefficients(3) ≈ [3 / 2, -3 / 20, 1 / 90]
    # Σ_m c_m m^{2k} = δ_{k1} for k = 1..n
    for n in 1:5
        c = Wannier.higher_order_coefficients(n)
        for k in 1:n
            @test isapprox(sum(c[m] * m^(2k) for m in 1:n), k == 1; atol = 1.0e-12)
        end
    end
    @test_throws ArgumentError Wannier.higher_order_coefficients(0)
end

@testitem "kspace_stencil higher order" begin
    using Wannier.Datasets, LinearAlgebra
    win = read_win(dataset"graphene/graphene.win")
    recip_lattice = reciprocal_lattice(win["unit_cell_cart"])
    kgrid, kpoints = win["mp_grid"], win["kpoints"]
    first = kspace_stencil(recip_lattice, kgrid, kpoints)
    ks1 = kspace_stencil(recip_lattice, kgrid, kpoints; order = 1)
    @test ks1.bvectors == first.bvectors && ks1.bweights == first.bweights
    n1 = length(first.bvectors)

    # Σ_b w_b b^{⊗2k}, as the 3^{2k} components of the tensor
    moment(ks, k) = sum(w * reduce(kron, fill(Vector(b), 2k)) for (b, w) in zip(ks.bvectors, ks.bweights))
    @test moment(first, 1) ≈ vec(Matrix(I, 3, 3))
    @test maximum(abs, moment(first, 2)) > 1.0e-2
    for order in (2, 3)
        ks = kspace_stencil(recip_lattice, kgrid, kpoints; order)
        c = Wannier.higher_order_coefficients(order)
        @test length(ks.bvectors) == order * n1
        for m in 1:order
            block = ((m - 1) * n1 + 1):(m * n1)
            @test ks.bvectors[block] ≈ m .* first.bvectors
            @test ks.bweights[block] ≈ c[m] .* first.bweights
        end
        @test moment(ks, 1) ≈ vec(Matrix(I, 3, 3))
        for k in 2:order
            @test maximum(abs, moment(ks, k)) < 1.0e-12
        end
        @test maximum(abs, moment(ks, order + 1)) > 1.0e-3

        # the weights are recovered from the b-vectors alone, in any order
        perm = sortperm(ks.bvectors; by = b -> (round(norm(b); digits = 6), b[1], b[2], b[3]))
        @test Wannier.compute_bweights(ks.bvectors[perm]) ≈ ks.bweights[perm]
        # an incomplete set of multiples is refused
        @test_throws ArgumentError Wannier.compute_bweights(ks.bvectors[1:(end - 1)])

        # wannier90's per-kpoint order: the first-order order, repeated for
        # each multiple
        kneighbors = KpointNeighbors(ks, kpoints)
        order1 = Wannier.w90_bvector_order(KpointNeighbors(first, kpoints))
        @test Wannier.w90_bvector_order(kneighbors) == reduce(vcat, [order1 .+ (m - 1) * n1 for m in 1:order])
    end
    @test Wannier.compute_bweights(first.bvectors) == first.bweights
end

@testitem "kspace_stencil 2D" begin
    using Wannier.Datasets
    win = read_win(dataset"graphene_coarse/graphene.win")
    nnkp = KpointNeighbors(read_nnkp(dataset"graphene_coarse/outputs/graphene.nnkp"))

    recip_lattice = reciprocal_lattice(win["unit_cell_cart"])
    kstencil = kspace_stencil(recip_lattice, win["mp_grid"], win["kpoints"])

    ref_bvectors = vec3.(
        [
            [0.0, 0.0, 0.628319],
            [0.0, 0.0, -0.628319],
            [0.793031, 0.457857, 0.0],
            [-0.793031, -0.457857, 0.0],
            [0.793031, -0.457857, 0.0],
            [-0.793031, 0.457857, 0.0],
            [0.0, -0.915713, 0.0],
            [0.0, 0.915713, 0.0],
        ]
    )
    ref_bweights = [
        1.266515
        1.266515
        0.397521
        0.397521
        0.397521
        0.397521
        0.397521
        0.397521
    ]
    ref_kstencil = Wannier.KSpaceStencil(
        recip_lattice, vec3(win["mp_grid"]), ref_bvectors, ref_bweights
    )
    # wout does not have enough digits, use a bit larger atol
    @test isapprox(kstencil, ref_kstencil; atol = 1.0e-5)
    nnkp_raw = read_nnkp(dataset"graphene_coarse/outputs/graphene.nnkp")
    kneighbors = KpointNeighbors(kstencil, win["kpoints"])
    @test Wannier.kpb_tables(kneighbors, Wannier.w90_bvector_order(kneighbors)) ==
        (nnkp_raw.kpb_k, nnkp_raw.kpb_G)
end

@testitem "kspace_stencil kmesh_tol" begin
    using Wannier.Datasets
    win = read_win(dataset"SnSe2/SnSe2.win")
    nnkp = KpointNeighbors(read_nnkp(dataset"SnSe2/outputs/SnSe2.nnkp"))
    recip_lattice = reciprocal_lattice(win["unit_cell_cart"])
    kstencil = kspace_stencil(
        recip_lattice, win["mp_grid"], win["kpoints"]; atol = win["kmesh_tol"]
    )

    ref_bvectors = vec3.(
        [
            [0.0, 0.0, 0.180597],
            [0.0, 0.0, -0.180597],
            [0.188176, 0.0, 0.000001],
            [-0.188176, 0.0, -0.000001],
            [-0.094088, 0.162971, -0.0],
            [0.094088, 0.162971, 0.0],
            [0.094088, -0.162971, 0.0],
            [-0.094088, -0.162971, -0.0],
            [-0.188176, 0.0, 0.180597],
            [0.188176, 0.0, -0.180597],
        ]
    )
    ref_bweights = [
        15.330158,
        15.330158,
        9.413752,
        9.413752,
        9.412853,
        9.412853,
        9.412853,
        9.412853,
        0.000048,
        0.000048,
    ]
    ref_kstencil = Wannier.KSpaceStencil(
        recip_lattice, vec3(win["mp_grid"]), ref_bvectors, ref_bweights
    )
    @test isapprox(kstencil, ref_kstencil; atol = 1.0e-6)
    nnkp_raw = read_nnkp(dataset"SnSe2/outputs/SnSe2.nnkp")
    kneighbors = KpointNeighbors(kstencil, win["kpoints"])
    order = Wannier.w90_bvector_order(kneighbors; atol = win["kmesh_tol"])
    @test Wannier.kpb_tables(kneighbors, order) == (nnkp_raw.kpb_k, nnkp_raw.kpb_G)
end

@testitem "has_cubic_neighbors" begin
    using Wannier.Datasets
    f = dataset"SnSe2/outputs/SnSe2.nnkp"
    @test Wannier.has_cubic_neighbors(f) == true

    f = dataset"CuBr2/outputs/CuBr2.nnkp"
    @test Wannier.has_cubic_neighbors(f) == false
end

@testitem "compute_bweights" begin
    using Wannier: compute_bweights

    # This set of bvectors are not ordered by norm
    bvectors = vec3.(
        [
            [0.0, 0.0, 0.3267379723643249],
            [0.41527557136667026, 0.0, 0.16336898618216245],
            [0.0, -0.41527557136667026, 0.16336898618216245],
            [0.0, 0.41527557136667026, 0.16336898618216245],
            [-0.41527557136667026, 0.0, 0.16336898618216245],
            [0.0, 0.0, -0.3267379723643249],
            [-0.41527557136667026, 0.0, -0.16336898618216245],
            [0.0, 0.41527557136667026, -0.16336898618216245],
            [0.0, -0.41527557136667026, -0.16336898618216245],
            [0.41527557136667026, 0.0, -0.16336898618216245],
        ]
    )
    weights = compute_bweights(bvectors)

    ref_weights = [
        3.23383985750139,
        1.4496635932248616,
        1.4496635932248616,
        1.4496635932248616,
        1.4496635932248616,
        3.23383985750139,
        1.4496635932248616,
        1.4496635932248616,
        1.4496635932248616,
        1.4496635932248616,
    ]
    @test isapprox(weights, ref_weights; atol = 1.0e-6)
end
