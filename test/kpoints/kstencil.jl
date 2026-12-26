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

@testitem "kspace_stencil positive weights" begin
    using Wannier.Datasets, LinearAlgebra
    algo = Wannier.PositiveWeightKSpaceStencil()
    second_moment(ks) = sum(w * b * b' for (b, w) in zip(ks.bvectors, ks.bweights))

    # wannier90's weights are positive: the same stencil, in the same order
    for f in (dataset"Si2_valence/Si2_valence.win", dataset"graphene/graphene.win")
        win = read_win(f)
        recip_lattice = reciprocal_lattice(win["unit_cell_cart"])
        w90 = kspace_stencil(recip_lattice, win["mp_grid"], win["kpoints"])
        ks = kspace_stencil(recip_lattice, win["mp_grid"], win["kpoints"], algo)
        @test all(>(0), w90.bweights)
        @test ks.bvectors == w90.bvectors && ks.bweights ≈ w90.bweights
    end

    # monoclinic CuBr2: wannier90 has a negative weight, replaced by a longer shell
    win = read_win(dataset"CuBr2/CuBr2.win")
    recip_lattice = reciprocal_lattice(win["unit_cell_cart"])
    kgrid, kpoints = win["mp_grid"], win["kpoints"]
    w90 = kspace_stencil(recip_lattice, kgrid, kpoints)
    ks = kspace_stencil(recip_lattice, kgrid, kpoints, algo)
    @test minimum(w90.bweights) < 0
    @test all(>(0), ks.bweights)
    @test second_moment(ks) ≈ I
    @test length(ks.bvectors) == length(w90.bvectors)
    negative = w90.bvectors[w90.bweights .< 0]
    @test !any(isapprox(b, c; atol = 1.0e-10) for b in negative, c in ks.bvectors)
    # closed under b → -b
    @test all(any(c -> isapprox(c, -b; atol = 1.0e-10), ks.bvectors) for b in ks.bvectors)
    # the weights are recovered from the b-vectors, also from nnkp tables
    @test Wannier.compute_bweights(ks.bvectors) ≈ ks.bweights
    nnkp = generate_nnkp(win, algo)
    kneighbors = KpointNeighbors(nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G)
    @test kneighbors.kstencil.bvectors ≈ ks.bvectors
    @test kneighbors.kstencil.bweights ≈ ks.bweights

    # the multiples of the positive stencil
    ks2 = kspace_stencil(recip_lattice, kgrid, kpoints, algo; order = 2)
    n1 = length(ks.bvectors)
    @test ks2.bvectors[(n1 + 1):end] ≈ 2 .* ks.bvectors
    @test ks2.bweights ≈ [(4 / 3) .* ks.bweights; (-1 / 12) .* ks.bweights]
    @test Wannier.compute_bweights(ks2.bvectors) ≈ ks2.bweights

    # the subsets of shells searched, and a single shell that cannot be complete
    @test Wannier._combinations(4, 2) == [[1, 2], [1, 3], [1, 4], [2, 3], [2, 4], [3, 4]]
    @test Wannier._combinations(2, 3) == Vector{Int}[]
    @test Wannier._combinations(3, 0) == [Int[]]
    @test_throws ErrorException Wannier.compute_positive_bweights([[Wannier.Vec3(1.0, 0, 0), Wannier.Vec3(-1.0, 0, 0)]])
end

@testitem "fitted_higher_order_coefficients" begin
    using Wannier: fitted_higher_order_coefficients, higher_order_coefficients, multiples_kernel_margin
    kernel(c, δ) = sum(c[m] * (1 - cos(m * δ)) for m in eachindex(c))
    for order in 1:4
        # all moment conditions: the Taylor coefficients
        @test fitted_higher_order_coefficients(order; n_moments = order) ≈ higher_order_coefficients(order)
        for n_moments in 1:order
            c = fitted_higher_order_coefficients(order; n_moments)
            for k in 1:n_moments
                @test isapprox(sum(c[m] * m^(2k) for m in 1:order), k == 1; atol = 1.0e-10)
            end
            # fewer moment conditions fit the variance kernel better and keep a
            # larger curvature margin than the Taylor coefficients
            δs = range(0, π; length = 201)
            error(c) = sum(δ -> (kernel(c, δ) - δ^2 / 2)^2, δs)
            if n_moments < order
                @test error(c) < error(higher_order_coefficients(order))
                @test multiples_kernel_margin(c) > multiples_kernel_margin(higher_order_coefficients(order))
            end
        end
    end
    # the chord 1 - cos δ: margin 4/π² at δ = π
    @test multiples_kernel_margin([1.0]) ≈ 4 / π^2
    @test multiples_kernel_margin(higher_order_coefficients(2)) ≈ (8 / 3) / (π^2 / 2)
    # a weight concentrated at small δ pulls the fit toward the Taylor coefficients
    c_uniform = fitted_higher_order_coefficients(2)
    c_small = fitted_higher_order_coefficients(2; weight = δ -> exp(-4δ^2))
    taylor = higher_order_coefficients(2)
    @test abs(c_small[2] - taylor[2]) < abs(c_uniform[2] - taylor[2])
    @test_throws ArgumentError fitted_higher_order_coefficients(0)
    @test_throws ArgumentError fitted_higher_order_coefficients(2; n_moments = 3)
    @test_throws ArgumentError fitted_higher_order_coefficients(2; n_moments = 0)

    # the stencil with fitted coefficients
    using Wannier.Datasets
    win = read_win(dataset"graphene/graphene.win")
    recip_lattice = reciprocal_lattice(win["unit_cell_cart"])
    kgrid, kpoints = win["mp_grid"], win["kpoints"]
    first = kspace_stencil(recip_lattice, kgrid, kpoints)
    c = fitted_higher_order_coefficients(3; n_moments = 2)
    ks = kspace_stencil(recip_lattice, kgrid, kpoints; order = 3, coefficients = c)
    n1 = length(first.bvectors)
    @test ks.bvectors ≈ [m .* b for m in 1:3 for b in first.bvectors]
    @test ks.bweights ≈ [c[m] * w for m in 1:3 for w in first.bweights]
    @test_throws ArgumentError kspace_stencil(recip_lattice, kgrid, kpoints; order = 2, coefficients = c)
end

@testitem "kspace_stencil automatic kmesh_tol" begin
    using LinearAlgebra
    using Wannier: Vec3, Mat3
    # Br4Ca2: orthorhombic up to a 7e-6 Å component of the third lattice
    # vector, so that the three nearest shells satisfy the completeness
    # condition to 1.5e-6 only, just above wannier90's kmesh_tol
    lattice = Mat3([6.843171232299997 0.0 -7.3105e-6; 0.0 4.3832079427 0.0; 0.0 0.0 6.8761659563])
    recip_lattice = reciprocal_lattice(lattice)
    kgrid = [6, 8, 6]
    kpoints = [Vec3(i / 6, j / 8, k / 6) for i in 0:5 for j in 0:7 for k in 0:5]
    completeness(ks) = sum(w * b * b' for (b, w) in zip(ks.bvectors, ks.bweights))

    # a given tolerance is used as it is
    @test_throws ErrorException kspace_stencil(recip_lattice, kgrid, kpoints; atol = 1.0e-6)
    # without one the next of `default_kmesh_tols` is taken: the 6 nearest neighbors
    kstencil = @test_logs (:info, r"completeness") kspace_stencil(recip_lattice, kgrid, kpoints)
    @test n_bvectors(kstencil) == 6
    @test isapprox(kstencil, kspace_stencil(recip_lattice, kgrid, kpoints; atol = 1.0e-5))
    @test norm(completeness(kstencil) - I) < 1.0e-5
    shells = Wannier.KSpaceStencilShells(recip_lattice, kgrid, kpoints)
    @test shells.atol == 1.0e-5
    # a tighter tolerance separates the shells that repair the xz component
    tight = kspace_stencil(recip_lattice, kgrid, kpoints; atol = 1.0e-8)
    @test n_bvectors(tight) == 8
    @test norm(completeness(tight) - I) < 1.0e-12

    # the weights of b-vectors read from a file are recovered the same way,
    # and the per-kpoint order with them
    kneighbors = KpointNeighbors(kstencil, kpoints)
    reread = KpointNeighbors(recip_lattice, kpoints, kneighbors.kpb_k, kneighbors.kpb_G)
    @test isapprox(reread.kstencil, kstencil)
    @test_throws ErrorException Wannier.compute_bweights(kstencil.bvectors; atol = 1.0e-6)

    # the symmetric cell takes wannier90's default silently
    recip_symmetric = reciprocal_lattice(Mat3(Diagonal(diag(lattice))))
    @test_logs Wannier.KSpaceStencilShells(recip_symmetric, kgrid, kpoints).atol == 1.0e-6

    # more shells never change a stencil that the default number gives
    @test kspace_stencil(recip_symmetric, kgrid, kpoints; max_shells = 200).bvectors ==
        kspace_stencil(recip_symmetric, kgrid, kpoints).bvectors
end

@testitem "kspace_stencil of a Γ-point calculation" begin
    using LinearAlgebra
    # the Na chain of wannier90's test-suite (`testw90_na_chain_gamma`), a
    # 30 × 10 × 10 Å cell with the Γ point alone. With `gamma_only` the stencil
    # keeps one b-vector of each pair ±b, with twice the weight: the one
    # wannier90 keeps, which has negative components in the second shell
    recip_lattice = Wannier.reciprocal_lattice(Wannier.Mat3(Diagonal([30.0, 10.0, 10.0])))
    Γ = [Wannier.Vec3(0.0, 0.0, 0.0)]
    kstencil = Wannier.kspace_stencil(recip_lattice, [1, 1, 1], Γ; gamma_only = true)
    bx, by = 2π / 30, 2π / 10
    @test kstencil.bvectors ≈ [[bx, 0, 0], [bx, by, 0], [bx, 0, by], [bx, 0, -by], [bx, -by, 0]]
    # the weights of the `wout`
    @test kstencil.bweights ≈ [17.731207, 1.266515, 1.266515, 1.266515, 1.266515] atol = 1.0e-6
    # completeness, Marzari–Vanderbilt Eq. (B1), with half of the b-vectors
    @test sum(w * b * b' for (w, b) in zip(kstencil.bweights, kstencil.bvectors)) ≈ I
    # without it the same mesh has both of each pair, as in wannier90
    full = Wannier.kspace_stencil(recip_lattice, [1, 1, 1], Γ)
    @test Wannier.n_bvectors(full) == 10
    @test sort(full.bweights) ≈ sort(repeat(kstencil.bweights ./ 2, 2))
    @test all(b -> any(c -> c ≈ -b, full.bvectors), full.bvectors)
    @test sum(w * b * b' for (w, b) in zip(full.bweights, full.bvectors)) ≈ I
    # `gamma_only` is for the Γ point alone
    kpoints = Wannier.uniform_kpoints([2, 1, 1])
    @test_throws ArgumentError Wannier.kspace_stencil(recip_lattice, [2, 1, 1], kpoints; gamma_only = true)
end
