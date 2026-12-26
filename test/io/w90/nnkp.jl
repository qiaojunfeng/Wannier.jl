@testitem "generate_nnkp matches wannier90" begin
    using Wannier.Datasets

    # (win, nnkp of `wannier90.x -pp`): spinless and spinor projections, an
    # explicit kmesh_tol, auto_projections with and without an empty
    # projections block, and exclude_bands
    cases = [
        (dataset"Si2_valence/Si2_valence.win", dataset"Si2_valence/outputs/Si2_valence.nnkp"),
        (dataset"graphene/graphene.win", dataset"graphene/outputs/graphene.nnkp"),
        (dataset"GaAs/GaAs.win", dataset"GaAs/outputs/GaAs.nnkp"),
        (dataset"CuBr2/CuBr2.win", dataset"CuBr2/outputs/CuBr2.nnkp"),
        (dataset"SnSe2/SnSe2.win", dataset"SnSe2/outputs/SnSe2.nnkp"),
        (dataset"TiO2/TiO2.win", dataset"TiO2/outputs/TiO2.nnkp"),
        (dataset"Fe_soc/Fe.win", dataset"Fe_soc/outputs/Fe.nnkp"),
        # first written in a global neighbor order, reordered into wannier90's
        (dataset"Si2_coarse/Si2.win", dataset"Si2_coarse/outputs/Si2.nnkp"),
        (dataset"Si2_3d/Si2.win", dataset"Si2_3d/outputs/Si2.nnkp"),
    ]
    for (winfile, nnkpfile) in cases
        nnkp = generate_nnkp(read_win(winfile))
        ref = read_nnkp(nnkpfile)
        @test (nnkp.kpb_k, nnkp.kpb_G) == (ref.kpb_k, ref.kpb_G)
        @test nnkp.lattice ≈ ref.lattice atol = 1.0e-6
        @test nnkp.recip_lattice ≈ ref.recip_lattice atol = 1.0e-6
        # exact mesh against the 8 decimals of wannier90, per kpoint
        @test maximum(k -> maximum(abs, k), nnkp.kpoints .- ref.kpoints) <= 5.0e-9
        @test nnkp.exclude_bands == ref.exclude_bands
        @test nnkp.auto_projections == ref.auto_projections
        @test isnothing(nnkp.projections) == isnothing(ref.projections)
        @test isnothing(nnkp.spinor_projections) == isnothing(ref.spinor_projections)
        projections = something(nnkp.projections, nnkp.spinor_projections)
        ref_projections = something(ref.projections, ref.spinor_projections)
        @test length(projections) == length(ref_projections)
        for (p, q) in zip(projections, ref_projections)
            @test (p.n, p.l, p.m) == (q.n, q.l, q.m)
            # the nnkp prints 5 decimals for the centers and 2 for α
            @test p.center ≈ q.center atol = 1.0e-5
            @test p.α ≈ q.α atol = 1.0e-2
            @test p.zaxis ≈ q.zaxis && p.xaxis ≈ q.xaxis
        end
    end
    @test !isempty(read_win(dataset"SnSe2/SnSe2.win")["exclude_bands"])
    @test generate_nnkp(read_win(dataset"Fe_soc/Fe.win")).spinor_projections isa
        Vector{WannierIO.SpinorHydrogenOrbital}

    # the written file reads back as the same stencil
    nnkp = generate_nnkp(read_win(dataset"Si2_valence/Si2_valence.win"))
    file = joinpath(mktempdir(), "Si2_valence.nnkp")
    write_nnkp(file, nnkp)
    nnkp2 = read_nnkp(file)
    @test (nnkp2.kpb_k, nnkp2.kpb_G) == (nnkp.kpb_k, nnkp.kpb_G)
    @test length(nnkp2.projections) == length(nnkp.projections)
end

@testitem "generate_nnkp keeps full precision" begin
    using Wannier.Datasets
    # the graphene win lists its 9x9x1 mesh with 8 decimals (0.11111111): the
    # nnkp carries the exact mesh, the centers and axes of the win, and reads
    # back bitwise, so pw2wannier90 sees no rounding of its own
    win = read_win(dataset"graphene/graphene.win")
    nnkp = generate_nnkp(win)
    @test nnkp.kpoints == [[i / 9, j / 9, 0] for i in 0:8 for j in 0:8]
    @test nnkp.projections[1].center == last(win["atoms_frac"][1])
    @test nnkp.projections[3].center == [0.16666667, 0.33333333, 0.0]
    file = joinpath(mktempdir(), "graphene.nnkp")
    write_nnkp(file, nnkp)
    @test read_nnkp(file) == nnkp
end

@testitem "generate_nnkp unsupported options" begin
    using Wannier.Datasets
    win = read_win(dataset"Si2_valence/Si2_valence.win")
    for (key, value) in ("shell_list" => "1", "higher_order_nearest_shells" => true)
        @test_throws ArgumentError generate_nnkp(merge(win, Dict(key => value)))
    end
    # `gamma_only` is for the Γ point alone, not this 6×6×6 mesh
    @test_throws ArgumentError generate_nnkp(merge(win, Dict("gamma_only" => true)))
    # at the Γ point alone it halves the neighbors, one of each pair ±b
    Γ = merge(win, Dict("mp_grid" => [1, 1, 1], "kpoints" => [Wannier.Vec3(0.0, 0.0, 0.0)]))
    full, half = generate_nnkp(Γ), generate_nnkp(merge(Γ, Dict("gamma_only" => true)))
    @test size(full.kpb_k, 1) == 2 * size(half.kpb_k, 1)
    @test issubset(half.kpb_G[:, 1], full.kpb_G[:, 1])
    @test all(G -> !(-G in half.kpb_G[:, 1]), half.kpb_G[:, 1])
    @test_throws ArgumentError generate_nnkp(merge(Γ, Dict("gamma_only" => true)), Wannier.CubicNearestKSpaceStencil())
    # wannier90's defaults are accepted
    nnkp = generate_nnkp(win)
    for (key, value) in ("higher_order_n" => "1", "gamma_only" => false)
        @test generate_nnkp(merge(win, Dict(key => value))) == nnkp
    end
    @test_throws ArgumentError generate_nnkp(merge(win, Dict("auto_projections" => true)))
end

@testitem "generate_nnkp higher_order_n" begin
    using Wannier.Datasets
    win = read_win(dataset"graphene/graphene.win")
    first = generate_nnkp(win)
    n1 = size(first.kpb_k, 1)
    for order in (2, 3)
        nnkp = generate_nnkp(merge(win, Dict("higher_order_n" => string(order))))
        # wannier90's kmesh_get: the first-order neighbors in their per-kpoint
        # order, then their multiples in the same order; the tables are those
        # of `wannier90.x -pp` (develop) with higher_order_n = 2 and 3
        @test size(nnkp.kpb_k, 1) == order * n1
        @test nnkp.kpb_k[1:n1, :] == first.kpb_k && nnkp.kpb_G[1:n1, :] == first.kpb_G
        for m in 2:order, ik in eachindex(nnkp.kpoints), jb in 1:n1
            b = first.kpoints[first.kpb_k[jb, ik]] + first.kpb_G[jb, ik] - first.kpoints[ik]
            jm = (m - 1) * n1 + jb
            bm = nnkp.kpoints[nnkp.kpb_k[jm, ik]] + nnkp.kpb_G[jm, ik] - nnkp.kpoints[ik]
            @test isapprox(bm, m * b; atol = 1.0e-6)
        end
    end
    # the weights recovered from the tables, copied from the wout file of
    # wannier90 with higher_order_n = 3
    nnkp = generate_nnkp(merge(win, Dict("higher_order_n" => "3")))
    kneighbors = KpointNeighbors(nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G)
    ref = [4.656144, 1.899772, -0.465614, -0.189977, 0.03449, 0.014072]
    ref_bweights = reduce(vcat, [fill(ref[2s - 1], 6); fill(ref[2s], 2)] for s in 1:3)
    @test all(isapprox.(kneighbors.kstencil.bweights, ref_bweights; atol = 1.0e-6))
end

@testitem "read nnkp" begin
    using Wannier.Datasets
    kneighbors = KpointNeighbors(read_nnkp(dataset"Si2_valence/outputs/Si2_valence.nnkp"))
    nnkp = read_nnkp(dataset"Si2_valence/outputs/Si2_valence.nnkp.toml")

    @test reciprocal_lattice(kneighbors) ≈ nnkp.recip_lattice
    @test kneighbors.kpoints ≈ nnkp.kpoints
    # the per-kpoint order of the file is that of wannier90
    order = Wannier.w90_bvector_order(kneighbors)
    @test Wannier.kpb_tables(kneighbors, order) == (nnkp.kpb_k, nnkp.kpb_G)

    # copied from wout file
    ref_bvectors = [
        [0.192835, 0.192835, -0.192835],
        [0.192835, -0.192835, 0.192835],
        [-0.192835, 0.192835, 0.192835],
        [0.192835, 0.192835, 0.192835],
        [-0.192835, -0.192835, 0.192835],
        [-0.192835, 0.192835, -0.192835],
        [0.192835, -0.192835, -0.192835],
        [-0.192835, -0.192835, -0.192835],
    ]
    ref_bweights = [
        3.361532, 3.361532, 3.361532, 3.361532, 3.361532, 3.361532, 3.361532, 3.361532,
    ]
    @test isapprox(kneighbors.kstencil.bvectors, ref_bvectors; atol = 1.0e-5)
    @test isapprox(kneighbors.kstencil.bweights, ref_bweights; atol = 1.0e-5)
end

@testitem "read/write nnkp" begin
    using Wannier.Datasets
    kneighbors = KpointNeighbors(read_nnkp(dataset"Si2_valence/outputs/Si2_valence.nnkp"))
    tmpfile = tempname(; cleanup = true)
    write_nnkp(tmpfile, kneighbors; exclude_bands = [1, 2])

    kneighbors2 = KpointNeighbors(read_nnkp(tmpfile))
    @test kneighbors ≈ kneighbors2
    @test read_nnkp(tmpfile).exclude_bands == [1, 2]

    # explicit weights, e.g. for the incomplete cubic stencil
    nnkp = read_nnkp(tmpfile)
    zero_weights = KpointNeighbors(nnkp, zeros(n_bvectors(kneighbors)))
    @test zero_weights.kstencil.bvectors ≈ kneighbors.kstencil.bvectors
    @test all(iszero, zero_weights.kstencil.bweights)
end

@testitem "KpointNeighbors(nnkp) restores the exact mesh" begin
    using Wannier.Datasets
    nnkp = read_nnkp(dataset"graphene/outputs/graphene.nnkp")
    kneighbors = Wannier.KpointNeighbors(nnkp)
    kgrid = Wannier.kgrid(kneighbors.kstencil)
    @test any(k -> k .* kgrid != round.(k .* kgrid), nnkp.kpoints)
    @test all(k -> k .* kgrid == round.(k .* kgrid), kneighbors.kpoints)
    @test kneighbors.kpoints ≈ nnkp.kpoints atol = 1.0e-7
end

@testitem "snap_nnkp restores the win precision of a wannier90 nnkp" begin
    using Wannier.Datasets, LinearAlgebra
    import WannierIO

    # graphene_sawf.nnkp comes from wannier90 -pp: a 7-digit hexagonal lattice
    # beside the 12 digits of the win
    prefix = dataset"graphene_sawf/graphene_sawf"
    win, nnkp = read_win("$prefix.win"), read_nnkp("$prefix.nnkp")
    snapped = snap_nnkp(nnkp, win)
    @test snapped.lattice == win["unit_cell_cart"]
    @test snapped.recip_lattice ≈ 2π * inv(snapped.lattice)' rtol = 1.0e-14
    @test snapped.kpoints == snap_kpoints(win["kpoints"], win["mp_grid"])
    @test (snapped.kpb_k, snapped.kpb_G, snapped.exclude_bands) == (nnkp.kpb_k, nnkp.kpb_G, nnkp.exclude_bands)
    @test snapped.projections == WannierIO.parse_projections(win)
    @test 1.0e-9 < maximum(abs, nnkp.lattice - snapped.lattice) < 1.0e-6

    # the 7-digit rounding of a general hexagonal cell (that of Cu2P2Zr; graphene's
    # only strains it along y) tilts the in-plane twofold axes of its exact orbital
    # representations by ~1e-8
    symops = read_isym("$prefix.isym").symops
    a, c = 3.7794344524, 6.0575103844
    exact = [a -a / 2 0; 0 a * sqrt(3) / 2 0; 0 0 c]
    p = WannierIO.parse_projections(["C:p"], exact, win["atoms_frac"])
    @test orbital_reps_mismatch(orbital_reps(p, symops, round.(exact; digits = 7)), orbital_reps(p, symops, exact)) > 1.0e-9

    # without parsable win projections the nnkp centers are snapped to the atoms
    no_block = merge(win, Dict("projections" => String[]))
    @test [o.center for o in snap_nnkp(nnkp, no_block).projections] ==
        snap_centers([o.center for o in nnkp.projections], win["atoms_frac"])

    # projections of the win that are not those of the nnkp: keep the nnkp ones
    other = merge(win, Dict("projections" => ["C:s", "f=0.5,0.5,0:s", "f=0,0.5,0:s", "f=0.5,0,0:s"]))
    @test (@test_logs (:warn, r"not those of the nnkp") snap_nnkp(nnkp, other)).projections ==
        snap_nnkp(nnkp, no_block).projections

    # a win of another structure is rejected
    @test_throws ArgumentError snap_nnkp(nnkp, merge(win, Dict("unit_cell_cart" => 1.01 * win["unit_cell_cart"])))
end
