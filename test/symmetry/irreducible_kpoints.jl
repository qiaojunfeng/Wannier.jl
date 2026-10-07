@testitem "IrreducibleKpoints of Si2" begin
    using Wannier.Datasets
    sm = read_w90_ibz(dataset"Si2_hse/Si2")
    symops = symmetry_operations(sm)
    kgrid = Wannier.kgrid(sm)
    ibz = IrreducibleKpoints(kgrid, symops)

    @test ibz.kgrid == Wannier.Vec3(kgrid)
    @test n_kpoints(ibz) == n_kpoints(sm)
    @test sum(ibz.weights) ≈ 1
    @test all(>(0), ibz.weights)
    # the weights are the orbit sizes
    counts = zeros(Int, n_kpoints(ibz))
    for (iki, _) in ibz.fbz2ibz
        counts[iki] += 1
    end
    @test counts ./ prod(kgrid) ≈ ibz.weights

    # the table reconstructs the full mesh from the representatives
    kpoints_fbz = Wannier.uniform_kpoints(kgrid)
    for (ikf, (iki, ig)) in enumerate(ibz.fbz2ibz)
        image = Wannier.rotate_kpoint(ibz.kpoints[iki], symops[ig])
        @test Wannier.isequivalent(image, kpoints_fbz[ikf])
    end

    # and given its own representatives, the same reduction, which reaches
    # them from themselves by the identity
    given = IrreducibleKpoints(kgrid, symops, kpoints_fbz, ibz.kpoints)
    @test given.fbz2ibz == ibz.fbz2ibz && given.weights == ibz.weights
    ig_identity = Wannier._identity_index(symops)
    @test all(ibz.fbz2ibz[ikf] == (iki, ig_identity) for (iki, ikf) in enumerate(ibz.ibz2fbz))

    # the two reductions are the same set of orbits, in whatever representatives
    kpoints_ibz = Wannier.kpoints(sm)
    for k in ibz.kpoints
        @test any(
            Wannier.isequivalent(Wannier.rotate_kpoint(k, op), ki)
                for ki in kpoints_ibz, op in symops
        )
    end

    @test sprint(show, MIME("text/plain"), ibz) ==
        "IrreducibleKpoints: $(n_kpoints(ibz)) of $(prod(kgrid)) kpoints (8 × 8 × 8) under $(length(symops)) symmetry operations"
end

@testitem "IrreducibleKpoints rejects a mesh the operations do not preserve" begin
    using Wannier.Datasets
    sm = read_w90_ibz(dataset"Si2_hse/Si2")
    symops = symmetry_operations(sm)
    @test_throws ArgumentError IrreducibleKpoints([4, 4, 6], symops)
    @test_throws ArgumentError IrreducibleKpoints([0, 4, 4], symops)
    tb = TightBindingModel(Wannier.Model(sm))
    @test_throws ArgumentError IrreducibleKpoints(tb, [4, 4, 4])
    # the identity alone reduces nothing
    identity_only = IrreducibleKpoints([3, 3, 3], symops[1:1])
    @test n_kpoints(identity_only) == 27
    @test all(==(1 / 27), identity_only.weights)
end

@testitem "IrreducibleKpoints is independent of the order and range of the kpoint list" begin
    using Wannier.Datasets
    sm = read_w90_ibz(dataset"Si2_hse/Si2")
    symops = symmetry_operations(sm)
    kgrid = [4, 4, 4]
    reference = IrreducibleKpoints(kgrid, symops)
    @test reference.kpoints_fbz == Wannier.uniform_kpoints(kgrid)
    @test Wannier.n_kpoints_fbz(reference) == prod(kgrid)
    @test Wannier.kpoints(reference) === reference.kpoints

    x_fastest = [
        Wannier.Vec3(ikx, iky, ikz) ./ kgrid for ikz in 0:(kgrid[3] - 1)
            for iky in 0:(kgrid[2] - 1) for ikx in 0:(kgrid[1] - 1)
    ]
    lists = Dict(
        "reversed" => reverse(Wannier.uniform_kpoints(kgrid)),
        "x fastest" => x_fastest,
        "[-0.5, 0.5)" => Wannier.uniform_kpoints(kgrid; negative = true),
    )
    for (name, kpoints_fbz) in lists
        ibz = IrreducibleKpoints(kgrid, symops, kpoints_fbz)
        @test ibz.kpoints_fbz == kpoints_fbz
        @test ibz.kpoints == kpoints_fbz[ibz.ibz2fbz]
        @test all(ibz.fbz2ibz[ikf] == (iki, ibz.fbz2ibz[ikf][2]) for (iki, ikf) in enumerate(ibz.ibz2fbz))
        for (ikf, (iki, ig)) in enumerate(ibz.fbz2ibz)
            @test Wannier.isequivalent(Wannier.rotate_kpoint(ibz.kpoints[iki], symops[ig]), kpoints_fbz[ikf])
        end
        # the same orbits as the reference, with the same weights
        @test n_kpoints(ibz) == n_kpoints(reference)
        mapping = match_kpoints(kpoints_fbz, reference.kpoints_fbz)
        labels = first.(ibz.fbz2ibz)
        labels_ref = first.(reference.fbz2ibz[mapping])
        @test length(unique(zip(labels, labels_ref))) == n_kpoints(reference)
        @test ibz.weights[labels] == reference.weights[labels_ref]
    end
    # the irreducible kpoints keep the coordinate range of the list
    negative = IrreducibleKpoints(kgrid, symops, lists["[-0.5, 0.5)"])
    @test all(all(-0.5 .<= k .< 0.5) for k in negative.kpoints)
end

@testitem "IrreducibleKpoints with the representatives of a .isym" begin
    using WannierIO
    using Wannier.Datasets
    using DelimitedFiles

    win = read_win(dataset"Si2_hse/Si2.win")
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    kgrid, kpoints_fbz = win["mp_grid"], win["kpoints"]
    ibz = IrreducibleKpoints(kgrid, isym.symops, kpoints_fbz, isym.kpoints_ibz)

    ref = readdlm(dataset"Si2_hse/outputs/test/kpt_map.txt", '\t', Int; comments = true)
    @test ibz.fbz2ibz == Tuple.(eachrow(ref))
    @test all(Wannier.isequivalent.(ibz.kpoints, isym.kpoints_ibz))
    @test sum(ibz.weights) ≈ 1

    # any order and coordinate range of the full-mesh list
    perm = reverse(eachindex(kpoints_fbz))
    shifted = [k .- round.(k) for k in kpoints_fbz[perm]]
    @test IrreducibleKpoints(kgrid, isym.symops, shifted, isym.kpoints_ibz).fbz2ibz == ibz.fbz2ibz[perm]
    # the representatives must not repeat an orbit, and must cover the mesh
    @test_throws ArgumentError IrreducibleKpoints(kgrid, isym.symops, kpoints_fbz, isym.kpoints_ibz[[1, 1]])
    @test_throws ArgumentError IrreducibleKpoints(kgrid, isym.symops, kpoints_fbz, isym.kpoints_ibz[1:3])
end
