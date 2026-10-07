@testitem "IrreducibleKpoints of Si2 reproduces map_fbz_to_ibz" begin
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

    # and agrees with the exhaustive search of map_fbz_to_ibz
    fbz2ibz = Wannier.map_fbz_to_ibz(kpoints_fbz, ibz.kpoints, symops)
    @test first.(fbz2ibz) == first.(ibz.fbz2ibz)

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
