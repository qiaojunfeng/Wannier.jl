@testitem "BlochSymmetry from isym" begin
    using WannierIO, Wannier.Datasets

    isym = read_isym(dataset"Si2_hse/Si2.isym")
    symmetry = BlochSymmetry(isym)

    @test n_symmetry_operations(symmetry) == 96
    @test symmetry_operations(symmetry) == isym.symops
    @test n_kpoints(symmetry) == 29
    @test kpoints(symmetry) == isym.kpoints_ibz
    @test n_bands(symmetry) == 16
    @test !isspinor(symmetry)
    @test repr(symmetry) == "BlochSymmetry(96 symops, 29 IBZ kpoints, 16 bands)"

    # the flat list of the file, regrouped per IBZ kpoint in operation order
    @test sum(length, symmetry.littlegroup_ops) == length(isym.littlegroup_reps)
    @test all(issorted, symmetry.littlegroup_ops)
    for rep in isym.littlegroup_reps
        jh = findfirst(==(rep.ig), symmetry.littlegroup_ops[rep.ik_ibz])
        @test symmetry.littlegroup_d[rep.ik_ibz][jh] == rep.d
    end
    ig2jh = Wannier._littlegroup_positions(symmetry)
    @test all(
        symmetry.littlegroup_ops[iki][ig2jh[iki][ih]] == ih
            for iki in 1:n_kpoints(symmetry) for ih in symmetry.littlegroup_ops[iki]
    )
    @test count(!iszero, ig2jh[1]) == length(symmetry.littlegroup_ops[1])
end

@testitem "BlochSymmetry input checks" begin
    using WannierIO, Wannier.Datasets

    isym = read_isym(dataset"Si2_hse/Si2.isym")
    (; symops, littlegroup_reps, kpoints_ibz, spinors) = isym

    # every IBZ kpoint needs its little group
    @test_throws ArgumentError BlochSymmetry(
        symops, filter(r -> r.ik_ibz != 2, littlegroup_reps), kpoints_ibz; spinors
    )
    @test_throws ArgumentError BlochSymmetry(symops, littlegroup_reps, kpoints_ibz[1:3]; spinors)
    @test_throws ArgumentError BlochSymmetry(reverse(symops), littlegroup_reps, kpoints_ibz; spinors)
    resized = [
        r.ik_ibz == 1 ? WannierIO.LittleGroupRep(r.ik_ibz, r.ig, r.d[1:8, 1:8]) : r for r in littlegroup_reps
    ]
    @test_throws DimensionMismatch BlochSymmetry(symops, resized, kpoints_ibz; spinors)
end

@testitem "SymmetryConstraint pairs the operations of both symmetries" begin
    using WannierIO, Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(nnkp)
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    bloch = BlochSymmetry(isym)
    centers = [p.center for p in nnkp.projections]

    sc = SymmetryConstraint(kneighbors, bloch, WannierSymmetry(isym, centers))
    @test sc.bloch_symmetry === bloch
    @test n_bands(sc) == n_bands(bloch)

    spinful = WannierSymmetry(isym.symops, isym.orbital_reps, centers; spinors = true)
    @test_throws ArgumentError SymmetryConstraint(kneighbors, bloch, spinful)
    fewer = WannierSymmetry(isym.symops[1:48], isym.orbital_reps[1:48], centers; spinors = false)
    @test_throws ArgumentError SymmetryConstraint(kneighbors, bloch, fewer)
end

@testitem "BlochSymmetry(isym) restores the exact IBZ kpoints" begin
    using Wannier.Datasets
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    bloch = BlochSymmetry(isym)
    kgrid = read_win(dataset"Si2_hse/Si2.win")["mp_grid"]
    @test all(k -> k .* kgrid == round.(k .* kgrid), bloch.kpoints_ibz)
    @test bloch.kpoints_ibz ≈ isym.kpoints_ibz atol = 1.0e-9
end
