@testitem "kpoint_mappings" begin
    using Wannier.Datasets
    win = read_win(dataset"Si2/Si2.win")
    kpoints = win["kpoints"]
    kgrid = win["mp_grid"]

    k_xyz, xyz_k = Wannier.kpoint_mappings(kpoints, kgrid)

    n_kx, n_ky, n_kz = kgrid
    n_kpts = prod(kgrid)

    k_xyz_ref = Vector{Wannier.Vec3{Int}}(undef, n_kpts)
    xyz_k_ref = Array{Int, 3}(undef, n_kx, n_ky, n_kz)

    # z increases the fastest
    for ikx in 1:n_kx
        for iky in 1:n_ky
            for ikz in 1:n_kz
                ik = (ikx - 1) * n_kx * n_ky + (iky - 1) * n_ky + ikz
                k_xyz_ref[ik] = [ikx, iky, ikz]
                xyz_k_ref[k_xyz_ref[ik]...] = ik
            end
        end
    end

    @test k_xyz == k_xyz_ref
    @test xyz_k == xyz_k_ref
end

@testitem "kpoint_mappings rejects a list that is not the mesh" begin
    kgrid = [2, 2, 2]
    kpoints = Wannier.uniform_kpoints(kgrid)
    _, xyz_k = Wannier.kpoint_mappings(Wannier.uniform_kpoints(kgrid; negative = true), kgrid)
    @test sort(vec(xyz_k)) == 1:8
    @test_throws DimensionMismatch Wannier.kpoint_mappings(kpoints[1:7], kgrid)
    @test_throws ArgumentError Wannier.kpoint_mappings([kpoints[1:7]; [kpoints[1]]], kgrid)
    off_mesh = copy(kpoints)
    off_mesh[2] = off_mesh[2] .+ 0.1
    @test_throws ArgumentError Wannier.kpoint_mappings(off_mesh, kgrid)
end

@testitem "uniform_kpoints" begin
    using Wannier: Vec3
    kpoints = Wannier.uniform_kpoints([2, 2, 2])

    ref_kpoints = Vec3[
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.5],
        [0.0, 0.5, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.0],
        [0.5, 0.0, 0.5],
        [0.5, 0.5, 0.0],
        [0.5, 0.5, 0.5],
    ]
    @test kpoints == ref_kpoints
end

@testitem "uniform_kpoints endpoint" begin
    using Wannier: Vec3
    kpoints = Wannier.uniform_kpoints([2, 2, 2]; endpoint = true)

    ref_kpoints = Vec3[
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 1.0, 0.0],
        [0.0, 1.0, 1.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 0.0],
        [1.0, 1.0, 1.0],
    ]
    @test kpoints == ref_kpoints
end

@testitem "uniform_kpoints negative" begin
    using Wannier: Vec3
    kpoints = Wannier.uniform_kpoints([2, 2, 2]; negative = true)

    ref_kpoints = Vec3[
        [0.0, 0.0, 0.0],
        [0.0, 0.0, -0.5],
        [0.0, -0.5, 0.0],
        [0.0, -0.5, -0.5],
        [-0.5, 0.0, 0.0],
        [-0.5, 0.0, -0.5],
        [-0.5, -0.5, 0.0],
        [-0.5, -0.5, -0.5],
    ]
    @test kpoints == ref_kpoints
end

@testitem "sort_points" begin
    using Wannier: Vec3
    ref_kpoints = Vec3[
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.5],
        [0.0, 0.5, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.0],
        [0.5, 0.0, 0.5],
        [0.5, 0.5, 0.0],
        [0.5, 0.5, 0.5],
    ]
    unsorted_kpoints = deepcopy(ref_kpoints)
    unsorted_kpoints[1] = Vec3(0.5, 0.5, 0.0)
    unsorted_kpoints[end - 1] = Vec3(0, 0, 0)
    sorted_kpoints = Wannier.sort_points(unsorted_kpoints)
    @test sorted_kpoints ≈ ref_kpoints
end

@testitem "guess_kgrid" begin
    using Wannier: Vec3
    kgrid = [2, 2, 2]
    kpoints = Wannier.uniform_kpoints(kgrid)
    kpoints[1] = Vec3(0.5, 0.5, 0.0)
    kpoints[end - 1] = Vec3(0, 0, 0)
    @test Wannier.guess_kgrid(kpoints) == kgrid
end

@testitem "guess_kgrid shifted" begin
    using Wannier: Vec3
    using Wannier.Datasets
    # this kgrid has negative coordinates
    mp_grid = [4, 4, 4]
    kpoints = Wannier.uniform_kpoints(mp_grid; negative = true)
    @test Wannier.guess_kgrid(kpoints) == mp_grid
end

@testitem "guess_kgrid partially shifted" begin
    using Wannier: Vec3
    using Wannier.Datasets
    # this kgrid has negative coordinates
    mp_grid = [4, 4, 4]
    kpoints = Wannier.uniform_kpoints(mp_grid)
    kpoints[end - 2] = kpoints[end - 2] .- 1
    @test Wannier.guess_kgrid(kpoints) == mp_grid
end

@testitem "rationalize_points" begin
    kpoints = [[1.0e-10, 0.0, 0.0], [0.5, 0.5, 0.5]]
    rationalized = Wannier.rationalize_points(kpoints)
    ref_kpoints = [[0 // 1, 0 // 1, 0 // 1], [1 // 2, 1 // 2, 1 // 2]]
    @test rationalized == ref_kpoints
end

@testitem "guess_kgrid inexact" begin
    # See issue #54
    kgrid = [2, 2, 2]
    kpoints = Wannier.uniform_kpoints(kgrid)
    kpoints[1] = kpoints[1] + [5.0e-10, 0, 0]
    @test Wannier.guess_kgrid(kpoints) == kgrid
end

@testitem "match_kpoints" begin
    using Wannier.Datasets
    win = read_win(dataset"Si2/Si2.win")
    kpoints = win["kpoints"]
    n = length(kpoints)
    perm = reverse(1:n)
    shifted = [kpoints[perm[i]] + Wannier.Vec3(1, -2, 0) for i in 1:n]
    mapping = Wannier.match_kpoints(kpoints, shifted)
    @test mapping == invperm(perm)
    @test Wannier.match_kpoints(kpoints, kpoints) == 1:n
    @test_throws ErrorException Wannier.match_kpoints(kpoints, shifted[1:(n - 1)])
    @test_throws ErrorException Wannier.match_kpoints(
        [kpoints[1] + Wannier.Vec3(1.0e-3, 0, 0)], kpoints
    )
end

@testitem "snap_kpoints restores the exact mesh" begin
    using Wannier: Vec3
    kgrid = [7, 7, 1]
    exact = Wannier.uniform_kpoints(kgrid)
    # the eight decimals of a .nnkp
    printed = [Vec3(round.(k; digits = 8)) for k in exact]
    @test maximum(maximum(abs, k - e) for (k, e) in zip(printed, exact)) > 1.0e-9
    @test snap_kpoints(printed, kgrid) == exact
    # a point outside [0, 1) keeps its cell image
    @test snap_kpoints([Vec3(-0.14285714, 1.0, 0.0)], kgrid) == [Vec3(-1 / 7, 1.0, 0.0)]
    # a shifted mesh keeps the shift of its first point
    shifted = [k + Vec3(0.05, 0.0, 0.0) for k in printed]
    snapped = snap_kpoints(shifted, kgrid)
    @test snapped[1] == shifted[1]
    @test snapped[2] ≈ exact[2] + Vec3(0.05, 0.0, 0.0) atol = 1.0e-15
    @test_throws ArgumentError snap_kpoints([exact[1], Vec3(0.1, 0.0, 0.0)], kgrid)
    @test_throws ArgumentError snap_kpoints(Vec3{Float64}[], kgrid)
    # without the mesh, as for the IBZ points of a .isym (ten decimals)
    ibz = [Vec3(round.(k; digits = 10)) for k in exact[[1, 2, 10, 23]]]
    @test snap_kpoints(ibz) == exact[[1, 2, 10, 23]]
    @test snap_kpoints([Vec3(0.58333333, 0.0, 0.0)]) == [Vec3(7 / 12, 0.0, 0.0)]
    @test_throws ArgumentError snap_kpoints(Vec3{Float64}[])
end
