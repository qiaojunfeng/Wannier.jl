@testmodule RealspaceEnv begin
    # This code runs once and the module is cached
    using Wannier
    using Wannier.Datasets

    model = read_w90(dataset"Si2_coarse/Si2"; chk = dataset"Si2_coarse/outputs/Si2.chk")
    unkdir = dataset"Si2_coarse"
end

@testitem "realspace xsf" setup = [RealspaceEnv] begin
    using Printf
    outdir = mktempdir(; cleanup = true)
    outseedname = joinpath(outdir, "wjl")

    write_realspace_wf(outseedname, RealspaceEnv.model; n_supercells = 3, RealspaceEnv.unkdir)

    for i in 1:n_wannier(RealspaceEnv.model)
        outxsf = read_xsf(joinpath(outdir, @sprintf("wjl_%05d.xsf", i)))
        refxsf = read_xsf(
            joinpath(RealspaceEnv.unkdir, "outputs", @sprintf("Si2_%05d.xsf", i))
        )

        @test all(isapprox.(outxsf.W, refxsf.W; atol = 1.0e-4))
        @test isapprox(outxsf.atom_positions, refxsf.atom_positions; atol = 1.0e-5)
        # refxsf.atom_labels = ["si", "si"], written by wannier90
        @test parse.(Int, outxsf.atom_labels) == CrystalBase.atomic_number(titlecase.(refxsf.atom_labels))
        @test isapprox(outxsf.convvec, refxsf.convvec; atol = 1.0e-5)
        @test isapprox(outxsf.primvec, refxsf.primvec; atol = 1.0e-5)
        @test isapprox(RealSpaceGrid(outxsf).X, RealSpaceGrid(refxsf).X; atol = 1.0e-5)
        @test isapprox(RealSpaceGrid(outxsf).Y, RealSpaceGrid(refxsf).Y; atol = 1.0e-5)
        @test isapprox(RealSpaceGrid(outxsf).Z, RealSpaceGrid(refxsf).Z; atol = 1.0e-5)
        @test isapprox(RealSpaceGrid(outxsf).basis, RealSpaceGrid(refxsf).basis; atol = 1.0e-5)
    end
end

@testitem "wannier function" begin
    using LinearAlgebra
    using Wannier: WannierFunction, Vec3, SVector
    x_range = -1:0.01:1
    y_range = -1:0.01:1
    z_range = -1:0.01:1

    wfc_grid = [Vec3(x, y, z) for x in x_range, y in y_range, z in z_range]

    px_orb = normalize(
        Wannier.WannierFunction(
            wfc_grid, [SVector(((p[1] + 0im) * ℯ^(-norm(p)^2))) for p in wfc_grid]
        ),
    )

    px_orb2 = px_orb'
    LinearAlgebra.adjoint!(px_orb2, px_orb2)

    @test values(px_orb2) == values(px_orb)

    @test norm(px_orb) ≈ norm(px_orb2) ≈ 1.0

    py_orb = normalize(
        WannierFunction(
            wfc_grid, [SVector(((p[2] + 0im) * ℯ^(-norm(p)^2))) for p in wfc_grid]
        ),
    )

    pz_orb = normalize(
        WannierFunction(
            wfc_grid, [SVector(((p[3] + 0im) * ℯ^(-norm(p)^2))) for p in wfc_grid]
        ),
    )

    @test dot(px_orb, py_orb) <= 1.0e-15
    @test dot(px_orb, px_orb) ≈ 1.0

    Lx = zeros(ComplexF64, 3, 3)
    Ly = zeros(ComplexF64, 3, 3)
    Lz = zeros(ComplexF64, 3, 3)
    for (i1, p1) in enumerate((px_orb, py_orb, pz_orb)),
            (i2, p2) in enumerate((px_orb, py_orb, pz_orb))

        Lx[i1, i2], Ly[i1, i2], Lz[i1, i2] = Wannier.calc_angmom(p1, p2, zero(Vec3))
    end

    @test norm(sum(Lx .- [0 0 0; 0 0 -im; 0 im 0])) < 1.0e-4
    @test norm(sum(Ly .- [0 0 im; 0 0 0; -im 0 0])) < 1.0e-4
    @test norm(sum(Lz .- [0 -im 0; im 0 0; 0 0 0])) < 1.0e-4

    px_orb_up = normalize(
        WannierFunction(
            wfc_grid,
            [SVector((p[1] + 0im, zero(ComplexF64)) .* ℯ^(-norm(p)^2)) for p in wfc_grid],
        ),
    )
    px_orb_dn = normalize(
        WannierFunction(
            wfc_grid,
            [SVector((zero(ComplexF64), p[1] + 0im) .* ℯ^(-norm(p)^2)) for p in wfc_grid],
        ),
    )

    @test dot(px_orb_dn, px_orb_up) ≈ 0.0
    @test Wannier.calc_spin(px_orb_up, px_orb_up) ≈
        Vec3(0.0 + 0im, 0.0 + 0.0im, 0.5 + 0.0im)

    @test norm(Wannier.calc_dipole(px_orb, py_orb)) < 1.0e-17
    @test norm(Wannier.calc_dipole(px_orb_up, px_orb_dn)) < 1.0e-17
end
