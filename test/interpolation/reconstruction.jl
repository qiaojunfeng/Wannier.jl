@testitem "reconstructed interpolation matches the direct full mesh for a symmetrized model" setup = [FeSOC] begin
    # bcc Fe with spin-orbit coupling under its magnetic group (16 operations,
    # 8 antiunitary): every observable law is exercised on the closed SAWF
    # model, and the unsymmetrized gauges show the covariance residual
    using LinearAlgebra
    kgrid = [6, 6, 6]
    ibz = IrreducibleKpoints(tb_sawf, kgrid)
    @test n_kpoints(ibz) < prod(kgrid)
    kpoints_fbz = Wannier.uniform_kpoints(kgrid)

    fermi_energy = win["fermi_energy"]
    observables = (
        BandEnergy(),
        BandVelocity(),
        BerryCurvature(fermi_energy; formulation = LVTS12()),
        BerryCurvature(; formulation = WYSV06BandResolved()),
    )
    @test_throws ArgumentError interpolate(tb_sawf, observables, ibz)   # berry_curvature twice
    observables = observables[1:3]

    direct = interpolate(tb_sawf, observables, kpoints_fbz)
    reconstructed = interpolate(tb_sawf, observables, ibz)
    @test keys(reconstructed) == keys(direct)
    for name in keys(direct)
        @test size(reconstructed[name]) == size(direct[name])
    end
    @test maximum(abs, reconstructed.band_energy - direct.band_energy) < 1.0e-9
    @test maximum(abs, reconstructed.band_velocity - direct.band_velocity) < 1.0e-6
    @test maximum(abs, reconstructed.berry_curvature - direct.berry_curvature) < 1.0e-6
    @test maximum(abs, direct.berry_curvature) > 1   # the comparison is not trivial

    # the band-resolved curvature is reconstructed band by band
    resolved = BerryCurvature(; formulation = WYSV06BandResolved())
    direct_resolved = interpolate(tb_sawf, resolved, kpoints_fbz).berry_curvature
    reconstructed_resolved = interpolate(tb_sawf, resolved, ibz).berry_curvature
    # large near degeneracies, where its scale sets the roundoff
    @test isapprox(reconstructed_resolved, direct_resolved; rtol = 1.0e-8)

    # unsymmetrized gauges: the reconstructed and direct evaluations differ by the
    # covariance residual, tiny for the raw SAWF gauge, O(1) for the MLWF
    for (tb, bound) in ((tb_raw, 1.0e-2), (tb_recon, 1.0))
        direct_tb = interpolate(tb, observables, kpoints_fbz)
        reconstructed_tb = interpolate(tb, observables, IrreducibleKpoints(kgrid, ibz.symops))
        mismatch = maximum(abs, reconstructed_tb.berry_curvature - direct_tb.berry_curvature)
        @test mismatch < bound
        tb === tb_recon && @test mismatch > 1.0e-2
    end
end

@testitem "reconstruction applies the transformation law of each observable" begin
    # a synthetic result on one irreducible kpoint whose orbit is the mesh
    # under a four-fold rotation and an antiunitary operation
    using LinearAlgebra
    using WannierIO: SymOp
    using Wannier: Vec3, Mat3, SMatrix
    lattice = Matrix(2.5I, 3, 3)   # cubic, so fractional and Cartesian rotations agree
    C2z = Mat3{Int}([-1 0 0; 0 -1 0; 0 0 1])
    E = Mat3{Int}(I)
    u = SMatrix{2, 2, ComplexF64}(I)
    # the magnetic group {E, C2z, T, C2z T}; k ↦ Wk k, negated when antiunitary
    symops = [
        SymOp("E", E, Vec3(0.0, 0, 0), E, false, u, 1, 1),
        SymOp("C2z", C2z, Vec3(0.0, 0, 0), C2z, false, u, 2, 2),
        SymOp("T", E, Vec3(0.0, 0, 0), E, true, u, 3, 3),
        SymOp("C2z T", C2z, Vec3(0.0, 0, 0), C2z, true, u, 4, 4),
    ]
    kgrid = [4, 4, 4]
    ibz = IrreducibleKpoints(kgrid, symops)
    kpoints_fbz = Wannier.uniform_kpoints(kgrid)
    # k = (1/4, 0, 1/4) has the four distinct images
    # (1/4, 0, 1/4), (3/4, 0, 1/4), (3/4, 0, 3/4), (1/4, 0, 3/4)
    iki = findfirst(==(Vec3(0.25, 0, 0.25)), ibz.kpoints)
    @test !isnothing(iki)
    @test ibz.weights[iki] == 4 / prod(kgrid)
    images = Dict(ig => findfirst(==((iki, ig)), ibz.fbz2ibz) for ig in 1:4)
    @test kpoints_fbz[images[2]] ≈ Vec3(0.75, 0, 0.25)
    @test kpoints_fbz[images[3]] ≈ Vec3(0.75, 0, 0.75)
    @test kpoints_fbz[images[4]] ≈ Vec3(0.25, 0, 0.75)
    R = Float64.(C2z)

    scalar = rand(5, n_kpoints(ibz))
    reconstructed = Wannier._reconstruct_result(scalar, Wannier._result_law(BandEnergy()), ibz, lattice)
    @test size(reconstructed) == (5, prod(kgrid))
    for ig in 1:4
        @test reconstructed[:, images[ig]] == scalar[:, iki]
    end

    # a time-odd polar vector: rotated by R, negated by time reversal
    vector = rand(3, 5, n_kpoints(ibz))
    reconstructed = Wannier._reconstruct_result(vector, Wannier._result_law(BandVelocity()), ibz, lattice)
    @test reconstructed[:, :, images[2]] ≈ R * vector[:, :, iki]
    @test reconstructed[:, :, images[3]] ≈ -vector[:, :, iki]
    @test reconstructed[:, :, images[4]] ≈ -R * vector[:, :, iki]

    # a time-odd axial vector: C2z is proper, so the same here
    reconstructed = Wannier._reconstruct_result(vector, Wannier._result_law(SpinExpectation()), ibz, lattice)
    @test reconstructed[:, :, images[4]] ≈ -R * vector[:, :, iki]
    @test_throws ArgumentError Wannier._result_law(SpinExpectation([0, 0, 1]))

    # the time-odd rank-two tensors of Berry curvature and orbital magnetization
    tensor = rand(3, 3, n_kpoints(ibz))
    law = Wannier._result_law(OrbitalMagnetization(0.0))
    @test law == Wannier._result_law(BerryCurvature(0.0))
    reconstructed = Wannier._reconstruct_result(tensor, law, ibz, lattice)
    @test reconstructed[:, :, images[2]] ≈ R * tensor[:, :, iki] * R'
    @test reconstructed[:, :, images[3]] ≈ -tensor[:, :, iki]
    @test reconstructed[:, :, images[4]] ≈ -R * tensor[:, :, iki] * R'

    @test_throws DimensionMismatch Wannier._reconstruct_result(rand(3, 2), law, ibz, lattice)
    @test_throws DimensionMismatch Wannier._reconstruct_result(rand(2, n_kpoints(ibz)), law, ibz, lattice)
end
