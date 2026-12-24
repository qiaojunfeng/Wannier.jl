@testitem "covariance_residual of observables and of operators at kpoints" begin
    using LinearAlgebra, Random
    using Wannier: Vec3
    using Wannier.AnalyticModels: QiHughesZhang, qhz_symops, qhz_basis_symmetry

    # the lattice Dirac model is symmetric under O_h × Θ exactly; its tb carries
    # no Wannier symmetry
    qhz = QiHughesZhang()
    tb = TightBindingModel(qhz)
    @test isnothing(tb.symmetry)
    symops = qhz_symops(Symbol("Pm-3m"))
    basis = qhz_basis_symmetry(qhz, symops)
    kpoints = [Vec3(0.137, -0.083, 0.219), Vec3(-0.071, 0.191, 0.043), Vec3(0.31, 0.27, -0.45)]

    # observable: band energies, the identity representation
    energies = covariance_residual(tb, BandEnergy(), symops, kpoints)
    @test size(energies.residual) == size(energies.target_norm) == (length(kpoints), length(symops))
    @test length(energies.source_norm) == length(kpoints)
    @test maximum(energies.residual) < 1.0e-12
    @test energies.target_norm ≈ repeat(energies.source_norm, 1, length(symops))

    # operator: the Hamiltonian in the basis of the two Kramers doublets
    operators = covariance_residual(tb, basis, kpoints)
    @test keys(operators) == (:hamiltonian,)
    @test size(operators.hamiltonian.residual) == (length(kpoints), length(symops))
    @test maximum(operators.hamiltonian.residual) < 1.0e-12

    # a random onsite term breaks every operation but the identity. The band
    # energies cannot see the operations that fix k (Θ times inversion), the
    # matrices can
    rng = MersenneTwister(1)
    perturbation = randn(rng, ComplexF64, 4, 4)
    perturbation = (perturbation + perturbation') / 10
    hoppings = Wannier.AnalyticModels.qhz_hoppings(qhz)
    hoppings[Vec3{Int}(0, 0, 0)] += perturbation
    broken = TightBindingModel(tb.crystal, tb.centers, hoppings)
    broken_energies = covariance_residual(broken, BandEnergy(), symops, kpoints)
    broken_operators = covariance_residual(broken, basis, kpoints)
    identity = findfirst(op -> op.W == I && !op.time_reversal, symops)
    others = setdiff(axes(broken_energies.residual, 2), identity)
    @test maximum(broken_energies.residual[:, identity]) < 1.0e-12
    @test maximum(broken_energies.residual[:, others]) > 1.0e-3
    @test maximum(broken_operators.hamiltonian.residual[:, identity]) < 1.0e-12
    @test minimum(broken_operators.hamiltonian.residual[:, others]) > 1.0e-3

    # band-resolved observables depend on the gauge of a degenerate group
    @test_throws ArgumentError covariance_residual(tb, BandVelocity(), symops, kpoints)
    @test_throws ArgumentError covariance_residual(
        tb, BerryCurvature(; formulation = WYSV06BandResolved()), symops, kpoints
    )
    @test_throws DimensionMismatch covariance_residual(tb, WannierSymmetry(basis, 1:2), kpoints)
end
