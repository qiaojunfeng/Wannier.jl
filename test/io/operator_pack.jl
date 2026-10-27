@testitem "OperatorPack of a TightBindingModel" begin
    using Wannier.Datasets

    tb = read_w90_tb(dataset"Si2_valence/outputs/MDRS/Si2_valence")
    pack = OperatorPack(tb)

    @test pack isa WannierIO.OperatorPack
    @test collect(keys(pack.operators)) == ["hamiltonian", "berry_connection"]
    @test pack.lattice == real_lattice(tb)
    @test pack.Rvectors == tb.Rspace.vectors
    @test pack.operators["hamiltonian"] == tb.operators.hamiltonian.coefficients
    # the component axis of a vector operator is kept
    @test size(pack.operators["berry_connection"]) == (4, 4, 3, n_Rvectors(tb))
    @test pack.operators["berry_connection"] == tb.operators.berry_connection.coefficients
end

@testitem "TightBindingModel of an OperatorPack" begin
    using Wannier.Datasets

    tb = read_w90_tb(dataset"Si2_valence/outputs/MDRS/Si2_valence")
    # through the sparse storage format of `write_operator`, losslessly
    lossless = WannierIO.SparseOption(; atol = 0.0, value_type = ComplexF64)
    pack = densify(sparsify(OperatorPack(tb), lossless))
    tb2 = TightBindingModel(pack)

    @test tb2.Rspace.vectors == tb.Rspace.vectors
    @test real_lattice(tb2) == real_lattice(tb)
    # the centers are inferred from the Berry connection, as for tb.dat
    @test tb2.centers ≈ tb.centers
    for name in (:hamiltonian, :berry_connection)
        operator, operator2 = tb.operators[name], tb2.operators[name]
        @test operator2.coefficients == operator.coefficients
        @test operator2.law == operator.law
        @test operator2.hermitian == operator.hermitian
    end

    # a reduced-precision pack is promoted to Float64
    tb32 = TightBindingModel(densify(sparsify(OperatorPack(tb))))
    @test eltype(tb32.operators.hamiltonian.coefficients) == ComplexF64
    @test maximum(abs, tb32.operators.hamiltonian.coefficients - tb.operators.hamiltonian.coefficients) < 2.0e-6

    # explicit centers and crystal
    centers = [Vec3(0.0, 0.0, 0.0) for _ in 1:4]
    crystal = Crystal(real_lattice(tb), [Vec3(0.0, 0.0, 0.0)], ["Si"])
    tb3 = TightBindingModel(pack; fractional_centers = centers, crystal)
    @test tb3.centers == centers
    @test tb3.crystal.atom_labels == ["Si"]
end

@testitem "TightBindingModel of an OperatorPack with spin" begin
    using Wannier.Datasets

    tb = Wannier.read_w90_tb_chk_spn(
        dataset"Fe_soc_coarse/outputs/Fe";
        chk = dataset"Fe_soc_coarse/outputs/Fe.chk",
        spn = dataset"Fe_soc_coarse/Fe.spn",
    )
    tb2 = TightBindingModel(OperatorPack(tb))
    @test keys(tb2.operators) == (:hamiltonian, :berry_connection, :spin)
    @test tb2.operators.spin.coefficients == tb.operators.spin.coefficients
    @test tb2.operators.spin.law == tb.operators.spin.law

    kpoints = [Vec3(0.13, 0.21, -0.07), Vec3(-0.19, 0.04, 0.31)]
    spin = interpolate(tb, SpinExpectation(), kpoints).spin_expectation
    spin2 = interpolate(tb2, SpinExpectation(), kpoints).spin_expectation
    @test spin2 ≈ spin
end

@testitem "TightBindingModel of an OperatorPack: errors" begin
    using OrderedCollections: OrderedDict

    lattice = [1.0 0 0; 0 1 0; 0 0 1]
    Rvectors = [Vec3(0, 0, 0)]
    H = zeros(ComplexF64, 1, 1, 1)
    build(operators) = OperatorPack("test", lattice, Rvectors, OrderedDict(operators...))

    # unknown operator name: its law is unknown
    @test_throws ArgumentError TightBindingModel(
        build(["hamiltonian" => H, "my_operator" => H]); fractional_centers = [Vec3(0.0, 0, 0)]
    )
    # a pack needs a Hamiltonian
    @test_throws ArgumentError TightBindingModel(
        build(["spin" => zeros(ComplexF64, 1, 1, 3, 1)]); fractional_centers = [Vec3(0.0, 0, 0)]
    )
    # centers cannot be inferred without a Berry connection
    @test_throws ArgumentError TightBindingModel(build(["hamiltonian" => H]))
    tb = TightBindingModel(build(["hamiltonian" => H]); fractional_centers = [Vec3(0.0, 0, 0)])
    @test keys(tb.operators) == (:hamiltonian,)
end
