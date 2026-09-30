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

@testitem "no methods on WannierIO functions over foreign types" begin
    # loading Wannier must not change what these WannierIO calls do
    @test !hasmethod(WannierIO.read_nnkp, Tuple{String, Nothing})
    @test !hasmethod(WannierIO.read_nnkp, Tuple{String, Vector{Float64}})
    @test !hasmethod(
        WannierIO.write_mmn,
        Tuple{String, Array{ComplexF64, 4}, Matrix{Int}, Matrix{Wannier.Vec3{Int}}},
    )
end

@testitem "read_w90_tb WS" begin
    using Wannier.Datasets
    model = read_w90_tb(dataset"Si2_valence/outputs/WS/Si2_valence")

    # just some simple tests
    R1 = Vec3(-4, 0, 2)
    R1_index = model.real_space.vector_index[R1]
    n_degen_R1 = 3
    H111 = 0.80451304e-3 + im * 0.16092791e-8
    @test model.operators.hamiltonian.coefficients[1, 1, R1_index] ≈
        H111 / n_degen_R1

    Rend = Vec3(4, 0, -2)
    @test haskey(model.real_space.vector_index, Rend)
    P111end = [0.67881607 + 0.0im, -0.67881621 + 0.0im, -0.67881622 + 0.0im]
    origin_index = model.real_space.vector_index[Vec3(0, 0, 0)]
    @test model.operators.berry_connection.coefficients[1, 1, :, origin_index] ≈
        P111end
end

@testitem "read_w90_tb MDRS" begin
    using Wannier.Datasets
    model = read_w90_tb(dataset"Si2_valence/outputs/MDRS/Si2_valence")

    R1 = Vec3(-4, 0, 2)
    R1_index = model.real_space.vector_index[R1]
    H111 = 0.0002681719333333333 + 5.364264333333333e-10im
    @test model.operators.hamiltonian.coefficients[1, 1, R1_index] ≈ H111
    P11_origin = ComplexF64[0.67881607 + 0.0im, -0.67881621 + 0.0im, -0.67881622 + 0.0im]
    origin_index = model.real_space.vector_index[Vec3(0, 0, 0)]
    @test model.operators.berry_connection.coefficients[1, 1, :, origin_index] ≈
        P11_origin
end

@testitem "write_w90_tb" begin
    using Wannier.Datasets
    model = read_w90_tb(dataset"Si2_valence/outputs/MDRS/Si2_valence")

    outdir = mktempdir(; cleanup = true)
    outprefix = joinpath(outdir, "Si2_valence")
    write_w90_tb(outprefix, model)

    model2 = read_w90_tb(outprefix)
    @test model.real_space.vectors == model2.real_space.vectors
    @test model.basis.fractional_centers ≈ model2.basis.fractional_centers
    @test model.operators.hamiltonian.coefficients ≈
        model2.operators.hamiltonian.coefficients
    @test model.operators.berry_connection.coefficients ≈
        model2.operators.berry_connection.coefficients
end

@testitem "read_w90_hr WS" begin
    using Wannier.Datasets
    reference = read_w90_tb(dataset"Si2_valence/outputs/WS/Si2_valence")
    model = read_w90_hr(
        dataset"Si2_valence/outputs/WS/Si2_valence",
        real_lattice(reference);
        fractional_centers = reference.basis.fractional_centers,
    )
    kpoints = [Vec3(0.13, 0.21, -0.07), Vec3(-0.19, 0.04, 0.31)]
    energy = interpolate(model, BandEnergy(), kpoints).band_energy
    reference_energy = interpolate(
        reference, BandEnergy(), kpoints
    ).band_energy
    @test maximum(abs, energy - reference_energy) < 5.0e-5
end

@testitem "read_w90_hr MDRS" begin
    using Wannier.Datasets
    reference = read_w90_tb(dataset"Si2_valence/outputs/MDRS/Si2_valence")
    model = read_w90_hr(
        dataset"Si2_valence/outputs/MDRS/Si2_valence",
        real_lattice(reference);
        fractional_centers = reference.basis.fractional_centers,
    )
    kpoints = [Vec3(0.13, 0.21, -0.07), Vec3(-0.19, 0.04, 0.31)]
    energy = interpolate(model, BandEnergy(), kpoints).band_energy
    reference_energy = interpolate(
        reference, BandEnergy(), kpoints
    ).band_energy
    @test maximum(abs, energy - reference_energy) < 5.0e-5
end

@testitem "write_w90_hr" begin
    using Wannier.Datasets
    reference = read_w90_tb(dataset"Si2_valence/outputs/MDRS/Si2_valence")

    outdir = mktempdir(; cleanup = true)
    outprefix = joinpath(outdir, "Si2_valence")
    write_w90_hr(outprefix, reference)

    model = read_w90_hr(
        outprefix,
        real_lattice(reference);
        fractional_centers = reference.basis.fractional_centers,
    )
    @test model.real_space.vectors == reference.real_space.vectors
    @test maximum(
        abs,
        reference.operators.hamiltonian.coefficients -
            model.operators.hamiltonian.coefficients,
    ) < 1.0e-6
end

@testitem "read_w90_tb_chk_spn" begin
    using Wannier.Datasets

    model = Wannier.read_w90_tb_chk_spn(
        dataset"Fe_soc_coarse/outputs/Fe";
        chk = dataset"Fe_soc_coarse/outputs/Fe.chk",
        spn = dataset"Fe_soc_coarse/Fe.spn",
    )

    source_model = read_w90(
        dataset"Fe_soc_coarse/Fe";
        chk = dataset"Fe_soc_coarse/outputs/Fe.chk",
    )
    reference = TightBindingModel(
        source_model;
        operators = (;
            spin = BlochOperator(read_spn(dataset"Fe_soc_coarse/Fe.spn")),
        ),
        real_space = MinimumDistance(),
    )
    kpoints = [Vec3(0.13, 0.21, -0.07), Vec3(-0.19, 0.04, 0.31)]
    spin = interpolate(model, SpinExpectation(), kpoints).spin_expectation
    reference_spin = interpolate(
        reference, SpinExpectation(), kpoints
    ).spin_expectation
    @test maximum(abs, spin - reference_spin) < 5.0e-7
end
