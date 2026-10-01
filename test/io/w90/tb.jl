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
