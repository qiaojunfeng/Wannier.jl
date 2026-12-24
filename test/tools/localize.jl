@testitem "Tools.localize writes the whole gauge to one u.mat" begin
    using Wannier.Datasets

    # isolated
    prefix = dataset"Si2_valence/Si2_valence"
    out = joinpath(mktempdir(), "si")
    code = redirect_stdout(devnull) do
        Wannier.Tools.main(["localize", prefix, "--out-prefix=$out", "--max-iter=20"])
    end
    @test code == 0
    model = read_w90(prefix)
    U_ref = redirect_stdout(() -> localize(model; max_iter = 20), devnull)
    # 16 decimals keep the Float64 gauges
    @test maximum(abs, read_u_mat("$(out)_u.mat").U - U_ref) < 1.0e-12

    # entangled: the same single file, n_bands × n_wann in DFT band order
    prefix = dataset"graphene_coarse/graphene"
    out = joinpath(mktempdir(), "graphene")
    U = redirect_stdout(devnull) do
        localize(prefix; out_prefix = out, max_iter = 20)
    end
    model = read_w90(prefix)
    U_read = read_u_mat("$(out)_u.mat").U
    @test size(U_read) == (n_bands(model), n_wannier(model), n_kpoints(model))
    @test maximum(abs, U_read - U) < 1.0e-12
    @test !isfile("$(out)_u_dis.mat")

    # symmetric: the gauge of the irreducible kpoints, in its own file
    prefix = dataset"graphene_sawf/graphene_sawf"
    out = joinpath(mktempdir(), "graphene")
    code = redirect_stdout(devnull) do
        Wannier.Tools.main(["localize", prefix, "--symmetric", "--out-prefix=$out", "--max-iter=20"])
    end
    @test code == 0
    sm = read_w90_ibz(prefix)
    U_ibz = read_u_mat("$(out)_u_ibz.mat")
    @test size(U_ibz.U) == (n_bands(sm), n_wannier(sm), n_kpoints(sm))
    @test all(isapprox.(U_ibz.kpoints, kpoints(sm); atol = 1.0e-10))
    @test !isfile("$(out)_u.mat")
end
