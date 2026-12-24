@testitem "Tools.spread of the amn and of a u.mat gauge" begin
    using Wannier.Datasets

    quiet(f) = redirect_stdout(f, devnull)
    prefix = dataset"Si2_valence/Si2_valence"
    model = read_w90(prefix)
    out = joinpath(mktempdir(), "si")

    # without a gauge file, the initial gauge of the amn
    @test quiet(() -> spread(prefix)).Ω ≈ spread(model).Ω
    U = quiet(() -> localize(prefix; out_prefix = out, max_iter = 20))
    @test quiet(() -> spread(prefix, "$(out)_u.mat")).Ω ≈ spread(model, U).Ω
    @test quiet(() -> Wannier.Tools.main(["spread", prefix, "$(out)_u.mat"])) == 0

    # a gauge of another mesh is refused
    write_u_mat("$(out)_wrong_u.mat", U[:, :, 1:2], kpoints(model)[1:2])
    @test_throws "holds a 4 × 4 × 2 gauge, not one on the full mesh" spread(prefix, "$(out)_wrong_u.mat")
end
