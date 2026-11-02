@testitem "Tools.extract_bands keeps the bands of mmn, eig and UNK" begin
    using Wannier.Datasets

    prefix = dataset"MoS2/MoS2"
    out_dir = mktempdir()
    code = redirect_stdout(devnull) do
        Wannier.Tools.main(["extract-bands", prefix, "2:3,7", "--out-dir=$out_dir", "--unk"])
    end
    @test code == 0
    keep_bands = [2, 3, 7]

    E, E_ref = read_eig(joinpath(out_dir, "MoS2.eig")), read_eig("$prefix.eig")
    @test E == E_ref[keep_bands, :]
    mmn, mmn_ref = read_mmn(joinpath(out_dir, "MoS2.mmn")), read_mmn("$prefix.mmn")
    @test mmn.M == mmn_ref.M[keep_bands, keep_bands, :, :]
    @test mmn.kpb_k == mmn_ref.kpb_k && mmn.kpb_G == mmn_ref.kpb_G

    ik, Ψ = read_unk(joinpath(out_dir, "UNK00001.1"))
    ik_ref, Ψ_ref = read_unk(joinpath(dirname(prefix), "UNK00001.1"))
    @test ik == ik_ref == 1
    @test Ψ == Ψ_ref[:, :, :, keep_bands, :]

    # the file and Model methods keep the same bands
    model_full = read_w90(prefix)
    model = extract_bands(model_full, keep_bands, 1:3)
    @test model.eigenvalues == E
    # the Model holds the overlaps in the b order of its stencil, not of the mmn
    @test model.overlaps == model_full.overlaps[keep_bands, keep_bands, :, :]
    @test n_wannier(model) == 3
end
