@testitem "Tools.generate_nnkp of a win, as wannier90 -pp writes it" begin
    using Wannier.Datasets

    prefix = joinpath(mktempdir(), "Si2")
    cp(dataset"Si2_hse/Si2.win", "$prefix.win")
    @test Wannier.Tools.main(["nnkp", prefix]) == 0
    nnkp, nnkp_ref = read_nnkp("$prefix.nnkp"), read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    @test nnkp.kpb_k == nnkp_ref.kpb_k
    @test nnkp.kpb_G == nnkp_ref.kpb_G
    @test nnkp.exclude_bands == nnkp_ref.exclude_bands

    # the 6 cubic neighbors of remix-manifolds, under another prefix
    @test Wannier.Tools.main(["nnkp", prefix, "--stencil=cubic", "--out-prefix=$(prefix)_cubic"]) == 0
    @test size(read_nnkp("$(prefix)_cubic.nnkp").kpb_k, 1) == 6

    @test_throws "unknown stencil \"bogus\"" generate_nnkp(prefix; stencil = "bogus")
end
