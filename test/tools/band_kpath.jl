@testitem "band_kpath writes the band.kpt of wannier90" begin
    using Wannier.Datasets

    directory = mktempdir()
    prefix = joinpath(directory, "si")
    cp(dataset"Si2_valence/Si2_valence.win", "$prefix.win")
    out = joinpath(directory, "out")
    @test Wannier.Tools.main(["band-kpath", prefix, "--out-prefix=$out"]) == 0

    # the kpoints and labels wannier90 wrote for the same win
    reference = dataset"Si2_valence/outputs/MDRS/Si2_valence"
    kpt, kpt_ref = WannierIO.read_w90_band_kpt("$(out)_band.kpt"), WannierIO.read_w90_band_kpt("$(reference)_band.kpt")
    @test kpt.kpoints == kpt_ref.kpoints
    @test kpt.kweights == kpt_ref.kweights
    kpath = Wannier.Tools.band_kpath(prefix; out_prefix = out)
    @test length(kpoints(kpath)) == 511

    # the same kpoints as the band structure interpolates
    bands = redirect_stdout(devnull) do
        band_structure(reference; win_file = "$prefix.win", out_prefix = joinpath(directory, "bands"))
    end
    @test bands.kpoints ≈ kpoints(kpath)
end
