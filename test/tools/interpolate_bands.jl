@testitem "Tools.interpolate_bands reproduces the wannier90 band files" begin
    using Wannier.Datasets

    prefix = dataset"Si2_valence/outputs/MDRS/Si2_valence"
    out_prefix = joinpath(mktempdir(), "si")
    code = Wannier.Tools.main(
        [
            "interpolate-bands", prefix,
            "--win-file=$(dataset"Si2_valence/Si2_valence.win")", "--out-prefix=$out_prefix",
        ]
    )
    @test code == 0
    # the same path division as wannier90, and its energies to the 1e-6 eV of `band.dat`
    recip_lattice = reciprocal_lattice(read_w90_tb(prefix))
    kpath, E = read_w90_band(out_prefix, recip_lattice)
    kpath_ref, E_ref = read_w90_band(prefix, recip_lattice)
    @test kpoints(kpath) == kpoints(kpath_ref)
    @test maximum(abs, E - E_ref) < 1.0e-6

    # the same win file without its kpoint_path block
    win_file = joinpath(mktempdir(), "nopath.win")
    lines = readlines(dataset"Si2_valence/Si2_valence.win")
    first_line = findfirst(contains("begin kpoint_path"), lines)
    last_line = findfirst(contains("end kpoint_path"), lines)
    write(win_file, join(lines[setdiff(eachindex(lines), first_line:last_line)], "\n"))
    @test_throws "has no kpoint_path block" Wannier.Tools.interpolate_bands(
        prefix; win_file, out_prefix
    )
end
