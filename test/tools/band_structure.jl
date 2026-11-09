@testitem "band_structure of a tb.dat reproduces the wannier90 band files" begin
    using Wannier.Datasets

    prefix = dataset"Si2_valence/outputs/MDRS/Si2_valence"
    out_prefix = joinpath(mktempdir(), "si")
    code = Wannier.Tools.main(
        [
            "band-structure", prefix,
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
    @test_throws "neither a kpoint_path nor an explicit_kpath" band_structure(
        prefix; win_file, out_prefix
    )

    # the same path as an explicit_kpath block (as aiida writes the win), labeled by
    # explicit_kpath_labels: the same kpoints, labels and energies
    kpath_win = Wannier.Tools._win_kpath(dataset"Si2_valence/Si2_valence.win")
    corners = [(l, v) for sp in kpath_win.subpaths for (l, v) in zip(sp.labels, sp.vertices) if !isempty(l)]
    explicit = vcat(
        lines[setdiff(eachindex(lines), first_line:last_line)],
        "begin explicit_kpath", [join(string.(k), " ") for k in kpoints(kpath_win)], "end explicit_kpath",
        "begin explicit_kpath_labels", [join([l; string.(v)], " ") for (l, v) in corners], "end explicit_kpath_labels",
    )
    write(win_file, join(explicit, "\n"))
    explicit_prefix = joinpath(mktempdir(), "explicit")
    redirect_stdout(devnull) do
        band_structure(prefix; win_file, out_prefix = explicit_prefix)
    end
    kpath_explicit, E_explicit = read_w90_band(explicit_prefix, recip_lattice)
    @test kpoints(kpath_explicit) == kpoints(kpath)
    @test E_explicit == E
    labels(path) = [l for sp in path.subpaths for l in sp.labels if !isempty(l)]
    @test labels(kpath_explicit) == labels(kpath)
end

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
