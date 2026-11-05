"""
    $(SIGNATURES)

Interpolate the bands along the `kpoint_path` of the win file.

Interpolate the band structure of the tight-binding model in `prefix_tb.dat`
(and `prefix_wsvec.dat` when present) along the `kpoint_path` block of the
win file, and write the wannier90 files `out_prefix_band.dat`,
`out_prefix_band.kpt` and `out_prefix_band.labelinfo.dat`. Returns the
[`BandStructure`](@ref), as the method on a `TightBindingModel` and a
`KPath` does.

The path is divided as in wannier90: its first segment gets
`bands_num_points` intervals (100 when the win file does not set it), and
every other segment the same spacing.

# Keyword Arguments
- `win_file`: the win file holding the `kpoint_path` block. Default is
    `prefix.win`.
- `out_prefix`: prefix of the output files. Default is `wjl`, so that the
    wannier90 band files of `prefix` are not overwritten.
"""
@command function Wannier.band_structure(
        prefix::AbstractString;
        win_file::AbstractString = "$prefix.win",
        out_prefix::AbstractString = "wjl",
    )
    win = read_win(win_file)
    haskey(win, "kpoint_path") ||
        throw(ArgumentError("$win_file has no kpoint_path block"))
    tb = read_w90_tb(prefix)
    kpath = KPath(
        reciprocal_lattice(tb), win["kpoint_path"];
        n_points_first_segment = get(win, "bands_num_points", 100),
    )
    bands = band_structure(tb, kpath)
    write_w90_band(out_prefix, kpath, bands.band_energy)
    return bands
end
