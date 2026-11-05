export band_kpath

"""
    $(SIGNATURES)

Interpolate the bands along the `kpoint_path` of the win file.

Interpolate the band structure of the tight-binding model in `prefix_tb.dat`
(and `prefix_wsvec.dat` when present) along the `kpoint_path` block of the
win file, and write the wannier90 files `out_prefix_band.dat`,
`out_prefix_band.kpt` and `out_prefix_band.labelinfo.dat`. Returns the
[`BandStructure`](@ref), as the method on a `TightBindingModel` and a
`KPath` does.

The path is that of the `band-kpath` command, divided as in wannier90.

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
    kpath = _win_kpath(win_file)
    bands = band_structure(read_w90_tb(prefix), kpath)
    write_w90_band(out_prefix, kpath, bands.band_energy)
    return bands
end

"""
    $(SIGNATURES)

Write the kpoints of the win `kpoint_path`, for pw.x.

Write the kpoints along the `kpoint_path` block of `prefix.win` to
`out_prefix_band.kpt`, with the labels in `out_prefix_band.labelinfo.dat`,
as wannier90 writes them, and return the `KPath`. The kpt file is the number
of kpoints followed by one `k1 k2 k3 weight` line per kpoint, in fractional
coordinates, which is the block that follows `K_POINTS crystal` in the input
of a pw.x `bands` calculation. The DFT bands on these kpoints then compare
point by point with those of the `band-structure` command, which interpolates
on the same path.

The path is divided as in wannier90: its first segment gets
`bands_num_points` intervals (100 when the win file does not set it), and
every other segment the same spacing.

# Keyword Arguments
- `out_prefix`: prefix of the output files. Default is `wjl`, so that the
    wannier90 band files of `prefix` are not overwritten.
"""
@command function band_kpath(prefix::AbstractString; out_prefix::AbstractString = "wjl")
    kpath = _win_kpath("$prefix.win")
    WannierIO.write_w90_band_kpt_labelinfo(out_prefix, kpath)
    return kpath
end

# The band path of the `kpoint_path` block of `win_file`, divided as in wannier90
function _win_kpath(win_file::AbstractString)
    win = read_win(win_file)
    haskey(win, "kpoint_path") ||
        throw(ArgumentError("$win_file has no kpoint_path block"))
    return KPath(
        reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"];
        n_points_first_segment = get(win, "bands_num_points", 100),
    )
end
