"""
    $(SIGNATURES)

Interpolate the bands along the band path of the win file.

Interpolate the band structure of the tight-binding model in `prefix_tb.dat`
(and `prefix_wsvec.dat` when present) along the band path of the win file
(its `kpoint_path` or `explicit_kpath` block), and write the wannier90 files `out_prefix_band.dat`,
`out_prefix_band.kpt` and `out_prefix_band.labelinfo.dat`. Returns the
[`BandStructure`](@ref), as the method on a `TightBindingModel` and a
`KPath` does.

The path is that of the `band-kpath` command.

# Keyword Arguments
- `win_file`: the win file holding the band path. Default is `prefix.win`.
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
