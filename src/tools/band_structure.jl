export band_kpath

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

"""
    $(SIGNATURES)

Write the kpoints of the win band path, for pw.x.

Write the kpoints along the band path of `prefix.win` to
`out_prefix_band.kpt`, with the labels in `out_prefix_band.labelinfo.dat`,
as wannier90 writes them, and return the `KPath`. The kpt file is the number
of kpoints followed by one `k1 k2 k3 weight` line per kpoint, in fractional
coordinates, which is the block that follows `K_POINTS crystal` in the input
of a pw.x `bands` calculation. The DFT bands on these kpoints then compare
point by point with those of the `band-structure` command, which interpolates
on the same path.

A `kpoint_path` block is divided as in wannier90: its first segment gets
`bands_num_points` intervals (100 when the win file does not set it), and
every other segment the same spacing. Without one, the path is the
`explicit_kpath` block of wannier90 (as aiida writes it), point by point,
labeled by its `explicit_kpath_labels`: each label goes to the first
matching point after the previous label, so that labels on consecutive
points mark a jump of the path.

# Keyword Arguments
- `out_prefix`: prefix of the output files. Default is `wjl`, so that the
    wannier90 band files of `prefix` are not overwritten.
"""
@command function band_kpath(prefix::AbstractString; out_prefix::AbstractString = "wjl")
    kpath = _win_kpath("$prefix.win")
    WannierIO.write_w90_band_kpt_labelinfo(out_prefix, kpath)
    return kpath
end

# The band path of `win_file`: its `kpoint_path` block, divided as in wannier90,
# or its `explicit_kpath` block verbatim, labeled by `explicit_kpath_labels`
function _win_kpath(win_file::AbstractString)
    win = read_win(win_file)
    recip_lattice = reciprocal_lattice(win["unit_cell_cart"])
    haskey(win, "kpoint_path") && return KPath(
        recip_lattice, win["kpoint_path"];
        n_points_first_segment = get(win, "bands_num_points", 100),
    )
    points = get(win, "explicit_kpath", nothing)
    (isnothing(points) || isempty(points)) && throw(
        ArgumentError("$win_file has neither a kpoint_path nor an explicit_kpath block")
    )
    return _explicit_kpath(recip_lattice, points, get(win, "explicit_kpath_labels", Pair[]))
end

# The verbatim path of the `points`, with each `label => kpoint` of `labels` at the
# first matching point after the previous label (labels on consecutive points mark
# a jump of the path, as in the band.labelinfo.dat of wannier90)
function _explicit_kpath(recip_lattice, points, labels; atol::Real = 1.0e-6)
    indices, next = Int[], 1
    for (label, kpoint) in labels
        i = findnext(p -> isapprox(p, kpoint; atol), points, next)
        isnothing(i) && throw(
            ArgumentError("the explicit_kpath_labels point $label $kpoint is not on the explicit_kpath after the previous label")
        )
        push!(indices, i)
        next = i + 1
    end
    return KPath(recip_lattice, points, indices, first.(labels))
end
