export BandStructure, band_structure

"""
Band energies and plotting coordinates along a labeled reciprocal-space path,
as returned by [`band_structure`](@ref).

# Fields
$(FIELDS)
"""
struct BandStructure{T <: Real, K <: AbstractVector, E <: AbstractMatrix}
    """kpoints along the path, in fractional coordinates; length `n_kpoints`"""
    kpoints::K

    """linear path coordinate of each kpoint (the cumulative distance along
    the `KPath`), for the plot abscissa"""
    path_coordinate::Vector{T}

    """indices into `kpoints` of the labeled high-symmetry points"""
    symmetry_point_indices::Vector{Int}

    """labels of the high-symmetry points, matching
    `symmetry_point_indices`"""
    symmetry_point_labels::Vector{String}

    """interpolated band energies in eV, `n_wannier × n_kpoints`"""
    band_energy::E
end

Base.length(bands::BandStructure) = length(bands.kpoints)

"""
    band_structure(tb, kpath)

Interpolate the band energy along a `KPath`, retaining its linear path
coordinate and high-symmetry labels.
"""
function band_structure(tb::TightBindingModel, kpath::KPath)
    kpts = kpoints(kpath)
    result = interpolate(tb, BandEnergy(), kpts)
    (; indices, labels) = ticks(kpath)
    return BandStructure(kpts, cumulative_distances(kpath), indices, labels, result.band_energy)
end
