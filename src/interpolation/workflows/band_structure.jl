export BandStructure, band_structure

"""Band energies and plotting coordinates along a labeled reciprocal-space path."""
struct BandStructure{T <: Real, K <: AbstractVector, E <: AbstractMatrix}
    kpoints::K
    path_coordinate::Vector{T}
    symmetry_point_indices::Vector{Int}
    symmetry_point_labels::Vector{String}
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
    result = interpolate(tb, kpts, BandEnergy())
    return BandStructure(
        kpts,
        axis(kpath),
        tick_indices(kpath),
        tick_labels(kpath),
        result.band_energy,
    )
end
