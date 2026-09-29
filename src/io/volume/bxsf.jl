# Methods of the `WannierIO` functions dispatch on `RGrid`; reading returns a
# `WannierIO.Bxsf`, whose grid is `RGrid(bxsf)`.
import WannierIO: write_bxsf

"""
    RGrid(bxsf::WannierIO.Bxsf)

The grid of a `bxsf` file read by [`WannierIO.read_bxsf`](@ref), on which
`bxsf.E` is defined.
"""
RGrid(bxsf::WannierIO.Bxsf) = RGrid(bxsf.span_vectors, bxsf.origin, bxsf.X, bxsf.Y, bxsf.Z)

"""
    write_bxsf(filename, rgrid, fermi_energy, E)

Write `bxsf` file.

# Arguments
- `rgrid`: `RGrid`, the kpoint grid on which `E` is defined
- `fermi_energy`: in eV
- `E`: `n_bands * n_kx * n_ky * n_kz`, energy eigenvalues

The `rgrid` contains the information of the grid origin and spanning vectors.
See also [`WannierIO.write_bxsf`](@ref).
"""
function write_bxsf(
        filename::AbstractString, rgrid::RGrid, fermi_energy::Real, E::AbstractArray{<:Real, 4}
    )
    _, n_x, n_y, n_z = size(E)
    bxsf = WannierIO.Bxsf(
        fermi_energy, Vec3(origin(rgrid)), mat3(span_vectors(rgrid)),
        collect(range(0.0, 1.0, n_x)), collect(range(0.0, 1.0, n_y)),
        collect(range(0.0, 1.0, n_z)), E,
    )
    return WannierIO.write_bxsf(filename, bxsf)
end
