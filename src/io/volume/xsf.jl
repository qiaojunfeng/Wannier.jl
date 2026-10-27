# XSF format
# Specification from http://www.xcrysden.org/doc/XSF.html

# Methods of the `WannierIO` functions dispatch on `RealSpaceGrid`; reading returns a
# `WannierIO.Xsf`, whose grid is `RealSpaceGrid(xsf)`.
import WannierIO: write_xsf

"""
    RealSpaceGrid(xsf::WannierIO.Xsf)

The grid of the `BLOCK_DATAGRID_3D` of a `xsf` file read by
[`WannierIO.read_xsf`](@ref), on which `xsf.W` is defined.
"""
RealSpaceGrid(xsf::WannierIO.Xsf) = RealSpaceGrid(xsf.span_vectors, xsf.origin, xsf.X, xsf.Y, xsf.Z)

# The `WannierIO.Xsf` of `crystal` with the volumetric data `W` on `rgrid`.
# The atoms are labeled by atomic number.
function _xsf(crystal::Crystal, rgrid::RealSpaceGrid, W::AbstractArray{<:Real, 3})
    lattice, atom_positions = crystal.lattice, crystal.atom_positions
    atom_labels = string.(crystal.atom_numbers)

    # atom_positions are fractional coordinates w.r.t. `lattice`; convert to Cartesian
    atom_positions_cart = vec3.(frac_to_cart(lattice, atom_positions))

    O = origin(rgrid)
    spanvec = span_vectors(rgrid)
    # Build X, Y, Z fractional grids consistent with WannierIO expectations
    n_x, n_y, n_z = size(W)
    X = collect(range(0.0, 1.0, n_x))
    Y = collect(range(0.0, 1.0, n_y))
    Z = collect(range(0.0, 1.0, n_z))

    return WannierIO.Xsf(
        mat3(lattice),
        mat3(lattice),
        atom_labels,
        atom_positions_cart,
        Vec3{Float64}(O),
        mat3(spanvec),
        X,
        Y,
        Z,
        W,
    )
end

"""
    write_xsf(filename, crystal, rgrid, W)

Write `xsf` file for the [`Crystal`](@ref) `crystal`, with the volumetric
data `W` on `rgrid`. See also [`WannierIO.write_xsf`](@ref).
"""
function write_xsf(
        filename::AbstractString, crystal::Crystal, rgrid::RealSpaceGrid, W::AbstractArray{<:Real, 3}
    )
    return WannierIO.write_xsf(filename, _xsf(crystal, rgrid, W))
end
