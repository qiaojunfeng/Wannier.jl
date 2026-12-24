export fermi_surface

"""
    $(SIGNATURES)

Write the band energies on a full-zone kgrid as a bxsf.

Interpolate the band energies of `tb` on a uniform kgrid of the whole
Brillouin zone and write them to `out_prefix.bxsf`, for Fermi-surface viewers
such as XCrySDen or FermiSurfer. Returns the `WannierIO.Bxsf`.

See the method on a `prefix` for the keywords.
"""
function fermi_surface(
        tb::TightBindingModel;
        kgrid::AbstractVector{<:Integer} = [50, 50, 50],
        kgrid_spacing::Union{Nothing, Real} = nothing,
        fermi_energy::Real = 0.0,
        out_prefix::AbstractString = "wjl",
    )
    @printf("* Fermi surface interpolation started on %s\n", string(now()))

    recip_latt = reciprocal_lattice(tb)
    if !isnothing(kgrid_spacing)
        kgrid = map(b -> round(Int, norm(b) / kgrid_spacing), eachcol(recip_latt))
    end
    length(kgrid) == 3 || throw(ArgumentError("kgrid needs 3 entries, got $(length(kgrid))"))
    # bxsf needs a general grid, whose last kpoint is the periodic image of the
    # first one, so each direction has one more point
    nks = kgrid .+ 1
    @printf("Interpolation grid: %d %d %d\n", nks...)

    # kpoints are in fractional coordinates
    kpoints = Wannier.uniform_kpoints(nks; endpoint = true)

    eigenvalues = interpolate(tb, BandEnergy(), kpoints).band_energy

    # reshape eigenvalues to a nwann * nkx * nky * nkz array
    E = zeros(n_wannier(tb), nks...)
    # The kz increase the fastest in kpoints
    counter = 1
    for i in 1:nks[1]
        for j in 1:nks[2]
            for k in 1:nks[3]
                E[:, i, j, k] .= eigenvalues[:, counter]
                counter += 1
            end
        end
    end

    coordinates = map(size -> collect(range(0.0, 1.0; length = size)), nks)
    bxsf = WannierIO.Bxsf(
        fermi_energy,
        Vec3(0.0, 0.0, 0.0),
        recip_latt,
        coordinates...,
        E,
    )
    WannierIO.write_bxsf("$out_prefix.bxsf", bxsf)

    @printf("* Fermi surface interpolation finished on %s\n", string(now()))
    return bxsf
end

"""
    $(SIGNATURES)

Write the band energies on a full-zone kgrid as a bxsf.

Interpolate the band energies of the tight-binding model in `prefix_tb.dat`
(and `prefix_wsvec.dat` when present) on a uniform kgrid of the whole
Brillouin zone and write them to `out_prefix.bxsf`, for Fermi-surface viewers
such as XCrySDen or FermiSurfer. Returns the `WannierIO.Bxsf`.

# Keyword Arguments
- `kgrid`: number of kpoints along each reciprocal lattice vector, e.g.
    `50,50,50` on the command line. Default is `[50, 50, 50]`. The bxsf has one
    more point along each, since its general grid ends on the periodic image
    of the first kpoint, as wannier90 writes it.
- `kgrid_spacing`: spacing of the kpoints along each reciprocal lattice
    vector, in Å⁻¹. When given, it replaces `kgrid` by the nearest integers to
    `|b| / kgrid_spacing`, with `|b|` the norm of each reciprocal lattice vector.
- `fermi_energy`: Fermi energy in eV, recorded in the bxsf. Default is `0.0`.
- `out_prefix`: prefix of the output bxsf. Default is `wjl`.
"""
@command function fermi_surface(
        prefix::AbstractString;
        kgrid::AbstractVector{<:Integer} = [50, 50, 50],
        kgrid_spacing::Union{Nothing, Float64} = nothing,
        fermi_energy::Float64 = 0.0,
        out_prefix::AbstractString = "wjl",
    )
    tb = read_w90_tb(prefix)
    return fermi_surface(tb; kgrid, kgrid_spacing, fermi_energy, out_prefix)
end
