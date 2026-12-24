const SMEARING_FUNCTIONS = Dict(
    "none" => Wannier.NoneSmearing(),
    "fermi-dirac" => Wannier.FermiDiracSmearing(),
    "cold" => Wannier.ColdSmearing(),
)

"""
    $(SIGNATURES)

Compute the Fermi energy of a tight-binding model.

Fermi energy in eV of the tight-binding model in `prefix_tb.dat` (and
`prefix_wsvec.dat` when present) with `n_electrons` electrons, from its bands
interpolated on the uniform `kgrid` (e.g. `24,24,24` on the command line),
which is refined adaptively near the Fermi surface. Prints and returns it.

# Keyword Arguments
- `smearing`: occupation smearing, `none`, `fermi-dirac` or `cold`
    (Marzari-Vanderbilt). Default is `cold`.
- `kBT`: smearing width in eV. Default is `0.01`.
- `prefactor`: electrons per state, 2 without spin-orbit coupling and 1 with
    it. Default is `2`.
"""
@command function Wannier.fermi_energy(
        prefix::AbstractString,
        n_electrons::Real,
        kgrid::AbstractVector{<:Integer};
        smearing::AbstractString = "cold",
        kBT::Real = 0.01,
        prefactor::Int = 2,
    )
    smearing_function = get(SMEARING_FUNCTIONS, smearing, nothing)
    isnothing(smearing_function) && throw(
        ArgumentError(
            "unknown smearing \"$smearing\", expected one of $(join(sort!(collect(keys(SMEARING_FUNCTIONS))), ", "))"
        ),
    )
    length(kgrid) == 3 || throw(ArgumentError("kgrid needs 3 entries, got $(length(kgrid))"))
    tb = read_w90_tb(prefix)
    εF = fermi_energy(tb, n_electrons, kBT, smearing_function, kgrid; prefactor)
    @printf("Fermi energy: %.8f eV\n", εF)
    return εF
end
