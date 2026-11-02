"""
    $(SIGNATURES)

Wannierize from the wannier90 files `prefix.win`/`amn`/`mmn`/`eig`, starting
from the projections of the `amn`, with the default objective and layout of
the `Model` (maximal localization, disentangled when the bands are
entangled). Writes the gauges to `out_prefix_u.mat`, and returns them.

The file holds the whole gauge ``U(\\mathbf{k})``, `n_bands × n_wann` at each
kpoint, with the bands in the order of the DFT calculation, for isolated and
entangled bands alike; read it back with `read_u_mat(file).U`. This differs
from the `u.mat` of wannier90, which for entangled bands holds only the
rotation within the disentangled subspace, the rest going to `u_dis.mat`; a
wannier90 restart file is [`write_chk`](@ref). The file stores `digits`
decimals, 16 by default, which keeps a `Float64` gauge exactly; wannier90
itself writes 10.

# Keyword Arguments
- `out_prefix`: prefix of the output file. Default is `wjl`, so that the
    wannier90 files of `prefix` are not overwritten.
- `max_iter`: maximum number of iterations; the solver default when not given.
- `digits`: decimal digits of the `u.mat` file.
"""
@command function Wannier.localize(
        prefix::AbstractString;
        out_prefix::AbstractString = "wjl",
        max_iter::Union{Nothing, Int} = nothing,
        digits::Int = 16,
    )
    model = read_w90(prefix)
    # the solver prints the initial and final spreads
    options = isnothing(max_iter) ? (;) : (; max_iter)
    U = localize(model; options...)
    header = WannierIO.default_header() * " gauge U(k), n_bands × n_wann in DFT band order"
    write_u_mat("$(out_prefix)_u.mat", U, kpoints(model); header, digits)
    return U
end
