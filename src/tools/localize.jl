"""
    $(SIGNATURES)

Wannierize from the wannier90 files `prefix.win`/`amn`/`mmn`/`eig`, starting
from the projections of the `amn`, with the default objective and layout of
the `Model` (maximal localization, disentangled when the bands are
entangled). Writes the gauges as `out_prefix_u.mat`, and for entangled bands
also `out_prefix_u_dis.mat`, and returns them.

The files follow wannier90: `u_dis.mat` rotates the Hamiltonian to a diagonal
one and lists the bands inside the outer window first at each kpoint, so that
`U(k) = P(k) Udis(k) U_ml(k)` with `P(k)` that permutation. They store
`digits` decimals, 16 by default, which keeps a `Float64` gauge exactly;
wannier90 itself writes 10.

# Keyword Arguments
- `out_prefix`: prefix of the output files. Default is `wjl`, so that the
    wannier90 `u.mat` files of `prefix` are not overwritten.
- `max_iter`: maximum number of iterations; the solver default when not given.
- `digits`: decimal digits of the `u.mat` files.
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
    _write_u_mats(out_prefix, model, U; digits)
    return U
end

# `U` as the wannier90 `prefix_u.mat`, and `prefix_u_dis.mat` if `model` is
# entangled, with the bands of the outer window first in each `u_dis.mat` block
function _write_u_mats(
        prefix::AbstractString, model::Model, U::AbstractArray{<:Complex, 3}; digits::Integer
    )
    Udis, Uml = Wannier._w90_gauge_split(model, U)
    kpts = kpoints(model)
    write_u_mat("$(prefix)_u.mat", Uml, kpts; digits)
    isentangled(model) || return nothing
    Udis_w90 = similar(Udis)
    for ik in axes(Udis, 3)
        # stable, so the bands keep their order within and outside the window
        p = sortperm(view(model.included_states, :, ik); rev = true)
        Udis_w90[:, :, ik] = Udis[p, :, ik]
    end
    write_u_mat("$(prefix)_u_dis.mat", Udis_w90, kpts; digits)
    return nothing
end
