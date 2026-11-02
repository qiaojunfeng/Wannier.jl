export extract_bands

"""
    extract_bands(model::Model, keep_bands, keep_wfs = 1:n_wannier(model);
        orthonormalize_gauge::Bool = true)

Keep the bands `keep_bands` and the Wannier functions `keep_wfs` of `model`:
a new `Model` with the rows `keep_bands` of the eigenvalues, the overlaps and
the frozen and included states, and the gauges restricted to `keep_bands` and
`keep_wfs`. The method on a `prefix` does the same to the `mmn`, `eig` and
`UNK` files.

# Arguments
- `model`: the `Model` to restrict.
- `keep_bands`: band indices to keep, starting from 1.
- `keep_wfs`: Wannier function indices to keep, starting from 1; all by default.

# Keyword arguments
- `orthonormalize_gauge`: Löwdin orthonormalize the restricted gauges, which
    must be (semi-)unitary; keep the default `true` unless they already are.
"""
function extract_bands(
        model::Model, keep_bands::AbstractVector{Int}, keep_wfs::AbstractVector{Int} = 1:n_wannier(model);
        orthonormalize_gauge::Bool = true,
    )
    nbands = n_bands(model)
    nwann = n_wannier(model)
    all(1 .<= keep_bands .<= nbands) || error("Invalid band index")
    all(1 .<= keep_wfs .<= nwann) || error("Invalid WF index")
    length(keep_wfs) <= length(keep_bands) || error("Number of WFs > number of bands")

    E = model.eigenvalues[keep_bands, :]
    M = model.overlaps[keep_bands, keep_bands, :, :]
    U = model.gauges[keep_bands, keep_wfs, :]
    if orthonormalize_gauge
        U = lowdin_orthonormalize(U)
    end
    frozen_states = model.frozen_states[keep_bands, :]
    included_states = model.included_states[keep_bands, :]

    return Model(
        model; overlaps = M, gauges = U, eigenvalues = E, frozen_states, included_states
    )
end
