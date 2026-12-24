import WannierIO: write_mmn

"""
    $(SIGNATURES)

Write `mmn` file.

# Arguments
- `filename`: filename of the `.mmn` file
- `overlaps`: the overlap matrices, in the b-vector order of `kneighbors`
- `kneighbors`: the [`KpointNeighbors`](@ref) of the overlaps

# Keyword Arguments
- `order`: the per-kpoint neighbor order of the file, by default that of
    wannier90 ([`w90_bvector_order`](@ref)); e.g. the order of an input `nnkp`
    file, from [`bvector_order`](@ref)
"""
function write_mmn(
        filename::AbstractString,
        overlaps::AbstractArray{<:Complex, 4},
        kneighbors::KpointNeighbors;
        order::AbstractMatrix{Int} = w90_bvector_order(kneighbors),
        kwargs...,
    )
    kpb_k, kpb_G = kpb_tables(kneighbors, order)
    mmn = WannierIO.Mmn(WannierIO.default_header(), permute_bvectors(overlaps, order), kpb_k, kpb_G)
    return WannierIO.write_mmn(filename, mmn; kwargs...)
end
