import WannierIO: write_mmn

"""
    $(SIGNATURES)

Write `mmn` file.

# Arguments
- `filename`: filename of the `.mmn` file
- `overlaps`: the overlap matrices, in the b-vector order of `kstencil`
- `kstencil`: the `KSpaceStencil` struct

# Keyword Arguments
- `order`: the per-kpoint neighbor order of the file, by default that of
    wannier90 ([`w90_bvector_order`](@ref)); e.g. the order of an input `nnkp`
    file, from [`bvector_order`](@ref)
"""
function write_mmn(
        filename::AbstractString,
        overlaps::AbstractArray{<:Complex, 4},
        kstencil::KSpaceStencil;
        order::AbstractMatrix{Int} = w90_bvector_order(kstencil),
        kwargs...,
    )
    kpb_k, kpb_G = kpb_tables(kstencil, order)
    return write_mmn(
        filename, permute_bvectors(overlaps, order), kpb_k, kpb_G; kwargs...
    )
end

function write_mmn(
        filename::AbstractString,
        overlaps::AbstractArray{<:Complex, 4},
        kpb_k::AbstractMatrix,
        kpb_G::AbstractMatrix;
        kwargs...,
    )
    mmn = WannierIO.Mmn(WannierIO.default_header(), overlaps, kpb_k, kpb_G)
    return WannierIO.write_mmn(filename, mmn; kwargs...)
end
