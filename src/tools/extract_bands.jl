"""
    $(SIGNATURES)

Keep the bands `keep_bands` of the `prefix.mmn` and `prefix.eig` files, and
of the `UNK` files next to them when `unk` is set, and write the results to
`outdir`. The method on a `Model` does the same in memory.

!!! tip

    This is useful for generating valence only `mmn`, `eig` files from a
    valence+conduction NSCF calculation, so that no need to recompute NSCF with
    lower number of bands again.

# Arguments
- `prefix`: prefix of the input `mmn` and `eig` files.
- `keep_bands`: band indices to keep, starting from 1, e.g. `1:16,20` on the
    command line.

# Keyword Arguments
- `outdir`: folder for the output files. Default is `extracted`.
- `unk`: also extract the bands of the `UNK` files. Default is `false`.
"""
@command function Wannier.extract_bands(
        prefix::AbstractString,
        keep_bands::AbstractVector{<:Integer};
        outdir::AbstractString = "extracted",
        unk::Bool = false,
    )
    _extract_mmn_eig(prefix, keep_bands, outdir)
    if unk
        dir = dirname(prefix)
        _extract_unk(isempty(dir) ? "." : dir, keep_bands, outdir)
    end
    println("Extracted files written in ", outdir)
    return nothing
end

# The bands `keep_bands` of `prefix.mmn` and `prefix.eig`, written to `outdir`
function _extract_mmn_eig(
        prefix::AbstractString, keep_bands::AbstractVector{<:Integer}, outdir::AbstractString
    )
    mkpath(outdir)
    # for safety, in case prefix = "../si" then joinpath(outdir, prefix)
    # would overwrite the original file
    prefix_base = basename(prefix)

    E = read_eig("$prefix.eig")
    write_eig(joinpath(outdir, "$prefix_base.eig"), E[keep_bands, :])

    mmn = read_mmn("$prefix.mmn")
    M = mmn.M[keep_bands, keep_bands, :, :]
    write_mmn(
        joinpath(outdir, "$prefix_base.mmn"), WannierIO.Mmn(mmn.header, M, mmn.kpb_k, mmn.kpb_G)
    )
    return nothing
end

# The bands `keep_bands` of the `UNK` files in `dir`, written to `outdir`
function _extract_unk(
        dir::AbstractString, keep_bands::AbstractVector{<:Integer}, outdir::AbstractString;
        binary::Bool = true,
    )
    mkpath(outdir)
    regex = r"UNK(\d{5})\.\d"
    for unk in readdir(dir)
        m = match(regex, unk)
        m === nothing && continue
        println(unk)
        # for safety, in case unk = "../UNK00001.1" then joinpath(dir, unk)
        # would overwrite the original file
        unk_base = basename(unk)

        ik = parse(Int, m.captures[1])
        ik1, Ψ = read_unk(joinpath(dir, unk))
        @assert ik == ik1
        write_unk(joinpath(outdir, unk_base), ik, Ψ[:, :, :, keep_bands, :]; binary)
    end
    return nothing
end
