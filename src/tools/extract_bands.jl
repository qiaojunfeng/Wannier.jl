"""
    $(SIGNATURES)

Keep a subset of the bands of the `mmn`, `eig` and `UNK` files.

Keep the bands `keep_bands` of the `prefix.mmn` and `prefix.eig` files, and
of the `UNK` files next to them when `unk` is set, and write the results to
`out_dir`. The method on a `Model` does the same in memory.

!!! tip

    This is useful for generating valence only `mmn`, `eig` files from a
    valence+conduction NSCF calculation, so that no need to recompute NSCF with
    lower number of bands again.

# Arguments
- `prefix`: prefix of the input `mmn` and `eig` files.
- `keep_bands`: band indices to keep, starting from 1, e.g. `1:16,20` on the
    command line.

# Keyword Arguments
- `out_dir`: folder for the output files. Default is `extracted`.
- `unk`: also extract the bands of the `UNK` files. Default is `false`.
"""
@command function Wannier.extract_bands(
        prefix::AbstractString,
        keep_bands::AbstractVector{<:Integer};
        out_dir::AbstractString = "extracted",
        unk::Bool = false,
    )
    _extract_mmn_eig(prefix, keep_bands, out_dir)
    if unk
        dir = dirname(prefix)
        _extract_unk(isempty(dir) ? "." : dir, keep_bands, out_dir)
    end
    println("Extracted files written in ", out_dir)
    return nothing
end

# The bands `keep_bands` of `prefix.mmn` and `prefix.eig`, written to `out_dir`
function _extract_mmn_eig(
        prefix::AbstractString, keep_bands::AbstractVector{<:Integer}, out_dir::AbstractString
    )
    mkpath(out_dir)
    # for safety, in case prefix = "../si" then joinpath(out_dir, prefix)
    # would overwrite the original file
    prefix_base = basename(prefix)

    E = read_eig("$prefix.eig")
    write_eig(joinpath(out_dir, "$prefix_base.eig"), E[keep_bands, :])

    mmn = read_mmn("$prefix.mmn")
    M = mmn.M[keep_bands, keep_bands, :, :]
    write_mmn(
        joinpath(out_dir, "$prefix_base.mmn"), WannierIO.Mmn(mmn.header, M, mmn.kpb_k, mmn.kpb_G)
    )
    return nothing
end

# The bands `keep_bands` of the `UNK` files in `dir`, written to `out_dir`
function _extract_unk(
        dir::AbstractString, keep_bands::AbstractVector{<:Integer}, out_dir::AbstractString;
        binary::Bool = true,
    )
    mkpath(out_dir)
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
        write_unk(joinpath(out_dir, unk_base), ik, Ψ[:, :, :, keep_bands, :]; binary)
    end
    return nothing
end
