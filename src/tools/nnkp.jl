const KSPACE_STENCILS = Dict(
    "first-order" => Wannier.FirstOrderKSpaceStencil(),
    "positive-weight" => Wannier.PositiveWeightKSpaceStencil(),
    "cubic" => Wannier.CubicNearestKSpaceStencil(),
)

"""
    $(SIGNATURES)

Write the `nnkp` file for `pw2wannier90.x`, as `wannier90.x -pp`.

Write the `nnkp` file of `prefix.win` to `out_prefix.nnkp`, as
`wannier90.x -pp` does, so that `pw2wannier90.x` can run without wannier90.
Returns the `WannierIO.Nnkp`. The output prefix defaults to `prefix`, since
`pw2wannier90.x` reads the `nnkp` of the prefix of its calculation.

The command is `wannier nnkp`, after the file it writes.

# Keyword Arguments
- `stencil`: the b-vectors, `first-order` (default) as wannier90 chooses
    them, `positive-weight` with positive weights only, or `cubic` for the 6
    cubic nearest neighbors that [`parallel_transport`](@ref) and the
    `remix-manifolds` command need.
- `out_prefix`: prefix of the output file. Default is `prefix`.
"""
@command "nnkp" function Wannier.generate_nnkp(
        prefix::AbstractString;
        stencil::AbstractString = "first-order",
        out_prefix::AbstractString = prefix,
    )
    algorithm = get(KSPACE_STENCILS, stencil, nothing)
    isnothing(algorithm) && throw(
        ArgumentError(
            "unknown stencil \"$stencil\", expected one of $(join(sort!(collect(keys(KSPACE_STENCILS))), ", "))"
        ),
    )
    nnkp = generate_nnkp(read_win("$prefix.win"), algorithm)
    write_nnkp("$out_prefix.nnkp", nnkp)
    return nnkp
end
