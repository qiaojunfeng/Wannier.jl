"""
    $(SIGNATURES)

Wannierize from the wannier90 files and write the gauge.

Wannierize from the wannier90 files of `prefix`, starting from the
projections of its `amn`, with the default objective and layout (maximal
localization, disentangled when the bands are entangled). Writes the gauges
to `out_prefix_u.mat`, and returns them.

With `symmetric`, Wannierize instead from the IBZ files (`prefix.isym`,
`iamn`, `immn`, `ieig`, with the `nnkp` and `win`) under the symmetry
constraint of [`read_w90_ibz`](@ref), and write the gauges of the irreducible
kpoints to `out_prefix_u_ibz.mat`.

The file holds the whole gauge ``U(\\mathbf{k})``, `n_bands × n_wann` at each
kpoint, with the bands in the order of the DFT calculation, for isolated and
entangled bands alike; read it back with `read_u_mat(file).U`, or pass it to
the `tb` and `spread` commands. This differs from the `u.mat` of wannier90,
which for entangled bands holds only the rotation within the disentangled
subspace, the rest going to `u_dis.mat`; a wannier90 restart file is
[`write_chk`](@ref). The file stores `digits` decimals, 16 by default, which
keeps a `Float64` gauge exactly; wannier90 itself writes 10.

# Keyword Arguments
- `symmetric`: Wannierize from the IBZ files under the symmetry constraint.
- `out_prefix`: prefix of the output file. Default is `wjl`, so that the
    wannier90 files of `prefix` are not overwritten.
- `max_iter`: maximum number of iterations; the solver default when not given.
- `digits`: decimal digits of the `u.mat` file.
"""
@command function Wannier.localize(
        prefix::AbstractString;
        symmetric::Bool = false,
        out_prefix::AbstractString = "wjl",
        max_iter::Union{Nothing, Int} = nothing,
        digits::Int = 16,
    )
    model = _read_model(prefix, symmetric)
    # the solver prints the initial and final spreads
    options = isnothing(max_iter) ? (;) : (; max_iter)
    U = localize(model; options...)
    mesh = symmetric ? "irreducible kpoints" : "full mesh"
    header = WannierIO.default_header() * " gauge U(k), n_bands × n_wann in DFT band order, $mesh"
    write_u_mat(_gauge_file(out_prefix, symmetric), U, kpoints(model); header, digits)
    return U
end

# The full-mesh `Model` of the wannier90 files of `prefix`, or with `symmetric`
# the `SymmetricModel` of its IBZ files
_read_model(prefix::AbstractString, symmetric::Bool) =
    symmetric ? read_w90_ibz(prefix) : read_w90(prefix)

_gauge_file(out_prefix::AbstractString, symmetric::Bool) =
    symmetric ? "$(out_prefix)_u_ibz.mat" : "$(out_prefix)_u.mat"

# The gauge of the `u.mat` file `file`, checked against the bands, Wannier
# functions and kpoints of `model`
function _read_gauge(file::AbstractString, model, symmetric::Bool)
    (; U, kpoints) = read_u_mat(file)
    kpts = Wannier.kpoints(model)
    expected = (n_bands(model), n_wannier(model), length(kpts))
    mesh = symmetric ? "irreducible kpoints" : "full mesh"
    size(U) == expected && all(isapprox.(kpoints, kpts; atol = 1.0e-6)) || throw(
        ArgumentError(
            "$file holds a $(join(size(U), " × ")) gauge, not one on the $mesh of the model, " *
                "$(join(expected, " × "))" *
                (symmetric ? "" : "; pass --symmetric for a gauge of the irreducible kpoints"),
        ),
    )
    return U
end
