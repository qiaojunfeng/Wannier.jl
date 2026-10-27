export BlochSymmetry

# Symmetry of the Bloch states at the irreducible kpoints: the operations and,
# per IBZ kpoint, the little-group representation d(ĥ, k) = ⟨ψ_mk|ĥ ψ_nk⟩ on
# its bands. The band-side partner of `WannierSymmetry` (the representation
# carried by the Wannier functions); a `SymmetryConstraint` pairs the two.
# Conventions in `symops.jl`, including the operation indices `ig`, `ih`, `jh`.

"""
    BlochSymmetry(symops, littlegroup_reps, kpoints_ibz; spinors)
    BlochSymmetry(isym::WannierIO.Isym)

Symmetry of the Bloch states at the irreducible kpoints: the symmetry
operations and, at every IBZ kpoint ``\\mathbf{k}``, the representation
``d_{mn}(\\hat{h}, \\mathbf{k}) = ⟨ψ_{m\\mathbf{k}}|\\hat{h} ψ_{n\\mathbf{k}}⟩``
of its little group ``G_\\mathbf{k}`` on the bands.

The band-side partner of [`WannierSymmetry`](@ref), which holds the
representation carried by the Wannier functions; a
[`SymmetryConstraint`](@ref) pairs the two. `littlegroup_reps` is the flat
`WannierIO.LittleGroupRep` list of a `.isym` file; the second form takes the
operations, little-group representations, IBZ kpoints and `spinors` flag of a
`WannierIO.read_isym` result, with the kpoints restored from the ten decimals
of the file to the exact mesh by [`snap_kpoints`](@ref). The file's
representation matrices are used as they are; `read_w90_ibz` cleans them
with [`clean_littlegroup_reps!`](@ref) first, which needs the eigenvalues.

# Fields
$(FIELDS)
"""
struct BlochSymmetry{T <: Real}
    """symmetry operations ``\\hat{g} = \\{W|\\mathbf{v}\\}``, stored in operation
    order (`symops[ig].ig == ig`), in the standard Seitz convention of
    [`WannierSymmetry`](@ref)"""
    symops::Vector{SymOp}

    """whether the Bloch states are spinors, so that `symops` act through the
    double group"""
    spinors::Bool

    """the IBZ kpoints in fractional coordinates"""
    kpoints_ibz::Vector{Vec3{T}}

    """per IBZ kpoint, the indices `ih` (into `symops`) of its little-group
    elements, ascending; the position `jh` of an element in this list indexes
    `littlegroup_d`"""
    littlegroup_ops::Vector{Vector{Int}}

    """per IBZ kpoint, the `n_bands × n_bands` matrices
    ``d(\\hat{h}, \\mathbf{k})`` in the order of `littlegroup_ops`. Unitary,
    except on a degenerate multiplet cut by the band window, where they are
    contractions (the part of ``\\hat{h} ψ`` inside the band space)"""
    littlegroup_d::Vector{Vector{Matrix{Complex{T}}}}
end

function BlochSymmetry(
        symops::AbstractVector{SymOp},
        littlegroup_reps::AbstractVector{<:LittleGroupRep},
        kpoints_ibz::AbstractVector;
        spinors::Bool,
    )
    isempty(symops) && throw(ArgumentError("Bloch symmetry needs at least one operation"))
    isempty(kpoints_ibz) && throw(ArgumentError("Bloch symmetry needs at least one IBZ kpoint"))
    all(op.ig == ig for (ig, op) in enumerate(symops)) ||
        throw(ArgumentError("symmetry operations must be stored in operation order, symops[ig].ig == ig"))
    ikig2rep = tabulate_littlegroup_reps(
        littlegroup_reps; n_kpts_ibz = length(kpoints_ibz), n_symops = length(symops)
    )
    for (iki, row) in enumerate(ikig2rep)
        any(!isnothing, row) || throw(ArgumentError("IBZ kpoint $iki has no little-group representation"))
    end
    T = float(eltype(eltype(kpoints_ibz)))
    littlegroup_ops = [findall(!isnothing, row) for row in ikig2rep]
    littlegroup_d = [
        [Matrix{Complex{T}}(row[ih].d) for ih in ihs] for (row, ihs) in zip(ikig2rep, littlegroup_ops)
    ]
    N = size(first(first(littlegroup_d)), 1)
    all(size(d) == (N, N) for ds in littlegroup_d for d in ds) ||
        throw(DimensionMismatch("little-group representations must all be $N × $N"))
    return BlochSymmetry{T}(
        Vector{SymOp}(symops), spinors, Vector{Vec3{T}}(kpoints_ibz), littlegroup_ops, littlegroup_d
    )
end

BlochSymmetry(isym::WannierIO.Isym) = BlochSymmetry(
    isym.symops, isym.littlegroup_reps, snap_kpoints(isym.kpoints_ibz); isym.spinors
)

n_bands(symmetry::BlochSymmetry) = size(first(first(symmetry.littlegroup_d)), 1)
n_kpoints(symmetry::BlochSymmetry) = length(symmetry.kpoints_ibz)
kpoints(symmetry::BlochSymmetry) = symmetry.kpoints_ibz
symmetry_operations(symmetry::BlochSymmetry) = symmetry.symops
n_symmetry_operations(symmetry::BlochSymmetry) = length(symmetry.symops)
isspinor(symmetry::BlochSymmetry) = symmetry.spinors

# `ig2jh[iki][ih]`: the position `jh` of operation `ih` in the little group of
# IBZ kpoint `iki`, or 0 when ĥ is not in it.
function _littlegroup_positions(symmetry::BlochSymmetry)
    nsym = n_symmetry_operations(symmetry)
    return map(symmetry.littlegroup_ops) do ihs
        ig2jh = zeros(Int, nsym)
        ig2jh[ihs] .= eachindex(ihs)
        ig2jh
    end
end

# The same operations, `spinors` flag and IBZ kpoint count, or an `ArgumentError`:
# a `SymmetryConstraint` pairs a Bloch and a Wannier symmetry of one group.
function _check_same_operations(bloch::BlochSymmetry, wannier::WannierSymmetry)
    a, b = symmetry_operations(bloch), symmetry_operations(wannier)
    length(a) == length(b) && all(
        x.W == y.W && isapprox(x.v, y.v; atol = 1.0e-6) && x.time_reversal == y.time_reversal
            for (x, y) in zip(a, b)
    ) || throw(ArgumentError("the Bloch and the Wannier symmetry have different operations"))
    isspinor(bloch) == isspinor(wannier) ||
        throw(ArgumentError("the Bloch and the Wannier symmetry must both be spinors or both not"))
    return nothing
end

function Base.show(io::IO, symmetry::BlochSymmetry)
    return print(
        io, "BlochSymmetry(", n_symmetry_operations(symmetry), " symops, ",
        n_kpoints(symmetry), " IBZ kpoints, ", n_bands(symmetry), " bands)",
    )
end
