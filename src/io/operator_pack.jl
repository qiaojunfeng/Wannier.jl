# Export of a `TightBindingModel` to a `WannierIO.OperatorPack`, the dense
# container that `SparseOperatorPack` stores with `write_operator` (HDF5, JLD2,
# Zarr), and import back.
#
# A pack keeps the coefficients of each operator on the R-vectors of
# `tb.Rspace` with their layout `n_wann × n_wann × component_size... × n_Rvecs`,
# keyed by the operator name of the model as a string. Since the coefficients
# of a model already absorb the Wigner–Seitz degeneracies and minimum-distance
# replicas, an operator at a kpoint is the plain Fourier sum over the R-vectors,
# which is the contract of an `OperatorPack`. A pack does not keep the crystal
# atoms, the Wannier centers, the operator laws or the symmetry: the import
# takes them as keywords and knows the laws of the operators Wannier.jl builds.

"""
    OperatorPack(tb::TightBindingModel; header = default_header())

Pack the operators of `tb` into a `WannierIO.OperatorPack`, for storage in
HDF5, JLD2 or Zarr files with `write_operator(file, SparseOperatorPack(pack))`. Each operator keeps its name, as
a string (`"hamiltonian"`, `"berry_connection"`, …), and its coefficients
`n_wannier × n_wannier × component_size... × n_Rvectors` on the R-vectors of
`tb.Rspace`.

The crystal atoms, the Wannier centers, the operator laws and the symmetry of
`tb` are not stored. Read a pack back with
[`TightBindingModel(::OperatorPack)`](@ref).
"""
function WannierIO.OperatorPack(tb::TightBindingModel; header::AbstractString = default_header())
    operators = OrderedDict(
        string(name) => Array(operator.coefficients) for (name, operator) in pairs(tb.operators)
    )
    return OperatorPack(header, real_lattice(tb), tb.Rspace.vectors, operators)
end

# The law and Hermiticity of every operator Wannier.jl builds, by name: from
# w90 files (`TightBindingModel(tbdat)`, `read_w90_tb_chk_spn`) and from the
# operator inputs of `TightBindingModel(model; operators)`.
const _PACK_OPERATOR_DESCRIPTIONS = (;
    hamiltonian = (; law = Scalar(time_reversal = Even()), hermitian = true),
    berry_connection = (; law = _BerryConnectionLaw(), hermitian = true),
    spin = (; law = AxialVector(time_reversal = Odd()), hermitian = true),
    hamiltonian_position = (; law = _HamiltonianPositionLaw(), hermitian = false),
    position_hamiltonian_position = (;
        law = _PositionHamiltonianPositionLaw(), hermitian = false,
    ),
)

function _pack_operator_description(name::Symbol)
    haskey(_PACK_OPERATOR_DESCRIPTIONS, name) || throw(
        ArgumentError(
            "operator `$name` of the pack has no known law; known operators: " *
                join(keys(_PACK_OPERATOR_DESCRIPTIONS), ", "),
        ),
    )
    return _PACK_OPERATOR_DESCRIPTIONS[name]
end

"""
    TightBindingModel(pack::OperatorPack; fractional_centers = nothing,
                      crystal = nothing, symmetry = nothing)

Construct a tight-binding model from a `WannierIO.OperatorPack`, e.g.
`OperatorPack(read_operator(file))` of a file written with `write_operator(file,
SparseOperatorPack(OperatorPack(tb)))`. The pack must hold a `"hamiltonian"`; its operators must be
ones Wannier.jl builds (`"hamiltonian"`, `"berry_connection"`, `"spin"`,
`"hamiltonian_position"`, `"position_hamiltonian_position"`), whose laws are
known by name.

A pack stores no atoms, centers or symmetry. `crystal` optionally supplies the
atoms and must have the lattice of the pack. `fractional_centers` are the
Wannier centers in lattice coordinates; when `nothing`, they are the diagonal
of the `"berry_connection"` at R = 0, as for a `tb.dat` file. A
[`WannierSymmetry`](@ref) symmetrizes the operators, as for
[`TightBindingModel(::WannierIO.TbDat)`](@ref).
"""
function TightBindingModel(
        pack::WannierIO.OperatorPack;
        fractional_centers::Union{Nothing, AbstractVector} = nothing,
        crystal::Union{Nothing, Crystal} = nothing,
        symmetry = nothing,
    )
    isnothing(symmetry) || symmetry isa WannierSymmetry ||
        throw(ArgumentError("symmetry must be a WannierSymmetry or nothing"))
    haskey(pack.operators, "hamiltonian") ||
        throw(ArgumentError("the operator pack has no \"hamiltonian\""))
    names = Tuple(Symbol.(keys(pack.operators)))
    descriptions = NamedTuple{names}(map(_pack_operator_description, names))
    # Wannier.jl models are Float64; a reduced-precision pack is promoted
    coefficients = NamedTuple{names}(
        Tuple(Array{ComplexF64}(operator) for operator in values(pack.operators))
    )
    lattice = Mat3{Float64}(pack.lattice)

    centers = isnothing(fractional_centers) ?
        _pack_fractional_centers(pack) : fractional_centers
    domain, operators = _pack_wannier_operators(
        lattice, Vec3{Int}.(pack.Rvectors), descriptions, coefficients
    )
    tb = TightBindingModel(_w90_crystal(lattice, crystal), centers, domain, operators, nothing)
    isnothing(symmetry) && return tb
    _check_symmetry_centers(tb.centers, symmetry)
    return symmetrize(tb, symmetry)
end

# The Wannier centers of a pack, in lattice coordinates: the diagonal of the
# Berry connection at R = 0, which carries no degeneracy weight in a pack.
function _pack_fractional_centers(pack::WannierIO.OperatorPack)
    haskey(pack.operators, "berry_connection") || throw(
        ArgumentError(
            "cannot infer Wannier centers: the operator pack has no \"berry_connection\"; " *
                "pass fractional_centers",
        ),
    )
    origin_index = findfirst(iszero, pack.Rvectors)
    isnothing(origin_index) && throw(
        ArgumentError("cannot infer Wannier centers: the operator pack has no R = 0"),
    )
    A = pack.operators["berry_connection"]
    inverse_lattice = inv(Mat3{Float64}(pack.lattice))
    return map(axes(A, 1)) do n
        inverse_lattice * Vec3{Float64}(real.(A[n, n, :, origin_index]))
    end
end
