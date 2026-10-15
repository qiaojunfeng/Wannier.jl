export BlochOperator
export Even, Odd, Scalar, PolarVector, AxialVector, CartesianTensor
export component_size, n_components

# How an operator transforms: its time-reversal parity and its law (scalar,
# polar or axial vector, Cartesian tensor), and the k-space `BlochOperator`
# that carries a law.

abstract type TimeReversalParity end

"""Time-reversal-even transformation parity."""
struct Even <: TimeReversalParity end

"""Time-reversal-odd transformation parity."""
struct Odd <: TimeReversalParity end

abstract type OperatorLaw end

"""
A scalar operator with the specified time-reversal parity.

# Fields
$(FIELDS)
"""
struct Scalar{P <: TimeReversalParity} <: OperatorLaw
    """time-reversal parity, `Even()` or `Odd()`"""
    time_reversal::P
end

Scalar(; time_reversal::TimeReversalParity = Even()) = Scalar(time_reversal)

"""
A polar-vector operator with the specified time-reversal parity.

# Fields
$(FIELDS)
"""
struct PolarVector{P <: TimeReversalParity} <: OperatorLaw
    """time-reversal parity, `Even()` or `Odd()`"""
    time_reversal::P
end

PolarVector(; time_reversal::TimeReversalParity = Even()) = PolarVector(time_reversal)

"""
An axial-vector operator with the specified time-reversal parity.

# Fields
$(FIELDS)
"""
struct AxialVector{P <: TimeReversalParity} <: OperatorLaw
    """time-reversal parity, `Even()` or `Odd()`"""
    time_reversal::P
end

AxialVector(; time_reversal::TimeReversalParity = Odd()) = AxialVector(time_reversal)

"""
    CartesianTensor(rank; axial = false, time_reversal = Even())

A rank-`rank` Cartesian tensor operator. Each component axis has length three.
Set `axial = true` when the tensor acquires a determinant factor under improper
spatial operations.

# Fields
$(FIELDS)
"""
struct CartesianTensor{P <: TimeReversalParity} <: OperatorLaw
    """tensor rank, nonnegative; the number of component axes, each of length
    three"""
    rank::Int

    """the tensor acquires a determinant factor under improper spatial
    operations"""
    axial::Bool

    """time-reversal parity, `Even()` or `Odd()`"""
    time_reversal::P

    function CartesianTensor(
            rank::Integer,
            axial::Bool,
            time_reversal::P,
        ) where {P <: TimeReversalParity}
        rank >= 0 || throw(ArgumentError("a Cartesian tensor rank must be nonnegative"))
        return new{P}(rank, axial, time_reversal)
    end
end

function CartesianTensor(
        rank::Integer;
        axial::Bool = false,
        time_reversal::TimeReversalParity = Even(),
    )
    return CartesianTensor(rank, axial, time_reversal)
end

"""
    component_size(law::OperatorLaw)
    component_size(operator::WannierOperator)

Size of one matrix element, as `size` is that of an array: `()` for a
[`Scalar`](@ref), `(3,)` for a vector, and `rank` threes for a
[`CartesianTensor`](@ref). Its product is [`n_components`](@ref).
"""
function component_size end

component_size(::Scalar) = ()
component_size(::Union{PolarVector, AxialVector}) = (3,)
component_size(law::CartesianTensor) = ntuple(_ -> 3, law.rank)

"""
    n_components(law::OperatorLaw)
    n_components(operator::WannierOperator)

Number of Cartesian components of one matrix element, the product of
[`component_size`](@ref) as `length` is that of `size`: 1 for a
[`Scalar`](@ref), 3 for a vector, ``3^r`` for a rank-``r``
[`CartesianTensor`](@ref).
"""
n_components(law::OperatorLaw) = prod(component_size(law); init = 1)

"""
    BlochOperator(values; law, hermitian)

Matrix elements of a lattice-periodic operator on the source k-point mesh.
Full matrix elements use the layout
`n_bands × n_bands × component_size... × n_kpoints`. A scalar operator that is
diagonal in the input Bloch basis may instead use `n_bands × n_kpoints`. The
transformation `law` and the `hermitian` flag are required explicitly because
they determine operator symmetrization and storage.

# Fields
$(FIELDS)
"""
struct BlochOperator{A <: AbstractArray, L <: OperatorLaw}
    """matrix elements, `n_bands × n_bands × component_size... × n_kpoints`,
    or `n_bands × n_kpoints` for a diagonal scalar operator"""
    values::A

    """transformation law, e.g. `Scalar()`, `PolarVector()`, `AxialVector()`,
    or `CartesianTensor(rank)`"""
    law::L

    """whether the operator is Hermitian"""
    hermitian::Bool

    function BlochOperator(
            values::A,
            law::L,
            hermitian::Bool,
        ) where {A <: AbstractArray, L <: OperatorLaw}
        eltype(values) <: Number ||
            throw(ArgumentError("Bloch-operator values must be numeric"))
        ndims(values) >= 2 ||
            throw(ArgumentError("Bloch-operator values must have at least two dimensions"))
        return new{A, L}(values, law, hermitian)
    end
end

function BlochOperator(
        values::AbstractArray{<:Number};
        law::OperatorLaw,
        hermitian::Bool,
    )
    return BlochOperator(values, law, hermitian)
end
