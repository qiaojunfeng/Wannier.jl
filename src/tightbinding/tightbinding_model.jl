export TightBindingModel

# `TightBindingModel`: persistent Wannier operators on one common R-space domain,
# in a Wannier basis. It is built from Bloch data (`construction.jl`), from
# hoppings (`hoppings.jl`) or read from w90 files (`io/w90/`).
#
# A lattice-periodic operator Ô has two representations: `BlochOperator` is
# O(k) on k-space, `WannierOperator` is O(R) = ⟨0m|Ô|Rn⟩ on an `RSpaceDomain`
# (docs/src/theory/fourier.md, "Dual spaces"). "Wannier" names the basis, not
# the gauge: an O(k) in the Wannier gauge is still a `BlochOperator`.

"""
    WannierOperator(coefficients, law, Rspace; hermitian)

A primitive operator in the Wannier basis, ``O_{mn}(\\mathbf{R}) = ⟨0m|Ô|\\mathbf{R}n⟩``,
on an [`RSpaceDomain`](@ref): the R-space representation of a lattice-periodic
operator whose k-space representation is a [`BlochOperator`](@ref).
"Wannier" names the basis, not the gauge: an operator sampled at k in the
Wannier gauge is still a `BlochOperator`. Coefficients use the layout
`n_wannier × n_wannier × component_size... × n_Rvectors`.

# Fields
$(FIELDS)
"""
struct WannierOperator{A <: AbstractArray, L <: OperatorLaw}
    """complex coefficients,
    `n_wannier × n_wannier × component_size... × n_Rvectors`"""
    coefficients::A

    """transformation law, whose `component_size` matches the coefficients"""
    law::L

    """whether the operator is Hermitian"""
    hermitian::Bool

    function WannierOperator(
            coefficients::A,
            law::L,
            hermitian::Bool,
            ::Val{:validated},
        ) where {A <: AbstractArray, L <: OperatorLaw}
        return new{A, L}(coefficients, law, hermitian)
    end
end

function WannierOperator(
        coefficients::AbstractArray{<:Number},
        law::OperatorLaw,
        Rspace::RSpaceDomain,
        ;
        hermitian::Bool,
    )
    ndims(coefficients) >= 3 ||
        throw(ArgumentError("Wannier-operator coefficients must have at least three dimensions"))
    size(coefficients, 1) == size(coefficients, 2) ||
        throw(ArgumentError("the two Wannier matrix dimensions must be equal"))
    size(coefficients, ndims(coefficients)) == length(Rspace) ||
        throw(ArgumentError("the final coefficient axis must match the R-space domain"))

    actual_shape = Tuple(size(coefficients)[3:(end - 1)])
    expected_shape = component_size(law)
    actual_shape == expected_shape || throw(
        ArgumentError(
            "operator component shape $actual_shape does not match the law's shape $expected_shape",
        ),
    )
    stored_coefficients = if coefficients isa Array && eltype(coefficients) <: Complex
        coefficients
    else
        complex.(coefficients)
    end
    return WannierOperator(stored_coefficients, law, hermitian, Val(:validated))
end

component_size(operator::WannierOperator) = Tuple(size(operator.coefficients)[3:(end - 1)])
n_components(operator::WannierOperator) = prod(component_size(operator); init = 1)
n_wannier(operator::WannierOperator) = size(operator.coefficients, 1)
n_Rvectors(operator::WannierOperator) = size(operator.coefficients, ndims(operator.coefficients))

"""
    TightBindingModel(model; operators = (;), Rspace_scheme = MinimumDistance(),
                       symmetry = nothing)

A persistent set of primitive Wannier operators ready for Wannier
interpolation. All operators share the R-space domain `Rspace`, so one Fourier
phase block can be reused throughout a calculation. Supplying a [`WannierSymmetry`](@ref)
symmetrizes the operators in R-space during construction (operator
symmetrization: the R-space support is completed under the group and the
coefficients are projected onto covariant ones), after which ordinary Fourier evaluation is covariant at arbitrary k points.

# Fields
$(FIELDS)
"""
struct TightBindingModel{
        T <: Real, O <: NamedTuple, S <: Union{Nothing, WannierSymmetry{T}},
    }
    """the crystal structure, whose `lattice` is the direct lattice"""
    crystal::Crystal{T}

    """Wannier centers ``\\tau_n`` in fractional coordinates, length
    `n_wannier`: the site each basis orbital sits at, used by the MDRS
    R-space scheme and by the overlaps of [`Model(tb, ...)`](@ref Model).
    They are the prescribed `symmetry.centers` when the model is
    symmetrized, else the computed centers ``\\bar{\\mathbf{r}}_n`` of the
    gauge, `center(model; fractional = true)`"""
    centers::Vector{Vec3{T}}

    """the [`RSpaceDomain`](@ref) shared by all operators"""
    Rspace::RSpaceDomain{T}

    """named tuple of the primitive [`WannierOperator`](@ref)s, e.g.
    `:hamiltonian`, all of the same Wannier dimension"""
    operators::O

    """the [`WannierSymmetry`](@ref) the operators were symmetrized
    with, or `nothing`"""
    symmetry::S

    function TightBindingModel(
            crystal::Crystal{T},
            centers::Vector{Vec3{T}},
            Rspace::RSpaceDomain{T},
            operators::O,
            symmetry::S,
            ::Val{:validated},
        ) where {T <: Real, O <: NamedTuple, S <: Union{Nothing, WannierSymmetry{T}}}
        return new{T, O, S}(crystal, centers, Rspace, operators, symmetry)
    end
end

function TightBindingModel(
        crystal::Crystal{T},
        centers::AbstractVector,
        Rspace::RSpaceDomain,
        operators::NamedTuple,
        symmetry::Union{Nothing, WannierSymmetry},
    ) where {T}
    isempty(operators) && throw(ArgumentError("an interpolation model needs an operator"))
    all(operator -> operator isa WannierOperator, values(operators)) ||
        throw(ArgumentError("all interpolation-model operators must be WannierOperator values"))

    first_operator = first(values(operators))
    n_wann = n_wannier(first_operator)
    for (name, operator) in pairs(operators)
        n_wannier(operator) == n_wann ||
            throw(ArgumentError("operator :$name has a different Wannier dimension"))
        n_Rvectors(operator) == length(Rspace) ||
            throw(ArgumentError("operator :$name does not use the common R-space domain"))
    end
    length(centers) == n_wann || throw(
        DimensionMismatch("expected $n_wann Wannier centers, got $(length(centers))"),
    )
    stored_centers = Vector{Vec3{T}}(centers)
    isnothing(symmetry) || _check_symmetry_centers(stored_centers, symmetry)
    return TightBindingModel(
        crystal, stored_centers, Rspace, operators, symmetry, Val(:validated)
    )
end

# The centers of a symmetric tb are those of its Wannier symmetry, up to
# lattice vectors.
function _check_symmetry_centers(centers::AbstractVector, symmetry::WannierSymmetry)
    n_wannier(symmetry) == length(centers) || throw(
        DimensionMismatch("operators and Wannier symmetry have different basis sizes"),
    )
    all(
        isapprox(center - prescribed, round.(center - prescribed); atol = 1.0e-8)
            for (center, prescribed) in zip(centers, symmetry.centers)
    ) || throw(
        ArgumentError(
            "interpolation-basis centers do not match the Wannier symmetry centers",
        ),
    )
    return nothing
end

n_wannier(tb::TightBindingModel) = n_wannier(first(values(tb.operators)))
n_Rvectors(tb::TightBindingModel) = length(tb.Rspace)
real_lattice(tb::TightBindingModel) = tb.crystal.lattice
reciprocal_lattice(tb::TightBindingModel) = reciprocal_lattice(real_lattice(tb))

"""
    KPath(tb::TightBindingModel; n_points_first_segment = 100)

Standard high-symmetry k-point path of the crystal structure of `tb`, see
[`KPath(::Crystal)`](@ref), e.g. for `band_structure(tb, KPath(tb))`.
Requires `using Spglib` and `import Brillouin`; not `using Brillouin`, which
exports its own `KPath`.
"""
CrystalBase.KPath(tb::TightBindingModel; kwargs...) = KPath(tb.crystal; kwargs...)

_parity_label(::Even) = "T-even"
_parity_label(::Odd) = "T-odd"

_law_label(law::Scalar) = "scalar, " * _parity_label(law.time_reversal)
_law_label(law::PolarVector) = "polar vector, " * _parity_label(law.time_reversal)
_law_label(law::AxialVector) = "axial vector, " * _parity_label(law.time_reversal)
_law_label(law::CartesianTensor) = string(
    "rank-", law.rank, law.axial ? " axial" : "", " tensor, ",
    _parity_label(law.time_reversal),
)

function Base.show(io::IO, ::MIME"text/plain", tb::TightBindingModel)
    println(
        io, "TightBindingModel: ", formula_prefix(tb.crystal), n_wannier(tb), " WFs, ",
        n_Rvectors(tb), " R-vectors",
    )
    show_nested(io, tb.crystal)
    println(io)

    println(io, "  Wannier centers (fractional):")
    table = sprint() do table_io
        show_indexed_table(
            table_io, ["fractional center"], [fmt_vec3_column(tb.centers)];
            indent = "    ", index_header = "WF",
        )
    end
    println(io, rstrip(table))

    println(io, "  operators:")
    width = maximum(name -> textwidth(string(name)), keys(tb.operators))
    for (name, operator) in pairs(tb.operators)
        hermitian = operator.hermitian ? ", hermitian" : ""
        println(io, "    ", rpad(name, width), "  ", _law_label(operator.law), hermitian)
    end

    symmetry = isnothing(tb.symmetry) ? "none" : "$(n_symmetry_operations(tb.symmetry)) operations"
    print(io, "  symmetry: ", symmetry)
    return nothing
end

function Base.show(io::IO, tb::TightBindingModel)
    print(
        io, "TightBindingModel(", n_wannier(tb), " WFs, ", n_Rvectors(tb), " R-vectors, ",
        join(keys(tb.operators), ", "), ")",
    )
    return nothing
end
