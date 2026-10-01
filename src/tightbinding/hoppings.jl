# `TightBindingModel` from a list of hoppings, the entry point of analytic
# models. Conventions in the header of `to_model.jl`.

"""
    TightBindingModel(crystal, centers, hoppings; position)
    TightBindingModel(lattice, centers, hoppings; position)

Analytic tight-binding model from a table of real-space hoppings
`hoppings[R] = H(R)` with `H(R)_{mn} = ⟨w_{m0}|Ĥ|w_{nR}⟩` (`R` an integer
lattice vector, `H(R)` an `n × n` matrix). Missing `-R` partners are completed
by Hermiticity. `centers` are the fractional orbital centers. The structure is
a [`Crystal`](@ref), or a bare column-vector `lattice` (Å), in which case a
dummy atom `X` is placed at every center. `position` optionally gives on-site
or general position matrix elements as a table `position[R]` of `n × n × 3`
arrays (Cartesian components, Å); when omitted the position operator is
diagonal in the basis with the given centers.
"""
function TightBindingModel(
        lattice::AbstractMatrix,
        centers::AbstractVector,
        hoppings::AbstractDict;
        kwargs...,
    )
    crystal = Crystal(lattice, centers, fill(CrystalBase.DUMMY_SYMBOL, length(centers)))
    return TightBindingModel(crystal, centers, hoppings; kwargs...)
end

function TightBindingModel(
        crystal::Crystal,
        centers::AbstractVector,
        hoppings::AbstractDict;
        position::Union{Nothing, AbstractDict} = nothing,
    )
    lattice = crystal.lattice
    n = length(centers)
    table = Dict{Vec3{Int}, Matrix{ComplexF64}}()
    for (R, H) in hoppings
        size(H) == (n, n) || throw(DimensionMismatch("hopping block for R = $R is not $n × $n"))
        table[Vec3{Int}(R)] = Matrix{ComplexF64}(H)
    end
    for (R, H) in collect(table)
        haskey(table, -R) || (table[-R] = Matrix(H'))
        isapprox(table[-R], H'; atol = 1.0e-10) ||
            throw(ArgumentError("hoppings are not Hermitian: H(-R) ≠ H(R)† for R = $R"))
    end
    Rs = collect(keys(table))
    isnothing(position) || union!(Rs, Vec3{Int}.(keys(position)))
    domain = RealSpaceDomain(lattice, Rs)
    coefficients = zeros(ComplexF64, n, n, length(domain))
    for (iR, R) in enumerate(domain.vectors)
        haskey(table, R) && (coefficients[:, :, iR] .= table[R])
    end
    hamiltonian = RealSpaceOperator(
        coefficients, Scalar(; time_reversal = Even()), domain; hermitian = true
    )
    operators = (; hamiltonian)
    if !isnothing(position)
        rcoef = zeros(ComplexF64, n, n, 3, length(domain))
        for (R, r) in position
            size(r) == (n, n, 3) || throw(DimensionMismatch("position block for R = $R is not $n × $n × 3"))
            rcoef[:, :, :, domain.vector_index[Vec3{Int}(R)]] .= r
        end
        operators = merge(
            operators,
            (; position = RealSpaceOperator(rcoef, PolarVector(; time_reversal = Even()), domain; hermitian = true)),
        )
    end
    basis = _wannier_basis(centers, n, eltype(lattice))
    return TightBindingModel(crystal, basis, domain, operators, nothing)
end
