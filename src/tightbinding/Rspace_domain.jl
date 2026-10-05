# R-space domain of a `TightBindingModel`: the canonical set of R-vectors that
# every `WannierOperator` of the model is defined on. The `RSpaceScheme` that
# selects them is in `Rspace_scheme.jl`.

"""
    RSpaceDomain(lattice, vectors)

A canonical finite set of R-vectors (Bravais translations), the common domain
of every [`WannierOperator`](@ref) of a [`TightBindingModel`](@ref). It is a
finite subset of R-space, the Fourier dual of k-space.

# Fields
$(FIELDS)
"""
struct RSpaceDomain{T <: Real}
    """lattice translations in integer fractional coordinates, unique and
    sorted; length `n_Rvectors`"""
    vectors::Vector{Vec3{Int}}

    """the corresponding vectors in Cartesian coordinates, `lattice * R`"""
    vectors_cart::Vector{Vec3{T}}

    """index of each translation in `vectors`; look it up with
    `index_Rvector(Rspace, R)`"""
    vector_index::Dict{Vec3{Int}, Int}

    function RSpaceDomain{T}(
            vectors::Vector{Vec3{Int}},
            vectors_cart::Vector{Vec3{T}},
            vector_index::Dict{Vec3{Int}, Int},
            ::Val{:validated},
        ) where {T <: Real}
        return new{T}(vectors, vectors_cart, vector_index)
    end
end

function RSpaceDomain(lattice::AbstractMatrix, vectors::AbstractVector)
    size(lattice) == (3, 3) || throw(ArgumentError("lattice must be a 3 × 3 matrix"))
    isempty(vectors) && throw(ArgumentError("an R-space domain cannot be empty"))

    integer_vectors = map(vectors) do vector
        length(vector) == 3 || throw(ArgumentError("each R-vector must have length three"))
        return Vec3{Int}(vector)
    end
    length(unique(integer_vectors)) == length(integer_vectors) ||
        throw(ArgumentError("R-vectors must be unique"))
    sort!(integer_vectors; by = Tuple)

    T = float(eltype(lattice))
    lattice_matrix = Mat3{T}(lattice)
    vectors_cart = map(integer_vectors) do vector
        Vec3{T}(lattice_matrix * vector)
    end
    vector_index = Dict(vector => index for (index, vector) in enumerate(integer_vectors))
    return RSpaceDomain{T}(
        integer_vectors, vectors_cart, vector_index, Val(:validated)
    )
end

Base.length(Rspace::RSpaceDomain) = length(Rspace.vectors)
Base.getindex(Rspace::RSpaceDomain, index::Integer) = Rspace.vectors[index]
Base.iterate(Rspace::RSpaceDomain, state...) = iterate(Rspace.vectors, state...)
n_Rvectors(Rspace::RSpaceDomain) = length(Rspace)
Base.in(R::AbstractVector, Rspace::RSpaceDomain) = haskey(Rspace.vector_index, R)

"""
    index_Rvector(Rspace, R)

Position of the R-vector `R` (integer fractional coordinates) in
`Rspace.vectors`, so that `Rspace[index_Rvector(Rspace, R)] == R`. Throws a
`KeyError` if `R` is not in the domain; test membership with `R in Rspace`.
"""
index_Rvector(Rspace::RSpaceDomain, R::AbstractVector) = Rspace.vector_index[R]
