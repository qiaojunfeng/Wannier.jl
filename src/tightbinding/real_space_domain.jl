export WignerSeitz, MinimumDistance

# Real-space domain of a `TightBindingModel`: the replica-selection scheme
# (WS or MDRS) and the lattice vectors it selects. The selection itself is in
# `replica_selection.jl`.

abstract type RealSpaceScheme end

"""
Select real-space representatives in the Wigner--Seitz cell.

# Fields
$(FIELDS)
"""
struct WignerSeitz{T <: Real} <: RealSpaceScheme
    """distance tolerance for equidistant representatives, in Å (wannier90
    `ws_distance_tol`)"""
    atol::T

    """search size: supercell translations up to `max_cell` in each direction
    are searched, nonnegative (wannier90 `ws_search_size`)"""
    max_cell::Int

    function WignerSeitz(atol::T, max_cell::Integer) where {T <: Real}
        max_cell >= 0 || throw(ArgumentError("max_cell must be nonnegative"))
        return new{T}(atol, Int(max_cell))
    end
end

function WignerSeitz(
        ;
        atol::Real = default_w90_ws_distance_tol(),
        max_cell::Integer = default_w90_ws_search_size(),
    )
    return WignerSeitz(float(atol), Int(max_cell))
end

"""
Select the nearest real-space representatives for each Wannier-orbital pair.

# Fields
$(FIELDS)
"""
struct MinimumDistance{T <: Real} <: RealSpaceScheme
    """distance tolerance for equidistant representatives, in Å (wannier90
    `ws_distance_tol`)"""
    atol::T

    """search size: supercell translations up to `max_cell` in each direction
    are searched, nonnegative (wannier90 `ws_search_size`)"""
    max_cell::Int

    function MinimumDistance(atol::T, max_cell::Integer) where {T <: Real}
        max_cell >= 0 || throw(ArgumentError("max_cell must be nonnegative"))
        return new{T}(atol, Int(max_cell))
    end
end

function MinimumDistance(
        ;
        atol::Real = default_w90_ws_distance_tol(),
        max_cell::Integer = default_w90_ws_search_size(),
    )
    return MinimumDistance(float(atol), Int(max_cell))
end

"""
    RealSpaceDomain(lattice, vectors)

A canonical finite set of lattice translations shared by every primitive
operator in an [`TightBindingModel`](@ref).

# Fields
$(FIELDS)
"""
struct RealSpaceDomain{T <: Real}
    """lattice translations in integer fractional coordinates, unique and
    sorted; length `n_Rvectors`"""
    vectors::Vector{Vec3{Int}}

    """the corresponding vectors in Cartesian coordinates, `lattice * R`"""
    cartesian_vectors::Vector{Vec3{T}}

    """index of each translation in `vectors`"""
    vector_index::Dict{Vec3{Int}, Int}

    function RealSpaceDomain{T}(
            vectors::Vector{Vec3{Int}},
            cartesian_vectors::Vector{Vec3{T}},
            vector_index::Dict{Vec3{Int}, Int},
            ::Val{:validated},
        ) where {T <: Real}
        return new{T}(vectors, cartesian_vectors, vector_index)
    end
end

function RealSpaceDomain(lattice::AbstractMatrix, vectors::AbstractVector)
    size(lattice) == (3, 3) || throw(ArgumentError("lattice must be a 3 × 3 matrix"))
    isempty(vectors) && throw(ArgumentError("a real-space domain cannot be empty"))

    integer_vectors = map(vectors) do vector
        length(vector) == 3 || throw(ArgumentError("each real-space vector must have length three"))
        return Vec3{Int}(vector)
    end
    length(unique(integer_vectors)) == length(integer_vectors) ||
        throw(ArgumentError("real-space vectors must be unique"))
    sort!(integer_vectors; by = Tuple)

    T = float(eltype(lattice))
    lattice_matrix = Mat3{T}(lattice)
    cartesian_vectors = map(integer_vectors) do vector
        Vec3{T}(lattice_matrix * vector)
    end
    vector_index = Dict(vector => index for (index, vector) in enumerate(integer_vectors))
    return RealSpaceDomain{T}(
        integer_vectors, cartesian_vectors, vector_index, Val(:validated)
    )
end

Base.length(real_space::RealSpaceDomain) = length(real_space.vectors)
Base.getindex(real_space::RealSpaceDomain, index::Integer) = real_space.vectors[index]
Base.iterate(real_space::RealSpaceDomain, state...) = iterate(real_space.vectors, state...)
n_Rvectors(real_space::RealSpaceDomain) = length(real_space)
