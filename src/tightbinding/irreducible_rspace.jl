export RSpaceStorage, FullRspace, IrreducibleRspace

# Irreducible R storage (SM Sec. interp_symmetry_map, "A memory-saving
# variant"): a symmetric operator is stored by one coefficient block per orbit
# of its `(block, block, R)` triples under the group (and the Hermiticity pair
# for a Hermitian operator), the orbits of `_coefficient_orbits` over the
# R-vectors of the realization. Evaluation expands one chunk of R-vectors at a
# time into a dense buffer and runs the batched product of the full-domain
# evaluation on it, so the memory is that of the representatives plus one
# chunk and the work that of the full domain plus one expansion per kpoint
# batch. The Berry connection is stored centered by the Wannier centers, its
# homogeneous polar-vector form (SM Sec. positionSM), and the centers are
# restored on the R = 0 diagonal whenever it is expanded.
#
# Bridge: `orbit[i, j, iR] = k` and `element[i, j, iR] = ±ig`: the orbit of the
# triple and the element of G × {1, †} that maps the orbit's representative
# to it, negative for the adjoint; `k = 0` for a zero block. The stored orbits
# keep only their representatives, so the bookkeeping is these two compact
# tables, a few bytes per triple.

"""
How the R-space coefficients of a symmetric [`TightBindingModel`](@ref) are
stored: [`FullRspace`](@ref) or [`IrreducibleRspace`](@ref).
"""
abstract type RSpaceStorage end

"""
    FullRspace()

Store every R-space coefficient (default): evaluation is one batched matrix
product per kpoint batch.
"""
struct FullRspace <: RSpaceStorage end

"""
    IrreducibleRspace(; chunk_size = 256)

Store one coefficient block per symmetry orbit of the coefficients, up to
the order of the group (twice that for Hermitian operators) fewer numbers.
Evaluation expands `chunk_size` R-vectors at a time and runs the batched
product on them, so it costs the full-domain product plus one expansion per
kpoint batch, amortized once a batch holds more kpoints than the size of the
largest orbital block. Supported for operators with a homogeneous
transformation law and for the Berry connection.
"""
struct IrreducibleRspace <: RSpaceStorage
    """number of R-vectors expanded at once during evaluation"""
    chunk_size::Int

    function IrreducibleRspace(chunk_size::Integer)
        chunk_size > 0 || throw(ArgumentError("chunk_size must be positive"))
        return new(chunk_size)
    end
end
IrreducibleRspace(; chunk_size::Integer = 256) = IrreducibleRspace(chunk_size)

"""
The coefficients `n_wannier × n_wannier × component_size... × n_Rvectors` of a
symmetric operator stored by orbit representatives. An `AbstractArray` with
the layout of the dense coefficients, so code that reads them still works;
indexing expands one block at a time, and the Fourier kernels expand whole
chunks of R-vectors.

# Fields
$(FIELDS)
"""
struct IrreducibleCoefficients{T <: Complex, N, O <: _CoefficientOrbits, G} <: AbstractArray{T, N}
    """orbits of the triples over the R-vectors of the realization"""
    orbits::O

    """component representation of every operation, with the time-reversal
    parity"""
    component_reps::G

    """coefficient block of each orbit representative,
    `s_i × s_j × n_comps`"""
    representatives::Vector{Array{T, 3}}

    """orbit of every triple `(i, j, iR)`, 0 for a zero block"""
    orbit::Array{Int32, 3}

    """element mapping the orbit's representative to every triple, `ig` or
    `-ig` for the adjoint"""
    element::Array{Int16, 3}

    """Cartesian Wannier centers restored on the R = 0 diagonal (the Berry
    connection), or `nothing`"""
    center_shift::Union{Nothing, Vector{Vec3{Float64}}}

    """index of R = 0 among the R-vectors, or 0"""
    origin::Int

    """size of the dense coefficient array"""
    dims::NTuple{N, Int}

    """number of R-vectors expanded at once by the Fourier kernels"""
    chunk_size::Int
end

Base.size(A::IrreducibleCoefficients) = A.dims

n_components(A::IrreducibleCoefficients) = prod(A.dims[3:(end - 1)]; init = 1)

"""Block `(i, j)` at the R-vector `iR`, `s_i × s_j × n_comps`, centers not restored."""
function _member_block(A::IrreducibleCoefficients{T}, i::Integer, j::Integer, iR::Integer) where {T}
    k, e = A.orbit[i, j, iR], A.element[i, j, iR]
    Y = zeros(T, length(A.orbits.blocks.orbitals[i]), length(A.orbits.blocks.orbitals[j]), n_components(A))
    k == 0 && return Y
    oi, oj, _ = A.orbits.representatives[k]
    X = A.representatives[k]
    return _transform_block!(Y, X, A.orbits, A.component_reps, (Int(abs(e)), e < 0), oi, oj)
end

function Base.getindex(A::IrreducibleCoefficients{T, N}, I::Vararg{Int, N}) where {T, N}
    m, n, iR = I[1], I[2], I[N]
    blocks = A.orbits.blocks
    i, j = blocks.block[m], blocks.block[n]
    c = N == 3 ? 1 : LinearIndices(A.dims[3:(N - 1)])[I[3:(N - 1)]...]
    value = _member_block(A, i, j, iR)[findfirst(==(m), blocks.orbitals[i]), findfirst(==(n), blocks.orbitals[j]), c]
    if !isnothing(A.center_shift) && iR == A.origin && m == n
        value += A.center_shift[m][c]
    end
    return value
end

"""Expand the R-vectors `iRs` into `buffer`, `n_wann × n_wann × n_comps × length(iRs)`."""
function _expand_chunk!(buffer::AbstractArray{<:Complex, 4}, A::IrreducibleCoefficients, iRs)
    blocks = A.orbits.blocks
    fill!(buffer, 0)
    for (b, iR) in enumerate(iRs), j in 1:n_blocks(blocks), i in 1:n_blocks(blocks)
        k, e = A.orbit[i, j, iR], A.element[i, j, iR]
        Y = view(buffer, blocks.orbitals[i], blocks.orbitals[j], :, b)
        if k != 0
            oi, oj, _ = A.orbits.representatives[k]
            _transform_block!(Y, A.representatives[k], A.orbits, A.component_reps, (Int(abs(e)), e < 0), oi, oj)
        end
        if !isnothing(A.center_shift) && iR == A.origin && i == j
            for (p, m) in enumerate(blocks.orbitals[i]), c in axes(Y, 3)
                Y[p, p, c] += A.center_shift[m][c]
            end
        end
    end
    return buffer
end

"""
The irreducible storage of the dense symmetric coefficients `C` on the
R-vectors `vectors`: orbits over the vectors, each representative block
averaged over its stabilizer.
"""
function IrreducibleCoefficients(
        C::AbstractArray{T}, vectors::AbstractVector, symmetry::WannierSymmetry, law::OperatorLaw,
        lattice::AbstractMatrix; hermitian::Bool, center_shift = nothing, chunk_size::Integer = 256,
    ) where {T <: Complex}
    n_wann, n_Rvecs = size(C, 1), size(C, ndims(C))
    n_comps = n_components(law)
    packed = reshape(copy(C), n_wann, n_wann, n_comps, n_Rvecs)
    origin = something(findfirst(R -> all(iszero, R), vectors), 0)
    if !isnothing(center_shift)
        origin == 0 && throw(ArgumentError("the R-vectors do not contain R = 0"))
        for m in 1:n_wann, c in 1:n_comps
            packed[m, m, c, origin] -= center_shift[m][c]
        end
    end
    # seeds: the blocks above roundoff of the largest coefficient; a block that
    # is zero by symmetry carries only roundoff, and its orbit may leave the
    # replicas of its pair
    blocks = _orbital_blocks(symmetry)
    floor = 1.0e-12 * maximum(abs, packed; init = zero(real(T)))
    support = (i, j, iR) -> any(x -> abs(x) > floor, view(packed, blocks.orbitals[i], blocks.orbitals[j], :, iR))
    orbits = _coefficient_orbits(symmetry, vectors; hermitian, support)
    component_reps = _component_reps(law, symmetry, lattice)
    representatives = _representative_coefficients(packed, orbits, component_reps)
    A = _irreducible_coefficients(orbits, component_reps, representatives, center_shift, size(C), chunk_size)
    # the representatives must reproduce every coefficient: they do exactly
    # when the operator is symmetric on its realization
    buffer = Array{T}(undef, n_wann, n_wann, n_comps, min(chunk_size, n_Rvecs))
    reference = reshape(C, n_wann, n_wann, n_comps, n_Rvecs)
    scale = max(maximum(abs, reference; init = zero(real(T))), floatmin(real(T)))
    for chunk in Iterators.partition(1:n_Rvecs, chunk_size)
        expanded = _expand_chunk!(view(buffer, :, :, :, 1:length(chunk)), A, chunk)
        mismatch = maximum(abs, expanded .- view(reference, :, :, :, chunk))
        mismatch <= 1.0e-8 * scale || throw(
            ArgumentError(
                "the operator is not symmetric on its R-space realization (mismatch $mismatch); " *
                    "irreducible storage needs symmetrized coefficients",
            ),
        )
    end
    return A
end

function _evaluate_wannier_operator!(
        destination::AbstractArray,
        operator::WannierOperator{<:IrreducibleCoefficients},
        phase::AbstractMatrix,
    )
    A = operator.coefficients
    n_Rvecs = size(A, ndims(A))
    size(phase, 1) == n_Rvecs ||
        throw(DimensionMismatch("operator and phase-block domains differ"))
    n_wann, n_comps = size(A, 1), n_components(A)
    packed_destination = reshape(destination, :, size(phase, 2))
    fill!(packed_destination, 0)
    buffer = Array{eltype(A)}(undef, n_wann, n_wann, n_comps, min(A.chunk_size, n_Rvecs))
    for chunk in Iterators.partition(1:n_Rvecs, A.chunk_size)
        expanded = view(buffer, :, :, :, 1:length(chunk))
        _expand_chunk!(expanded, A, chunk)
        mul!(packed_destination, reshape(expanded, :, length(chunk)), view(phase, chunk, :), true, true)
    end
    return destination
end

function _evaluate_wannier_operator_gradient!(
        destination::AbstractArray,
        operator::WannierOperator{<:IrreducibleCoefficients},
        Rspace::RSpaceDomain,
        phase::AbstractMatrix,
        derivative_phase::AbstractMatrix,
        derivative_values::AbstractMatrix,
    )
    A = operator.coefficients
    n_Rvecs, n_kpts = size(A, ndims(A)), size(phase, 2)
    value_shape = size(A)[1:(end - 1)]
    size(destination) == (value_shape..., 3, n_kpts) || throw(
        DimensionMismatch("operator-gradient destination has the wrong shape"),
    )
    number_values = prod(value_shape)
    n_wann, n_comps = size(A, 1), n_components(A)
    fill!(destination, 0)
    packed_destination = reshape(destination, number_values, 3, n_kpts)
    buffer = Array{eltype(A)}(undef, n_wann, n_wann, n_comps, min(A.chunk_size, n_Rvecs))
    active = view(derivative_values, 1:number_values, :)
    for chunk in Iterators.partition(1:n_Rvecs, A.chunk_size)
        expanded = view(buffer, :, :, :, 1:length(chunk))
        _expand_chunk!(expanded, A, chunk)
        packed = reshape(expanded, number_values, length(chunk))
        dphase = view(derivative_phase, 1:length(chunk), :)
        for α in 1:3
            for ik in 1:n_kpts, (r, iR) in enumerate(chunk)
                dphase[r, ik] = im * Rspace.vectors_cart[iR][α] * phase[iR, ik]
            end
            mul!(active, packed, dphase)
            view(packed_destination, :, α, :) .+= active
        end
    end
    return destination
end

"""
`tb` with the coefficients of every operator stored by orbit representatives
under `tb.symmetry`, which must be set: the operators are symmetric under it.
"""
function _irreducible_storage(tb::TightBindingModel, storage::IrreducibleRspace)
    symmetry = tb.symmetry
    isnothing(symmetry) && throw(ArgumentError("irreducible R storage needs a symmetric TightBindingModel"))
    lattice = real_lattice(tb)
    cartesian_centers = [Vec3{Float64}(lattice * c) for c in symmetry.centers]
    operators = map(tb.operators) do operator
        law, center_shift = if operator.law isa _BerryConnectionLaw
            PolarVector(time_reversal = Even()), cartesian_centers
        elseif _supports_homogeneous_operator_symmetrization(operator.law)
            operator.law, nothing
        else
            throw(ArgumentError("irreducible R storage does not support the $(_law_label(operator.law)) law"))
        end
        A = IrreducibleCoefficients(
            operator.coefficients, tb.Rspace.vectors, symmetry, law, lattice;
            operator.hermitian, center_shift, storage.chunk_size,
        )
        WannierOperator(A, operator.law, operator.hermitian, Val(:validated))
    end
    return TightBindingModel(tb.crystal, tb.centers, tb.Rspace, operators, symmetry)
end

_with_storage(tb::TightBindingModel, ::FullRspace) = tb
_with_storage(tb::TightBindingModel, storage::IrreducibleRspace) = _irreducible_storage(tb, storage)

# Hermiticity halving on irreducible storage: orbits taken under G × {1, †}
# obey O(-R) = O(R)† by construction, and the chunks run over the R > 0 half.
_obeys_hermiticity_pairing(A::IrreducibleCoefficients, ::_HalfLattice, ::Real) = A.orbits.hermitian

function _evaluate_wannier_operator!(
        destination::AbstractArray, operator::WannierOperator{<:IrreducibleCoefficients},
        phase::AbstractMatrix, half_lattice::_HalfLattice,
    )
    A = operator.coefficients
    n_wann, n_comps, n_kpts = size(A, 1), n_components(A), size(phase, 2)
    packed_destination = reshape(destination, :, n_kpts)
    fill!(packed_destination, 0)
    buffer = Array{eltype(A)}(undef, n_wann, n_wann, n_comps, max(1, min(A.chunk_size, length(half_lattice.half))))
    for chunk in Iterators.partition(half_lattice.half, A.chunk_size)
        expanded = _expand_chunk!(view(buffer, :, :, :, 1:length(chunk)), A, chunk)
        mul!(packed_destination, reshape(expanded, :, length(chunk)), view(phase, chunk, :), true, true)
    end
    C0 = _expand_chunk!(view(buffer, :, :, :, 1:1), A, half_lattice.origin:half_lattice.origin)
    D = reshape(destination, n_wann, n_wann, n_comps, n_kpts)
    for ik in 1:n_kpts, c in 1:n_comps
        _add_adjoint!(view(D, :, :, c, ik), view(C0, :, :, c, 1))
    end
    return destination
end

function _evaluate_wannier_operator_gradient!(
        destination::AbstractArray, operator::WannierOperator{<:IrreducibleCoefficients},
        Rspace::RSpaceDomain, phase::AbstractMatrix, derivative_phase::AbstractMatrix,
        derivative_values::AbstractMatrix, half_lattice::_HalfLattice,
    )
    A = operator.coefficients
    n_kpts = size(phase, 2)
    value_shape = size(A)[1:(end - 1)]
    number_values = prod(value_shape)
    n_wann, n_comps = size(A, 1), n_components(A)
    fill!(destination, 0)
    packed_destination = reshape(destination, number_values, 3, n_kpts)
    buffer = Array{eltype(A)}(undef, n_wann, n_wann, n_comps, max(1, min(A.chunk_size, length(half_lattice.half))))
    active = view(derivative_values, 1:number_values, :)
    for chunk in Iterators.partition(half_lattice.half, A.chunk_size)
        expanded = _expand_chunk!(view(buffer, :, :, :, 1:length(chunk)), A, chunk)
        packed = reshape(expanded, number_values, length(chunk))
        dphase = view(derivative_phase, 1:length(chunk), :)
        for α in 1:3
            for ik in 1:n_kpts, (r, iR) in enumerate(chunk)
                dphase[r, ik] = im * Rspace.vectors_cart[iR][α] * phase[iR, ik]
            end
            mul!(active, packed, dphase)
            view(packed_destination, :, α, :) .+= active
        end
    end
    D = reshape(destination, n_wann, n_wann, n_comps, 3, n_kpts)
    for ik in 1:n_kpts, α in 1:3, c in 1:n_comps
        _add_adjoint!(view(D, :, :, c, α, ik), nothing)
    end
    return destination
end

"""
`IrreducibleCoefficients` from orbits over the R-vectors of a realization and
the blocks of their representatives, with the member table of the orbits.
"""
function _irreducible_coefficients(
        orbits::_CoefficientOrbits{_LatticeSpace}, component_reps, representatives::Vector{Array{T, 3}},
        center_shift, dims::Tuple, chunk_size::Integer,
    ) where {T <: Complex}
    n_blks, n_Rvecs = n_blocks(orbits.blocks), n_vectors(orbits.space)
    length(orbits.actions) <= typemax(Int16) && length(orbits.members) <= typemax(Int32) ||
        throw(ArgumentError("too many orbits or operations for the compact member tables"))
    orbit = zeros(Int32, n_blks, n_blks, n_Rvecs)
    element = zeros(Int16, n_blks, n_blks, n_Rvecs)
    for k in eachindex(orbits.members), (triple, (ig, adjoint)) in zip(orbits.members[k], orbits.elements[k])
        orbit[triple...] = k
        element[triple...] = adjoint ? -ig : ig
    end
    # the member lists are in the tables now; keep the representatives only
    n_orbs = length(orbits.representatives)
    empty_lists(T) = fill(T[], n_orbs)   # one shared, never mutated, empty list
    orbits = _CoefficientOrbits(
        orbits.space, orbits.blocks, orbits.actions, orbits.hermitian, orbits.representatives,
        empty_lists(NTuple{3, Int}), empty_lists(Tuple{Int, Bool}), empty_lists(Tuple{Int, Bool}),
    )
    origin = get(orbits.space.index, Vec3{Int}(0, 0, 0), 0)
    shift = isnothing(center_shift) ? nothing : Vector{Vec3{Float64}}(center_shift)
    isnothing(shift) || origin != 0 || throw(ArgumentError("the R-vectors do not contain R = 0"))
    return IrreducibleCoefficients{T, length(dims), typeof(orbits), typeof(component_reps)}(
        orbits, component_reps, representatives, orbit, element, shift, origin, dims, chunk_size,
    )
end

"""
The common fractional center of the orbitals of each block, or `nothing` when
a block holds orbitals with different centers: a minimum-distance selection
per block pair needs one center difference per pair.
"""
function _block_centers(symmetry::WannierSymmetry, blocks::_OrbitalBlocks; atol::Real = 1.0e-10)
    centers = Vec3{Float64}[]
    for orbitals in blocks.orbitals
        c = symmetry.centers[first(orbitals)]
        all(o -> maximum(abs, symmetry.centers[o] - c) <= atol, orbitals) || return nothing
        push!(centers, c)
    end
    return centers
end

"""
Orbits of the realization triples `(i, j, R)` of a minimum-distance selection,
built from the class orbits without the selection of every pair (SM Sec.
interp_symmetry_map, "A memory-saving variant"). Each class representative
`(i, j, c)` seeds the realization triples `(i, j, c + T)` of its tied nearest
supercell translations `T`, with weight `1/|T|`; the group action then grows
their orbits, which by the covariance of the selection (SM Eq.
MDRS_covariance) cover the replicas of every class triple. Returns the orbits
over the sorted R-vectors they reach, and for each realization orbit the
class orbit it comes from and its weight. The total number of realization
triples is checked against the replicas of all class triples.
"""
function _realization_orbits(
        class_orbits::_CoefficientOrbits{_ClassSpace}, block_centers::AbstractVector,
        lattice::AbstractMatrix, scheme::MinimumDistance,
    )
    N = class_orbits.space.kgrid
    actions, blocks = class_orbits.actions, class_orbits.blocks
    n_blks = n_blocks(blocks)
    supercell = Mat3{Float64}(lattice * Diagonal(N))
    supercell_inverse = inv(supercell)
    replicas(i, j, c) = _nearest_supercell_translations(
        lattice * (c + block_centers[j] - block_centers[i]), supercell, supercell_inverse, N;
        atol = scheme.atol, max_radius = scheme.max_cell + 1,
    )
    elements = [(ig, adjoint) for adjoint in (class_orbits.hermitian ? (false, true) : (false,)) for ig in eachindex(actions)]
    function act(element, (i, j, R))
        ig, adjoint = element
        a = actions[ig]
        v = Vec3{Int}(a.W * R + a.translation[j] - a.translation[i])
        gi, gj = a.image[i], a.image[j]
        return adjoint ? (gj, gi, -v) : (gi, gj, v)
    end
    visited = Set{Tuple{Int, Int, Vec3{Int}}}()
    representatives = Tuple{Int, Int, Vec3{Int}}[]
    members = Vector{Tuple{Int, Int, Vec3{Int}}}[]
    member_elements = Vector{Tuple{Int, Bool}}[]
    stabilizers = Vector{Tuple{Int, Bool}}[]
    source, weight = Int[], Float64[]
    for (k, (i, j, ic)) in enumerate(class_orbits.representatives)
        c = _class_vector(ic, N)
        Ts = replicas(i, j, c)
        for T in Ts
            seed = (i, j, Vec3{Int}(c + T))
            seed in visited && continue
            orbit, orbit_elements, stabilizer = Tuple{Int, Int, Vec3{Int}}[], Tuple{Int, Bool}[], Tuple{Int, Bool}[]
            for element in elements
                member = act(element, seed)
                member == seed && push!(stabilizer, element)
                member in visited && continue
                push!(visited, member)
                push!(orbit, member)
                push!(orbit_elements, element)
            end
            p = findfirst(==(seed), orbit)
            orbit[1], orbit[p] = orbit[p], orbit[1]
            orbit_elements[1], orbit_elements[p] = orbit_elements[p], orbit_elements[1]
            push!(representatives, seed)
            push!(members, orbit)
            push!(member_elements, orbit_elements)
            push!(stabilizers, stabilizer)
            push!(source, k)
            push!(weight, inv(length(Ts)))
        end
    end
    # every class triple must be covered by exactly its own replicas
    expected = sum(length(replicas(i, j, _class_vector(ic, N))) for ic in 1:n_vectors(class_orbits.space), j in 1:n_blks, i in 1:n_blks)
    length(visited) == expected || throw(
        ArgumentError(
            "the minimum-distance replicas are not closed under the symmetry operations " *
                "($(length(visited)) triples reached, $expected expected); the centers must be symmetric",
        ),
    )
    space = _LatticeSpace(sort!(unique!([R for (_, _, R) in visited]); by = Tuple))
    to_index((i, j, R)) = (i, j, space.index[R])
    orbits = _CoefficientOrbits(
        space, blocks, actions, class_orbits.hermitian, map(to_index, representatives),
        [map(to_index, orbit) for orbit in members], member_elements, stabilizers,
    )
    return (; orbits, source, weight)
end

"""
The `TightBindingModel` of the IBZ construction in irreducible storage, built
from the class representatives `items = (representatives, recipe,
description, component_reps)` of every operator through `_realization_orbits`,
without forming the class-level, selected or dense coefficients.
"""
function _direct_irreducible_tightbinding_model(
        crystal, symmetry::WannierSymmetry, orbits_of, items, descriptions::NamedTuple,
        lattice::AbstractMatrix, cartesian_centers, scheme::MinimumDistance, storage::IrreducibleRspace,
    )
    blocks = first(values(orbits_of)).blocks
    block_centers = _block_centers(symmetry, blocks)
    realization_of = Dict(h => _realization_orbits(orbits_of[h], block_centers, lattice, scheme) for h in keys(orbits_of))
    vectors = first(values(realization_of)).orbits.space.vectors
    all(r -> r.orbits.space.vectors == vectors, values(realization_of)) ||
        error("the realizations of the Hermitian and non-Hermitian orbits differ")
    domain = RSpaceDomain(lattice, vectors)
    domain.vectors == vectors || error("the realization R-vectors are not in canonical order")
    n_wann = n_wannier(symmetry)
    operators = map(items) do (representatives, recipe, description, component_reps)
        realization = realization_of[description.hermitian]
        blocks_real = [representatives[k] .* w for (k, w) in zip(realization.source, realization.weight)]
        # orbits of blocks that are zero by symmetry store nothing, as for
        # the compressed dense model
        floor = 1.0e-12 * maximum(X -> maximum(abs, X; init = 0.0), blocks_real; init = 0.0)
        keep = [maximum(abs, X; init = 0.0) > floor for X in blocks_real]
        dims = (n_wann, n_wann, component_size(description.law)..., length(vectors))
        center_shift = recipe.center_shift ? cartesian_centers : nothing
        A = _irreducible_coefficients(
            _orbit_subset(realization.orbits, keep), component_reps, blocks_real[keep], center_shift, dims, storage.chunk_size,
        )
        WannierOperator(A, description.law, description.hermitian, Val(:validated))
    end
    return TightBindingModel(crystal, symmetry.centers, domain, NamedTuple{keys(descriptions)}(operators), symmetry)
end

"""The orbits of `orbits` flagged in `keep`; the triples of the others are zero blocks."""
_orbit_subset(orbits::_CoefficientOrbits, keep::AbstractVector{Bool}) = _CoefficientOrbits(
    orbits.space, orbits.blocks, orbits.actions, orbits.hermitian, orbits.representatives[keep],
    orbits.members[keep], orbits.elements[keep], orbits.stabilizers[keep],
)
