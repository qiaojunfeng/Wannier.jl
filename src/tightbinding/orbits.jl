# Orbits of Wannier-operator coefficients under the operations of a
# `WannierSymmetry`: the bookkeeping of the orbit-representative construction and
# of the irreducible R-space storage of SM Sec. interp_symmetry_map.
#
# The unit is a triple (i, j, c) of Wannier blocks i, j and a supercell class
# c ∈ Z³/NZ³ of R-vectors, N the kgrid. A block is a set of Wannier functions
# that the orbital representations mix, so D(g) maps block i onto one block
# g·i through its dense submatrix D[g·i, i] (D̃ is block monomial, SM Remark
# monomial). The quotient coefficients of a kgrid (SM Eq.
# quotient_coefficient) are indexed by classes, and the orbit map (SM Eq.
# hopping_orbit_map) is well defined on classes when every W maps the
# supercell lattice to itself:
#   g: (i, j, c) ↦ (g·i, g·j, W c + t_j − t_i mod N),
#      X ↦ Γ(g) ⊗ D[g·i, i] 𝒦_g[X] D[g·j, j]†,
# with t_i = `translations[ig]` of the columns of block i and Γ(g) the
# component representation of the operator law times its time-reversal
# parity under an antiunitary g (SM Eq. Rspace_symmetrization). For a
# Hermitian operator the Hermiticity pair (SM Sec. Rspace_hermiticity) adds
#   †: (i, j, c) ↦ (j, i, −c),  X ↦ X†,
# which commutes with every g, so the orbits are taken under G × {1, †}.
#
# The same orbits act on the R-vectors of a realization instead of classes
# (`_LatticeSpace`), the set the minimum-distance replicas of a covariant
# gauge keep closed (SM Eq. MDRS_covariance): the irreducible R storage.
#
# Bridge: `X` is one coefficient block, `s_i × s_j × n_comps`; an element of
# G × {1, †} is a pair `(ig, adjoint)`; `Γ` is `component_reps[ig]`. A class
# is stored by its linear index `ic` into the kgrid, `c = (c₁, c₂, c₃)` with
# `0 ≤ cₐ < Nₐ` and `ic = 1 + c₁ + N₁(c₂ + N₂c₃)`, the index of the
# class-level coefficient arrays `n_wann × n_wann × n_comps × n_classes`; an
# R-vector of a `_LatticeSpace` by its position in `vectors`.

"""
Partition of the Wannier functions into blocks: the sets that the orbital
representations of a [`WannierSymmetry`](@ref) mix.

# Fields
$(FIELDS)
"""
struct _OrbitalBlocks
    """Wannier functions of each block, in ascending order"""
    orbitals::Vector{Vector{Int}}

    """block of each Wannier function"""
    block::Vector{Int}
end

n_blocks(blocks::_OrbitalBlocks) = length(blocks.orbitals)

"""
Action of one operation ĝ on the blocks: the block permutation, the cell
shift of each block and the submatrices of ``D(ĝ)`` between them.

# Fields
$(FIELDS)
"""
struct _BlockAction
    """rotation part of ĝ on fractional coordinates"""
    W::Mat3{Int}

    """whether ĝ is antiunitary, 𝒦_g = complex conjugation"""
    trev::Bool

    """operation index `ig` of ĝ⁻¹"""
    inverse::Int

    """image block `g·i` of each block `i`"""
    image::Vector{Int}

    """integer cell shift `t_i` of each block, `translations[ig]` of its
    columns"""
    translation::Vector{Vec3{Int}}

    """submatrix `D[g·i, i]` of each block `i`"""
    D::Vector{Matrix{ComplexF64}}
end

"""
Index space of the third member of a coefficient triple: the supercell
classes of a kgrid (`_ClassSpace`) or the R-vectors of a realization
(`_LatticeSpace`).
"""
abstract type _VectorSpace end

"""
The supercell classes ``\\mathbb Z^3/N\\mathbb Z^3`` of the kgrid `N`.

# Fields
$(FIELDS)
"""
struct _ClassSpace <: _VectorSpace
    """size of the kgrid whose supercell defines the classes"""
    kgrid::Vec3{Int}
end

"""
A finite set of R-vectors, closed under the orbit map.

# Fields
$(FIELDS)
"""
struct _LatticeSpace <: _VectorSpace
    """the R-vectors, in integer fractional coordinates"""
    vectors::Vector{Vec3{Int}}

    """position of each R-vector in `vectors`"""
    index::Dict{Vec3{Int}, Int}
end

_LatticeSpace(vectors::AbstractVector) = _LatticeSpace(
    Vector{Vec3{Int}}(vectors), Dict(Vec3{Int}(R) => i for (i, R) in enumerate(vectors)),
)

n_vectors(space::_ClassSpace) = prod(space.kgrid)
n_vectors(space::_LatticeSpace) = length(space.vectors)
_vector(space::_ClassSpace, i::Integer) = _class_vector(i, space.kgrid)
_vector(space::_LatticeSpace, i::Integer) = space.vectors[i]
_vector_index(space::_ClassSpace, v) = _class_index(_reduce_class(v, space.kgrid), space.kgrid)
function _vector_index(space::_LatticeSpace, v)
    i = get(space.index, Vec3{Int}(v), 0)
    i == 0 && throw(ArgumentError("the R-vectors are not closed under the symmetry operations: $(Tuple(v)) is missing"))
    return i
end

"""
Orbits of the coefficient triples `(i, j, c)` of a kgrid under the
operations of a [`WannierSymmetry`](@ref), and under the Hermiticity pair
when `hermitian`. Each orbit has one representative triple, the element of
G × {1, †} reaching each member from it, and the stabilizer of the
representative.

# Fields
$(FIELDS)
"""
struct _CoefficientOrbits{S <: _VectorSpace}
    """the index space of the third member of a triple: kgrid classes or
    R-vectors"""
    space::S

    """the Wannier blocks"""
    blocks::_OrbitalBlocks

    """the action of each operation, in operation order"""
    actions::Vector{_BlockAction}

    """whether the orbits include the Hermiticity pair"""
    hermitian::Bool

    """representative triple `(i, j, ic)` of each orbit"""
    representatives::Vector{NTuple{3, Int}}

    """member triples of each orbit, the representative first"""
    members::Vector{Vector{NTuple{3, Int}}}

    """for each member, an element `(ig, adjoint)` mapping the representative
    to it"""
    elements::Vector{Vector{Tuple{Int, Bool}}}

    """elements `(ig, adjoint)` fixing the representative of each orbit"""
    stabilizers::Vector{Vector{Tuple{Int, Bool}}}
end

n_orbits(orbits::_CoefficientOrbits) = length(orbits.representatives)
n_classes(orbits::_CoefficientOrbits) = n_vectors(orbits.space)
_group_order(orbits::_CoefficientOrbits) =
    length(orbits.actions) * (orbits.hermitian ? 2 : 1)

_class_index(c, N) = 1 + c[1] + N[1] * (c[2] + N[2] * c[3])

function _class_vector(ic::Integer, N)
    r = ic - 1
    c1 = r % N[1]
    r ÷= N[1]
    return Vec3{Int}(c1, r % N[2], r ÷ N[2])
end

_reduce_class(v, N) = Vec3{Int}(mod(v[1], N[1]), mod(v[2], N[2]), mod(v[3], N[3]))

function _orbital_blocks(symmetry::WannierSymmetry; atol::Real = 1.0e-8)
    n_wann = n_wannier(symmetry)
    parent = collect(1:n_wann)
    function root(a)
        while parent[a] != a
            parent[a] = parent[parent[a]]
            a = parent[a]
        end
        return a
    end
    function join!(a, b)
        ra, rb = root(a), root(b)
        ra == rb || (parent[max(ra, rb)] = min(ra, rb))
        return nothing
    end
    for rep in symmetry.orbital_reps
        nonzero = abs.(rep.D) .> atol
        # the rows reached from one column form one block, and so do the
        # columns reaching one row
        for n in 1:n_wann
            rows = findall(view(nonzero, :, n))
            foreach(m -> join!(first(rows), m), rows)
            columns = findall(view(nonzero, n, :))
            foreach(m -> join!(first(columns), m), columns)
        end
    end
    roots = unique(root(a) for a in 1:n_wann)
    orbitals = [findall(a -> root(a) == r, 1:n_wann) for r in roots]
    block = zeros(Int, n_wann)
    for (ib, members) in enumerate(orbitals)
        block[members] .= ib
    end
    return _OrbitalBlocks(orbitals, block)
end

function _block_actions(symmetry::WannierSymmetry, blocks::_OrbitalBlocks; atol::Real = 1.0e-8)
    return map(enumerate(symmetry.symops)) do (ig, op)
        D = symmetry.orbital_reps[ig].D
        image = map(blocks.orbitals) do columns
            rows = findall(m -> any(n -> abs(D[m, n]) > atol, columns), axes(D, 1))
            targets = unique(blocks.block[rows])
            length(targets) == 1 && length(rows) == length(columns) || throw(
                ArgumentError("operation $(op.comment) does not map a Wannier block onto one block"),
            )
            only(targets)
        end
        translation = map(blocks.orbitals) do columns
            shifts = unique(symmetry.translations[ig][columns])
            length(shifts) == 1 || throw(
                ArgumentError(
                    "the Wannier functions of a block have different cell shifts under " *
                        "$(op.comment); their centers must coincide",
                ),
            )
            only(shifts)
        end
        submatrices = [
            Matrix{ComplexF64}(D[blocks.orbitals[image[ib]], columns])
                for (ib, columns) in enumerate(blocks.orbitals)
        ]
        _BlockAction(Mat3{Int}(op.W), op.time_reversal, op.ig_inv, image, translation, submatrices)
    end
end

function _check_kgrid_compatible(actions::AbstractVector{_BlockAction}, N)
    for a in actions, axis in 1:3
        column = a.W[:, axis] * N[axis]
        all(mod(column[b], N[b]) == 0 for b in 1:3) || throw(
            ArgumentError(
                "kgrid $(Tuple(N)) is not compatible with the symmetry operations: " *
                    "a rotation does not map the supercell lattice to itself",
            ),
        )
    end
    return nothing
end

"""Triple `(g·i, g·j, ·)` reached from `(i, j, ic)` by the element `(ig, adjoint)`."""
function _act(actions::AbstractVector{_BlockAction}, space::_VectorSpace, element::Tuple{Int, Bool}, triple::NTuple{3, Int})
    ig, adjoint = element
    i, j, ic = triple
    a = actions[ig]
    v = a.W * _vector(space, ic) + a.translation[j] - a.translation[i]
    gi, gj = a.image[i], a.image[j]
    adjoint && return (gj, gi, _vector_index(space, -v))
    return (gi, gj, _vector_index(space, v))
end

function _coefficient_orbits(
        symmetry::WannierSymmetry, kgrid::AbstractVector{<:Integer};
        hermitian::Bool, atol::Real = 1.0e-8,
    )
    N = Vec3{Int}(kgrid)
    all(>(0), N) || throw(ArgumentError("kgrid sizes must be positive"))
    blocks = _orbital_blocks(symmetry; atol)
    actions = _block_actions(symmetry, blocks; atol)
    _check_kgrid_compatible(actions, N)
    return _coefficient_orbits(_ClassSpace(N), blocks, actions; hermitian)
end

"""
Orbits of the triples `(i, j, iR)` over the R-vectors `vectors` of a
realization. Only the triples in `support(i, j, iR)` seed an orbit, the
nonzero blocks of a symmetric operator: the realization is the union of the
replicas of every block pair, and only each pair's own replicas are closed
under the orbit map. Images of a seed may be any triple of the realization.
"""
function _coefficient_orbits(
        symmetry::WannierSymmetry, vectors::AbstractVector{<:AbstractVector{<:Integer}};
        hermitian::Bool, support = (i, j, iR) -> true, atol::Real = 1.0e-8,
    )
    blocks = _orbital_blocks(symmetry; atol)
    actions = _block_actions(symmetry, blocks; atol)
    return _coefficient_orbits(_LatticeSpace(vectors), blocks, actions; hermitian, support)
end

function _coefficient_orbits(
        space::_VectorSpace, blocks::_OrbitalBlocks, actions::AbstractVector{_BlockAction};
        hermitian::Bool, support = (i, j, ic) -> true,
    )

    elements = [(ig, adjoint) for adjoint in (hermitian ? (false, true) : (false,)) for ig in eachindex(actions)]
    n_blks, n_cls = n_blocks(blocks), n_vectors(space)
    visited = falses(n_blks, n_blks, n_cls)
    representatives = NTuple{3, Int}[]
    members = Vector{NTuple{3, Int}}[]
    member_elements = Vector{Tuple{Int, Bool}}[]
    stabilizers = Vector{Tuple{Int, Bool}}[]
    # classes outermost, so that the representatives gather on the classes
    # of lowest index and share few distinct R-vectors
    for ic in 1:n_cls, j in 1:n_blks, i in 1:n_blks
        (visited[i, j, ic] || !support(i, j, ic)) && continue
        representative = (i, j, ic)
        orbit = NTuple{3, Int}[]
        orbit_elements = Tuple{Int, Bool}[]
        stabilizer = Tuple{Int, Bool}[]
        for element in elements
            member = _act(actions, space, element, representative)
            member == representative && push!(stabilizer, element)
            visited[member...] && continue
            visited[member...] = true
            push!(orbit, member)
            push!(orbit_elements, element)
        end
        # the identity is the first unitary element only if listed first;
        # move the representative to the front in any case
        k = findfirst(==(representative), orbit)
        orbit[1], orbit[k] = orbit[k], orbit[1]
        orbit_elements[1], orbit_elements[k] = orbit_elements[k], orbit_elements[1]
        push!(representatives, representative)
        push!(members, orbit)
        push!(member_elements, orbit_elements)
        push!(stabilizers, stabilizer)
    end
    return _CoefficientOrbits(space, blocks, actions, hermitian, representatives, members, member_elements, stabilizers)
end

"""
Component representation `Γ(g)` of `law` for every operation of `symmetry`,
times the time-reversal parity of the law under the antiunitary ones.
"""
function _component_reps(law::OperatorLaw, symmetry::WannierSymmetry, lattice::AbstractMatrix)
    parity = _time_reversal_sign(_time_reversal_parity(law))
    return map(symmetry.symops) do op
        Γ = _component_representation(law, op, lattice)
        op.time_reversal ? parity * Γ : Γ
    end
end

"""
Add `T_u X` to `Y` for the element `u = (ig, adjoint)` acting on block pair
`(i, j)`: ``Y_β += w Σ_α Γ_{βα} D_i 𝒦[X_α] D_j†``, transposed and conjugated
for the adjoint. Plain loops, since the blocks hold a few orbitals and the
expansion of irreducible storage calls this once per block and R-vector.
"""
function _transform_block!(
        Y::AbstractArray{<:Complex, 3}, X::AbstractArray{<:Complex, 3},
        orbits::_CoefficientOrbits, component_reps, element::Tuple{Int, Bool},
        i::Integer, j::Integer, weight::Real = 1,
    )
    ig, adjoint = element
    a = orbits.actions[ig]
    Γ = component_reps[ig]
    Di, Dj = a.D[i], a.D[j]
    si, sj = size(X, 1), size(X, 2)
    @inbounds for c_in in axes(X, 3), c_out in axes(Y, 3)
        γ = weight * Γ[c_out, c_in]
        iszero(γ) && continue
        for q in 1:size(Dj, 1), p in 1:size(Di, 1)
            # (D_i 𝒦[X] D_j†)[p, q]
            value = zero(eltype(Y))
            for n in 1:sj
                d = conj(Dj[q, n])
                iszero(d) && continue
                for m in 1:si
                    x = X[m, n, c_in]
                    value += Di[p, m] * (a.trev ? conj(x) : x) * d
                end
            end
            if adjoint
                Y[q, p, c_out] += γ * conj(value)
            else
                Y[p, q, c_out] += γ * value
            end
        end
    end
    return Y
end

_block_view(C::AbstractArray, blocks::_OrbitalBlocks, (i, j, ic)::NTuple{3, Int}) =
    view(C, blocks.orbitals[i], blocks.orbitals[j], :, ic)

"""
Group average of the class-level coefficients `C`, `n_wann × n_wann × n_comps
× n_classes`: the R-space projector (SM Eq. Rspace_symmetrization) on the
quotient coefficients of the kgrid, including the Hermiticity pair when the
orbits do.
"""
function _orbit_average(C::AbstractArray{<:Complex, 4}, orbits::_CoefficientOrbits, component_reps)
    size(C, 4) == n_classes(orbits) || throw(DimensionMismatch("coefficient and class counts differ"))
    Y = zero(C)
    weight = inv(_group_order(orbits))
    elements = [(ig, adjoint) for adjoint in (orbits.hermitian ? (false, true) : (false,)) for ig in eachindex(orbits.actions)]
    n_blks = n_blocks(orbits.blocks)
    for ic in axes(C, 4), j in 1:n_blks, i in 1:n_blks
        source = _block_view(C, orbits.blocks, (i, j, ic))
        for element in elements
            target = _act(orbits.actions, orbits.space, element, (i, j, ic))
            _transform_block!(_block_view(Y, orbits.blocks, target), source, orbits, component_reps, element, i, j, weight)
        end
    end
    return Y
end

"""
The coefficient block of each orbit representative in the class-level
coefficients `C`, averaged over the stabilizer of the representative so that
it is invariant under it.
"""
function _representative_coefficients(C::AbstractArray{<:Complex, 4}, orbits::_CoefficientOrbits, component_reps)
    return map(orbits.representatives, orbits.stabilizers) do representative, stabilizer
        _stabilizer_average(_block_view(C, orbits.blocks, representative), orbits, component_reps, representative, stabilizer)
    end
end

function _stabilizer_average(X::AbstractArray{<:Complex, 3}, orbits::_CoefficientOrbits, component_reps, (i, j, _)::NTuple{3, Int}, stabilizer)
    Y = zeros(eltype(X), size(X))
    weight = inv(length(stabilizer))
    for element in stabilizer
        _transform_block!(Y, X, orbits, component_reps, element, i, j, weight)
    end
    return Y
end

"""
Class-level coefficients `n_wann × n_wann × n_comps × n_classes` from the
blocks `representatives` of the orbit representatives, each copied to its
orbit by the element recorded for every member.
"""
function _expand_orbits(representatives::AbstractVector, orbits::_CoefficientOrbits, component_reps)
    length(representatives) == n_orbits(orbits) || throw(DimensionMismatch("one block per orbit is required"))
    n_wann = length(orbits.blocks.block)
    n_comps = size(first(representatives), 3)
    T = eltype(first(representatives))
    C = zeros(T, n_wann, n_wann, n_comps, n_classes(orbits))
    for (k, X) in enumerate(representatives)
        i, j, _ = orbits.representatives[k]
        for (member, element) in zip(orbits.members[k], orbits.elements[k])
            _transform_block!(_block_view(C, orbits.blocks, member), X, orbits, component_reps, element, i, j)
        end
    end
    return C
end
