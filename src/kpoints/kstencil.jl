export KSpaceStencil, KpointNeighbors, kspace_stencil, index_bvector, bvectors

"""
    $(TYPEDEF)

Finite-difference stencil in k-space: the ``\\mathbf{b}``-vectors (offsets
`bvectors`) and their weights `bweights` for a uniform kpoint grid `kgrid` of
the reciprocal lattice `recip_lattice`. It has no kpoint index: the same
stencil serves the full mesh and the irreducible kpoints of a
[`SymmetricModel`](@ref). [`KpointNeighbors`](@ref) applies it to a list of
kpoints.

# Fields
$(FIELDS)

The ``\\mathbf{b}``-vectors have one global order. Their set is fixed by
`recip_lattice` and `kgrid`; their order is a stored choice, made once by
[`kspace_stencil`](@ref) or read from a wannier90 file, and every
b-indexed array (overlaps, weights, ...) follows it.

!!! note

    Wannier90 orders the neighbors separately at each kpoint, and the `mmn`,
    `chk` and `uHu` files follow that per-kpoint order. The readers convert it
    to the global order with [`bvector_order`](@ref), and the writers convert
    back with [`w90_bvector_order`](@ref). The global order is that of
    wannier90 at the first kpoint, so `bvectors` and `bweights` are listed as
    in the `wout` file.

!!! note "Kpoint coordinate precision"

    The spread, center and position kernels use `bvectors[ib]` at every
    kpoint. Wannier90 instead rebuilds ``\\mathbf{b}`` at each kpoint from the
    kpoint coordinates, which the `win` and `nnkp` files store with 8
    decimals: its ``\\mathbf{b}`` then differ from each other, and from
    `bvectors`, by up to ``10^{-7}`` relative on such meshes. The spreads
    agree with wannier90's to about ``10^{-6}`` relative, limited by that
    precision; on meshes with exact coordinates they agree to rounding.
"""
struct KSpaceStencil{T <: Real}
    """reciprocal lattice vectors, 3 * 3, each column is a reciprocal lattice
    vector in Å⁻¹ unit"""
    recip_lattice::Mat3{T}

    """number of kpoints along three reciprocal lattice vectors"""
    kgrid::Vec3{Int}

    """``\\mathbf{b}``-vectors, length-`n_bvectors` vector, each element is a `Vec3`
    in Cartesian coordinates, in Å⁻¹ unit"""
    bvectors::Vector{Vec3{T}}

    """weight of each bvector, length-`n_bvectors` vector, Å² unit"""
    bweights::Vector{T}

    function KSpaceStencil{T}(
            recip_lattice::AbstractMatrix, kgrid::AbstractVector,
            bvectors::AbstractVector, bweights::AbstractVector,
        ) where {T <: Real}
        length(bweights) == length(bvectors) ||
            throw(DimensionMismatch("expected one weight per b-vector"))
        return new{T}(
            Mat3{T}(recip_lattice), Vec3{Int}(kgrid), Vector{Vec3{T}}(bvectors),
            Vector{T}(bweights),
        )
    end
end

function KSpaceStencil(
        recip_lattice::AbstractMatrix{T}, kgrid::AbstractVector,
        bvectors::AbstractVector, bweights::AbstractVector,
    ) where {T <: Real}
    return KSpaceStencil{T}(recip_lattice, kgrid, bvectors, bweights)
end

"""
    $(TYPEDEF)

A [`KSpaceStencil`](@ref) applied to a list of kpoints: the kpoints and, for
each of them, the kpoint reached by every ``\\mathbf{b}``-vector.

# Fields
$(FIELDS)

The neighbor tables `kpb_k` and `kpb_G` are derived: the constructor
`KpointNeighbors(kstencil, kpoints)` folds `kpoints[ik] + bvectors[ib]` back
onto the kpoints, so column `ib` of every b-indexed array (overlaps,
weights, ...) is the same ``\\mathbf{b}`` at every kpoint.
"""
struct KpointNeighbors{T <: Real}
    """the stencil, whose b-vector order the tables follow"""
    kstencil::KSpaceStencil{T}

    """kpoint fractional coordinates, length-`n_kpoints` vector of `Vec3`.
    Should be a uniformlly-spaced kpoint grid."""
    kpoints::Vector{Vec3{T}}

    """Indices of kpoints that are periodic images of ``\\mathbf{k+b}`` vectors.
    the real ``\\mathbf{k+b}`` vector has periodic image ``\\mathbf{k^\\prime}``
    kpoint inside the reciprocal lattice, the `kpb_k[ib, ik]` is the index
    of this ``\\mathbf{k^\\prime}`` kpoint of the `kpoints` variable, i.e.,
    `kpoints[kpb_k[ib, ik]] + kpb_G[ib, ik] = kpoints[ik] + bvectors[ib]`
    (fractional coordinates). `n_bvectors × n_kpoints` matrix. `kpb` is the
    abbreviation for `k plus b`."""
    kpb_k::Matrix{Int}

    """displacement vector between the true ``\\mathbf{k+b}`` vector and its
    periodic image inside reciprocal lattice.
    The `k + b` is wrapped around into the reciprocal lattice, and by adding
    this `kpb_G` we restores the true `k+b` vector which can be outside of
    reciprocal lattice. See also the definition of `kpb_k`.

    In fractional coordinates, actually always integers since they are
    multiples of reciprocal lattice vectors.
    `n_bvectors × n_kpoints` matrix, each element is a `Vec3`."""
    kpb_G::Matrix{Vec3{Int}}

    function KpointNeighbors{T}(
            kstencil::KSpaceStencil{T}, kpoints::AbstractVector
        ) where {T <: Real}
        kpts = Vector{Vec3{T}}(kpoints)
        inv_recip = inv(kstencil.recip_lattice)
        bvecs_frac = [inv_recip * b for b in kstencil.bvectors]
        nbvecs, nkpts = length(bvecs_frac), length(kpts)
        kpb_k = zeros(Int, nbvecs, nkpts)
        kpb_G = zeros(Vec3{Int}, nbvecs, nkpts)
        index = _kpoint_index(kpts)
        for (ik, k) in enumerate(kpts)
            kpb_k[:, ik], kpb_G[:, ik] = bvectors_to_kpb(bvecs_frac, k, kpts, index)
        end
        return new{T}(kstencil, kpts, kpb_k, kpb_G)
    end
end

KpointNeighbors(kstencil::KSpaceStencil{T}, kpoints::AbstractVector) where {T} =
    KpointNeighbors{T}(kstencil, kpoints)

"""
    KpointNeighbors(recip_lattice, kpoints, kpb_k, kpb_G)

The neighbors of the per-kpoint tables of a wannier90 file (`nnkp`, `mmn`):
the b-vectors and their order are those of the first kpoint, and the weights
are recomputed with [`compute_bweights`](@ref). Data stored in the per-kpoint
order of the tables is converted with [`bvector_order`](@ref).
"""
function KpointNeighbors(
        recip_lattice::AbstractMatrix, kpoints::AbstractVector,
        kpb_k::AbstractMatrix, kpb_G::AbstractMatrix,
    )
    kgrid = vec3(guess_kgrid(kpoints))
    kpoints = snap_kpoints(kpoints, kgrid)
    bvecs = bvectors(recip_lattice, kpoints, kpb_k, kpb_G)
    bweights = compute_bweights(bvecs)
    return KpointNeighbors(KSpaceStencil(recip_lattice, kgrid, bvecs, bweights), kpoints)
end

"""
    $(SIGNATURES)

The b-vectors at kpoint `ik` of per-kpoint neighbor tables (e.g. of a
wannier90 `nnkp` or `mmn` file), in Cartesian coordinates.

!!! warning

    Wannier90 orders the neighbors separately at each kpoint, so the b-vectors
    of such tables differ in order between kpoints. A [`KSpaceStencil`](@ref)
    has one order for all kpoints: use `bvectors(kstencil)` for it.
"""
function bvectors(
        recip_lattice::Mat3,
        kpoints::AbstractVector,
        kpb_k::AbstractMatrix,
        kpb_G::AbstractMatrix,
        ik::Integer = 1,
    )
    (0 < ik <= length(kpoints)) || error("ik out of bounds")
    n_bvecs = size(kpb_k, 1)
    bvecs = zeros(Vec3{Float64}, n_bvecs)
    for ib in 1:n_bvecs
        ikpb = kpb_k[ib, ik]
        G = kpb_G[ib, ik]
        bvecs[ib] = recip_lattice * (kpoints[ikpb] + G - kpoints[ik])
    end
    return bvecs
end

"""
    $(SIGNATURES)

Return ``b``-vectors in fractional coordinates.
"""
function bvectors(
        kpoints::AbstractVector, kpb_k::AbstractMatrix, kpb_G::AbstractMatrix, ik::Integer = 1
    )
    return bvectors(mat3(I(3)), kpoints, kpb_k, kpb_G, ik)
end

"""
    bvectors(kstencil::KSpaceStencil; fractional = false)
    bvectors(kneighbors::KpointNeighbors; fractional = false)
    bvectors(model::Model; fractional = false)
    bvectors(sm::SymmetricModel; fractional = false)

The b-vectors, the same at every kpoint: Cartesian (Å⁻¹), or fractional (in
units of the reciprocal lattice) with `fractional = true`. From a
`KpointNeighbors` (and a `Model`, through its `kneighbors`) they are the
kpoint differences of its tables at the first kpoint, exact on the mesh,
unlike `inv(recip_lattice) * b`; a `SymmetricModel` has only the stencil.
"""
function bvectors(kstencil::KSpaceStencil; fractional::Bool = false)
    fractional || return copy(kstencil.bvectors)
    inv_recip = inv(kstencil.recip_lattice)
    return [inv_recip * b for b in kstencil.bvectors]
end

function bvectors(kneighbors::KpointNeighbors; fractional::Bool = false)
    recip = fractional ? mat3(I(3)) : reciprocal_lattice(kneighbors)
    return bvectors(recip, kneighbors.kpoints, kneighbors.kpb_k, kneighbors.kpb_G)
end

n_bvectors(kstencil::KSpaceStencil) = length(kstencil.bvectors)
reciprocal_lattice(kstencil::KSpaceStencil) = kstencil.recip_lattice
real_lattice(kstencil::KSpaceStencil) = real_lattice(kstencil.recip_lattice)

n_kpoints(kneighbors::KpointNeighbors) = length(kneighbors.kpoints)
n_bvectors(kneighbors::KpointNeighbors) = n_bvectors(kneighbors.kstencil)
reciprocal_lattice(kneighbors::KpointNeighbors) = reciprocal_lattice(kneighbors.kstencil)
real_lattice(kneighbors::KpointNeighbors) = real_lattice(kneighbors.kstencil)

const HEADER_BVEC = "[bx, by, bz] (Å⁻¹)"
const HEADER_NORM = "norm (Å⁻¹)"
const HEADER_WEIGHT = "weight (Å²)"

"""
    $(SIGNATURES)

Print one **b**-vector per line, optionally with its norm and weight.

Columns are formatted by `CrystalBase._fmt_aligned`, so decimal points line up
within each column block; a block widens to its header when the numbers are
narrower than the label.
"""
function show_bvector_table(
        io::IO, bvectors::AbstractVector; norms = nothing, weights = nothing, indent = "  "
    )
    fmt = CrystalBase._fmt_aligned
    header = [HEADER_BVEC]
    columns = [fmt_vec3_column(bvectors)]
    if !isnothing(norms)
        push!(header, HEADER_NORM)
        push!(columns, fmt(norms))
    end
    if !isnothing(weights)
        push!(header, HEADER_WEIGHT)
        push!(columns, fmt(weights))
    end
    return show_indexed_table(io, header, columns; indent)
end

function Base.show(io::IO, ::MIME"text/plain", kstencil::KSpaceStencil{T}) where {T}
    println(
        io, "KSpaceStencil{", T, "}: ", n_bvectors(kstencil), " b-vectors, kgrid ",
        join(kstencil.kgrid, " × "),
    )
    CrystalBase.show_recip_lattice(io, kstencil.recip_lattice; indent = "  ")
    println(io, "  b-vectors:")
    table = sprint() do table_io
        show_bvector_table(
            table_io, kstencil.bvectors;
            norms = norm.(kstencil.bvectors), weights = kstencil.bweights, indent = "    ",
        )
    end
    print(io, rstrip(table))
    return
end

function Base.show(io::IO, kstencil::KSpaceStencil)
    return print(
        io, "KSpaceStencil(", n_bvectors(kstencil), " b-vectors, ",
        join(kstencil.kgrid, " × "), ")",
    )
end

function Base.show(io::IO, ::MIME"text/plain", kneighbors::KpointNeighbors{T}) where {T}
    println(io, "KpointNeighbors{", T, "}: ", n_kpoints(kneighbors), " kpoints")
    show_nested(io, kneighbors.kstencil)
    return
end

function Base.show(io::IO, kneighbors::KpointNeighbors)
    return print(
        io, "KpointNeighbors(", n_kpoints(kneighbors), " kpoints, ",
        n_bvectors(kneighbors), " b-vectors)",
    )
end

"""
    $(SIGNATURES)

Compare two `KSpaceStencil`, or two `KpointNeighbors`, objects.
"""
function Base.isapprox(a::KSpaceStencil, b::KSpaceStencil; kwargs...)
    return isapprox_struct(a, b; kwargs...)
end

function Base.isapprox(a::KpointNeighbors, b::KpointNeighbors; kwargs...)
    return isapprox_struct(a, b; kwargs...)
end

"""
    $(SIGNATURES)

Compute bvector bweights from MV1997 Eq. (B1).

# Arguments
- `bvectors`: a **flattened** vector of bvectors, assuming the bvectors are
    already correct but only need to compute the bweights. e.g., after parsing
    the `mmn` or `nnkp` file, the bvector themselves are already known, but
    the bweights are still missing.

# Keyword Arguments
- `atol`: tolerance to satisfy B1 condition

A higher-order stencil (wannier90's `higher_order_n`, `kspace_stencil(...;
order)`) is recognized from its b-vectors, in any order: they are the
multiples ``m\\mathbf{b}``, ``m = 1, \\dots, n``, of a first-order stencil,
whose weights are solved from Eq. (B1) and scaled by
[`higher_order_coefficients`](@ref).

!!! note

    To reproduce wannier90's behavior,
    - `atol` should be set to wannier90's input parameter `kmesh_tol`
"""
function compute_bweights(
        bvectors::Vector{Vec3{T}}; atol::Union{Nothing, Real} = nothing
    ) where {T}
    isnothing(atol) || return _compute_bweights(bvectors, atol)
    # as in `KSpaceStencilShells`: the b-vectors of a file may be those of a
    # tolerance other than wannier90's default
    failure = nothing
    for tol in default_kmesh_tols()
        try
            return _compute_bweights(bvectors, tol)
        catch e
            e isa Union{ErrorException, AssertionError} || rethrow()
            isnothing(failure) && (failure = e)
        end
    end
    throw(failure)
end

function _compute_bweights(bvectors::Vector{Vec3{T}}, atol::Real) where {T}
    base, multiple = _split_multiples(bvectors; atol)
    firsts = findall(==(1), multiple)
    weight = Dict(zip(firsts, _first_order_bweights(bvectors[firsts]; atol)))
    c = higher_order_coefficients(maximum(multiple))
    return [c[multiple[ib]] * weight[base[ib]] for ib in eachindex(bvectors)]
end

"""
    _split_multiples(bvectors; atol) -> (base, multiple)

Write every b-vector as a multiple of a first-order one,
`bvectors[ib] ≈ multiple[ib] * bvectors[base[ib]]`, with
`multiple[base[ib]] == 1`. A first-order b-vector is one that is no integer
multiple ``\\geq 2`` of another; a first-order stencil has no parallel
b-vectors ([`check_parallel`](@ref)), so all its b-vectors are first order.
Throws unless every first-order b-vector appears exactly once with every
multiple `1:maximum(multiple)`, as in a stencil of
`kspace_stencil(...; order)`.
"""
function _split_multiples(bvectors::AbstractVector{<:Vec3}; atol = default_w90_kmesh_tol())
    base, multiple = collect(eachindex(bvectors)), ones(Int, length(bvectors))
    # the largest multiple finds the shortest parallel b-vector, the first-order one
    for (ib, b) in enumerate(bvectors), (jb, b1) in enumerate(bvectors)
        m = round(Int, norm(b) / norm(b1))
        if m > multiple[ib] && isapprox(b, m * b1; atol)
            base[ib], multiple[ib] = jb, m
        end
    end
    n = maximum(multiple)
    firsts = findall(==(1), multiple)
    slots = Set(zip(base, multiple))
    (
        length(slots) == length(bvectors) == n * length(firsts) &&
            all((f, m) in slots for f in firsts, m in 1:n)
    ) || throw(
        ArgumentError(
            "the b-vectors are not the multiples 1:$n of a first-order stencil"
        ),
    )
    return base, multiple
end

function _first_order_bweights(bvectors::Vector{Vec3{T}}; atol = default_w90_kmesh_tol()) where {T}
    # assume the bvectors are correct: they should be able to be nested into
    # a shell structure
    bvectors_norm = map(norm, bvectors)
    # the input bvectors can be unordered, so I sort them to be safe, then
    # fold them into shells which are ordered by the norm of bvectors
    perm = sortperm(bvectors_norm)

    # permute bvectors so that they are ordered by norm
    bvectors_sorted = bvectors[perm]
    # nest bvectors into equal-norm shells
    bvectors_nested = Vector{Vector{Vec3{T}}}(undef, 0)
    # indices of bvectors_sort in each shell
    shells = Vector{Vector{Int}}(undef, 0)

    nbvecs = length(bvectors)
    ib = 1
    bvectors_norm_sorted = bvectors_norm[perm]
    while ib <= nbvecs
        # find bvectors having equal norm
        b_norm = bvectors_norm_sorted[ib]
        eqnorm_idxs = findall(x -> isapprox(x, b_norm; atol), bvectors_norm_sorted)
        push!(bvectors_nested, bvectors_sorted[eqnorm_idxs])
        push!(shells, eqnorm_idxs)
        ib += length(eqnorm_idxs)
    end
    keep_shells, bweights = compute_bweights(bvectors_nested; atol)
    @assert keep_shells == 1:length(bvectors_nested) "compute_bweights should be " *
        " idempotent to the bvectors, maybe the input bvectors are not complete?"

    # now remap bweights of shells to the sorted bvector order
    bweights_sorted = zeros(T, nbvecs)
    # un-nest the shells
    for (i, sh) in enumerate(shells)
        for j in sh
            # map back to the index of bvectors_sorted
            bweights_sorted[j] = bweights[i]
        end
    end
    # now remap back to the original bvector order
    bweights = zeros(T, nbvecs)
    for (i, j) in enumerate(perm)
        bweights[j] = bweights_sorted[i]
    end

    return bweights
end

"""
    $(SIGNATURES)

Sort supercell to fix the order of bvectors.

Both input and output `translations` are in fractional coordinates.

# Arguments
- `translations`: length-`n_supercell` vector, each element is a 3-vector for
    translations in fractional coordinates
- `recip_lattice`: each column is a reciprocal lattice vector in Å⁻¹ unit

# Keyword Arguments
- `atol`: tolerance to compare bvectors

# Return
- `translations`: sorted supercell translations

!!! note

    To reproduce wannier90's behavior,
    - `atol` should be set to wannier90's internal constant `1e-8`.
"""
function sort_supercell(
        translations::AbstractVector,
        recip_lattice::AbstractMatrix;
        atol = default_w90_bvectors_sort_supercell_atol(),
    )
    n_cells = length(translations)
    distances = map(translations) do t
        norm(recip_lattice * t)
    end

    # In W90, if the distances are degenerate, the distance which has larger index
    # is put at the front. Weird but I need to reproduce this.
    # So I reverse it, then do a stable sort in ascending order, so that this is a
    # "reversed" stable sort in ascending order.
    rev_distances = reverse(distances)
    # W90 atol = 1e-8, and need the equal sign
    lt(x, y) = x <= y - atol
    # The permutation is guaranteed to be stable
    perm = sortperm(rev_distances; lt)

    idxs = collect(n_cells:-1:1)[perm]

    # The returned translations are in ascending order of distances w.r.t. to
    # origin. For degenerate distances, the larger index (in the original
    # translations) is put at the front.
    return translations[idxs]
end

"""
    $(SIGNATURES)

Find equivalent kpoints and displacement vectors of bvectors.

# Arguments
- `bvectors_frac`: length-`n_bvectors` vector, each element is a b-vectors in
    fractional coordinates
- `k`: fractional coodinates of a single kpoint, which can be outside of [0, 1);
    therefore, its `G ≠ [0, 0, 0]`.
- `kpoints`: length-`n_kpoints` vector of fractional coordinates of all kpoints

# Return
- `kpb_k`: length-`n_bvectors` vector of (shifted) `k+b` kpoint indices
- `kpb_G`: length-`n_bvectors` vector of displacement vectors to reach `k+b`
    kpoints, in fractional coordinates

!!! note

    All inputs in fractional coordinates for better floating-point comparisons.
"""
function bvectors_to_kpb(
        bvectors_frac::AbstractVector, k::Vec3, kpoints::AbstractVector,
        index::AbstractDict = _kpoint_index(kpoints),
    )
    nbvecs = length(bvectors_frac)

    kpb_k = zeros(Int, nbvecs)
    kpb_G = zeros(Vec3{Int}, nbvecs)

    # Check if two vectors are equivalent apart from some integers.

    # W90 internally use `kmesh_tol` to compare the norm of (v1 - v2) which are
    # in Cartesian coordinates; while here we compare directly the fractional
    # coordinates so it's safer (does not depend on the actual length of
    # recip_lattice), thus I choose a (somewhat arbitrary) constant `1e-6`.
    for ib in 1:nbvecs
        kpb = k + bvectors_frac[ib]
        # the rounded-coordinate table answers in O(1); a point within the
        # tolerance but rounded to the other side falls back to the scan
        ik = get(index, _kpoint_key(kpb), nothing)
        if isnothing(ik) || !isequivalent(kpb; atol = 1.0e-6)(kpoints[ik])
            ik = findfirst(isequivalent(kpb; atol = 1.0e-6), kpoints)
        end
        isnothing(ik) && error("No equivalent kpoint found for k=$k ib=$ib")
        kpb_k[ib] = ik
        kpb_G[ib] = round.(Int, kpb - kpoints[ik])
    end

    return kpb_k, kpb_G
end

# Fractional coordinates rounded to 1e-6 and wrapped into [0, 1), as integers:
# the key of `_kpoint_index`.
_kpoint_key(k) = Vec3{Int}(mod.(round.(Int, k .* 1_000_000), 1_000_000))

"""
    $(SIGNATURES)

Lookup table of `kpoints` by their [`_kpoint_key`](@ref), the first index of
each key: makes [`bvectors_to_kpb`](@ref) O(1) per neighbor instead of a scan
over the mesh, which made [`KpointNeighbors`](@ref) quadratic in the number
of kpoints.
"""
function _kpoint_index(kpoints::AbstractVector)
    index = Dict{Vec3{Int}, Int}()
    for (ik, k) in enumerate(kpoints)
        get!(index, _kpoint_key(k), ik)
    end
    return index
end

"""
    $(SIGNATURES)

Sort bvectors (at a single kpoint) specified by equivalent kpoint indices `iks`
and cell displacements `Gs`.

Sorting order:
1. length of bvectors: nearest k+b goes first, this is achieved by comparing
    the bvector norms `b_norms`.
2. supercell index: the supercell are already sorted by [`sort_supercell`](@ref),
    which generates our input `translations`.
3. index of kpoint: the smaller index goes first, dictated by the input `kpoints`.

# Arguments
- `b_norms`: norm of bvectors, Cartesian in Å⁻¹ unit.
- `iks`: indices in `kpoints` for equivalent kpoints of `k+b` vectors
- `Gs`: cell displacements to reach `k+b` vectors, fractional coordinates
- `translations`: of supercell, fractional coordinates

# Return
- `perm`: permutation of `1:n_bvectors` such that the bvectors at this kpoint
    are sorted in the order described above.
    e.g., if on input the bvectors are stored in a `bs::Vector{Vec3}`,
    then `bs[perm]` is the sorted bvectors.

!!! note

    To reproduce wannier90's behavior,
    - `atol` should be set to wannier90's input parameter `kmesh_tol`
"""
function sort_kpb(
        b_norms::AbstractVector,
        iks::AbstractVector{Int},
        Gs::AbstractVector{Vec3{Int}},
        translations::AbstractVector{Vec3{Int}};
        atol = default_w90_kmesh_tol(),
    )
    G_idxs = map(Gs) do G
        # this is for comparing fractional coordinates, 1e-6 should be already safe
        findfirst(isapprox(G; atol = 1.0e-6), translations)
    end

    lt(i, j) = begin
        if b_norms[i] <= b_norms[j] - atol
            return true
        elseif b_norms[i] >= b_norms[j] + atol
            return false
        else
            if G_idxs[i] < G_idxs[j]
                return true
            elseif G_idxs[i] == G_idxs[j]
                if iks[i] < iks[j]
                    return true
                else
                    return false
                end
            else
                return false
            end
        end
    end

    perm = sortperm(1:length(iks); lt)
    # @debug "sort_kpb" perm
    return perm
end

# supercell translations in the order wannier90 visits them, see `sort_supercell`
function _w90_sorted_translations(recip_lattice::Mat3{T}) where {T}
    _, translations = make_supercell([Vec3{T}(0, 0, 0)])
    # Becareful, the `atol` of `sort_supercell` is different from `kmesh_tol`!
    # If using `kmesh_tol`, the dataset"graphene" nnkp file test will fail.
    return sort_supercell(translations, recip_lattice)
end

"""
    $(SIGNATURES)

The stencil of the shells `shells`, with the global b-vector order of
wannier90 at the first kpoint of `shells.kpoints`.

Wannier90 sorts the neighbors of each kpoint by length, then by supercell
translation, then by kpoint index ([`sort_kpb`](@ref)), which gives a
different order at each kpoint. The global order is its order at the first
kpoint; [`w90_bvector_order`](@ref) recovers the order at the others.

# Arguments
- `shells`: `KSpaceStencilShells`

# Keyword Arguments
- `atol`: floating point tolerance

!!! note

    To reproduce wannier90's behavior,
    - `atol` should be set to wannier90's input parameter `kmesh_tol`
"""
function sort_bvectors(
        shells::KSpaceStencilShells{T}; atol = shells.atol
    ) where {T}
    kpoints = shells.kpoints
    recip_lattice = shells.recip_lattice
    translations = _w90_sorted_translations(recip_lattice)

    bvectors, bweights = flatten_shells(shells)
    inv_recip_lattice = inv(recip_lattice)
    bvectors_frac = [inv_recip_lattice * b for b in bvectors]
    ik_equiv, G_equiv = bvectors_to_kpb(bvectors_frac, kpoints[1], kpoints)
    perm = sort_kpb(norm.(bvectors), ik_equiv, G_equiv, translations; atol)
    # since small-length bvectors go first, their bweights should not change
    @assert bweights == bweights[perm] "bvector bweights should not change"

    return KSpaceStencil(recip_lattice, shells.kgrid, bvectors[perm], bweights[perm])
end

"""
    w90_bvector_order(kneighbors; atol = default_w90_kmesh_tol()) -> Matrix{Int}

The per-kpoint neighbor order of wannier90 for the b-vectors of `kneighbors`:
`order[jb, ik]` is the index `ib` in the stencil of the `jb`-th neighbor that
wannier90 lists at kpoint `ik`. This is the order of the `mmn`, `chk` and `uHu`
files; see [`bvector_order`](@ref) for the conventions.

!!! note

    To reproduce wannier90's behavior,
    - `atol` should be set to wannier90's input parameter `kmesh_tol`
"""
function w90_bvector_order(kneighbors::KpointNeighbors; atol = default_w90_kmesh_tol())
    translations = _w90_sorted_translations(reciprocal_lattice(kneighbors))
    bvecs = kneighbors.kstencil.bvectors
    # a higher-order stencil lists the first-order neighbors in their
    # per-kpoint order, then their multiples 2b, 3b, ... in the same order
    # (wannier90's kmesh_get)
    base, multiple = _split_multiples(bvecs; atol)
    firsts = findall(==(1), multiple)
    slot = Dict(zip(zip(base, multiple), eachindex(bvecs)))
    norms = norm.(bvecs[firsts])
    order = zeros(Int, n_bvectors(kneighbors), n_kpoints(kneighbors))
    for ik in axes(order, 2)
        kpb_k, kpb_G = kneighbors.kpb_k[firsts, ik], kneighbors.kpb_G[firsts, ik]
        sorted = firsts[sort_kpb(norms, kpb_k, kpb_G, translations; atol)]
        order[:, ik] = [slot[(f, m)] for m in 1:maximum(multiple) for f in sorted]
    end
    return order
end

"""
    bvector_order(kneighbors, kpb_k, kpb_G) -> Matrix{Int}

Match per-kpoint neighbor tables (e.g. those of an `nnkp` or `mmn` file) to
the b-vectors of `kneighbors`: `order[jb, ik]` is the index `ib` in its stencil
of the neighbor `(kpb_k[jb, ik], kpb_G[jb, ik])`.

Data indexed in the order of the tables converts to the stencil order with
[`invpermute_bvectors`](@ref), and back with [`permute_bvectors`](@ref). Throws
if the tables contain a neighbor that is not in `kneighbors`.
"""
function bvector_order(
        kneighbors::KpointNeighbors, kpb_k::AbstractMatrix, kpb_G::AbstractMatrix
    )
    nbvecs, nkpts = n_bvectors(kneighbors), n_kpoints(kneighbors)
    size(kpb_k) == size(kpb_G) == (nbvecs, nkpts) || throw(
        DimensionMismatch(
            "neighbor tables have size $(size(kpb_k)), expected ($nbvecs, $nkpts)"
        ),
    )
    order = zeros(Int, nbvecs, nkpts)
    for ik in 1:nkpts, jb in 1:nbvecs
        ib = index_bvector(kneighbors, ik, kpb_k[jb, ik], kpb_G[jb, ik])
        order[jb, ik] = ib
    end
    for ik in 1:nkpts
        isperm(view(order, :, ik)) ||
            error("neighbor tables list a b-vector twice at kpoint $ik")
    end
    return order
end

"""
    bvector_order(kneighbors, kpoints, kpb_k, kpb_G) -> Matrix{Int}

[`bvector_order`](@ref) for neighbor tables written on their own list
`kpoints` of the mesh, which may order the kpoints differently or write them
with other coordinates (`open_grid.x` wraps them into ``[-1/2, 1/2)``), so
that the `kpb_G` of the tables differ from those of `kneighbors`. A neighbor
is matched by its b-vector `kpoints[kpb_k[jb, ik]] + kpb_G[jb, ik] -
kpoints[ik]` (fractional), which does not depend on how either kpoint is
written: `order[jb, ik]` is its index in the stencil, at the kpoint
`kpoints[ik]` of the tables. [`match_kpoints`](@ref) maps the kpoints
themselves. Throws if a neighbor is not a b-vector of the stencil.
"""
function bvector_order(
        kneighbors::KpointNeighbors, kpoints::AbstractVector, kpb_k::AbstractMatrix, kpb_G::AbstractMatrix
    )
    nbvecs, nkpts = n_bvectors(kneighbors), length(kpoints)
    size(kpb_k) == size(kpb_G) == (nbvecs, nkpts) || throw(
        DimensionMismatch(
            "neighbor tables have size $(size(kpb_k)), expected ($nbvecs, $nkpts)"
        ),
    )
    order = zeros(Int, nbvecs, nkpts)
    for ik in 1:nkpts, jb in 1:nbvecs
        b = kpoints[kpb_k[jb, ik]] + kpb_G[jb, ik] - kpoints[ik]
        ib = index_bvector(kneighbors, b)
        isnothing(ib) && error("the neighbor $jb of kpoint $ik is not a b-vector of the stencil")
        order[jb, ik] = ib
    end
    for ik in 1:nkpts
        isperm(view(order, :, ik)) ||
            error("neighbor tables list a b-vector twice at kpoint $ik")
    end
    return order
end

"""
    permute_bvectors(M, order)
    invpermute_bvectors(M, order)

Reorder the b-vector dimension (the third) of `M` between the order of a
[`KSpaceStencil`](@ref) and a per-kpoint order `order`, from
[`bvector_order`](@ref) or [`w90_bvector_order`](@ref).
`permute_bvectors` goes from the stencil order to `order`,
`M′[:, :, jb, ik] = M[:, :, order[jb, ik], ik]`, as `permute!`;
`invpermute_bvectors` is its inverse, as `invpermute!`.
"""
function permute_bvectors(M::AbstractArray{<:Any, 4}, order::AbstractMatrix{Int})
    size(order) == (size(M, 3), size(M, 4)) ||
        throw(DimensionMismatch("order has size $(size(order)), expected $(size(M)[3:4])"))
    Mp = similar(M)
    for ik in axes(M, 4), jb in axes(M, 3)
        Mp[:, :, jb, ik] = view(M, :, :, order[jb, ik], ik)
    end
    return Mp
end

function invpermute_bvectors(M::AbstractArray{<:Any, 4}, order::AbstractMatrix{Int})
    size(order) == (size(M, 3), size(M, 4)) ||
        throw(DimensionMismatch("order has size $(size(order)), expected $(size(M)[3:4])"))
    Mp = similar(M)
    for ik in axes(M, 4), jb in axes(M, 3)
        Mp[:, :, order[jb, ik], ik] = view(M, :, :, jb, ik)
    end
    return Mp
end

@doc (@doc permute_bvectors) invpermute_bvectors

"""
    $(SIGNATURES)

The neighbor tables `(kpb_k, kpb_G)` of `kneighbors` in the per-kpoint order
`order`, e.g. to write an `nnkp` or `mmn` file in the order of
[`w90_bvector_order`](@ref).
"""
function kpb_tables(kneighbors::KpointNeighbors, order::AbstractMatrix{Int})
    kpb_k = similar(kneighbors.kpb_k)
    kpb_G = similar(kneighbors.kpb_G)
    for ik in axes(order, 2), jb in axes(order, 1)
        kpb_k[jb, ik] = kneighbors.kpb_k[order[jb, ik], ik]
        kpb_G[jb, ik] = kneighbors.kpb_G[order[jb, ik], ik]
    end
    return kpb_k, kpb_G
end

"""Abstract type for b-vector generation algorithms"""
abstract type KSpaceStencilAlgorithm end

"""Generate b-vectors for first-order finite difference, i.e., MV1997 Eq. (B1),
as wannier90 does; the global order is that of wannier90 at the first kpoint."""
struct FirstOrderKSpaceStencil <: KSpaceStencilAlgorithm end

"""Generate b-vectors for 6 (cubic, ±x, ±y, ±z) nearest neighbors"""
struct CubicNearestKSpaceStencil <: KSpaceStencilAlgorithm end

"""Generate b-vectors for first-order finite difference with positive weights,
[`compute_positive_bweights`](@ref); the global order is that of wannier90 at
the first kpoint. Where wannier90's weights are positive they are one of its
candidates, and it returns them unless another has a smaller fourth moment
(on every WannierDatasets `win` it does); in a low-symmetry cell it replaces
the shell of a negative weight by a longer one."""
struct PositiveWeightKSpaceStencil <: KSpaceStencilAlgorithm end

"""
    kspace_stencil(recip_lattice, kgrid, kpoints[, algorithm]; atol)

Generate the b-vectors and their weights for the grid `kgrid`. The kpoints
(fractional coordinates) only fix the order of the b-vectors, that of
wannier90 at `kpoints[1]`; apply the stencil to them with
[`KpointNeighbors`](@ref).

# Keyword Arguments
- `atol`: tolerance of the shell search and of the completeness condition,
    wannier90's `kmesh_tol`. With `nothing` (default) it is wannier90's
    default, and where that fails the first of `default_kmesh_tols()` that
    satisfies the condition, which is then reported.
- `max_shells`: the number of shells searched for b-vectors
    (`FirstOrderKSpaceStencil`, `PositiveWeightKSpaceStencil`), wannier90's
    `search_shells`. With `nothing` (default) it is wannier90's default, and
    where that fails every shell the neighbor search holds.
- `order`: the order ``n`` of the finite-difference formula
    (`FirstOrderKSpaceStencil`, `PositiveWeightKSpaceStencil`), wannier90's
    `higher_order_n`. The first-order
    stencil is extended by the multiples ``m\\mathbf{b}``, ``m = 2, \\dots,
    n``, listed after it, with the weights of
    [`higher_order_coefficients`](@ref): the completeness condition then
    holds for the second moment and every higher even moment up to ``2n``
    vanishes, which removes the ``O(b^{2n})`` error of the finite-difference
    spread and centers. Weights of ``m \\geq 2`` are negative for even
    ``m``.
- `coefficients`: the weights ``c_m`` of the multiples, by default
    `higher_order_coefficients(order)`; e.g.
    [`fitted_higher_order_coefficients`](@ref) trades moment conditions for a
    kernel closer to the variance on the circle.
- `gamma_only`: wannier90's keyword of that name
    (`FirstOrderKSpaceStencil`, `PositiveWeightKSpaceStencil`), for the Γ
    point alone (a 1×1×1 mesh): keep one b-vector of every pair `b`, `-b`,
    the one wannier90 keeps, with twice the weight, since
    ``M^{(\\Gamma, -\\mathbf{b})} = M^{(\\Gamma, \\mathbf{b})\\dagger}`` there.
    Without it (default) a 1×1×1 mesh has both, as in wannier90.

# Return
- a [`KSpaceStencil`](@ref) struct

!!! tip

    The default algorithm is `FirstOrderKSpaceStencil`, which generates the
    same bvectors as wannier90, in wannier90's order at the first kpoint (see
    [`w90_bvector_order`](@ref) for the other kpoints).
    To fully reproduce wannier90's behavior,
    - `atol` should be set to wannier90's input parameter `kmesh_tol`
    - `max_shells` should be set to wannier90's input parameter `search_shells`
    [`generate_nnkp`](@ref) does both. The defaults give wannier90's stencil
    wherever wannier90 finds one, and one where it stops with an error.

    The `CubicNearestKSpaceStencil` generates bvectors containing only 6 nearest
    neighbors (cubic case). This is useful for [`parallel_transport`](@ref),
    since we only need overlap matrices between 6 nearest neighbors, and some
    times the `FirstOrderKSpaceStencil` does not contain those 6 nearest neighbors.
"""
function kspace_stencil end

function kspace_stencil(
        recip_lattice::Mat3,
        kgrid::AbstractVector,
        kpoints::AbstractVector,
        algo::Union{FirstOrderKSpaceStencil, PositiveWeightKSpaceStencil};
        atol::Union{Nothing, Real} = nothing,
        max_shells::Union{Nothing, Integer} = nothing,
        order::Integer = 1,
        coefficients::AbstractVector = higher_order_coefficients(order),
        gamma_only::Bool = false,
    )
    kstencil, _ = _kspace_stencil_with_tol(
        recip_lattice, kgrid, kpoints, algo; atol, max_shells, order, coefficients, gamma_only
    )
    return kstencil
end

_bweights_solver(::FirstOrderKSpaceStencil) = compute_bweights
_bweights_solver(::PositiveWeightKSpaceStencil) = compute_positive_bweights

"""
The stencil of [`kspace_stencil`](@ref) with the tolerance its shells were
solved with (`KSpaceStencilShells.atol`), which the per-kpoint order of
[`w90_bvector_order`](@ref) needs as well.
"""
function _kspace_stencil_with_tol(
        recip_lattice::Mat3,
        kgrid::AbstractVector,
        kpoints::AbstractVector,
        algo::Union{FirstOrderKSpaceStencil, PositiveWeightKSpaceStencil};
        atol::Union{Nothing, Real} = nothing,
        max_shells::Union{Nothing, Integer} = nothing,
        order::Integer = 1,
        coefficients::AbstractVector = higher_order_coefficients(order),
        gamma_only::Bool = false,
    )
    shells = KSpaceStencilShells(
        _bweights_solver(algo), recip_lattice, kgrid, kpoints; atol, max_shells, gamma_only
    )
    length(coefficients) == order || throw(
        ArgumentError("expected $order coefficients, one per multiple, got $(length(coefficients))")
    )
    return _higher_order_stencil(sort_bvectors(shells), coefficients), shells.atol
end

"""
    $(SIGNATURES)

The stencil built from the first-order stencil `kstencil` and the weights
`c` of its multiples: its b-vectors followed by their multiples
``2\\mathbf{b}, \\dots, n\\mathbf{b}``, ``n`` = `length(c)`, in the same
order, with the weights scaled by `c` (wannier90's `kmesh_shell_reconstruct`
with the `c` of [`higher_order_coefficients`](@ref)).
"""
function _higher_order_stencil(kstencil::KSpaceStencil, c::AbstractVector)
    order = length(c)
    order >= 1 || throw(ArgumentError("expected at least one coefficient"))
    order == 1 && c[1] == 1 && return kstencil
    bvecs = [m * b for m in 1:order for b in kstencil.bvectors]
    bweights = [c[m] * w for m in 1:order for w in kstencil.bweights]
    return KSpaceStencil(kstencil.recip_lattice, kstencil.kgrid, bvecs, bweights)
end

"""The same as wannier90's default algorithm"""
default_kstencil_algo() = FirstOrderKSpaceStencil()

function kspace_stencil(
        recip_lattice::Mat3, kgrid::AbstractVector, kpoints::AbstractVector; kwargs...
    )
    return kspace_stencil(
        recip_lattice, kgrid, kpoints, default_kstencil_algo(); kwargs...
    )
end

"""
    $(SIGNATURES)

Given bvector `b` connecting kpoints `ik` and `ikpb`, return the index of the
bvector `ib`.

This is a reverse search of bvector index if you only know the two kpoints
`ik` and `ikpb`, and the connecting displacement vector `G`, such that
`kpoints[ikpb] + G = kpoints[ik] + b`.

# Arguments
- `kpb_k`: length-`n_kpoints` vector, each element is a length-`n_bvectors`
    vector of k+b kpoint indices at kpoint `ik`
- `kpb_G`: length-`n_kpoints` vector, each element is a length-`n_bvectors`
    vector, then each element is a `Vec3` displacement vector for k+b bvectors
    at `ik`
- `ik`: integer, index of kpoint `k`
- `ikpb`: integer, index of kpoint `k+b`
- `G`: displacement vector from `k1` to `k2`, e.g. `Vec3{Int}`
"""
function index_bvector(
        kpb_k::AbstractMatrix,
        kpb_G::AbstractMatrix,
        ik::Integer,
        ikpb::Integer,
        G::AbstractVector,
    )
    for jb in axes(kpb_k, 1)
        if kpb_k[jb, ik] == ikpb && kpb_G[jb, ik] == G
            return jb
        end
    end
    return error("No neighbors found for ik = $(ik), ikpb = $(ikpb), G = $(G)")
end

"""
    $(SIGNATURES)

See also [`index_bvector`](@ref).
"""
function index_bvector(
        kneighbors::KpointNeighbors, ik::Integer, ikpb::Integer, G::AbstractVector
    )
    return index_bvector(kneighbors.kpb_k, kneighbors.kpb_G, ik, ikpb, G)
end

"""
    index_bvector(kstencil, b; atol = default_w90_kmesh_tol())
    index_bvector(kneighbors, b; atol = default_w90_kmesh_tol())

The index of the b-vector `b` (fractional coordinates) in the stencil, the
same at every kpoint; `nothing` if `b` is not in the stencil.

A `b` rebuilt from kpoint coordinates as `k_{b} + G - k` carries the precision
of the file they were read from (8 decimals in `win` and `nnkp`), so it is
compared with the absolute tolerance `atol`: the default relative tolerance of
`isapprox` is below that precision, and `atol` is far below the spacing
``\\geq 1/N_k`` between distinct b-vectors.
"""
function index_bvector(
        stencil::Union{KSpaceStencil, KpointNeighbors}, b::AbstractVector;
        atol = default_w90_kmesh_tol(),
    )
    return findfirst(x -> isapprox(x, b; atol), bvectors(stencil; fractional = true))
end

function kspace_stencil(
        recip_lattice::Mat3,
        kgrid::AbstractVector,
        kpoints::AbstractVector,
        ::CubicNearestKSpaceStencil,
    )
    dkx, dky, dkz = 1 ./ kgrid
    T = eltype(recip_lattice)

    # only 6 nearest neighbors
    nbvecs = 6
    bvectors_frac = zeros(Vec3{T}, nbvecs)
    bvectors_frac[1] = Vec3{T}(dkx, 0, 0)
    bvectors_frac[2] = Vec3{T}(-dkx, 0, 0)
    bvectors_frac[3] = Vec3{T}(0, dky, 0)
    bvectors_frac[4] = Vec3{T}(0, -dky, 0)
    bvectors_frac[5] = Vec3{T}(0, 0, dkz)
    bvectors_frac[6] = Vec3{T}(0, 0, -dkz)

    # just a fake weight
    bweights = zeros(T, nbvecs)

    bvectors = map(bvectors_frac) do b
        recip_lattice * b
    end
    return KSpaceStencil(recip_lattice, vec3(kgrid), bvectors, bweights)
end
