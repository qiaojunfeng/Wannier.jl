using NearestNeighbors: knn, KDTree

"""
    $(TYPEDEF)

Shells of b-vectors.

The ``\\mathbf{b}``-vectors are are vectors connecting a kpoint to its neighboring
kpoints. To find a stencil for approximating finite differences, the neighboring
kpoints are sorted by their distance to the original kpoint, such that equal-distance
``\\mathbf{b}``-vectors are grouped into one shell.

# Fields
$(FIELDS)
"""
struct KSpaceStencilShells{T <: Real}
    """reciprocal lattice vectors, 3 * 3, each column is a reciprocal lattice
    vector in Å⁻¹ unit"""
    recip_lattice::Mat3{T}

    """number of kpoints along three reciprocal lattice vectors"""
    kgrid::Vec3{Int}

    """kpoint fractional coordinates, length-`n_kpoints` vector of `Vec3`.
    Should be a uniformlly-spaced kpoint grid."""
    kpoints::Vector{Vec3{T}}

    """dengeneracy (i.e. the number of bvectors) of each shell,
    length-`n_shells` vector of integers"""
    n_degens::Vector{Int}

    """bvectors of each shell, Cartesian coordinates in Å⁻¹ unit,
    length-`n_shells` vector, each element is a length-`n_degens[i_shell]`
    vector of `Vec3`.

    Here we use Cartesian coordinates because it is easier to compute the
    completeness condition (MV1997 Eq. (B1)).
    """
    bvectors::Vector{Vector{Vec3{T}}}

    """bvector weight of each shell, length-`n_shells` vector, Å² unit."""
    bweights::Vector{T}

    """tolerance the shells were grouped and solved with, wannier90's
    `kmesh_tol`: the one given, or the first of `default_kmesh_tols()` that
    satisfies the completeness condition."""
    atol::T
end

n_kpoints(shells::KSpaceStencilShells) = length(shells.kpoints)
"""number of b-vector shells"""
n_shells(shells::KSpaceStencilShells) = length(shells.n_degens)
n_bvectors(shells::KSpaceStencilShells) = sum(shells.n_degens)
reciprocal_lattice(shells::KSpaceStencilShells) = shells.recip_lattice

"""
    $(SIGNATURES)

Convenience constructor of `KSpaceStencilShells`, auto set `n_degens`.

# Arguments
See the fields of [`KSpaceStencilShells`](@ref) struct.
"""
function KSpaceStencilShells(recip_lattice, kgrid, kpoints, bvectors, bweights, atol)
    n_degens = [length(bvecs) for bvecs in bvectors]
    return KSpaceStencilShells(
        recip_lattice, Vec3(kgrid), kpoints, n_degens, bvectors, bweights,
        eltype(bweights)(atol),
    )
end

function KSpaceStencilShells(
        recip_lattice, kgrid, kpoints;
        atol::Union{Nothing, Real} = nothing,
        max_shells::Union{Nothing, Integer} = nothing,
        gamma_only::Bool = false,
    )
    return KSpaceStencilShells(compute_bweights, recip_lattice, kgrid, kpoints; atol, max_shells, gamma_only)
end

"""
    KSpaceStencilShells(solve_bweights, recip_lattice, kgrid, kpoints; atol, max_shells, gamma_only)

The shells of the stencil whose weights `solve_bweights(shells; atol)` chooses
among the candidate shells of [`search_shells`](@ref), returning the kept
shells and their weights, as [`compute_bweights`](@ref) (wannier90) and
[`compute_positive_bweights`](@ref) do.

A given `atol` (wannier90's `kmesh_tol`) or `max_shells` (`search_shells`) is
used as it is. With `atol = nothing` the tolerances of `default_kmesh_tols()`
are tried in turn, and with `max_shells = nothing` wannier90's default
number of shells and then every shell the neighbor search holds, the tolerances first: the solvers stop at the first
shells that satisfy Eq. (B1), so more candidates never change a stencil that
fewer already give. The first combination that satisfies it is kept, its
tolerance in the field `atol`, and reported when it is not the first one.

With `gamma_only` (wannier90's keyword, for the Γ point alone) each shell
keeps one b-vector of every pair `b`, `-b`, with twice the weight
([`delete_shells_Γ`](@ref)).
"""
function KSpaceStencilShells(
        solve_bweights, recip_lattice, kgrid, kpoints;
        atol::Union{Nothing, Real} = nothing,
        max_shells::Union{Nothing, Integer} = nothing,
        gamma_only::Bool = false,
    )
    gamma_only && !(length(kpoints) == 1 && all(kgrid .== 1) && all(iszero, kpoints[1])) && throw(
        ArgumentError("`gamma_only` needs the Γ point alone, a 1×1×1 mesh; got the mesh $(join(kgrid, "×")) with $(length(kpoints)) kpoints")
    )
    atols = isnothing(atol) ? default_kmesh_tols() : (atol,)
    shell_counts = isnothing(max_shells) ?
        (default_w90_bvectors_search_shells(), typemax(Int)) : (max_shells,)
    failure = nothing
    for n in shell_counts, tol in atols
        shells = try
            _stencil_shells(solve_bweights, recip_lattice, kgrid, kpoints, tol, n, gamma_only)
        catch e
            e isa ErrorException || rethrow()
            isnothing(failure) && (failure = e)
            continue
        end
        isnothing(failure) || @info "the b-vector shells do not satisfy the completeness " *
            "condition with wannier90's defaults; using" kmesh_tol = tol search_shells =
            n == typemax(Int) ? "all" : n
        return shells
    end
    length(atols) * length(shell_counts) == 1 && throw(failure)
    return error(
        "no b-vector shells satisfy the completeness condition with a kmesh_tol of " *
            "$(join(atols, ", ")): $(failure.msg)"
    )
end

"""The shells of one tolerance `atol` and shell count `max_shells`; throws if they do not satisfy Eq. (B1)."""
function _stencil_shells(solve_bweights, recip_lattice, kgrid, kpoints, atol, max_shells, gamma_only)
    # find shells
    shells = search_shells(recip_lattice, kgrid, kpoints; atol, max_shells)
    keep_shells = check_parallel(shells)
    shells = delete_shells(shells, keep_shells)

    keep_shells, bweights = solve_bweights(shells; atol)
    shells = delete_shells(shells, keep_shells)
    shells.bweights .= bweights
    # a link needs its reverse (the Hermiticity pair): a shell cut by the
    # neighbor search, or split by a tolerance below the noise of the cell,
    # has a b-vector without its opposite (wannier90's "non-symmetric" error)
    for bvecs in shells.bvectors
        all(b -> any(c -> isapprox(c, -b; atol), bvecs), bvecs) ||
            error("a b-vector shell lacks the opposite of one of its b-vectors")
    end

    # a Γ-point calculation keeps half of the b-vectors
    gamma_only && (shells = delete_shells_Γ(shells))

    check_completeness(shells; atol)
    return shells
end

@doc raw"""
    $(SIGNATURES)

Weights ``c_m``, ``m = 1, \dots, n``, of the ``n``-th order finite-difference
stencil built from the multiples ``m\mathbf{b}`` of a first-order one:
wannier90's `kmesh_shell_reconstruct` (`higher_order_n`, Lihm et al.'s
"multiples" scheme),

```math
c_m = \frac{1}{m^2} \prod_{j \ne m}^{n} \frac{j^2}{j^2 - m^2}.
```

With ``x_m = m^2``, ``c_m m^{2k} = x_m^{k-1} \prod_{j \ne m} x_j / (x_j -
x_m)``, so the sum over ``m`` is the Lagrange interpolation of ``x^{k-1}`` at
``x = 0``, exact for ``k \le n``:

```math
\sum_{m=1}^{n} c_m m^{2k} = \delta_{k1}, \qquad k = 1, \dots, n.
```

Scaling a shell by ``m`` scales its ``2k``-th moment by ``m^{2k}``, so the
weights ``c_m w_{\mathbf{b}}`` keep the completeness of the second moment and
cancel every higher even moment up to ``2n``: ``n = 2`` gives
``(4/3, -1/12)``, ``n = 3`` gives ``(3/2, -3/20, 1/90)``.
"""
function higher_order_coefficients(order::Integer)
    order >= 1 || throw(ArgumentError("the finite-difference order must be ≥ 1, got $order"))
    return map(1:order) do m
        c = 1 / m^2
        for j in 1:order
            j == m && continue
            c *= j^2 / (j^2 - m^2)
        end
        return c
    end
end

@doc raw"""
    fitted_higher_order_coefficients(order; n_moments = 1, weight = one) -> Vector

Weights ``c_m``, ``m = 1, \dots, n``, of the multiples ``m\mathbf{b}`` of a
first-order stencil, fitted to the kernel instead of the Taylor order of
[`higher_order_coefficients`](@ref).

Along one first-order ``\mathbf{b}``, the overlaps ``z(m\mathbf{b})`` are
the moments ``\int e^{i m \delta} d\mu(\delta)`` of one distribution of the
phase ``\delta = \mathbf{b} \cdot (\mathbf{r} - \bar{\mathbf{r}})``, and the
multiples contribute ``\int S(\delta) d\mu(\delta)`` with the kernel

```math
S(\delta) = \sum_{m=1}^{n} c_m (1 - \cos m\delta),
```

a nonnegative dispersion where ``S \geq 0``, to be compared with the variance
kernel ``\delta^2/2``. The Taylor coefficients make ``S = \delta^2/2 +
O(\delta^{2n+2})``, and below ``\delta^2/2`` everywhere else (``n \leq 4``):
the tails of the distribution cost less than their variance. These
coefficients instead minimize the weighted squared error on the circle,

```math
\int_0^\pi w(\delta) \left[S(\delta) - \delta^2/2\right]^2 d\delta,
```

subject to the first `n_moments` moment conditions ``\sum_m c_m m^{2k} =
\delta_{k1}``, ``k = 1, \dots, n_\mathrm{moments}``. The first keeps the
completeness condition (the curvature of ``S`` at ``0``), each further one
cancels the ``O(b^{2k})`` error of the finite-difference spread, and
`n_moments = order` leaves no freedom: the Taylor coefficients.
`weight` is ``w(\delta)``; the integral is evaluated by Simpson's rule.
[`multiples_kernel_margin`](@ref) measures the result.

These weights are not recovered from the b-vectors by
[`compute_bweights`](@ref), which assumes the Taylor coefficients: build the
[`KSpaceStencil`](@ref) with `kspace_stencil(...; order, coefficients)`.
"""
function fitted_higher_order_coefficients(order::Integer; n_moments::Integer = 1, weight = one)
    order >= 1 || throw(ArgumentError("the finite-difference order must be ≥ 1, got $order"))
    1 <= n_moments <= order ||
        throw(ArgumentError("n_moments must be in 1:$order, got $n_moments"))
    n_intervals = 2048
    δs = range(0, π; length = n_intervals + 1)
    # Simpson's rule
    quadrature = [isodd(i) ? 2 : 4 for i in 0:n_intervals]
    quadrature[[1, end]] .= 1
    quadrature = quadrature .* weight.(δs) .* (step(δs) / 3)
    basis = [1 - cos(m * δ) for δ in δs, m in 1:order]
    G = basis' * (quadrature .* basis)
    g = basis' * (quadrature .* (δs .^ 2 ./ 2))
    moments = [Float64(m)^(2k) for k in 1:n_moments, m in 1:order]
    rhs = [k == 1 ? 1.0 : 0.0 for k in 1:n_moments]
    # the equality-constrained least squares, by its KKT system
    kkt = [G moments'; moments zeros(n_moments, n_moments)]
    return (kkt \ [g; rhs])[1:order]
end

@doc raw"""
    multiples_kernel_margin(coefficients) -> Real

The smallest ratio ``\min_{0 < \delta \leq \pi} S(\delta) / (\delta^2/2)`` of
the kernel ``S(\delta) = \sum_m c_m (1 - \cos m\delta)`` of the multiples
weights `coefficients` (see [`fitted_higher_order_coefficients`](@ref)) to the
variance kernel: the curvature margin of the functional along each
first-order b-vector. A positive margin makes the multiples a nonnegative
dispersion; it is ``4/\pi^2`` at first order (the chord), and ``1`` only for
the exact variance on the circle, the Fourier series of ``\delta^2/2``.
"""
function multiples_kernel_margin(coefficients::AbstractVector)
    δs = range(0, π; length = 4097)[2:end]
    return minimum(δs) do δ
        S = sum(c * (1 - cos(m * δ)) for (m, c) in enumerate(coefficients))
        return S / (δ^2 / 2)
    end
end

function Base.show(io::IO, ::MIME"text/plain", shells::KSpaceStencilShells)
    nshells = n_shells(shells)
    # format every shell's components in one pass, so the columns line up across
    # the whole listing rather than only within a shell
    T = eltype(eltype(eltype(shells.bvectors)))
    flat = CrystalBase._fmt_aligned(reduce(vcat, reduce(vcat, shells.bvectors; init = Vec3{T}[]); init = T[]))
    width_index = max(3, ndigits(maximum(length, shells.bvectors; init = 0)))
    width_field = maximum(length, flat; init = 0)
    width_block = 3 * width_field + 4
    println(
        io, " "^(width_index + 2),
        lpad(HEADER_BVEC, length(HEADER_BVEC) + (width_block - length(HEADER_BVEC)) ÷ 2)
    )
    norms = CrystalBase._fmt_aligned(
        [isempty(bvecs) ? T(NaN) : norm(bvecs[1]) for bvecs in shells.bvectors]
    )
    weights = CrystalBase._fmt_aligned(shells.bweights)
    offset = 0
    for (ish, bvecs) in enumerate(shells.bvectors)
        @printf(io, "b-vector shell %3d:", ish)
        print(io, "    norm = ", norms[ish], " (Å⁻¹)   weight = ", weights[ish], " (Å²)")
        for ib in eachindex(bvecs)
            fields = view(flat, (offset + 1):(offset + 3))
            offset += 3
            print(io, "\n", rstrip(string(lpad(ib, width_index), "  ", join(fields, "  "))))
        end
        ish != nshells && println(io)
    end
    return
end

"""
    $(SIGNATURES)

Search bvector shells satisfing completeness condition.

# Arguments
- `recip_lattice`: each column is a reciprocal lattice vector
- `kpoints`: fractional coordinates

# Keyword Arguments
- `atol`: tolerance to select a shell (points having equal distances)
- `max_shells`: max number of nearest-neighbor shells

# Return
- a `KSpaceStencilShells` struct, note the `bweights` are not computed yet, all zeros!

!!! note
    To reproduce wannier90's behavior,
    - `atol` should be set to wannier90's input parameter `kmesh_tol`
    - `max_shells` should be set to wannier90's input parameter `search_shells`
"""
function search_shells(
        recip_lattice::Mat3,
        kgrid::AbstractVector,
        kpoints::AbstractVector;
        atol = default_w90_kmesh_tol(),
        max_shells = default_w90_bvectors_search_shells(),
    )
    # Usually these "magic" numbers work well for normal recip_lattice.
    # Number of nearest-neighbors to be returned
    max_neighbors = 500
    # Max number of stencils in one shell
    max_degens = 40
    # max_shells = round(Int, max_neighbors / max_degens)

    # 1. Candidate neighbors: the points of the uniform mesh within
    # `max_steps` steps of the first kpoint in every direction (25³ points,
    # enough to hold its `max_neighbors` nearest ones for any reasonable
    # cell). The mesh replicated over 11³ cells, used before, grew with the
    # mesh and allocated about a gigabyte at 16³.
    max_steps = 12
    k1 = Vec3(kpoints[1])
    supercell = [
        k1 + Vec3(ix, iy, iz) ./ Vec3(kgrid)
            for ix in (-max_steps):max_steps for iy in (-max_steps):max_steps for iz in (-max_steps):max_steps
    ]
    # To cartesian coordinates
    supercell_cart = map(supercell) do cell
        recip_lattice * cell
    end
    # use the 1st kpt to search bvectors, usually Γ point
    kpt_orig = recip_lattice * k1

    # 2. KDTree to search nearest neighbors
    kdtree = KDTree(supercell_cart)
    idxs, dists = knn(kdtree, kpt_orig, max_neighbors)
    # activate debug info with: JULIA_DEBUG=Main julia
    # @debug "KDTree nearest neighbors" dists
    # @debug "KDTree nearest neighbors" idxs

    # 3. Arrange equal-distance kpoint indices in layer of shells
    shells = Vector{Vector{Int}}()

    # The 1st result is the search point itself, dist = 0
    inb = 2  # index of neighbors
    ish = 1  # index of shells
    while (inb <= max_neighbors) && (ish <= max_shells)
        # use the 1st kpoint to find bvector shells & bweights
        eqdist_idxs = findall(x -> isapprox(x, dists[inb]; atol), dists)
        degen = length(eqdist_idxs)
        if degen >= max_degens
            # skip large-degeneracy shells
            inb += degen
            break
        end
        push!(shells, idxs[eqdist_idxs])
        inb += degen
        ish += 1
    end

    # 4. Get Cartesian-coordinate vectors
    T = eltype(recip_lattice)
    bvectors = map(shells) do idxs
        kpb_cart = supercell_cart[idxs]
        return map(v -> Vec3{T}(v .- kpt_orig), kpb_cart)
    end
    @debug "Found bvector shells" bvectors

    bweights = zeros(T, length(shells))
    return KSpaceStencilShells(recip_lattice, kgrid, kpoints, bvectors, bweights, atol)
end

"""
    $(SIGNATURES)

Check if the columns of matrix `A` and columns of matrix `B` are parallel.

# Arguments
- `A`: vector, each element is a vector, often `Vec3`
- `B`: similar to `A`

# Keyword Arguments
- `atol`: tolerance to check parallelism.

# Return
- `checkerboard`: boolean matrix, `checkerboard[i, j]` is `true`
    if `A[i]` and `B[j]` are parallel

!!! note
    Wannier90 uses a constant `1e-6` as `atol`, thus here its default is set to
    `1e-6` as well to reproduce the same result.
"""
function are_parallel(
        A::AbstractVector, B::AbstractVector; atol = default_w90_bvectors_check_parallel_atol()
    )
    n_A = length(A)
    n_B = length(B)

    checkerboard = fill(false, n_A, n_B)

    for (i, a) in enumerate(A)
        for (j, b) in enumerate(B)
            p = cross(a, b)
            if all(isapprox.(0, p; atol))
                checkerboard[i, j] = true
            end
        end
    end

    return checkerboard
end

"""
    $(SIGNATURES)

Check if shells having parallel bvectors.

# Arguments
- `bvectors`: vector of bvectors in each shell

# Keyword Arguments
- `atol`: tolerance to check parallelism, see [`are_parallel`](@ref)

# Return
- `keep_shells`: indices of shells that do not have parallel bvectors

!!! note

    To reproduce wannier90's behavior,
    - `atol` should be set to wannier90's internal constant `1e-6`.
"""
function check_parallel(
        bvectors::Vector{Vector{Vec3{T}}}; atol = default_w90_bvectors_check_parallel_atol()
    ) where {T}
    nshells = length(bvectors)
    keep_shells = collect(1:nshells)

    for ish in 2:nshells
        for jsh in 1:(ish - 1)
            if !(jsh in keep_shells)
                continue
            end

            p = are_parallel(bvectors[jsh], bvectors[ish]; atol)
            if any(p)
                @debug "has parallel bvectors between shells $jsh $ish"
                filter!(s -> s != ish, keep_shells)
                break
            end
        end
    end
    return keep_shells
end

"""
    $(SIGNATURES)

Check if shells having parallel bvectors.

# Arguments
- `shells`: `KSpaceStencilShells` containing bvectors in each shell
"""
function check_parallel(shells::KSpaceStencilShells)
    return check_parallel(shells.bvectors)
end

function delete_shells(bvectors::Vector{Vector{Vec3{T}}}, keep_shells) where {T}
    return bvectors[keep_shells]
end

"""
    $(SIGNATURES)

Remove shells.

# Arguments
- `keep_shells`: indices of shells to keep
"""
function delete_shells(shells::KSpaceStencilShells, keep_shells)
    bvectors = delete_shells(shells.bvectors, keep_shells)
    bweights = shells.bweights[keep_shells]
    return KSpaceStencilShells(
        shells.recip_lattice, shells.kgrid, shells.kpoints, bvectors, bweights, shells.atol
    )
end

"""
    $(SIGNATURES)

Keep one b-vector of each pair `b`, `-b` for a Γ-point calculation, with
twice the weight: the first of the two in the neighbor order of wannier90
([`sort_kpb`](@ref)), which is the one wannier90 keeps, so that the stencil
is that of its `nnkp` and `mmn` files.
"""
function delete_shells_Γ(shells::KSpaceStencilShells)
    translations = _w90_sorted_translations(shells.recip_lattice)
    inv_recip_lattice = inv(shells.recip_lattice)
    bvectors = map(shells.bvectors) do bvecs  # for each shell
        bvecs_frac = [inv_recip_lattice * b for b in bvecs]
        ik_equiv, G_equiv = bvectors_to_kpb(bvecs_frac, shells.kpoints[1], shells.kpoints)
        perm = sort_kpb(norm.(bvecs), ik_equiv, G_equiv, translations; atol = shells.atol)
        bvecs_new = empty(bvecs)
        for b in bvecs[perm]
            any(c -> isapprox(c, -b; atol = shells.atol), bvecs_new) || push!(bvecs_new, b)
        end
        if length(bvecs_new) != length(bvecs) // 2
            error("Non-symmetric bvectors for Γ-point calculation: ", bvecs)
        end
        bvecs_new
    end
    bweights = [2w for w in shells.bweights]
    return KSpaceStencilShells(
        shells.recip_lattice, shells.kgrid, shells.kpoints, bvectors, bweights, shells.atol
    )
end

"""
    $(SIGNATURES)

Try to guess bvector bweights from MV1997 Eq. (B1).

The input bvectors are overcomplete vectors found during shell search, i.e., from
[`search_shells`](@ref). This function tries to find the minimum number of bvector
shells that satisfy the B1 condition, and return the new `KSpaceStencilShells` and bweights.

# Arguments
- `bvectors`: vector of bvectors in each shell

# Keyword Arguments
- `atol`: tolerance to satisfy B1 condition

!!! note

    To reproduce wannier90's behavior,
    - `atol` should be set to wannier90's input parameter `kmesh_tol`
"""
function compute_bweights(
        bvectors::Vector{Vector{Vec3{T}}}; atol = default_w90_kmesh_tol()
    ) where {T}
    nshells = length(bvectors)
    @assert nshells > 0 "empty bvectors"

    # only compare the upper triangular part of bvec * bvec', 6 elements
    B = zeros(T, 6, nshells)

    # return the upper triangular part of a matrix column-by-column as a vector
    # e.g., triu2vec(I) = [1 0 1 0 0 1]
    triu2vec(m::AbstractMatrix) = m[triu!(trues(size(m)), 0)]
    triu_I = triu2vec(diagm([1, 1, 1]))

    # weight of each shell
    W = zeros(nshells)

    # sigular value tolerance, to reproduce W90 behavior
    σ_atol = default_w90_bvectors_singular_value_atol()

    keep_shells = zeros(Int, 0)
    ish = 1
    while ish <= nshells
        push!(keep_shells, ish)
        # to 3 * n_degens[ish] matrix
        b = reduce(hcat, bvectors[ish])
        B[:, ish] = triu2vec(b * b')
        # Solve equation B * W = triu_I
        # size(B) = (6, n_shells), W is diagonal matrix of size n_shells
        # B = U * S * V' -> W = V * S^-1 * U' * triu_I
        U, S, V = svd(B[:, keep_shells])
        @debug "S" ish S = S' keep_shells = keep_shells'
        if all(S .> σ_atol)
            W[keep_shells] = V * inv(Diagonal(S)) * U' * triu_I
            BW = B[:, keep_shells] * W[keep_shells]
            @debug "BW" ish BW = BW'
            if isapprox(BW, triu_I; atol)
                break
            end
        else
            pop!(keep_shells)
        end
        ish += 1
    end
    if ish == nshells + 1
        error("not enough shells to satisfy B1 condition")
    end

    bweights = W[keep_shells]
    return keep_shells, bweights
end

"""
    $(SIGNATURES)

Try to guess bvector bweights from MV1997 Eq. (B1).

# Arguments
- `shells`: `KSpaceStencilShells` containing bvectors in each shell

# Keyword Arguments
- `atol`: tolerance to satisfy B1 condition

!!! note

    To reproduce wannier90's behavior,
    - `atol` should be set to wannier90's input parameter `kmesh_tol`
"""
function compute_bweights(shells::KSpaceStencilShells; atol = shells.atol)
    return compute_bweights(shells.bvectors; atol)
end

@doc raw"""
    compute_positive_bweights(bvectors; atol) -> (keep_shells, bweights)
    compute_positive_bweights(shells::KSpaceStencilShells; atol)

Positive shell weights ``w_s > 0`` satisfying the completeness condition MV1997
Eq. (B1), ``\sum_s w_s \sum_{\mathbf{b} \in s} \mathbf{b} \mathbf{b}^{T} = I``.

Wannier90 ([`compute_bweights`](@ref)) adds the shells in order of length
until Eq. (B1) is solvable, and then its solution is unique; in a
low-symmetry cell it can have a negative weight. A positive solution exists
once ``I`` lies in the cone of the shell matrices ``\sum_{\mathbf{b} \in s}
\mathbf{b} \mathbf{b}^{T}``, and then also one on at most six linearly
independent shells (Carathéodory's theorem; a symmetric matrix has six
components), whose weights are unique. Among those the solution chosen has,
in this order of priority,
1. the shortest longest b-vector: the shells are taken in order of length,
   and the first `1:K` whose cone holds ``I`` is used, so every candidate
   contains shell `K`;
2. the smallest fourth moment ``\sum_s w_s \sum_{\mathbf{b} \in s}
   |\mathbf{b}|^4``, the leading error of the finite-difference spread;
3. the fewest b-vectors, the number of overlap matrices to compute.

The shells are those of [`search_shells`](@ref) without parallel ones
([`check_parallel`](@ref)), so that the stencil extends to higher orders by
multiples. The weights are recovered from the b-vectors alone by
[`compute_bweights`](@ref): on independent shells with a positive solution no
shorter prefix solves Eq. (B1), so wannier90's procedure keeps them all.
"""
function compute_positive_bweights(
        bvectors::Vector{Vector{Vec3{T}}}; atol = default_w90_kmesh_tol()
    ) where {T}
    nshells = length(bvectors)
    @assert nshells > 0 "empty bvectors"
    # the six components of the upper triangle of a symmetric matrix
    triu2vec(m::AbstractMatrix) = m[triu!(trues(size(m)), 0)]
    triu_I = triu2vec(Matrix{T}(I, 3, 3))
    B = reduce(hcat, [triu2vec(Matrix(sum(b * b' for b in bvecs))) for bvecs in bvectors])
    n_bvecs = length.(bvectors)
    moment4 = [sum(b -> norm(b)^4, bvecs) for bvecs in bvectors]
    σ_atol = default_w90_bvectors_singular_value_atol()

    for K in 1:nshells
        best = nothing
        for r in 1:min(6, K), others in _combinations(K - 1, r - 1)
            keep = [others; K]
            Bk = B[:, keep]
            last(svdvals(Bk)) > σ_atol || continue
            w = Bk \ triu_I
            (all(>(0), w) && isapprox(Bk * w, triu_I; atol)) || continue
            key = (dot(w, moment4[keep]), sum(n_bvecs[keep]))
            if isnothing(best) || key < best[1]
                best = (key, keep, w)
            end
        end
        isnothing(best) || return best[2], best[3]
    end
    return error(
        "no positive weights satisfy the B1 condition on these $nshells shells; try more shells (max_shells)"
    )
end

function compute_positive_bweights(shells::KSpaceStencilShells; atol = shells.atol)
    return compute_positive_bweights(shells.bvectors; atol)
end

"""The `r`-element subsets of `1:n`, in lexicographic order."""
function _combinations(n::Integer, r::Integer)
    r > n && return Vector{Int}[]
    subsets = Vector{Int}[]
    c = collect(1:r)
    while true
        push!(subsets, copy(c))
        i = r
        while i >= 1 && c[i] == n - r + i
            i -= 1
        end
        i == 0 && return subsets
        c[i] += 1
        for j in (i + 1):r
            c[j] = c[j - 1] + 1
        end
    end
    return
end

"""
    $(SIGNATURES)

Check completeness (B1 condition) of `KSpaceStencilShells`.

# Arguments
- `shells`: `KSpaceStencilShells` containing bvectors in each shell

# Keyword Arguments
- `atol`: floating point tolerance

!!! note

    To reproduce wannier90's behavior,
    - `atol` should be set to wannier90's input parameter `kmesh_tol`
"""
function check_completeness(
        shells::KSpaceStencilShells{T}; atol = shells.atol
    ) where {T}
    M = zeros(T, 3, 3)

    for (bvecs, w) in zip(shells.bvectors, shells.bweights)
        bvec = reduce(hcat, bvecs)
        M += w * bvec * bvec'
    end

    @debug "Bvector sum" M
    Δ = M - Matrix(I, 3, 3)
    # compare element-wise, to be consistent with W90
    if !all(isapprox.(Δ, 0; atol))
        error(
            """b-vector completeness condition not satisfied
            atol = $atol
            Δ = $(maximum(abs.(Δ)))
            try increasing atol?"""
        )
    end

    return nothing
end

"""
    $(SIGNATURES)

Unwrap nested shell vectors into a flattened vector.

# Return
- `bvectors`: length-`n_bvectors` vector, each element is a `Vec3`
- `bweights`: length-`n_bvectors` vector of bweights for each bvector
"""
function flatten_shells(shells::KSpaceStencilShells{T}) where {T}
    nbvecs = n_bvectors(shells)

    bvectors = zeros(Vec3{T}, nbvecs)
    bweights = zeros(T, nbvecs)

    counter = 1
    for (bvecs, w, degen) in zip(shells.bvectors, shells.bweights, shells.n_degens)
        bvectors[counter:(counter + degen - 1)] = bvecs
        bweights[counter:(counter + degen - 1)] .= w
        counter += degen
    end

    return bvectors, bweights
end
