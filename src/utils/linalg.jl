export lowdin_orthonormalize, isunitary, isequivalent, subspace_projectability

"""
    $(SIGNATURES)

Return the imaginary part of the logarithm of `z`.
"""
imaglog(z::Complex) = atan(imag(z), real(z))

"""
    $(SIGNATURES)

Lowdin orthonormalize a matrix `U` to be (semi-)unitary.

If `U` is a matrix with orthogonal columns and `V` a non-singular matrix,
then Lowdin-orthogonalizing `U*V` is equivalent to computing `U*lowdin_orthonormalize(V)`.
"""
function lowdin_orthonormalize(U::AbstractMatrix)
    A, _, B = _svd(U)
    # @assert U ≈ A * Diagonal(S) * B'
    return A * B'
end

# The thin SVD of `U`. The divide-and-conquer driver of LAPACK (`gesdd`)
# sometimes does not converge on a well-conditioned matrix; the slower QR
# iteration (`gesvd`) then does. `alg` is an argument for the tests only.
function _svd(U::AbstractMatrix, alg = LinearAlgebra.DivideAndConquer())
    try
        return svd(U; alg)
    catch err
        err isa LinearAlgebra.LAPACKException && alg isa LinearAlgebra.DivideAndConquer || rethrow()
        return svd(U; alg = LinearAlgebra.QRIteration())
    end
end

"""
    $(SIGNATURES)

Lowdin orthonormalize a series of matrices `U`.
"""
lowdin_orthonormalize(U::AbstractVector) = lowdin_orthonormalize.(U)

function lowdin_orthonormalize(U::AbstractArray{T, 3}) where {T}
    U2 = similar(U)
    for ik in axes(U, 3)
        U2[:, :, ik] .= lowdin_orthonormalize(view(U, :, :, ik))
    end
    return U2
end

function orthonormalize_cholesky(U)
    return U / chol(U'U)
end

# ---- Stiefel retraction and tangent projection ------------------------------
#
# The manifolds of the localization layouts retract a trial point X (m × n,
# m ≥ n) to its polar factor, the orthonormal X(X'X)^(-1/2) that
# `lowdin_orthonormalize` computes by an SVD. Near the manifold the
# Newton–Schulz iteration X ← X (3I − X'X)/2 reaches it with matrix products
# alone, several times faster than the SVD and allocation-free: 0.13 s against
# 1.21 s for 100 Wannier functions on 1000 kpoints at 48 threads.

"""
Scratch of `_polar!` and `_project_stiefel_tangent!` for matrices of up to
`m × n`; one per chunk of a threaded loop.

# Fields
$(FIELDS)
"""
struct _StiefelScratch{T}
    """`n × n`: the Gram matrix `X'X`, or `X'G`"""
    XtX::Matrix{T}

    """`m × n`: a product of `X`, before it is copied back"""
    XS::Matrix{T}
end

_StiefelScratch{T}(m::Integer, n::Integer) where {T} =
    _StiefelScratch{T}(zeros(T, n, n), zeros(T, m, n))

# Newton–Schulz converges for singular values in (0, √3); a Frobenius distance
# of the Gram matrix to the identity below 1/2 bounds them to (0.7, 1.3).
const POLAR_NEWTON_SCHULZ_RADIUS = 0.5
const POLAR_MAX_ITERATIONS = 10

"""
    _polar!(X, scratch) -> X

Replace `X` (`m × n`, `m ≥ n`, full rank) in place by its polar factor
`X (X'X)^(-1/2)`, the closest matrix with orthonormal columns. Newton–Schulz
iterations when `‖X'X − I‖_F < 1/2`; otherwise, or if they have not converged
after `POLAR_MAX_ITERATIONS`, the SVD of `lowdin_orthonormalize`. The result
depends on `X` alone, not on where or how often it is called.
"""
function _polar!(X::AbstractMatrix, scratch::_StiefelScratch)
    m, n = size(X)
    S = view(scratch.XtX, 1:n, 1:n)
    XS = view(scratch.XS, 1:m, 1:n)
    # the distance is squared at each step: one step from below √eps reaches
    # round-off
    last_step = sqrt(eps(real(eltype(X))))
    for _ in 1:POLAR_MAX_ITERATIONS
        _blocked_gram!(S, X)
        for j in 1:n
            S[j, j] -= 1
        end
        distance = norm(S)
        distance < POLAR_NEWTON_SCHULZ_RADIUS || break
        # X ← X (3I − X'X)/2 = X (I − (X'X − I)/2)
        S .*= -0.5
        for j in 1:n
            S[j, j] += 1
        end
        _blocked_mul!(XS, X, S)
        copyto!(X, XS)
        distance < last_step && return X
    end
    X .= lowdin_orthonormalize(X)
    return X
end

"""
    _project_stiefel_tangent!(G, X, scratch) -> G

Project `G` onto the tangent space of the Stiefel manifold at `X` (orthonormal
columns), `G ← G − X sym(X'G)`, in the metric inherited from the ambient
matrices; the same map as `Optim.project_tangent!` of `Optim.Stiefel`.
"""
function _project_stiefel_tangent!(G::AbstractMatrix, X::AbstractMatrix, scratch::_StiefelScratch)
    n = size(X, 2)
    S = view(scratch.XtX, 1:n, 1:n)
    _blocked_mul!(S, X', G)
    for j in 1:n, i in 1:j
        s = (S[i, j] + conj(S[j, i])) / 2
        S[i, j] = s
        S[j, i] = conj(s)
    end
    _blocked_mul!(G, X, S, -1, true)
    return G
end

"""
    $(SIGNATURES)

Return a factor to fix the global phase of wavefunction,
such that the point having max norm is real.

# Arguments
- `W`: usually `size(W) = nx * ny * nz`

!!! note

    This follows the same logic as `Wannier90` when computing the ratio for real space WFs.
"""
function fix_global_phase(W::AbstractArray)
    f = 1.0 + 0.0im
    # I use abs2 and findmax (returns the 1st maximum)
    # to exactly reproduce W90 behavior
    m, idx = findmax(abs2, W)
    if m > 0
        f = conj(W[idx]) / sqrt(m)
    end
    return f
end

"""
    $(SIGNATURES)

Compute Im/Re ratio of the wavefunction.

!!! note

    This follows the same logic as `Wannier90` when computing the ratio for real space WFs.
"""
function compute_imre_ratio(W::AbstractArray)
    # only calculate real >= 0.01 elements, same as W90
    V = W[abs.(real(W)) .>= 0.01]
    if isempty(V)
        return 0.0
    end
    r = maximum(abs.(imag(V) ./ real(V)))
    return r
end

# TODO cleanup this, seems not used anymore
"""
Power of a unitary (or at least, normal) matrix `U`.
"""
function powm(U::AbstractMatrix{T}, p::F) where {T <: Union{Complex, Real}, F <: Real}
    # Workaround, eigen incompatible with lazy adjoint.
    d, V = eigen(Matrix(U))

    V = lowdin_orthonormalize(V)
    # accuracy = norm(V * Diagonal(d) * V' - U)
    # @assert accuracy < 1e-10

    return V * Diagonal(d .^ p) * V'
end

"""
    eig_log(O; tol=0.01)

Eigendecomposition-based matrix logarithm of a (near-)unitary matrix `O`.

Return `(V, logd)` such that `log(O) ≈ V * Diagonal(logd) * V'`, with `V`
Löwdin-orthonormalized so the reconstruction is robust to degenerate
eigenvalues. Since the eigenvector column phases cancel in `V * D * V'`, this
matches the raw `eigen` result in the non-degenerate case.

The branch of the logarithm uses the principal value `angle(d) ∈ (-π, π]`, but
eigenphases within `tol` of `-π` are lifted by `+2π` to keep a cluster of
eigenvalues near `-1` on the same side of the cut.

!!! note

    A purely spectral branch choice (e.g. placing the cut in the largest empty
    arc of the eigenvalue distribution) is *not* generally better here: the
    branch that yields the smoothest gauge in [`parallel_transport`](@ref)
    depends on the propagation history, not on the spectrum of `O` alone.
"""
function eig_log(O::AbstractMatrix; tol::Real = 0.01)
    d, V = eigen(Matrix(O))
    V = lowdin_orthonormalize(V)
    θ = angle.(d)
    # principal branch, keeping near-(-π) eigenphases on the +π side
    θ = @. θ + 2π * (θ < -π + tol)
    return V, im .* θ
end

"""
    $(SIGNATURES)

Check if matrix is unitary or semi-unitary for all the kpoints.

I.e. if it has orthogonal columns.
"""
function isunitary(U::AbstractArray{T, 3}; atol = 1.0e-10) where {T}
    for ik in axes(U, 3)
        u = view(U, :, :, ik)
        if norm(u' * u - I) > atol
            @debug "not unitary" ik norm(u' * u - I)
            return false
        end
    end
    return true
end

"""
    $(SIGNATURES)

The total projectability (summed over all the orbitals) at each kpoint.

The projections (gauge matrices) are <ψ|ϕ> where |ψ> is the Bloch state and
|ϕ> is the projection orbital. The projectability ∈ [0, 1] is given by |<ψ|ϕ>|^2.
The ϕ should be properly normalized, otherwise the projectability can
be larger than 1.

# Arguments
- `U`: `n_bands × n_wann × n_kpts` gauge matrices, indexed by `U[m, n, k]`
    where `m`, `n`, `k` are the indices of bands, WFs, and kpoints,
    respectively.

# Returns
- `P`: `n_bands × n_kpts` total projectabilities
    ``p_{m k} = \\sum_{n} |U_{m n k}|^2``
"""
function total_projectability(U::AbstractArray{<:Number, 3})
    return dropdims(sum(abs2, U; dims = 2); dims = 2)
end

"""
    subspace_projectability(A; rtol = 1e-8) -> Matrix

The weight of each Bloch state inside the span of the columns of `A`
(`n_bands × n_columns × n_kpoints`, the projections ``A_{mn} = ⟨ψ_m|g_n⟩``
of a set of trial orbitals): the diagonal of the projector onto that span,
``p_{m\\mathbf{k}} = [A (A^†A)^{-1} A^†]_{mm}``, an `n_bands × n_kpoints`
matrix of numbers in ``[0, 1]``.

Unlike [`total_projectability`](@ref), which is ``[A A^†]_{mm}``, it does
not need orthonormal columns, and it does not change when the columns are
recombined: it measures the subspace, not the orbitals. The two agree for
orthonormal columns. Directions whose singular value is below `rtol` times
the largest one of the kpoint are dropped, so linearly dependent columns
are allowed.
"""
function subspace_projectability(A::AbstractArray{<:Number, 3}; rtol::Real = 1.0e-8)
    n_bands, _, n_kpts = size(A)
    P = zeros(real(float(eltype(A))), n_bands, n_kpts)
    for ik in 1:n_kpts
        F = svd(A[:, :, ik])
        (isempty(F.S) || iszero(first(F.S))) && continue
        for (i, σ) in enumerate(F.S)
            σ > rtol * first(F.S) || break
            for m in 1:n_bands
                P[m, ik] += abs2(F.U[m, i])
            end
        end
    end
    return P
end

"""
    $(SIGNATURES)

Sum the projectability for the given indices of orbitals.

# Arguments
- `U`: `n_bands × n_wann × n_kpts` gauge matrices, indexed by `U[m, n, k]`
    where `m`, `n`, `k` are the indices of bands, WFs, and kpoints,
    respectively.
- `index_map`: a series of indices of orbitals to be summed over, e.g.,
    `[[1, 2], [3, 4, 5, 6]]` for summing the first two orbitals into a new one,
    and the last four orbitals into another new one.

# Returns
- `P`: `n_bands × length(index_map) × n_kpts` orbital-resolved
    projectabilities, indexed by `P[m, i, k]`
    ``p_{m i k} = \\sum_{n \\in \\text{index\\_map}[i]} |U_{m n k}|^2``
    where `m` is the index of band, `i` is the index of new orbital,
    `k` is the index of kpoint, and `n` is the index of Wannier function.
"""
function projectability(
        U::AbstractArray{<:Number, 3}, index_map::AbstractVector{<:AbstractVector{<:Integer}}
    )
    nbands, nprojs, nkpts = size(U)
    1 <= minimum(minimum.(index_map)) <= maximum(maximum.(index_map)) <= nprojs ||
        error("Indices out of bounds")
    P = zeros(real(eltype(U)), nbands, length(index_map), nkpts)
    for ik in 1:nkpts, (i, idx) in enumerate(index_map), n in idx, m in 1:nbands
        P[m, i, ik] += abs2(U[m, n, ik])
    end
    return P
end

"""
Projectability of each eigenstate onto each orbital, `P[m, n, k] = |U[m, n, k]|²`.
"""
projectability(U::AbstractArray{<:Number, 3}) = abs2.(U)

"""
    $(SIGNATURES)

Sum the projectability over unique labels.

# Arguments
- `P`: `n_bands × n_projs × n_kpts` projectability indexed by `P[m, i, k]`
    where `m`, `i`, `k` are the indices of bands, orbitals, and kpoints,
    respectively. Note this is NOT the gauge matrices, they should be
    real-valued.
- `labels`: the labels of the orbitals, indexed by `labels[i]` where `i` is the
    index of orbital. Orbitals with the same label will be summed together.
    e.g., `["s", "p", "p", "p"]` for keeping the first orbital as "s", and summing the last three orbitals into "p".
    One can also use `["Si1:s", "Si1:p", "Si1:p", "Si1:p", "Si2:s", "Si2:p", "Si2:p", "Si2:p"]`
    for summing the orbitals of same angular momentum on the same atom, but
    keeping the orbitals of different atoms separate.

# Returns
- `P_new`: `n_bands × length(labels_new) × n_kpts` summed projectability
- `labels_new`: the unique labels
"""
function sum_projectability(P::AbstractArray{<:Real, 3}, labels::AbstractVector)
    labels_new = unique(labels)
    P_new = similar(P, size(P, 1), length(labels_new), size(P, 3))
    for (i, lab) in enumerate(labels_new)
        idx = findall(==(lab), labels)
        P_new[:, i, :] .= dropdims(sum(view(P, :, idx, :); dims = 2); dims = 2)
    end
    return P_new, labels_new
end

"""
Sum projectability over all orbitals, returning an `n_bands × n_kpts` matrix.
"""
sum_projectability(P::AbstractArray{<:Real, 3}) = dropdims(sum(P; dims = 2); dims = 2)

"""Compare two structs recursively using `isapprox`."""
function isapprox_struct(a, b; kwargs...)
    for f in propertynames(a)
        va = getproperty(a, f)
        vb = getproperty(b, f)

        if va isa Vector{String}
            all(va == vb) || return false
        elseif va isa Vector
            all(isapprox.(va, vb; kwargs...)) || return false
        elseif va isa String
            va == vb || return false
        else
            isapprox(va, vb; kwargs...) || return false
        end
    end
    return true
end

"""
    $(SIGNATURES)

Check if two vectors are equivalent within a tolerance, optionally considering periodicity.

# Arguments
- `v1`: first vector
- `v2`: second vector

# Keyword Arguments
- `atol`: absolute tolerance for comparison (default: `1e-6`)
- `periodic`: whether to consider periodic boundary conditions (default: `true`)
"""
function isequivalent(v1::AbstractVector, v2::AbstractVector; atol::AbstractFloat = 1.0e-6, periodic::Bool = true)
    d = v1 - v2
    if periodic
        d -= round.(d)
    end
    return all(isapprox.(d, 0; atol))
end

"""
    $(SIGNATURES)

Create a function that compares its argument to `x` using [`isequivalent`](@ref), i.e.
a function equivalent to `y -> isequivalent(y, x)`.
"""
isequivalent(y; kwargs...) = x -> isequivalent(x, y; kwargs...)
# Cannot use the following as I want to also fix the keyword arguments.
# isequivalent(x) = Base.Fix2(isequivalent, x)

export orthonormalize_projectors

# Symmetric inverse square root in the atomic metric. The residual block
# uses the absolute cutoff of compute_amn_with_atomproj in pw2wannier90.
function _atomic_inverse_sqrt(S, k; cutoff = 0)
    λ, V = eigen(Hermitian(S))
    minimum(λ) > 0 && minimum(λ) >= cutoff ||
        throw(ArgumentError("linearly dependent atomic projectors at kpoint $k"))
    return V * Diagonal(inv.(sqrt.(λ))) * V'
end

"""
    orthonormalize_projectors(A, S, C = I; frozen = Int[])

Reproduce the atomic Löwdin projections of `pw2wannier90` from raw `A`
(bands × projectors × kpoints) and `S` (projectors × projectors × kpoints)
from the same run. Columns of `C` define the candidate orbitals. At each
kpoint return `(A*C) * (C' * S * C)^(-1/2)` for an unfrozen candidate.

`frozen` indexes columns **of the candidate**. Orthonormalize the two
blocks separately, remove the frozen span from the other block and
orthonormalize the residual. Keep the original candidate order. For IBZ
data choose a symmetry-closed frozen block. The result can be passed to
[`total_projectability`](@ref) without normalizing in band space.
"""
function orthonormalize_projectors(
        A::AbstractArray{<:Number, 3}, S::AbstractArray{<:Number, 3}, C = I;
        frozen::AbstractVector{<:Integer} = Int[],
    )
    _, n, nk = size(A)
    size(S) == (n, n, nk) || throw(DimensionMismatch("atomic overlaps must have size ($n, $n, $nk)"))
    m = C === I ? n : size(C, 2)
    m > 0 || throw(ArgumentError("empty candidate"))
    allunique(frozen) && all(in(1:m), frozen) || throw(ArgumentError("invalid frozen columns"))
    free = setdiff(1:m, frozen)
    return stack(1:nk) do k
        a = view(A, :, :, k) * C
        s = view(S, :, :, k)
        isapprox(s, s') || throw(ArgumentError("non-Hermitian atomic overlap at kpoint $k"))
        g = C' * s * C
        if isempty(frozen) || isempty(free)
            return a * _atomic_inverse_sqrt(g, k)
        end
        xf = _atomic_inverse_sqrt(g[frozen, frozen], k)
        xu = _atomic_inverse_sqrt(g[free, free], k)
        b = xf' * g[frozen, free] * xu
        f = a[:, frozen] * xf
        u = a[:, free] * xu - f * b
        result = similar(f, size(a))
        result[:, frozen] = f
        result[:, free] = u * _atomic_inverse_sqrt(I - b' * b, k; cutoff = 1.0e-8)
        return result
    end
end

function _candidate_projections(A, S, C)
    isnothing(S) && return stack([a * C for a in eachslice(A; dims = 3)])
    return orthonormalize_projectors(A, S, C)
end
