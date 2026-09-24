export lowdin_orthonormalize,
    identity_gauge,
    zeros_gauge,
    rand_gauge,
    merge_gauge,
    zeros_overlap,
    zeros_eigenvalues,
    isunitary,
    isequivalent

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
    A, S, B = svd(U)
    # @assert U ≈ A * Diagonal(S) * B'
    return A * B'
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

Allocate gauge matrix `U` filled with identity matrices.

The `U` is an `nwann × nwann × nkpts` array, accessed by `U[m, n, ik]`, where
`m`, `n` are WF indices and `ik` is the kpoint index.

# Arguments
- `T`: the type of the matrix elements
- `nwann`: number of Wannier functions
- `nkpts`: number of kpoints
"""
function identity_gauge(T::Type, nwann::Integer, nkpts::Integer)
    U = zeros(T, nwann, nwann, nkpts)
    for ik in 1:nkpts
        for i in 1:nwann
            U[i, i, ik] = one(T)
        end
    end
    return U
end

"""
    zeros_gauge(T, nbands, nwann, nkpts)
    zeros_gauge(T, nwann, nkpts)

Allocate an `nbands × nwann × nkpts` gauge matrix `U` filled with zeros; the
sizes are given in the order of the array axes.

See also [`identity_gauge`](@ref).
"""
function zeros_gauge end

function zeros_gauge(T::Type, nbands::Integer, nwann::Integer, nkpts::Integer)
    return zeros(T, nbands, nwann, nkpts)
end

function zeros_gauge(T::Type, nwann::Integer, nkpts::Integer)
    return zeros_gauge(T, nwann, nwann, nkpts)
end

"""
    $(SIGNATURES)

Merge the two sets of gauge matrices `U` and `V`.

For each kpoint ``\\mathbf{k}``, return ``U_{\\mathbf{k}} V_{\\mathbf{k}}``.

# Arguments
- `U`: a series of gauge matrices
- `V`: a series of gauge matrices
"""
function merge_gauge(U::AbstractArray{T1, 3}, V::AbstractArray{T2, 3}) where {T1, T2}
    T = promote_type(T1, T2)
    nkpts = size(U, 3)
    nbands = size(U, 1)
    nwann = size(V, 2)
    W = zeros(T, nbands, nwann, nkpts)
    for ik in 1:nkpts
        W[:, :, ik] .= view(U, :, :, ik) * view(V, :, :, ik)
    end
    return W
end

"""Apply the same `W` rotation to every k-point of `U`."""
function merge_gauge(U::AbstractArray{T1, 3}, W::AbstractMatrix{T2}) where {T1, T2}
    T = promote_type(T1, T2)
    nbands, nwann_in, nkpts = size(U)
    size(W, 1) == nwann_in || error("W rows ($(size(W, 1))) must equal n_wann_in ($nwann_in)")
    nwann_out = size(W, 2)
    UW = zeros(T, nbands, nwann_out, nkpts)
    for ik in 1:nkpts
        UW[:, :, ik] .= view(U, :, :, ik) * W
    end
    return UW
end

"""
    rand_gauge(T, nwann)
    rand_gauge(T, nbands, nwann)
    rand_gauge(T, nbands, nwann, nkpts)

Generate random (semi-)unitary matrices using Lowdin orthonormalization.

The two- and three-argument forms return one `nbands × nwann` matrix. The
four-argument form returns an `nbands × nwann × nkpts` array accessed by
`U[m, n, ik]`, where `m`, `n`, `ik` are the indices of bands, WFs, and
kpoints, respectively, and each `U[:, :, ik]` is (semi-)unitary.

# Arguments
- `T`: the type of the matrix elements, e.g., `ComplexF64`, `Float64`
- `nbands`: number of bands
- `nwann`: number of Wannier functions
- `nkpts`: number of kpoints
"""
function rand_gauge end

@inline function rand_gauge(T::Type, nbands::Integer, nwann::Integer)
    return lowdin_orthonormalize(randn(T, nbands, nwann))
end

@inline rand_gauge(T::Type, nwann::Integer) = rand_gauge(T, nwann, nwann)

function rand_gauge(T::Type, nbands::Integer, nwann::Integer, nkpts::Integer)
    U = zeros(T, nbands, nwann, nkpts)
    for ik in 1:nkpts
        U[:, :, ik] .= rand_gauge(T, nbands, nwann)
    end
    return U
end

"""
    $(SIGNATURES)

Allocate `nbands × nbands × nbvecs × nkpts` overlap matrices `M` filled with
zeros; the sizes are given in the order of the array axes.

The `M` is accessed by `M[m, n, ib, ik]`, where `m`, `n` are band indices and
`ib`, `ik` are the indices of b-vectors and kpoints, respectively.
"""
function zeros_overlap(T::Type, nbands::Integer, nbvecs::Integer, nkpts::Integer)
    return zeros(T, nbands, nbands, nbvecs, nkpts)
end

"""
    $(SIGNATURES)

Allocate an `nbands × nkpts` eigenvalues matrix filled with zeros.

The returned `E` can be accessed by `E[n, ik]`, where `n`, `ik` are the indices
of bands and kpoints, respectively.
"""
function zeros_eigenvalues(T::Type, nbands::Integer, nkpts::Integer)
    return zeros(T, nbands, nkpts)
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
