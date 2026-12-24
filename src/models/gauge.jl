export transform_gauge
export identity_gauge, zeros_gauge, rand_gauge, merge_gauge, zeros_overlap, zeros_eigenvalues

"""
    $(SIGNATURES)

Transform the gauge of digonal matrices (e.g., eigenvalues of Hamiltonian).

e.g., construct k-space Hamiltonian ``H(\\mathbf{k})``.
```math
H_{\\mathbf{k}} = U_{\\mathbf{k}}^\\dagger [\\epsilon_{n \\mathbf{k}}] U_{\\mathbf{k}},
```
where ``[\\epsilon_{n \\bm{k}}]`` is a diagonal matrix with
``\\epsilon_{n \\bm{k}}`` as the diagonal elements.

# Arguments
- `eigenvalues`: the eigenvalues, `n_bands × n_kpoints` matrix
- `gauges`: the gauges, `n_bands × n_wannier × n_kpoints` array
"""
function transform_gauge(eigenvalues::AbstractMatrix, gauges::AbstractArray{T, 3}) where {T}
    nkpts = size(eigenvalues, 2)
    nwann = size(gauges, 2)
    H = zeros(T, nwann, nwann, nkpts)
    for ik in 1:nkpts
        U = view(gauges, :, :, ik)
        ε = view(eigenvalues, :, ik)
        # I need to force Hermiticity here, otherwise in some cases,
        # especially degenerate eigenvalues, the eigenvectors of Hᵏ,
        #   F = eigen(Hᵏ)
        # does not satisfy unitarity,
        #   F.vectors' ≈ F.vectors
        # and this leads to
        #   norm(F.vectors * diagm(F.values) * F.vectors' - Hᵏ) ≈ 1e-1
        # If I compute explicitly its inverse,
        #   norm(F.vectors * diagm(F.values) * inv(F.vectors) - Hᵏ) ≈ 1e-14
        # However, replacing all the `'` by `inv` is not a good idea,
        # since gauge rotation is used a lot throughout the code;
        # so I enforce Hermiticity here.
        # See also
        # https://discourse.julialang.org/t/a-b-a-is-not-hermitian-even-when-b-is/70611
        H[:, :, ik] .= Hermitian(U' * Diagonal(ε) * U)
    end
    return H
end

"""
    $(SIGNATURES)

Transform the gauge of the (assuming a gauge-covariant) operator `O`.

For each kpoint ``\\mathbf{k}``,
```math
U^{\\dagger}_{\\mathbf{k}} O_{\\mathbf{k}} U_{\\mathbf{k}}.
```
"""
function transform_gauge(O::AbstractArray{T1, 3}, U::AbstractArray{T2, 3}) where {T1, T2}
    T = promote_type(T1, T2)
    nkpts = size(U, 3)
    nwann = size(U, 2)
    O2 = zeros(T, nwann, nwann, nkpts)
    for ik in 1:nkpts
        u = view(U, :, :, ik)
        o = view(O, :, :, ik)
        O2[:, :, ik] .= u' * o * u
    end
    return O2
end

"""
    $(SIGNATURES)

Rotate overlap `M` matrices according to gauge `U`.

For each kpoint ``\\mathbf{k}``,
```math
U_{\\mathbf{k}}^{\\dagger} M_{\\mathbf{k},\\mathbf{b}} U_{\\mathbf{k + b}}
```
"""
function transform_gauge(
        M::AbstractArray{<:Complex, 4}, kpb_k::AbstractMatrix, U::AbstractArray{<:Complex, 3}
    )
    nkpts = size(M, 4)
    nbvecs = size(M, 3)
    nwann = size(U, 2)
    T = promote_type(eltype(M), eltype(U))
    M2 = zeros(T, nwann, nwann, nbvecs, nkpts)
    for ik in 1:nkpts
        u = view(U, :, :, ik)
        for ib in 1:nbvecs
            ikpb = kpb_k[ib, ik]
            upb = view(U, :, :, ikpb)
            M2[:, :, ib, ik] .= u' * view(M, :, :, ib, ik) * upb
        end
    end
    return M2
end

"""
    $(SIGNATURES)

Transform a `Model` to the gauge `U`, returning a new `Model` with `n_wannier`
bands.

# Arguments
- `model`: a [`Model`](@ref)
- `U`: semi-unitary gauge matrices, `n_bands × n_wannier × n_kpoints` array

# Keyword Arguments
- `ensure_bloch_gauge`: if the rotated Hamiltonian is not diagonal at a
    kpoint, diagonalize it, keep its eigenvalues, and store the inverse of the
    eigenvectors in the gauges of the returned model; otherwise raise an error.

!!! note

    The original `model.gauges` is not used; the `model.overlaps` and
    `model.eigenvalues` are rotated by `U`. Since `model.eigenvalues` holds
    only the diagonal of the Hamiltonian, without `ensure_bloch_gauge` only
    rotations that keep the Hamiltonian diagonal are supported.
"""
function transform_gauge(
        model::Model, U::AbstractArray{<:Complex, 3}; ensure_bloch_gauge::Bool = false
    )
    nbands = n_bands(model)
    nkpts = n_kpoints(model)
    (size(U, 1), size(U, 3)) == (nbands, nkpts) ||
        error("inconsistent size between U and model")
    nwann = size(U, 2)

    U2 = identity_gauge(eltype(U), nwann, nkpts)

    E = model.eigenvalues
    E2 = zeros(real(eltype(U)), nwann, nkpts)
    H = zeros(eltype(U), nwann, nwann)
    atol = 1.0e-8
    diag_kpts = Int[]
    for ik in 1:nkpts
        Uₖ = view(U, :, :, ik)
        H .= Uₖ' * diagm(0 => view(E, :, ik)) * Uₖ
        ϵ = diag(H)
        if norm(H - diagm(0 => ϵ)) > atol
            if ensure_bloch_gauge
                ϵ, v = eigen(H)
                U2[:, :, ik] .= v
                push!(diag_kpts, ik)
            else
                error("H is not diagonal after gauge rotation")
            end
        end
        if any(imag(ϵ) .> atol)
            error("H has non-zero imaginary part")
        end
        E2[:, ik] .= real(ϵ)
    end

    M = model.overlaps
    kpbk = model.kneighbors.kpb_k
    M2 = transform_gauge(M, kpbk, U)
    if ensure_bloch_gauge && length(diag_kpts) > 0
        M2 = transform_gauge(M2, kpbk, U2)
        for ik in diag_kpts
            U2[:, :, ik] .= inv(view(U2, :, :, ik))
        end
    end

    return Model(
        model; overlaps = M2, gauges = U2, eigenvalues = E2,
        frozen_states = falses(nwann, nkpts), included_states = trues(nwann, nkpts),
    )
end

# ---- gauge, overlap and eigenvalue allocators ---------------------------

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
