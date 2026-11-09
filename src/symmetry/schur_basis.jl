# -----------------------------------------------------------------------------
# Schur (per-irrep block) parametrization — "Phase B" of the design doc.
#
# At each IBZ kpoint the unitary little subgroup acts on the (unmasked) band
# space by d̂(ĥ) and on the orbital space by W(ĥ) = 𝓛_ĥ(ki)† = D̃(ĥ, ki). Simultaneous
# block diagonalization (via eigenspaces of a generic commutant element)
# splits both into irrep copies; aligning every copy to a per-class reference
# irrep turns the covariance constraint into Schur block form
#   U(ki) = Σ_λ Σ_{j=1..dλ} Bb_λ[j] · C_λ · Bo_λ[j]†,
# with C_λ (m_b × m_o) free up to the Stiefel + frozen conditions, which are
# handled by the per-block DLL (X, Y) parametrization. Unitary-subgroup
# covariance is then exact by construction.
#
# Anti-unitary little-group elements â₀ (action ρ(â₀)[U] = d_a · conj(U A_a))
# permute the unitary-subgroup irrep classes, so the fixed-point condition
# U = ρ(â₀)[U] is block-wise antilinear ("corepresentation Schur blocks"):
# for every class λ there is a partner class λ′ and unitary intertwiners
# (S_b, S_o) on the copy spaces — Kronecker factors of the stacked-basis
# intertwiners, by Schur's lemma — such that
#   C_{λ′} = S_b · conj(C_λ) · S_o†.
# Pairing type (λ′ ≠ λ): C_{λ′} is derived from C_λ during gauge assembly (S_b/S_o
# absorbed into the λ′ bases), halving those variables. Self-paired classes
# (λ′ = λ) satisfy an antilinear block involution K[C] = S_b conj(C) S_o†
# with K² = ω = ±1 (Wigner type, S conj(S) = ω·1 with consistent signs):
#   real type (ω = +1): Takagi-factorize S = W Wᵀ and absorb W into the
#     bases — the block becomes conj(C̃) = C̃, i.e. REAL (X, Y) variables;
#   quaternionic type (ω = −1): Youla-factorize S = W J Wᵀ (J the standard
#     interleaved symplectic form) and absorb W — the block becomes
#     conj(C̃) = J_b C̃ J_o†, i.e. quaternion-structured (X, Y) stored by
#     their independent quaternion components.
# The flat variable vector `x` is therefore REAL: unconstrained blocks
# store re/im pairs, real-type blocks store real entries, quaternionic
# blocks store the (a, b) components of q = [a b; -conj(b) conj(a)].
# Anti-unitary covariance is encoded in the classified blocks. Failed
# classification is an error: linear averaging would violate the nonlinear
# semiunitarity and frozen-subspace constraints.
# -----------------------------------------------------------------------------

using Random: MersenneTwister, randn!

"""
How a Schur block carries the anti-unitary part of the little group
(assigned by `_classify_aop`):

- `ANTIUNITARY_NONE`: purely unitary little group, or an unclassified
  intermediate block (rejected for magnetic little groups).
- `ANTIUNITARY_PAIRING_SOURCE`: pairing source — the block keeps its free
  variables and its partner class is derived from them.
- `ANTIUNITARY_PAIRING_DERIVED`: pairing derived — no variables of its own
  (S_b/S_o are absorbed into `Bb`/`Bo`), the block value is `conj(C)` of the
  source block named by `partner`.
- `ANTIUNITARY_WIGNER_REAL`: self-paired, Wigner real type (ω = +1); the
  Takagi factor W is absorbed into the bases, leaving a REAL block.
- `ANTIUNITARY_WIGNER_QUATERNIONIC`: self-paired, Wigner quaternionic type
  (ω = −1); the Youla factor W is absorbed, leaving a quaternion-structured
  block.
"""
@enum AntiunitaryKind begin
    ANTIUNITARY_NONE
    ANTIUNITARY_PAIRING_SOURCE
    ANTIUNITARY_PAIRING_DERIVED
    ANTIUNITARY_WIGNER_REAL
    ANTIUNITARY_WIGNER_QUATERNIONIC
end

"""
One irrep class at one IBZ kpoint: partner-stacked band/orbital bases.

# Fields
$(FIELDS)
"""
struct SchurBlock{T}
    """irrep dimension dλ"""
    dim::Int

    """band multiplicity (frozen copies first)"""
    mb::Int

    """orbital multiplicity"""
    mo::Int

    """frozen band multiplicity"""
    mf::Int

    """band bases: dλ matrices, `n_bands × mb`"""
    Bb::Vector{Matrix{Complex{T}}}

    """orbital bases: dλ matrices, `n_wann × mo`"""
    Bo::Vector{Matrix{Complex{T}}}

    """how the block carries the anti-unitary part of the little group; see
    `AntiunitaryKind`, `_classify_aop`"""
    akind::AntiunitaryKind

    """class index of the pairing partner (pairing kinds), else 0"""
    partner::Int
end

SchurBlock{T}(dim, mb, mo, mf, Bb, Bo) where {T} =
    SchurBlock{T}(dim, mb, mo, mf, Bb, Bo, ANTIUNITARY_NONE, 0)

"""
Schur-adapted bases for all IBZ kpoints. Every magnetic block must have a
verified corepresentation classification.

# Fields
$(FIELDS)
"""
struct SchurBasis{T}
    """per IBZ kpoint, the [`SchurBlock`](@ref) of each irrep class"""
    blocks::Vector{Vector{SchurBlock{T}}}

    """number of REAL variables (see `_block_nvariables`)"""
    nx::Int
end

# eigenvalue clustering: indices grouped by gaps
function _cluster(E::AbstractVector{<:Real}; rtol = 1.0e-4)
    tol = rtol * (E[end] - E[1] + 1)
    groups = Vector{UnitRange{Int}}()
    lo = 1
    for i in 1:(length(E) - 1)
        if E[i + 1] - E[i] > tol
            push!(groups, lo:i)
            lo = i + 1
        end
    end
    push!(groups, lo:length(E))
    return groups
end

# One for an irreducible representation; an integer greater than one for a
# reducible sum (character orthogonality, allowing for noisy input matrices).
function _character_norm(ρs)
    return sum(abs2(tr(ρ)) for ρ in ρs) / length(ρs)
end

# Irrep copies of the unitary representation ρs (list of dim×dim matrices):
# eigenspaces of a generic commutant element. A rare accidental collision of
# distinct commutant eigenvalues can merge copies, so validate the resulting
# blocks by character orthogonality and redraw in that case.
function _irrep_copies(ρs::Vector{Matrix{CT}}, rng; max_attempts = 8) where {CT}
    copies = _find_irrep_copies(ρs, rng, max_attempts)
    isnothing(copies) &&
        error("failed to separate irreducible copies after $max_attempts commutant draws")
    return copies
end

_is_irreducible(ρQ) = abs(_character_norm(ρQ) - 1) < 0.25

# The irrep copies of ρs, or `nothing`. The eigenvalues of the commutant
# element on different isotypic components are independent, so with many
# copies (a large band space under a small little group) two of them fall
# within the clustering tolerance of `_cluster` in most draws, and redrawing
# alone fails. A cluster that holds several copies (character norm above one)
# is an invariant subspace of small dimension: split it again with a commutant
# element of its own, where a collision is improbable. Whole draws come first,
# so a representation that the redraws separate keeps its random stream.
function _find_irrep_copies(ρs::Vector{Matrix{CT}}, rng, max_attempts) where {CT}
    for _ in 1:max_attempts
        copies = _commutant_copies(ρs, rng)
        all(_is_irreducible(ρQ) for (_, ρQ) in copies) && return copies
    end
    dim = size(ρs[1], 1)
    for _ in 1:max_attempts
        refined = Tuple{Matrix{CT}, Vector{Matrix{CT}}}[]
        for (Q, ρQ) in _commutant_copies(ρs, rng)
            if _is_irreducible(ρQ)
                push!(refined, (Q, ρQ))
                continue
            end
            # a split piece (norm below one) or the whole space: redraw
            _character_norm(ρQ) > 1 && size(Q, 2) < dim || (refined = nothing; break)
            sub = _find_irrep_copies(ρQ, rng, max_attempts)
            isnothing(sub) && (refined = nothing; break)
            for (Qs, ρs_sub) in sub
                push!(refined, (Q * Qs, ρs_sub))
            end
        end
        isnothing(refined) || return refined
    end
    return nothing
end

# Clusters of the eigenvectors of one random element of the commutant of ρs,
# each with the representation restricted to it
function _commutant_copies(ρs::Vector{Matrix{CT}}, rng) where {CT}
    dim = size(ρs[1], 1)
    H = randn(rng, CT, dim, dim)
    H = Matrix(Hermitian(H + H'))
    Hc = zeros(CT, dim, dim)
    for ρ in ρs
        Hc .+= ρ * H * ρ'
    end
    Hc ./= length(ρs)
    E, V = eigen(Hermitian((Hc + Hc') / 2))
    copies = Tuple{Matrix{CT}, Vector{Matrix{CT}}}[]
    for g in _cluster(E)
        Q = V[:, g]
        push!(copies, (Q, [Q' * ρ * Q for ρ in ρs]))
    end
    return copies
end

# SM, "Constructing the adapted bases": character orthogonality decides
# equivalence; the one-dimensional nullspace of a*S - S*b gives the aligner.
# Both irreps must use the same ordered group and projective factor system.
# `rtol` measures representation noise, not the size of a random probe.
function _align_to(
        ρQ::Vector{Matrix{CT}}, ρref::Vector{Matrix{CT}}; rtol::Real = 1.0e-3
    ) where {CT}
    0 < rtol < 0.5 || throw(ArgumentError("irrep alignment requires 0 < rtol < 0.5"))
    isempty(ρQ) && throw(ArgumentError("cannot align an empty representation"))
    length(ρQ) == length(ρref) || throw(DimensionMismatch("representation group sizes differ"))
    d = size(ρQ[1], 1)
    size(ρref[1], 1) == d || return nothing
    for ρ in (ρQ, ρref)
        abs(_character_norm(ρ) - 1) <= rtol ||
            error("irrep character norm is inconsistent with irreducibility; check representation accuracy")
    end
    c = sum(conj(tr(a)) * tr(b) for (a, b) in zip(ρQ, ρref)) / length(ρQ)
    abs(c) <= rtol && return nothing
    abs(c - 1) <= rtol ||
        error("ambiguous irrep character overlap $c; check representation accuracy")

    # Column-major vec(a*S - S*b) = (I ⊗ a - transpose(b) ⊗ I) vec(S).
    # Dividing by sqrt(2|H|) gives exact singular values 0 (once) and 1
    # for equivalent unitary irreps, providing a fixed residual scale.
    identity = Matrix{CT}(I, d, d)
    L = reduce(
        vcat, [
            kron(identity, a) - kron(transpose(b), identity) for (a, b) in zip(ρQ, ρref)
        ]
    ) / sqrt(2 * length(ρQ))
    F = svd(L)
    last(F.S) <= rtol ||
        error("equivalent characters but no accurate intertwiner; residual $(last(F.S))")
    (d == 1 || F.S[end - 1] > rtol) ||
        error("intertwiner nullspace is not one-dimensional; check irrep decomposition")
    S = reshape(F.V[:, end], d, d)
    # For an irreducible pair, a unit-Frobenius-norm intertwiner obeys
    # S†S = I/d. Reject a spurious or rank-deficient null vector before polar.
    norm(d * S' * S - I) / sqrt(d) <= rtol ||
        error("intertwiner is not proportional to a unitary; check representation accuracy")
    u = lowdin_orthonormalize(S)
    residual = maximum(norm(a * u - u * b) for (a, b) in zip(ρQ, ρref)) / sqrt(d)
    residual <= rtol || error("irrep alignment residual $residual exceeds tolerance $rtol")
    return u
end

# Kronecker factors of an irrep-class intertwiner T ≈ kron(R, S), with R
# (d × d) acting on the partner index and S (m2 × m) on the copy index —
# exact by Schur's lemma since every copy carries the same reference irrep.
function _kron_factor(T::AbstractMatrix, d::Int, m2::Int, m::Int)
    blk(j2, j) = T[((j2 - 1) * m2 + 1):(j2 * m2), ((j - 1) * m + 1):(j * m)]
    nrm, j2m, jm = -1.0, 1, 1
    for j2 in 1:d, j in 1:d
        n = norm(blk(j2, j))
        n > nrm && ((nrm, j2m, jm) = (n, j2, j))
    end
    S = blk(j2m, jm) .* (sqrt(m) / nrm)
    R = [sum(conj.(S) .* blk(j2, j)) / m for j2 in 1:d, j in 1:d]
    return R, S, norm(kron(R, S) - T)
end

# standard interleaved symplectic form: blkdiag([0 1; -1 0], …), n even
function _jmat(::Type{CT}, n::Int) where {CT}
    J = zeros(CT, n, n)
    for i in 1:2:n
        J[i, i + 1] = 1
        J[i + 1, i] = -1
    end
    return J
end

# Takagi factor of a unitary SYMMETRIC S: unitary W with W Wᵀ = S, via the
# principal square root with the branch cut placed in the largest spectral gap
function _takagi_unitary(S::Matrix{CT}) where {CT}
    n = size(S, 1)
    n == 0 && return zeros(CT, 0, 0)
    θ = sort(angle.(eigvals(S)))
    gaps = [(i == n ? θ[1] + 2π : θ[i + 1]) - θ[i] for i in 1:n]
    i = argmax(gaps)
    α = θ[i] + gaps[i] / 2 - π
    return Matrix(sqrt(Matrix(cis(-α) .* S)) .* cis(α / 2))
end

# Youla factor of a unitary ANTISYMMETRIC S (n even): unitary W with
# W J Wᵀ = S, built two columns at a time from w₂ = -S conj(w₁)
function _youla_unitary(S::Matrix{CT}) where {CT}
    n = size(S, 1)
    W = zeros(CT, n, 0)
    for _ in 1:(n ÷ 2)
        k = argmin(vec(sum(abs2, W; dims = 2)))   # least-covered canonical axis
        v = -W * conj.(W[k, :])
        v[k] += 1
        v ./= norm(v)
        w = -S * conj.(v)
        w .-= W * (W' * w)
        w .-= v .* (v' * w)
        w ./= norm(w)
        W = hcat(W, v, w)
    end
    return W
end

# quaternion-structured (2p)×(2q) matrix M (conj(M) = J M J† in the
# interleaved convention) from its quaternion components q = [a b; -b̄ ā]
function _quat_assemble!(M::AbstractMatrix, A::AbstractMatrix, B::AbstractMatrix)
    p, q = size(A)
    for k in 1:q, i in 1:p
        M[2i - 1, 2k - 1] = A[i, k]
        M[2i - 1, 2k] = B[i, k]
        M[2i, 2k - 1] = -conj(B[i, k])
        M[2i, 2k] = conj(A[i, k])
    end
    return M
end

_quat_assemble(A::AbstractMatrix{CT}, B::AbstractMatrix{CT}) where {CT} =
    _quat_assemble!(zeros(CT, 2 .* size(A)), A, B)

# inverse of `_quat_assemble` (with symmetrization = structure projection),
# the components scaled by `s`
function _quat_extract!(A::AbstractMatrix, B::AbstractMatrix, M::AbstractMatrix, s = 1)
    p, q = size(A)
    for k in 1:q, i in 1:p
        A[i, k] = s * ((M[2i - 1, 2k - 1] + conj(M[2i, 2k])) / 2)
        B[i, k] = s * ((M[2i - 1, 2k] - conj(M[2i, 2k - 1])) / 2)
    end
    return A, B
end

# Kramers partner J·conj(v) in the interleaved convention
function _jconj(v::AbstractVector)
    w = similar(v)
    for i in 1:2:length(v)
        w[i] = conj(v[i + 1])
        w[i + 1] = -conj(v[i])
    end
    return w
end

# structured orthonormal basis (ncols columns, in Kramers pairs) of the
# column range of a quaternion-structured matrix M
function _quat_range(M::Matrix{CT}, ncols::Int) where {CT}
    n = size(M, 1)
    W = zeros(CT, n, ncols)
    nw = 0
    R = copy(M)
    while nw < ncols
        k = argmax(vec(sum(abs2, R; dims = 1)))
        v = R[:, k] ./ norm(R[:, k])
        w = -_jconj(v)   # col 2k = -J conj(col 2k-1), the `_quat_assemble` pairing
        Wv = view(W, :, 1:nw)
        w .-= Wv * (Wv' * w)
        w .-= v .* (v' * w)
        w ./= norm(w)
        W[:, nw + 1] .= v
        W[:, nw + 2] .= w
        nw += 2
        Wv = view(W, :, 1:nw)
        R .= M .- Wv * (Wv' * M)
    end
    return W
end

# Corepresentation classification of the Schur classes at one IBZ kpoint.
#
# The anti-unitary coset representative â₀ maps the isotypic component of
# class c antilinearly onto that of a partner class c′: on the stacked bases,
#   d_a · conj([Bb_c[1] … Bb_c[d]]) = [Bb_c′[1] … Bb_c′[d]] · kron(R_b, S_b),
#   A_aᵀ · conj([Bo_c[1] … Bo_c[d]]) = [Bo_c′[1] … Bo_c′[d]] · kron(R_o, S_o),
# with R_b R_o† = φ·1 (the φ is folded into S_b below). The fixed point
# U = ρ(â₀)[U] then reads block-wise C_{c′} = S_b · conj(C_c) · S_o†.
#
# Pairing type (c′ ≠ c): the lower-index class of the pair keeps its free
# variables (`ANTIUNITARY_PAIRING_SOURCE`); the partner block becomes
# derived (`ANTIUNITARY_PAIRING_DERIVED`) with S_b/S_o absorbed into its
# bases, so its assembly is simply Σ_j Bb′[j] · conj(C_c) · Bo′[j]†.
#
# Self-paired classes (c′ = c): Wigner classification by the sign ω of
# S conj(S) = ω·1. Real type (ω = +1): Takagi factors W (per frozen block on
# the band side) are absorbed into the bases, making the block constraint
# conj(C̃) = C̃ (`ANTIUNITARY_WIGNER_REAL`). Quaternionic type (ω = −1):
# Youla factors W with the interleaved symplectic J are absorbed, making the
# constraint conj(C̃) = J_b C̃ J_o† (`ANTIUNITARY_WIGNER_QUATERNIONIC`).
#
# Every derived identity is verified numerically (tolerance `rtol`, loose
# enough for noisy isym data); failures leave `ANTIUNITARY_NONE`, which
# the Schur-basis constructor rejects before optimization.
function _classify_aop(
        blks::Vector{SchurBlock{T}}, da::Matrix{Complex{T}},
        Aa::Matrix{Complex{T}}, rng; rtol = 1.0e-3,
    ) where {T}
    CT = Complex{T}
    ncl = length(blks)
    SBb = [hcat(b.Bb...) for b in blks]
    SBo = [hcat(b.Bo...) for b in blks]
    Yb = [da * conj.(S) for S in SBb]
    Yo = [transpose(Aa) * conj.(S) for S in SBo]

    # intertwiner pair (S_b, S_o) mapping class c onto class c2, polished to
    # exact unitarity and to the exact frozen split of S_b; nothing if the
    # numerical Kronecker/phase structure fails
    function block_maps(c, c2)
        b, b2 = blks[c], blks[c2]
        (b.dim == b2.dim && b.mb == b2.mb && b.mo == b2.mo && b.mf == b2.mf) ||
            return nothing
        Tb = SBb[c2]' * Yb[c]
        To = SBo[c2]' * Yo[c]
        tolb, tolo = rtol * sqrt(b.dim * b.mb), rtol * sqrt(b.dim * b.mo)
        (norm(Tb' * Tb - I) < tolb && norm(To' * To - I) < tolo) || return nothing
        Rb, Sb, resb = _kron_factor(Tb, b.dim, b2.mb, b.mb)
        Ro, So, reso = _kron_factor(To, b.dim, b2.mo, b.mo)
        (resb < tolb && reso < tolo) || return nothing
        φ = tr(Rb * Ro') / b.dim
        (norm(Rb * Ro' - φ * I) < rtol * sqrt(b.dim) && abs(abs(φ) - 1) < rtol) ||
            return nothing
        # â₀ preserves the frozen (energy-window) subspace, so S_b is exactly
        # frozen-block-diagonal; enforce the split and polish per block
        mf = b.mf
        r = (mf + 1):b.mb
        (norm(Sb[1:mf, r]) + norm(Sb[r, 1:mf])) < tolb || return nothing
        Sb2 = zeros(CT, b.mb, b.mb)
        Sb2[1:mf, 1:mf] .= lowdin_orthonormalize(Sb[1:mf, 1:mf])
        Sb2[r, r] .= lowdin_orthonormalize(Sb[r, r])
        Sb2 .*= φ / abs(φ)
        return Sb2, Matrix{CT}(lowdin_orthonormalize(So))
    end

    out = copy(blks)
    assigned = falses(ncl)
    for c in 1:ncl
        assigned[c] && continue
        assigned[c] = true
        # partner class: the antilinear image of the copy spaces of c must
        # lie in the span of exactly one class (same on band/orbital sides)
        reso = [norm(SBo[c2] * (SBo[c2]' * Yo[c]) - Yo[c]) / norm(Yo[c]) for c2 in 1:ncl]
        c2 = argmin(reso)
        resb = norm(SBb[c2] * (SBb[c2]' * Yb[c]) - Yb[c]) / norm(Yb[c])
        (reso[c2] < rtol && resb < rtol) || continue
        if c2 == c
            # Wigner classification of the self-paired antilinear involution
            fw = block_maps(c, c)
            fw === nothing && continue
            Sb, So = fw
            b = blks[c]
            mf = b.mf
            r = (mf + 1):b.mb
            tolb, tolo = rtol * sqrt(b.mb), rtol * sqrt(b.mo)
            ωb = real(tr(Sb * conj.(Sb))) / b.mb
            ωo = real(tr(So * conj.(So))) / b.mo
            (
                abs(abs(ωb) - 1) < rtol && abs(ωb - ωo) < rtol &&
                    norm(Sb * conj.(Sb) - ωb * I) < tolb &&
                    norm(So * conj.(So) - ωo * I) < tolo
            ) || continue
            Wb = zeros(CT, b.mb, b.mb)
            local Wo, kind, Ct
            if ωb > 0   # real type: S = W Wᵀ
                Wb[1:mf, 1:mf] .= _takagi_unitary(Sb[1:mf, 1:mf])
                Wb[r, r] .= _takagi_unitary(Sb[r, r])
                Wo = _takagi_unitary(So)
                (
                    norm(Wb * transpose(Wb) - Sb) < tolb &&
                        norm(Wo * transpose(Wo) - So) < tolo
                ) || continue
                kind = ANTIUNITARY_WIGNER_REAL
                Ct = Matrix{CT}(randn(rng, T, b.mb, b.mo))
            else        # quaternionic type: S = W J Wᵀ
                (iseven(mf) && iseven(b.mb) && iseven(b.mo)) || continue
                Wb[1:mf, 1:mf] .= _youla_unitary(Sb[1:mf, 1:mf])
                Wb[r, r] .= _youla_unitary(Sb[r, r])
                Wo = _youla_unitary(So)
                (
                    norm(Wb * _jmat(CT, b.mb) * transpose(Wb) - Sb) < tolb &&
                        norm(Wo * _jmat(CT, b.mo) * transpose(Wo) - So) < tolo
                ) ||
                    continue
                kind = ANTIUNITARY_WIGNER_QUATERNIONIC
                Ct = _quat_assemble(
                    randn(rng, CT, b.mb ÷ 2, b.mo ÷ 2),
                    randn(rng, CT, b.mb ÷ 2, b.mo ÷ 2),
                )
            end
            Bb2 = [B * Wb for B in b.Bb]
            Bo2 = [B * Wo for B in b.Bo]
            # end-to-end: a random structured block value must give an
            # exactly â₀-invariant contribution
            D = sum(Bb2[j] * Ct * Bo2[j]' for j in 1:b.dim)
            norm(da * conj.(D * Aa) - D) < rtol * norm(D) || continue
            out[c] = SchurBlock{T}(b.dim, b.mb, b.mo, b.mf, Bb2, Bo2, kind, 0)
            continue
        end
        assigned[c2] && continue
        fw = block_maps(c, c2)
        bw = block_maps(c2, c)
        assigned[c2] = true
        # the two directions must invert each other (ρ(â₀)² acts trivially
        # on covariant gauges) up to a common phase μ on both sides — each
        # (S_b, S_o) pair is itself only defined up to a common phase
        fw !== nothing && bw !== nothing || continue
        Pb = bw[1] * conj.(fw[1])
        Po = bw[2] * conj.(fw[2])
        μ = tr(Pb) / blks[c].mb
        (
            norm(Pb - μ * I) < rtol * sqrt(blks[c].mb) &&
                norm(Po - μ * I) < rtol * sqrt(blks[c].mo) &&
                abs(abs(μ) - 1) < rtol
        ) || continue
        b, b2 = blks[c], blks[c2]
        Bb2 = [B * fw[1] for B in b2.Bb]
        Bo2 = [B * fw[2] for B in b2.Bo]
        # end-to-end check on a random block value C: the â₀ image of the
        # class-c contribution must equal the derived class-c2 contribution
        Ct = randn(rng, CT, b.mb, b.mo)
        Dc = sum(b.Bb[j] * Ct * b.Bo[j]' for j in 1:b.dim)
        Dc2 = sum(Bb2[j] * conj.(Ct) * Bo2[j]' for j in 1:b.dim)
        norm(da * conj.(Dc * Aa) - Dc2) < rtol * norm(Dc) || continue
        out[c] = SchurBlock{T}(
            b.dim, b.mb, b.mo, b.mf, b.Bb, b.Bo, ANTIUNITARY_PAIRING_SOURCE, c2
        )
        out[c2] = SchurBlock{T}(
            b2.dim, b2.mb, b2.mo, b2.mf, Bb2, Bo2, ANTIUNITARY_PAIRING_DERIVED, c
        )
    end
    return out
end

# Irrep classes at one IBZ kpoint, shared by `schur_basis` and
# `wannier_feasibility`. Returns `(classes, band_only)`: `classes` holds one
# entry `(ρref, orbital copies Qo, band copies Qb, n frozen band copies)` per
# irrep present in the orbital (target-Wannier) representation, in the order
# the irreps were first found; `band_only` holds the same tuple (with empty
# `Qo`) for irreps that occur in the band space but not in the target
# representation. Frozen band copies are stored first in `Qb`.
function _schur_classes(
        sc::SymmetryConstraint{T}, frozen_ibz::AbstractMatrix{Bool}, iki::Int, rng;
        rtol::Real = 1.0e-3, included_ibz::AbstractMatrix{Bool} = trues(size(frozen_ibz)),
    ) where {T}
    CT = Complex{T}
    nb = n_bands(sc)
    entries = sc.projector.entries[iki]
    uidx = findall(e -> !e[3], entries)

    # orbital representation W(ĥ) = 𝓛_ĥ(ki)† = D̃(ĥ, ki)
    Wo = [Matrix(entries[i][2])' for i in uidx]
    db = [Matrix(entries[i][1]) for i in uidx]

    # excluded states are dropped like the symmetry-broken ones
    ok = sc.projector.covariant_bands[iki] .& view(included_ibz, :, iki)
    f = frozen_ibz[:, iki] .& ok
    r = ok .& .!f
    # band-space bases: the coordinate states of `f` and `r`, plus the kept
    # subspaces of cut multiplets (never frozen: a frozen state outside the
    # covariant space is reported as omitted by `schur_basis`)
    Ib = Matrix{CT}(I, nb, nb)
    Bf = Ib[:, f]
    Br = Ib[:, r]
    for (idx, V) in sc.projector.covariant_subspaces[iki]
        all(view(included_ibz, idx, iki)) || continue
        any(view(frozen_ibz, idx, iki)) && continue
        Vb = zeros(CT, nb, size(V, 2))
        Vb[idx, :] .= V
        Br = hcat(Br, Vb)
    end
    # the frozen subspace must be invariant (energy blocks)
    for d in db
        norm(Bf' * d * Br) < 1.0e-5 * max(1, norm(d)) ||
            error("frozen window cuts a degenerate multiplet at IBZ kpoint $iki")
    end

    ClassT = Tuple{Vector{Matrix{CT}}, Vector{Matrix{CT}}, Vector{Matrix{CT}}, Int}
    # copies: orbital side (defines the references), then band side
    ocopies = _irrep_copies([Matrix{CT}(w) for w in Wo], rng)
    classes = ClassT[]
    for (Q, ρQ) in ocopies
        matched = false
        for cl in classes
            u = _align_to(ρQ, cl[1]; rtol)
            if u !== nothing
                push!(cl[2], Q * u)
                matched = true
                break
            end
        end
        matched || push!(classes, (ρQ, [Q], Matrix{CT}[], 0))
    end
    # band side: frozen subspace first, then the rest
    band_only = ClassT[]
    for (B, is_froz) in ((Bf, true), (Br, false))
        size(B, 2) == 0 && continue
        ρsub = [B' * d * B for d in db]
        for (Qs, ρQ) in _irrep_copies(ρsub, rng)
            Q = B * Qs
            matched = false
            for cls in (classes, band_only), (ci, cl) in enumerate(cls)
                u = _align_to(ρQ, cl[1]; rtol)
                if u !== nothing
                    if is_froz
                        insert!(cl[3], cl[4] + 1, Q * u)
                        cls[ci] = (cl[1], cl[2], cl[3], cl[4] + 1)
                    else
                        push!(cl[3], Q * u)
                    end
                    matched = true
                    break
                end
            end
            # unmatched band copies carry irreps absent from the orbitals:
            # a covariant gauge has no weight there; `schur_basis` drops them,
            # `wannier_feasibility` lists them.
            matched || push!(band_only, (ρQ, Matrix{CT}[], [Q], is_froz ? 1 : 0))
        end
    end
    return classes, band_only
end

"""
    $(SIGNATURES)

Build the Schur-adapted bases for every IBZ kpoint. `frozen_ibz` is the
frozen-band mask at the IBZ kpoints. Errors when the frozen window cuts a
degenerate multiplet (the frozen subspace must be little-group invariant) or
when the feasibility counts `m_f ≤ m_o ≤ m_b` fail for some irrep.
The relative tolerance `rtol` controls the character, normalized intertwiner,
and corepresentation checks for numerical representation data (default
`1e-3`). Irrep matching uses characters and SVD, not random probes. Failed
magnetic classification or omitted frozen states cause an error; no coset
average is applied to the assembled gauge.
"""
function schur_basis(
        sc::SymmetryConstraint{T}, frozen_ibz::AbstractMatrix{Bool}; rtol::Real = 1.0e-3,
        included_ibz::AbstractMatrix{Bool} = trues(size(frozen_ibz)),
    ) where {T}
    CT = Complex{T}
    rng = MersenneTwister(20260819)
    arng = MersenneTwister(20260820)   # separate stream: keep `rng` draws stable
    nb, nw = n_bands(sc), n_wannier(sc)
    blocks = Vector{Vector{SchurBlock{T}}}(undef, n_kpoints(sc))

    for iki in 1:n_kpoints(sc)
        classes, _ = _schur_classes(sc, frozen_ibz, iki, rng; rtol, included_ibz)
        entries = sc.projector.entries[iki]
        aidx = findall(e -> e[3], entries)

        blks = SchurBlock{T}[]
        for (ρref, Qos, Qbs, nf) in classes
            isempty(Qos) && continue   # band-only irrep classes carry no gauge weight
            dλ = size(ρref[1], 1)
            mo, mb, mf = length(Qos), length(Qbs), nf
            if !(mf <= mo <= mb)
                n_masked = nb - count(sc.projector.covariant_bands[iki])
                masked_note = iszero(n_masked) ? "" :
                    " (m_b is counted on the covariant band space: $n_masked of $nb bands are masked " *
                    "because the window cuts their multiplet, so the count can be conservative; " *
                    "enlarge the window if the missing irrep lies in a cut multiplet)"
                error(
                    "infeasible symmetry constraint at IBZ kpoint $iki: " *
                        "irrep with (m_f, m_o, m_b) = ($mf, $mo, $mb) violates m_f ≤ m_o ≤ m_b; " *
                        "see wannier_feasibility" * masked_note
                )
            end
            Bo = [hcat((Q[:, j] for Q in Qos)...) for j in 1:dλ]
            Bb = [hcat((Q[:, j] for Q in Qbs)...) for j in 1:dλ]
            push!(blks, SchurBlock{T}(dλ, mb, mo, mf, Bb, Bo))
        end
        sum(b.dim * b.mf for b in blks) == count(frozen_ibz[:, iki]) ||
            error("Schur basis omits frozen states at IBZ kpoint $iki; check symmetry compatibility")
        if !isempty(aidx)
            da, Aa, _ = entries[first(aidx)]
            blks = _classify_aop(blks, Matrix(da), Matrix(Aa), arng; rtol)
            failed = findall(b -> b.akind == ANTIUNITARY_NONE, blks)
            isempty(failed) || error(
                "corepresentation classification failed at IBZ kpoint $iki for classes $failed; " *
                    "check representation accuracy and antiunitary closure. " *
                    "Schur parameterization cannot use a coset average without violating gauge constraints; " *
                    "SymmetricXYLayout() optimizes through the covariance projector instead"
            )
        end
        blocks[iki] = blks
    end

    nx = sum(sum(_block_nvariables(blk)) for blks in blocks for blk in blks)
    return SchurBasis{T}(blocks, nx)
end

# REAL variable counts (nX, nY) of a block: complex entries as re/im pairs
# for unconstrained/pairing-source blocks, one real per entry for real-type
# blocks, 4 reals per quaternion (= one real per complex entry) for
# quaternionic blocks; derived pairing partners carry none
function _block_nvariables(blk::SchurBlock)
    blk.akind == ANTIUNITARY_PAIRING_DERIVED && return (0, 0)
    nX = blk.mo^2
    nY = (blk.mb - blk.mf) * (blk.mo - blk.mf)
    structured = blk.akind == ANTIUNITARY_WIGNER_REAL ||
        blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
    fac = structured ? 1 : 2
    return (fac * nX, fac * nY)
end
