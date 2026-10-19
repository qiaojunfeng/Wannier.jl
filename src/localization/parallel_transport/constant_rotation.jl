# Constant (k-independent) rotation of a smooth gauge by approximate joint
# diagonalization of the averaged link generators: the Foster–Boys rotation.
#
# A transport gauge is smooth in k but arbitrarily mixed: every functional built
# from the link rotations O_e alone (Σ‖log O_e‖², the alignment functional) is
# invariant under U(k) → U(k) G with a constant unitary G, while the spread is
# not. The k-averages Ā_b = (1/N_k) Σ_k (−i log O(k, b)) are the discrete position
# operators in the Wannier basis; the G that makes them jointly as diagonal as
# possible is the Foster–Boys constant rotation, found by Jacobi sweeps with the
# closed-form 2×2 rotations of Cardoso and Souloumiac (SIAM J. Matrix Anal. Appl.
# 17, 161 (1996)). No k-loop is needed after the averages.

export foster_boys_rotation

"""
    joint_diagonalize(As; sweeps=20, atol=1e-12) -> G

Unitary `G` that approximately diagonalizes every Hermitian matrix of `As` at
once, `G' * A * G ≈ diagonal`, maximizing `Σ_A Σ_n |(G'AG)_nn|²` by Jacobi
sweeps over index pairs with the closed-form 2×2 rotation of Cardoso and
Souloumiac. Stops after `sweeps` sweeps or when no rotation angle exceeds
`atol`.
"""
function joint_diagonalize(As::AbstractVector{<:AbstractMatrix}; sweeps::Integer = 20, atol::Real = 1.0e-12)
    n = size(As[1], 1)
    A = [Matrix{ComplexF64}(a) for a in As]
    G = Matrix{ComplexF64}(I, n, n)
    H = zeros(3, 3)
    for _ in 1:sweeps
        largest = 0.0
        for p in 1:(n - 1), q in (p + 1):n
            # the pair (p, q) contributes Σ_a |h_a ⋅ v|² with h_a the real 3-vector
            # below and v the Bloch vector of the 2×2 rotation; maximize by taking the
            # top eigenvector of Σ_a h_a h_aᵀ
            fill!(H, 0)
            for a in A
                h = (real(a[p, p] - a[q, q]), real(a[p, q] + a[q, p]), real(im * (a[q, p] - a[p, q])))
                for i in 1:3, j in 1:3
                    H[i, j] += h[i] * h[j]
                end
            end
            v = eigen(Symmetric(H)).vectors[:, end]
            v[1] < 0 && (v = -v)
            c = sqrt((1 + v[1]) / 2)
            s = complex(v[2], -v[3]) / (2c)
            abs(s) < atol && continue
            largest = max(largest, abs(s))
            R = [c conj(s); -s c]
            for a in A
                a[[p, q], :] = R * a[[p, q], :]
                a[:, [p, q]] = a[:, [p, q]] * R'
            end
            G[:, [p, q]] = G[:, [p, q]] * R'
        end
        largest < atol && break
    end
    return G
end

"""
    foster_boys_rotation(model, U = model.gauges; sweeps=20) -> G

Constant unitary `G` (`n_wann × n_wann`) that best diagonalizes, jointly, the
k-averaged link generators `Ā_b = (1/N_k) Σ_k (−i log O(k, b))` of the gauge
`U`, with `O(k, b)` the polar factor of `U(k)' M(k, b) U(k + b)`. For a smooth
gauge these averages are the position operators in the Wannier basis, so
`U(k) * G` is the constant rotation that minimizes the spread to leading
order: the Foster–Boys rotation, the closed-form counterpart of the
iterative `WLayout` minimization. Apply it after a transport gauge (which is
smooth but arbitrarily mixed) and before a maximal localization. Requires a
resolved gauge (no link eigenphase near π; the principal logarithm is used).
"""
function foster_boys_rotation(model::Model{T}, U::AbstractArray{Complex{T}, 3} = model.gauges; sweeps::Integer = 20) where {T <: Real}
    kneighbors = model.kneighbors
    M = model.overlaps
    n_kpts = size(U, 3)
    n_wann = size(U, 2)
    n_bvecs = n_bvectors(kneighbors)
    Ā = [zeros(Complex{T}, n_wann, n_wann) for _ in 1:n_bvecs]
    for ik in 1:n_kpts, ib in 1:n_bvecs
        O = lowdin_orthonormalize(view(U, :, :, ik)' * view(M, :, :, ib, ik) * view(U, :, :, kneighbors.kpb_k[ib, ik]))
        Ā[ib] .+= -im .* log(O)
    end
    for a in Ā
        a .= (a .+ a') ./ (2 * n_kpts)
    end
    return joint_diagonalize(Ā; sweeps)
end
