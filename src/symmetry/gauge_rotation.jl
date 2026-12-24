export perturb_gauges
# Gauges, eigenvalues and overlaps carried along symmetry operations, from the
# IBZ to the full mesh. Conventions in `symops.jl`.

"""
    $(SIGNATURES)

Reconstruct eigenvalues from the IBZ on the full Brillouin-zone mesh: every
FBZ kpoint takes the eigenvalues of the IBZ kpoint it is mapped from.

# Arguments
- `eigenvalues_ibz`: `n_bands × n_kpoints_ibz` matrix of IBZ eigenvalues.
- `fbz2ibz`: the `fbz2ibz` table of [`IrreducibleKpoints`](@ref).

# Return
- `eigenvalues_fbz`: `n_bands × n_kpoints_fbz` matrix of FBZ eigenvalues.
"""
function reconstruct_eigenvalues(eigenvalues_ibz::AbstractMatrix, fbz2ibz::AbstractVector)
    return eigenvalues_ibz[:, first.(fbz2ibz)]
end

"""
    $(SIGNATURES)

Rotate the gauge matrix at a *single* kpoint by a symmetry operation, giving
the gauge at the rotated kpoint. The symop-driven [`reconstruct_gauges`](@ref)
applies it along each star, [`symmetrize_gauges`](@ref) over the little group.

CPC Eq. 9.
```math
U_{m n k_f}
= \\braket{\\psi_{m k_i} | g_{0}^{-1}(k_f) | g_n}
= \\sum_j U_{m j k_i} e^{-i k_i R_j} D_{j n}(g_{0}^{-1})
```

# Arguments
- `Ui`: gauge matrix at IBZ kpoint.
- `ki`: fractional coordinate of the IBZ kpoint.
- `D`: representation matrix ``D(g_0^{-1})`` acting on the Wannier functions.
- `R`: vector of translation vectors ``R_{n^\\prime}(g_0^{-1})``, fractional
    coordinates (integers), indexed by the *column* of `D`.
- `time_reversal`: whether the symmetry operation involves time-reversal.
"""
function rotate_gauge(
        Ui::AbstractMatrix,
        ki::AbstractVector,
        D::AbstractMatrix,
        R::AbstractVector,
        time_reversal::Bool,
    )
    # These all = n_wann
    size(Ui, 2) == size(D, 1) == size(D, 2) == length(R) ||
        error("Mismatch in size of Ui, D, R")

    phases = [exp(-im * 2π * dot(ki, Ri)) for Ri in R]
    # `R[j]` is indexed by the *column* j of D; since D's nonzero pattern is a
    # permutation of site blocks (row block n' fixed by column j), scaling
    # column j by exp(-i k R[j]) is identical to the row scaling
    # exp(-i k R_n') in the reconstruction formula.
    Uf = Ui * (D .* transpose(phases))
    if time_reversal
        Uf = conj.(Uf)
    end
    return Uf
end

"""
    $(SIGNATURES)

Reconstruct gauge matrices from the IBZ on the full Brillouin-zone mesh.

CPC Eq. 9.
```math
U_{m n k_f}
= \\braket{\\psi_{m k_i} | g_{0}^{-1}(k_f) | g_n}
= \\sum_j U_{m j k_i} e^{-i k_i R_j} D_{j n}(g_{0}^{-1})
```

"""
function reconstruct_gauges(
        U_ibz::AbstractArray{<:Complex, 3},
        kpoints_ibz::AbstractVector,
        fbz2ibz::AbstractVector,
        symops::AbstractVector{SymOp},
        orbital_reps::AbstractVector{<:OrbitalRep},
        Rs::AbstractVector,
    )
    nk_fbz = length(fbz2ibz)
    nband, nwann = size(U_ibz, 1), size(U_ibz, 2)
    U_fbz = zeros_gauge(ComplexF64, nband, nwann, nk_fbz)

    for ik in 1:nk_fbz
        # `ig` moves ik_ibz to ik_fbz, i.e. g₀(k_f) = symops[ig]; the formula
        # needs D(g₀⁻¹(k_f)) and R(g₀⁻¹(k_f)), so index by the inverse.
        # The stored inverse element equals the exact inverse only up to a
        # lattice translation, g₀⁻¹ = t₋L ∘ ĝ_{ig_inv}; D is unaffected but the
        # translation vectors must be corrected: R(g₀⁻¹) = R(ĝ_{ig_inv}) - L.
        ik_ibz, ig = fbz2ibz[ik]
        ki = kpoints_ibz[ik_ibz]
        ig_inv = symops[ig].ig_inv
        D = _inverse_matrix(orbital_reps[ig].D, symops[ig].time_reversal)
        L = stored_inverse_shift(symops, ig)
        R = [Ri - L for Ri in Rs[ig_inv]]
        t_rev = symops[ig_inv].time_reversal
        view(U_fbz, :, :, ik) .= rotate_gauge(view(U_ibz, :, :, ik_ibz), ki, D, R, t_rev)
    end
    return U_fbz
end

"""
    $(SIGNATURES)

Symmetrize the gauge matrices.

CPC Eq. 13.

```math
U_{m n k} = \\braket{ \\psi_{m k} | g_n }
= \\frac{1}{N_h} \\sum_h \\braket{\\psi_{m k} | h h^{-1} | g_n}
= \\frac{1}{N_h} \\sum_h \\braket{\\psi_{m k} | h | \\psi_{l k}}
                         \\braket{\\psi_{l k} | h^{-1} | g_n}
= \\frac{1}{N_h} \\sum_h d_{m l}(h, k) \\sum_j U_{l j k} e^{-i k R_j} D_{j n}(h^{-1})
```
Note that ``h \\in G_k``, the little group of kpoint.

# Return
- `U_sym`: symmetrized gauge matrices at each IBZ kpoint.
"""
function symmetrize_gauges(
        U_ibz::AbstractArray{<:Complex, 3},
        kpoints_ibz::AbstractVector,
        symops::AbstractVector{SymOp},
        littlegroup_reps::AbstractVector{<:LittleGroupRep},
        orbital_reps::AbstractVector{<:OrbitalRep},
        Rs::AbstractVector,
    )
    nband = size(littlegroup_reps[1].d, 1)
    nwann = size(orbital_reps[1].D, 1)
    nk_ibz = length(kpoints_ibz)
    nsym = length(symops)

    U_sym = zeros_gauge(ComplexF64, nband, nwann, nk_ibz)

    ikig2rep = tabulate_littlegroup_reps(
        littlegroup_reps; n_kpts_ibz = nk_ibz, n_symops = nsym
    )

    for ik in 1:nk_ibz
        nh = 0
        for ig in 1:nsym
            rep = ikig2rep[ik][ig]
            isnothing(rep) && continue
            nh += 1

            # The formula needs D(h⁻¹) and R(h⁻¹); index by the inverse, and
            # correct the translations for the stored-inverse lattice shift
            # (see the symop-driven `reconstruct_gauges`).
            ig_inv = symops[ig].ig_inv
            L = stored_inverse_shift(symops, ig)
            Uf = rotate_gauge(
                view(U_ibz, :, :, ik),
                kpoints_ibz[ik],
                _inverse_matrix(orbital_reps[ig].D, symops[ig].time_reversal),
                [Ri - L for Ri in Rs[ig_inv]],
                symops[ig_inv].time_reversal,
            )
            view(U_sym, :, :, ik) .+= rep.d * Uf
        end
        view(U_sym, :, :, ik) ./= nh
    end

    return U_sym
end

"""
    perturb_gauges(U, ε; rng = Random.default_rng()) -> V

A smooth random rotation of the gauge `U` (`n_bands × n_wann × n_kpts`) among
its Wannier functions, `V(k) = U(k) exp(iεH(k))` with an independent random
Hermitian `H(k)` of unit-variance entries at every kpoint: a kick of size
`ε` that keeps the gauge semi-unitary and its subspace, but breaks every
symmetry the gauge carried. Used to test whether a constrained minimizer is
a local minimum of the unconstrained problem: a free minimization started
from `perturb_gauges(U, 0.1)` returns to `U` when it is.
"""
function perturb_gauges(U::AbstractArray{<:Complex, 3}, ε::Real; rng::Random.AbstractRNG = Random.default_rng())
    V = copy(U)
    nw = size(U, 2)
    for ik in axes(U, 3)
        H = randn(rng, ComplexF64, nw, nw)
        H = (H + H') / 2
        V[:, :, ik] .= U[:, :, ik] * exp(im * ε * H)
    end
    return V
end
