# Gauges, eigenvalues and overlaps carried along symmetry operations, from the
# IBZ to the full mesh. Conventions in `symops.jl`.

"""
    $(SIGNATURES)

Reconstruct eigenvalues from the IBZ on the full Brillouin-zone mesh: every
FBZ kpoint takes the eigenvalues of the IBZ kpoint it is mapped from.

# Arguments
- `eigenvalues_ibz`: `n_bands × n_kpoints_ibz` matrix of IBZ eigenvalues.
- `fbz2ibz`: output of `map_fbz_to_ibz`.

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
    # exp(-i k R_n') in the unfolding formula.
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
        # `is` moves ik_ibz to ik_fbz, i.e. g₀(k_f) = symops[is]; the formula
        # needs D(g₀⁻¹(k_f)) and R(g₀⁻¹(k_f)), so index by the inverse.
        # The stored inverse element equals the exact inverse only up to a
        # lattice translation, g₀⁻¹ = t₋L ∘ ĝ_isinv; D is unaffected but the
        # translation vectors must be corrected: R(g₀⁻¹) = R(ĝ_isinv) - L.
        ik_ibz, is = fbz2ibz[ik]
        ki = kpoints_ibz[ik_ibz]
        isinv = symops[is].isym_inv
        D = _inverse_matrix(orbital_reps[is].D, symops[is].time_reversal)
        L = stored_inverse_shift(symops, is)
        R = [Ri - L for Ri in Rs[isinv]]
        t_rev = symops[isinv].time_reversal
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

    idx_littlegroup = WannierIO.build_mapping_ik_isym(
        littlegroup_reps; nkpts_ibz = nk_ibz, n_symops = nsym
    )

    for ik in 1:nk_ibz
        nh = 0
        for is in 1:nsym
            ih = idx_littlegroup[ik][is]
            isnothing(ih) && continue
            nh += 1

            # The formula needs D(h⁻¹) and R(h⁻¹); index by the inverse, and
            # correct the translations for the stored-inverse lattice shift
            # (see the symop-driven `reconstruct_gauges`).
            isinv = symops[is].isym_inv
            L = stored_inverse_shift(symops, is)
            Uf = rotate_gauge(
                view(U_ibz, :, :, ik),
                kpoints_ibz[ik],
                _inverse_matrix(orbital_reps[is].D, symops[is].time_reversal),
                [Ri - L for Ri in Rs[isinv]],
                symops[isinv].time_reversal,
            )
            view(U_sym, :, :, ik) .+= littlegroup_reps[ih].d * Uf
        end
        view(U_sym, :, :, ik) ./= nh
    end

    return U_sym
end

"""
    $(SIGNATURES)

Reconstruct overlap matrices from the IBZ on the full Brillouin-zone mesh.

CPC Eq. 6 and 7.

```math
M_{m n}^{k_f, b_f} = \\sum_l M_{m l}^{k_i, b_i} d_{l n}(\\hat{h}, k_i)
```

# Arguments
- `M_ibz`: overlap matrices at each IBZ kpoint.
- `kpb_k_ibz`: index of k+b at each IBZ kpoint.
- `kpb_G_ibz`: G-vector part of k+b at each IBZ kpoint.
- `kpoints_ibz`: fractional coordinates of IBZ kpoints.
- `bvectors`: b vectors in fractional coordinates.
    The IBZ mmn has the same b vectors ordering for all the kpoints.
- `kpoints_fbz`: fractional coordinates of FBZ kpoints.
- `fbz2ibz`: output of `map_fbz_to_ibz`.
- `spinors`: whether spinors symmetry operations are used.
- `symops`: vector of symmetry operations.
- `littlegroup_reps`: representation matrices acting on the Bloch states.

# Return
- `M_fbz`: overlap matrices at each FBZ kpoint, with the b vectors in the order
    of `bvectors` at every kpoint (the global order of a [`KSpaceStencil`](@ref)).
"""
function reconstruct_overlaps(
        M_ibz::AbstractArray{<:Complex, 4},
        kpb_k_ibz::AbstractMatrix{Int},
        kpb_G_ibz::AbstractMatrix,
        kpoints_ibz::AbstractVector,
        bvectors::AbstractVector,
        kpoints_fbz::AbstractVector,
        fbz2ibz::AbstractVector,
        spinors::Bool,
        symops::AbstractVector{SymOp},
        littlegroup_reps::AbstractVector{<:LittleGroupRep},
    )
    nk_fbz = length(kpoints_fbz)
    length(fbz2ibz) == nk_fbz || error("Mismatch in number of FBZ kpoints")
    nband = size(M_ibz, 1)
    nbvec = length(bvectors)
    Mf = zeros_overlap(ComplexF64, nband, nbvec, nk_fbz)

    ikisym2ih = WannierIO.build_mapping_ik_isym(
        littlegroup_reps; nkpts_ibz = length(kpoints_ibz), n_symops = length(symops)
    )
    # permutation of the b-vector stencil under each operation
    b2b = bvector_permutations(bvectors, symops)

    for (ikf, kf) in enumerate(kpoints_fbz)
        # isym: from ki to kf
        iki, isym_kf = fbz2ibz[ikf]
        ki = kpoints_ibz[iki]

        for (ibf, bf) in enumerate(bvectors)
            # In CPC Eq. 6, g₀(k_f) is from ki to kf, we need its inverse
            # g₀⁻¹(k_f) to go from kf to ki, to obtain b_i:
            # b_i = Wk⁻¹ b_f (with time reversal: b_i = -Wk⁻¹ b_f)
            ibi = b2b[ibf, isym_kf]
            bi = bvectors[ibi]

            # We need symmetries at ki + bi:
            # 1. find the index of ki + bi in the FBZ
            ikbi_fbz = findfirst(isequivalent(ki + bi), kpoints_fbz)
            # 2. find the index of ki+bi in the IBZ, and symmetry to get ki+bi in IBZ
            ikbi_ibz, isym_kbi = fbz2ibz[ikbi_fbz]
            # 3. find the index of kf + bf in the FBZ
            ikbf_fbz = findfirst(isequivalent(kf + bf), kpoints_fbz)
            # 4. find the index of kf+bf in the IBZ, and symmetry to get kf+bf in IBZ
            isym_kbf = fbz2ibz[ikbf_fbz][2]

            kpb_k_ibz[ibi, iki] == ikbi_ibz ||
                error("Mismatch in k+b index at iki=$(iki) ibi=$(ibi)")

            # get equivalent operation of h = g₀⁻¹(ki+bi) ∘ g₀⁻¹(kf) ∘ g₀(kf+bf)
            isym_h, factor, T = compose_symops(
                spinors, symops, [isym_kbi, isym_kf, isym_kbf], [true, true, false]
            )

            ih = ikisym2ih[ikbi_ibz][isym_h]
            d = littlegroup_reps[ih].d
            Mf_view = view(Mf, :, :, ibf, ikf)
            M_ibz_view = view(M_ibz, :, :, ibi, iki)
            # d(ĥ, k_b) passes through the antiunitary g₀(ki+bi): conjugate
            if symops[isym_kbi].time_reversal
                Mf_view .= M_ibz_view * conj.(d) * factor
            else
                Mf_view .= M_ibz_view * d * factor
            end
            # ⟨g₀(k_f)ψ| ...: overall conjugation for antiunitary g₀(k_f)
            if symops[isym_kf].time_reversal
                Mf_view .= conj.(Mf_view)
            end

            # Phase e^{-i b_f·v₀} where v₀ is the translation of g₀(k_f).
            # Identical for unitary and antiunitary g₀(k_f): the conjugation
            # from ⟨g₀ψ| combines with b_i = ∓Wk⁻¹b_f to give the same sign.
            θ1 = dot(bf, symops[isym_kf].v)
            # Phase e^{-i k_b·T} from the lattice translation t_T; it is
            # conjugated once for each antiunitary operation it passes through
            # (g₀(ki+bi), ĥ, and the final g₀(k_f) conjugation), giving a net
            # sign (-1)^(t_rev_kbi ⊻ t_rev_h ⊻ t_rev_kf) = (-1)^(t_rev_kbf).
            θ2 = dot(kpoints_ibz[ikbi_ibz], T)
            if symops[isym_kbf].time_reversal
                θ2 = -θ2
            end
            phase = exp(-im * 2π * (θ1 + θ2))
            Mf_view .*= phase
        end
    end
    return Mf
end
