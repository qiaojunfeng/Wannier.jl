# -----------------------------------------------------------------------------
# Full-mesh evaluation: reconstruct the IBZ gauge on the full mesh, run the standard
# full-mesh spread/gradient kernels, and pull the gradient back to the IBZ.
# -----------------------------------------------------------------------------

"""
Scratch buffers for symmetry-constrained localization. `full` carries the
standard [`FullMeshWorkspace`](@ref) (its `U`/`GU`/`MU`/`Mt` buffers are
used by the full-mesh kernels); the `*_ibz` arrays hold the IBZ variables in
the `(X, Y)` disentanglement layout.

# Fields
$(FIELDS)
"""
struct SymmetricFullMeshWorkspace{T} <: Workspace
    """the full-mesh model the ordinary kernels run on"""
    model::Model{T}

    """the standard [`FullMeshWorkspace`](@ref) of `model`, whose
    `U`/`GU`/`MU`/`Mt` buffers the full-mesh kernels use"""
    full::FullMeshWorkspace{T}

    """the covariant gauge at the IBZ kpoints,
    `n_bands × n_wann × n_kpoints_ibz`"""
    U_ibz::Array{Complex{T}, 3}

    """the canonical gradient `dΩ/dU*(ki)` pulled back to the IBZ kpoints,
    `n_bands × n_wann × n_kpoints_ibz`"""
    G_ibz::Array{Complex{T}, 3}

    """dense scratch of the `X` factor of the `(X, Y)` layout at the IBZ
    kpoints, `n_wann × n_wann × n_kpoints_ibz`"""
    X_ibz::Array{Complex{T}, 3}

    """dense scratch of the `Y` factor of the `(X, Y)` layout at the IBZ
    kpoints, `n_bands × n_wann × n_kpoints_ibz`"""
    Y_ibz::Array{Complex{T}, 3}

    """frozen-state mask at the IBZ kpoints, `n_bands × n_kpoints_ibz`"""
    frozen_ibz::BitMatrix

    """static ranges and row maps of the compact `(X, Y)` storage at the IBZ
    kpoints"""
    xy::_XYStructure
end

_smallest_diagonal_overlap(ws::SymmetricFullMeshWorkspace) = _smallest_diagonal_overlap(ws.full)

# NOTE: the full-mesh path (this workspace + `_fg_fullmesh_core!`) is the only place in
# this file that takes a `Model`, and it reads nothing beyond the size
# accessors, `model.kneighbors`, `model.overlaps`, and `model.frozen_states`
# (via `FullMeshWorkspace(model)` and `compute_MU_Mt!`/`omega_grad!`). Everything
# else in this file acts on gauge arrays + `SymmetryConstraint` only. The
# workspace keeps `model`, e.g. `Model(sm)` reconstructed once from a
# `SymmetricModel`.
function SymmetricFullMeshWorkspace(model::Model{T}, sc::SymmetryConstraint{T}) where {T}
    nb, nw = n_bands(model), n_wannier(model)
    nb == n_bands(sc) && nw == n_wannier(sc) ||
        error("model and symmetry constraint sizes do not match")
    n_kpoints(model) == n_kpoints_fbz(sc) ||
        error("model must live on the full mesh of the symmetry constraint")
    full = FullMeshWorkspace(model)
    U_ibz = zeros(Complex{T}, nb, nw, n_kpoints(sc))
    G_ibz = zeros(Complex{T}, nb, nw, n_kpoints(sc))
    X_ibz = zeros(Complex{T}, nw, nw, n_kpoints(sc))
    Y_ibz = zeros(Complex{T}, nb, nw, n_kpoints(sc))
    frozen_ibz = model.frozen_states[:, sc.kpoint_stars.ibz2fbz]
    included_ibz = model.included_states[:, sc.kpoint_stars.ibz2fbz]
    _check_included_multiplets(included_ibz, sc)
    xy = _xy_structure(frozen_ibz, nw, included_ibz)
    _initialize_compact_y!(Y_ibz, xy)
    return SymmetricFullMeshWorkspace(model, full, U_ibz, G_ibz, X_ibz, Y_ibz, frozen_ibz, xy)
end

"""
Full-mesh-path core: value and (unprojected) canonical gradient `dΩ/dU*(ki)` for the
covariant gauge already stored in `ws.U_ibz` — reconstruct it on the full mesh, run
the standard full-mesh kernels, pull the gradient back to the IBZ. Writes the
gradient into `G_ibz` when given. Counterpart of [`_fg_factorized_core!`](@ref).
"""
_fg_fullmesh_core!(F, G_ibz, model::Model, sc::SymmetryConstraint, ws::SymmetricFullMeshWorkspace) =
    _fg_fullmesh_core!(F, G_ibz, (r, _) -> r, model, sc, ws)

function _fg_fullmesh_core!(
        F, G_ibz, penalty::Function,
        model::Model, sc::SymmetryConstraint, ws::SymmetricFullMeshWorkspace,
    )
    reconstruct_gauges!(ws.full.U, ws.U_ibz, sc)

    kneighbors, overlaps = model.kneighbors, model.overlaps
    compute_MU_Mt!(ws.full, kneighbors, overlaps, ws.full.U)

    if G_ibz !== nothing
        omega_grad!(penalty, ws.full.GU, kneighbors, overlaps, ws.full)
        pullback_gauges!(G_ibz, ws.full.GU, sc)
    end

    F === nothing && return nothing
    # value of the *plain* spread; penalty terms are the objective's to add
    # (the WF centers are left in `ws.full.r` for it)
    return omega!(kneighbors, overlaps, ws.full).Ω
end

# -----------------------------------------------------------------------------
# IBZ-factorized evaluation: all band-dimension products stay on the IBZ; star
# members are reached through the nw×nw star expansion matrices (factorization
# identity, SM Theorem "overlap reconstruction")
#   M̃^{(kf,bf)} = phase · 𝒦_f[ L† M̃_i R ],
# and the gradient seeds are accumulated back onto the IBZ pairs,
#   𝒦^{(ki,bi)} = Σ_{kf ∈ star} (4 w_b/N_k) 𝒦_f[phase] · R 𝒦_f[diag T] L†,
#   dΩ/dU*(ki) = Σ_bi MU_i 𝒦^{(ki,bi)}  (then projected).
# -----------------------------------------------------------------------------

"""
Scratch buffers for the IBZ-factorized evaluation. All arrays are IBZ-sized except
the reconstructed diagonals `tdiag`, which live on the full mesh but hold only
`n_wann` numbers per (kpoint, b-vector).

The pass-0 buffers `Ukb`, `MU`, `Mt` and the seed accumulators `K` are
indexed per (ibi, iki) in their last two dimensions.

# Fields
$(FIELDS)
"""
struct IBZFactorizedWorkspace{T} <: Workspace
    """the covariant gauge at the IBZ kpoints,
    `n_bands × n_wann × n_kpoints_ibz`"""
    U_ibz::Array{Complex{T}, 3}

    """the canonical gradient `dΩ/dU*(ki)` at the IBZ kpoints,
    `n_bands × n_wann × n_kpoints_ibz`"""
    G_ibz::Array{Complex{T}, 3}

    """dense scratch of the `X` factor of the `(X, Y)` layout at the IBZ
    kpoints, `n_wann × n_wann × n_kpoints_ibz`"""
    X_ibz::Array{Complex{T}, 3}

    """dense scratch of the `Y` factor of the `(X, Y)` layout at the IBZ
    kpoints, `n_bands × n_wann × n_kpoints_ibz`"""
    Y_ibz::Array{Complex{T}, 3}

    """frozen-state mask at the IBZ kpoints, `n_bands × n_kpoints_ibz`"""
    frozen_ibz::BitMatrix

    """static ranges and row maps of the compact `(X, Y)` storage at the IBZ
    kpoints"""
    xy::_XYStructure

    """U(ki+bi) per (ibi, iki), `n_bands × n_wann × n_bvectors × n_kpoints_ibz`"""
    Ukb::Array{Complex{T}, 4}

    """MU_i = M^{(ki,bi)} U(ki+bi) per (ibi, iki),
    `n_bands × n_wann × n_bvectors × n_kpoints_ibz`"""
    MU::Array{Complex{T}, 4}

    """M̃_i = U(ki)† MU_i per (ibi, iki),
    `n_wann × n_wann × n_bvectors × n_kpoints_ibz`"""
    Mt::Array{Complex{T}, 4}

    """per-(ibi, iki) seed accumulators 𝒦,
    `n_wann × n_wann × n_bvectors × n_kpoints_ibz`"""
    K::Array{Complex{T}, 4}

    """reconstructed diagonals t_n^{(kf, bf)} on the full mesh,
    `n_wann × n_bvectors × n_kpoints`"""
    tdiag::Array{Complex{T}, 3}

    """WF centers of the last evaluation, Cartesian (Å), length `n_wann`"""
    r::Vector{Vec3{T}}

    """fixed guiding centers for Im-log branches (zeros = principal branch)"""
    guiding_centers::Vector{Vec3{T}}

    """`n_wann × n_wann` scratch"""
    tmp1::Matrix{Complex{T}}

    """`n_wann × n_wann` scratch"""
    tmp2::Matrix{Complex{T}}
end

# the reconstructed full-mesh diagonals of the last evaluation
_smallest_diagonal_overlap(ws::IBZFactorizedWorkspace) = minimum(abs, ws.tdiag)

# `frozen_ibz` and `included_ibz` are the masks at the IBZ kpoints
function IBZFactorizedWorkspace(
        frozen_ibz::AbstractMatrix{Bool}, sc::SymmetryConstraint{T},
        included_ibz::AbstractMatrix{Bool} = trues(size(frozen_ibz)),
    ) where {T}
    nb, nw, nki, nkf, nbv = n_bands(sc), n_wannier(sc), n_kpoints(sc), n_kpoints_fbz(sc), n_bvectors(sc)
    size(frozen_ibz) == size(included_ibz) == (nb, nki) || throw(
        DimensionMismatch("masks must have size ($nb, $nki), got $(size(frozen_ibz))")
    )
    CT = Complex{T}
    frozen_ibz = BitMatrix(frozen_ibz)
    _check_included_multiplets(included_ibz, sc)
    xy = _xy_structure(frozen_ibz, nw, included_ibz)
    Y_ibz = zeros(CT, nb, nw, nki)
    _initialize_compact_y!(Y_ibz, xy)
    return IBZFactorizedWorkspace(
        zeros(CT, nb, nw, nki), zeros(CT, nb, nw, nki),
        zeros(CT, nw, nw, nki), Y_ibz, frozen_ibz, xy,
        zeros(CT, nb, nw, nbv, nki), zeros(CT, nb, nw, nbv, nki),
        zeros(CT, nw, nw, nbv, nki), zeros(CT, nw, nw, nbv, nki),
        zeros(CT, nw, nbv, nkf), zeros(Vec3{T}, nw), zeros(Vec3{T}, nw),
        zeros(CT, nw, nw), zeros(CT, nw, nw),
    )
end

"""
IBZ-factorized core: value and (unprojected) canonical gradient `dΩ/dU*(ki)` for the
covariant gauge already stored in `ws.U_ibz`. Writes the gradient into
`G_ibz` when given. The `penalty` function hooks a WF-center penalty into the
gradient seeds' `q_n`, exactly as in the penalty-aware `omega_grad!` of
src/spread.jl (the value of the penalty term is the objective's to add; the
WF centers are left in `ws.r` for it). The identity default is a no-op.
"""
_fg_factorized_core!(
    F, G_ibz,
    M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint,
    ws::IBZFactorizedWorkspace,
) = _fg_factorized_core!(F, G_ibz, (r, _) -> r, M_ibz, sc, ws)

function _fg_factorized_core!(
        F, G_ibz, penalty::Function,
        M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint{T},
        ws::IBZFactorizedWorkspace{T},
    ) where {T}
    nw, nki, nkf, nbv = n_wannier(sc), n_kpoints(sc), n_kpoints_fbz(sc), n_bvectors(sc)
    (; fbz2ibz) = sc.kpoint_stars
    (; ibi_of, ikpb_fbz, minus_b) = sc.neighbor_stars
    (; Lmat) = sc.kpoint_star_reps
    trev_f = sc.kpoint_star_reps.trev
    (; phase, Rmat) = sc.neighbor_star_reps
    bvecs, wb = sc.neighbor_stars.kstencil.bvectors, sc.neighbor_stars.kstencil.bweights

    # Pass 0 (heavy, IBZ only): U(ki+bi), MU_i, M̃_i — with Hermiticity-pair
    # halving of the band-dimension GEMMs. The pair (ki, bi) has its dagger
    # member at the FBZ point ikpb = ikpb_fbz[ibi, iki] with b-vector −bi:
    # in the fixed gauge M̃^{(ikpb, −bi)} = (M̃_i^{(iki,ibi)})† exactly. The
    # star tables at (ib2, ikpb), ib2 = minus_b[ibi], map that same object
    # to the IBZ pair p = (kb, ibi2) = (first(fbz2ibz[ikpb]), ibi_of[ib2,ikpb]):
    #   (M̃_q)† = phase2 · 𝒦_2[ L2† · M̃_p · R2 ],   q = (iki, ibi),
    # with phase2 = phase[ib2,ikpb], L2 = Lmat[ikpb],
    # R2 = Rmat[ib2,ikpb], 𝒦_2 flag trev_f[ikpb]. Solving (L2, R2
    # unitary) gives the partner M̃ as a cheap nw-dimensional conjugation:
    #   M̃_q = conj(phase2) · 𝒦_2[ R2† · M̃_p† · L2 ]                     (HP)
    #
    # The partner map q ↦ p is not an involution: P² can land on a
    # little-group-related b at ki. Where q and p form a true 2-cycle
    # (P(p) = q) the stored overlaps are Hermiticity-consistent and (HP) is
    # machine-exact (max 5e-12 on Si2_hse, 3e-13 on Ge4Ru4); along P-chains
    # the two data entries are related only through a little-group rotation,
    # so (HP) holds only to the data's symmetry noise (4e-7 on Ge4Ru4, 7e-4
    # on Si2_hse). Only 2-cycle pairs are therefore *derived* (the member
    # with the larger linear key (iki−1)·nbv + ibi); everything else —
    # including self-paired pairs — is *canonical* and computed directly,
    # which keeps the IBZ-factorized value/gradient identical to the full-mesh path instead of
    # only data-noise-close.
    pair_key(jki, jbi) = (jki - 1) * nbv + jbi
    function partner_of(jki, jbi)
        ikpb = ikpb_fbz[jbi, jki]
        return (first(fbz2ibz[ikpb]), ibi_of[minus_b[jbi], ikpb])
    end
    function pair_derived(jki, jbi)
        kb, jbi2 = partner_of(jki, jbi)
        return pair_key(kb, jbi2) < pair_key(jki, jbi) &&
            partner_of(kb, jbi2) == (jki, jbi)
    end

    # Loop A (all pairs): U(ki+bi); and MU_i when the gradient is requested —
    # the gradient assembly needs MU for every pair, so there is no halving
    # there. The value-only path skips MU here entirely and skips U(ki+bi)
    # for the derived pairs (unused there) — that is where the pass-0 gain
    # lives.
    for iki in 1:nki, ibi in 1:nbv
        G_ibz === nothing && pair_derived(iki, ibi) && continue
        # U(ki+bi) = 𝒦_f[U(kb) · 𝓛(ki+bi)], the gauge of the full-mesh point
        ikpb = ikpb_fbz[ibi, iki]
        kb = first(fbz2ibz[ikpb])
        Uk = view(ws.Ukb, :, :, ibi, iki)
        mul!(Uk, view(ws.U_ibz, :, :, kb), Lmat[ikpb])
        trev_f[ikpb] && (Uk .= conj.(Uk))
        if G_ibz !== nothing
            mul!(view(ws.MU, :, :, ibi, iki), view(M_ibz, :, :, ibi, iki), Uk)
        end
    end
    # Loop B (canonical pairs only): M̃_i = U(ki)† (M·U(ki+bi)); on the
    # value-only path the M·U product is formed here, for the canonical
    # pairs only, reusing the MU slice as scratch.
    for iki in 1:nki, ibi in 1:nbv
        pair_derived(iki, ibi) && continue
        MUv = view(ws.MU, :, :, ibi, iki)
        if G_ibz === nothing
            mul!(MUv, view(M_ibz, :, :, ibi, iki), view(ws.Ukb, :, :, ibi, iki))
        end
        mul!(view(ws.Mt, :, :, ibi, iki), view(ws.U_ibz, :, :, iki)', MUv)
    end
    # Loop C (derived pairs): M̃ from the canonical partner via the
    # Hermiticity-pair identity (HP) — no band-dimension GEMM. The partner of a derived pair is the
    # smaller-key member of a 2-cycle, hence canonical and already computed.
    for iki in 1:nki, ibi in 1:nbv
        pair_derived(iki, ibi) || continue
        kb, ibi2 = partner_of(iki, ibi)
        ikpb = ikpb_fbz[ibi, iki]
        ib2 = minus_b[ibi]
        Mq = view(ws.Mt, :, :, ibi, iki)
        ws.tmp1 .= view(ws.Mt, :, :, ibi2, kb)'
        mul!(ws.tmp2, Rmat[ib2, ikpb]', ws.tmp1)
        mul!(Mq, ws.tmp2, Lmat[ikpb])
        trev_f[ikpb] && (Mq .= conj.(Mq))
        Mq .*= conj(phase[ib2, ikpb])
    end

    # Sweep 1 (light, full mesh): reconstructed diagonals and centers.
    # `ws.guiding_centers` fixes the Im-log branches (cf. spread.jl; zeros by default).
    rg = ws.guiding_centers
    fill!(ws.r, zero(Vec3{T}))
    for ikf in 1:nkf
        iki = fbz2ibz[ikf][1]
        L = Lmat[ikf]
        Lrv, Lnz = rowvals(L), nonzeros(L)
        for ibf in 1:nbv
            ibi = ibi_of[ibf, ikf]
            R = Rmat[ibf, ikf]
            Rrv, Rnz = rowvals(R), nonzeros(R)
            Mt = view(ws.Mt, :, :, ibi, iki)
            ph = phase[ibf, ikf]
            trev = trev_f[ikf]
            # t_n = (L e_n)† M̃_i (R e_n): O(s²) per diagonal via the sparse
            # columns of the block-monomial expansion matrices
            @inbounds for n in 1:nw
                t = zero(Complex{T})
                for iL in nzrange(L, n), iR in nzrange(R, n)
                    t += conj(Lnz[iL]) * Mt[Lrv[iL], Rrv[iR]] * Rnz[iR]
                end
                trev && (t = conj(t))
                t *= ph
                ws.tdiag[n, ibf, ikf] = t
                gl = imaglog_guided(t, bvecs[ibf] ⋅ rg[n])
                ws.r[n] -= gl * (wb[ibf] * bvecs[ibf])
            end
        end
    end
    ws.r ./= nkf

    Ω = nothing
    if F !== nothing
        Ω = zero(T)
        @inbounds for ikf in 1:nkf, ibf in 1:nbv, n in 1:nw
            t = ws.tdiag[n, ibf, ikf]
            gl = imaglog_guided(t, bvecs[ibf] ⋅ rg[n])
            Ω += wb[ibf] * (1 - abs2(t) + gl^2)
        end
        Ω = Ω / nkf - sum(r -> sum(abs2, r), ws.r)
    end

    if G_ibz !== nothing
        # Sweep 2: accumulate the seeds 𝒦 on the IBZ pairs
        fill!(ws.K, 0)
        Tn = zeros(Complex{T}, nw)
        for ikf in 1:nkf
            iki = fbz2ibz[ikf][1]
            L = Lmat[ikf]
            Lrv, Lnz = rowvals(L), nonzeros(L)
            trev = trev_f[ikf]
            for ibf in 1:nbv
                ibi = ibi_of[ibf, ikf]
                c = 4 * wb[ibf] / nkf
                # 𝒦_f[phase · diag(T)]: both factors conjugated for
                # time-reversal star members, neither otherwise
                ph = _kconj(phase[ibf, ikf], trev)
                @inbounds for n in 1:nw
                    t = ws.tdiag[n, ibf, ikf]
                    q = imaglog_guided(t, bvecs[ibf] ⋅ rg[n]) +
                        bvecs[ibf] ⋅ penalty(ws.r[n], n)
                    s = -im * q / t - conj(t)
                    trev && (s = conj(s))
                    Tn[n] = c * ph * s
                end
                # 𝒦 += R diag(Tn) L† = Σ_n Tn[n] (R e_n)(L e_n)†:
                # O(s²) outer products over the sparse columns
                R = Rmat[ibf, ikf]
                Rrv, Rnz = rowvals(R), nonzeros(R)
                Kv = view(ws.K, :, :, ibi, iki)
                @inbounds for n in 1:nw
                    for iR in nzrange(R, n)
                        rt = Rnz[iR] * Tn[n]
                        m = Rrv[iR]
                        for iL in nzrange(L, n)
                            Kv[m, Lrv[iL]] += rt * conj(Lnz[iL])
                        end
                    end
                end
            end
        end
        # assembly: dΩ/dU*(ki) = Σ_bi MU_i 𝒦
        fill!(G_ibz, 0)
        for iki in 1:nki, ibi in 1:nbv
            mul!(
                view(G_ibz, :, :, iki), view(ws.MU, :, :, ibi, iki),
                view(ws.K, :, :, ibi, iki), true, true,
            )
        end
    end

    return Ω
end

"""
    spread_ibz(M_ibz, U_ibz, sc) -> Spread

The full-mesh MV spread of the covariant IBZ gauge `U_ibz`, evaluated on the
IBZ: the value sweep of [`_fg_factorized_core!`](@ref) followed by the
decomposition of `omega!` (src/spread.jl). The full-mesh overlaps
`M̃^{(kf,bf)} = phase · 𝒦_f[L† M̃_i R]` have the Frobenius norm of their IBZ
source `M̃_i`, since the expansion matrices `L`, `R` are unitary and `|phase| = 1`; so
ΩI and the off-diagonal sum come from the IBZ `M̃`, and the diagonal parts
from the reconstructed diagonals `t_n^{(kf,bf)}` of the sweep.
"""
function spread_ibz(
        M_ibz::AbstractArray{<:Complex, 4}, U_ibz::AbstractArray{<:Complex, 3},
        sc::SymmetryConstraint{T},
    ) where {T}
    nb, nw, nki, nkf, nbv = n_bands(sc), n_wannier(sc), n_kpoints(sc), n_kpoints_fbz(sc), n_bvectors(sc)
    (; fbz2ibz) = sc.kpoint_stars
    (; ibi_of) = sc.neighbor_stars
    bvecs = sc.neighbor_stars.kstencil.bvectors
    # the masks only shape the gradient layout, not the value
    ws = IBZFactorizedWorkspace(falses(nb, nki), sc)
    copyto!(ws.U_ibz, U_ibz)
    # the sweep fills `ws.Mt`, the reconstructed diagonals `ws.tdiag` and the centers
    _fg_factorized_core!(nothing, nothing, M_ibz, sc, ws)

    wb, rg, r = sc.neighbor_stars.kstencil.bweights, ws.guiding_centers, copy(ws.r)
    frobenius = [sum(abs2, view(ws.Mt, :, :, ibi, iki)) for ibi in 1:nbv, iki in 1:nki]
    r² = zeros(T, nw)
    ΩI = ΩOD = ΩD = zero(T)
    @inbounds for ikf in 1:nkf, ibf in 1:nbv
        b = bvecs[ibf]
        f = frobenius[ibi_of[ibf, ikf], fbz2ibz[ikf][1]]
        diagonal = zero(T)
        for n in 1:nw
            t = ws.tdiag[n, ibf, ikf]
            gl = imaglog_guided(t, b ⋅ rg[n])
            diagonal += abs2(t)
            r²[n] += wb[ibf] * (1 - abs2(t) + gl^2)
            ΩD += wb[ibf] * (-gl - b ⋅ r[n])^2
        end
        ΩI += wb[ibf] * (nw - f)
        ΩOD += wb[ibf] * (f - diagonal)
    end
    r² ./= nkf
    ΩI /= nkf
    ΩOD /= nkf
    ΩD /= nkf
    ω = r² - map(x -> sum(abs2, x), r)
    return Spread(ΩI + ΩOD + ΩD, ΩI, ΩOD, ΩD, ΩOD + ΩD, ω, r)
end

"""
    $(SIGNATURES)

Transverse residual of the ambient spread gradient at a covariant IBZ gauge:
`‖G − 𝒫[G]‖ / ‖G‖`, with `G = dΩ/dU*` pulled back to the IBZ and `𝒫` the
covariance projector. An implementation diagnostic: `G` includes the
component normal to the orthonormal manifold, which depends on how the spread
formula extends off that manifold and which no admissible update can follow,
so the ratio is not an intrinsic measure of how strongly the gauge wants to
break the symmetry. Use [`constraint_release`](@ref) for that. Overwrites the
scratch buffers `ws.U_ibz` and `ws.G_ibz`.
"""
function symmetry_breaking_force!(
        M_ibz::AbstractArray{<:Complex, 4},
        sc::SymmetryConstraint,
        U_ibz::AbstractArray{<:Complex, 3},
        ws::IBZFactorizedWorkspace,
    )
    ws.U_ibz .= U_ibz
    _fg_factorized_core!(nothing, ws.G_ibz, M_ibz, sc, ws)
    G = copy(ws.G_ibz)
    P = project_covariant(G, sc)
    return norm(G - P) / norm(G)
end

# Orthogonal projection (real inner product Re tr) of an ambient gradient `G`
# onto the tangent space, at `U`, of the admissible gauges of one kpoint:
# U†U = I, the frozen states inside the range of U, the excluded states
# outside it. Tangent vectors are U A (A anti-Hermitian, a rotation among the
# Wannier functions) plus (P_inc − UU†) Z (1 − F F†), a motion of the subspace
# that keeps the frozen directions F = U[frozen, :]† of the Wannier space fixed.
function _admissible_tangent(
        U::AbstractMatrix, G::AbstractMatrix,
        frozen::AbstractVector{Bool}, included::AbstractVector{Bool},
    )
    UG = U' * G
    T = U * ((UG .- UG') ./ 2)
    R = copy(G)
    R[.!included, :] .= 0
    R .-= U * UG
    if any(frozen)
        F = U[frozen, :]'
        R .-= (R * F) * F'
    end
    return T .+ R
end

# Split a full-mesh tangent field `g` at the covariant gauge
# U(kf) = 𝒦_f[U(ki) L(kf)] into its symmetry-allowed part, the orthogonal
# projection onto the variations E[δU_ibz] of the expansion (C2) with δU_ibz a
# covariant tangent vector at the IBZ, and the rest. With E* the pullback,
# E*E = |star(ki)|, so the projection is E 𝒫 T (E* g / |star|). Returns the
# allowed part.
function _symmetric_part(
        g::AbstractArray{<:Complex, 3}, U_ibz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint,
        frozen_ibz::AbstractMatrix{Bool}, included_ibz::AbstractMatrix{Bool},
    )
    gi = pullback_gauges!(similar(U_ibz), g, sc)
    for iki in 1:n_kpoints(sc)
        view(gi, :, :, iki) ./= length(sc.kpoint_stars.members[iki])
    end
    project_covariant!(gi, sc)
    for iki in 1:n_kpoints(sc)
        view(gi, :, :, iki) .= _admissible_tangent(
            view(U_ibz, :, :, iki), view(gi, :, :, iki),
            view(frozen_ibz, :, iki), view(included_ibz, :, iki),
        )
    end
    return reconstruct_gauges(gi, sc)
end

# iterate the flat REAL parameter vector over the parameter-bearing blocks:
# yields (iki, blk, Xrange, Yrange)
function _schur_ranges(sb::SchurBasis)
    out = Tuple{Int, SchurBlock, UnitRange{Int}, UnitRange{Int}}[]
    off = 0
    for (iki, blks) in enumerate(sb.blocks), blk in blks
        blk.akind == ANTIUNITARY_PAIRING_DERIVED && continue
        nX, nY = _block_nparams(blk)
        push!(out, (iki, blk, (off + 1):(off + nX), (off + nX + 1):(off + nX + nY)))
        off += nX + nY
    end
    return out
end

_blockC(blk, X, Y) = vcat(X[1:blk.mf, :], Y * X[(blk.mf + 1):end, :])

# materialize / store the (X, Y) block matrices from / into the flat REAL
# parameter vector, per `AntiunitaryKind` storage layout. `grad = true` applies the
# gradient convention: real-type gradients are Re-projected, quaternionic
# component gradients carry the factor 2 from the two copies of each
# component in the structured matrix.
function _schur_getM(x::AbstractVector{T}, blk, r, m1::Int, m2::Int) where {T}
    if blk.akind == ANTIUNITARY_WIGNER_REAL
        return Matrix(reshape(view(x, r), m1, m2))
    elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
        v = reinterpret(Complex{T}, view(x, r))
        h = (m1 ÷ 2) * (m2 ÷ 2)
        return _quat_assemble(
            reshape(v[1:h], m1 ÷ 2, m2 ÷ 2), reshape(v[(h + 1):end], m1 ÷ 2, m2 ÷ 2)
        )
    else
        return Matrix(reshape(reinterpret(Complex{T}, view(x, r)), m1, m2))
    end
end

function _schur_setM!(x::AbstractVector{T}, blk, r, M; grad::Bool = false) where {T}
    if blk.akind == ANTIUNITARY_WIGNER_REAL
        reshape(view(x, r), size(M)) .= real.(M)
    elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
        A, B = _quat_extract(M)
        grad && (A .*= 2; B .*= 2)
        v = reinterpret(Complex{T}, view(x, r))
        h = length(A)
        v[1:h] .= vec(A)
        v[(h + 1):end] .= vec(B)
    else
        reshape(reinterpret(Complex{T}, view(x, r)), size(M)) .= M
    end
    return x
end

_schur_getX(x, blk, rX) = _schur_getM(x, blk, rX, blk.mo, blk.mo)
_schur_getY(x, blk, rY) = _schur_getM(x, blk, rY, blk.mb - blk.mf, blk.mo - blk.mf)

"""
    $(SIGNATURES)

Assemble the covariant IBZ gauge `U_ibz` from the real Schur parameters `x`.
"""
function assemble_gauge!(
        U_ibz::AbstractArray{<:Complex, 3}, sb::SchurBasis, x::AbstractVector{<:Real}
    )
    fill!(U_ibz, 0)
    for (iki, blk, rX, rY) in _schur_ranges(sb)
        X = _schur_getX(x, blk, rX)
        Y = _schur_getY(x, blk, rY)
        C = _blockC(blk, X, Y)
        for j in 1:blk.dim
            mul!(view(U_ibz, :, :, iki), blk.Bb[j] * C, blk.Bo[j]', true, true)
        end
        if blk.akind == ANTIUNITARY_PAIRING_SOURCE
            pb = sb.blocks[iki][blk.partner]
            Cc = conj.(C)
            for j in 1:pb.dim
                mul!(view(U_ibz, :, :, iki), pb.Bb[j] * Cc, pb.Bo[j]', true, true)
            end
        end
    end
    return U_ibz
end

"""
    $(SIGNATURES)

Pull the canonical IBZ gradient `G_ibz = dΩ/dU*` back to the Schur parameter
gradient `g` (the layout of `x`).
"""
function pullback_gradient!(
        g::AbstractVector{<:Real}, sb::SchurBasis,
        x::AbstractVector{<:Real}, G_ibz::AbstractArray{<:Complex, 3},
    )
    for (iki, blk, rX, rY) in _schur_ranges(sb)
        X = _schur_getX(x, blk, rX)
        Y = _schur_getY(x, blk, rY)
        GC = zeros(eltype(G_ibz), blk.mb, blk.mo)
        for j in 1:blk.dim
            mul!(GC, blk.Bb[j]', view(G_ibz, :, :, iki) * blk.Bo[j], true, true)
        end
        if blk.akind == ANTIUNITARY_PAIRING_SOURCE
            pb = sb.blocks[iki][blk.partner]
            GCp = zeros(eltype(G_ibz), blk.mb, blk.mo)
            for j in 1:pb.dim
                mul!(GCp, pb.Bb[j]', view(G_ibz, :, :, iki) * pb.Bo[j], true, true)
            end
            GC .+= conj.(GCp)
        end
        # C = J(Y) X: GX = J† GC ; GY = (GC X†) bottom-right block
        GX = vcat(GC[1:blk.mf, :], Y' * GC[(blk.mf + 1):end, :])
        GCXt = GC * X'
        GY = GCXt[(blk.mf + 1):end, (blk.mf + 1):end]
        _schur_setM!(g, blk, rX, GX; grad = true)
        _schur_setM!(g, blk, rY, GY; grad = true)
    end
    return g
end

"""
    $(SIGNATURES)

Construct initial Schur parameters from an IBZ gauge (its covariant block content).
"""
function initial_parameters(
        U_ibz::AbstractArray{CT, 3}, sb::SchurBasis{T}
    ) where {CT <: Complex, T}
    x = zeros(T, sb.nx)
    for (iki, blk, rX, rY) in _schur_ranges(sb)
        C = zeros(CT, blk.mb, blk.mo)
        for j in 1:blk.dim
            mul!(C, blk.Bb[j]', view(U_ibz, :, :, iki) * blk.Bo[j], true, true)
        end
        C ./= blk.dim
        # direct (empty-shape-safe) construction of the per-block (X, Y):
        # Y spans the dominant non-frozen row space of C, X aligns J(Y)† C;
        # for constrained blocks C is first projected onto the structure and
        # Y is built structure-preserving (real / Kramers-paired columns)
        mf, mo, mb = blk.mf, blk.mo, blk.mb
        if blk.akind == ANTIUNITARY_WIGNER_REAL
            Cs = real.(C)
            Y = zeros(T, mb - mf, mo - mf)
            if mo > mf && mb > mf
                Cr = Cs[(mf + 1):end, :]
                E, V = eigen(Symmetric(Cr * transpose(Cr)))
                Y .= V[:, (end - (mo - mf) + 1):end]
            end
        elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
            Jb = cat(_jmat(CT, mf), _jmat(CT, mb - mf); dims = (1, 2))
            Cs = (C .+ Jb * conj.(C) * transpose(_jmat(CT, mo))) ./ 2
            Y = zeros(CT, mb - mf, mo - mf)
            if mo > mf && mb > mf
                Y .= _quat_range(Cs[(mf + 1):end, :], mo - mf)
            end
        else
            Cs = C
            Y = zeros(CT, mb - mf, mo - mf)
            if mo > mf && mb > mf
                Cr = Cs[(mf + 1):end, :]
                E, V = eigen(Hermitian(Cr * Cr'))
                Y .= V[:, (end - (mo - mf) + 1):end]
            end
        end
        JtC = vcat(Cs[1:mf, :], Y' * Cs[(mf + 1):end, :])
        X = lowdin_orthonormalize(JtC)
        _schur_setM!(x, blk, rX, X)
        _schur_setM!(x, blk, rY, Y)
    end
    return x
end

"""
Product-of-Stiefel manifold over the per-(kpoint, irrep) Schur blocks.

# Fields
$(FIELDS)
"""
struct SchurManifold <: Optim.Manifold
    """per parameterized block, `(iki, blk, rX, rY)`: the IBZ kpoint index,
    the [`SchurBlock`](@ref), and the ranges of its `X` and `Y` parameters in
    the flat REAL parameter vector (from `_schur_ranges`, which skips
    pairing-derived blocks)"""
    ranges::Vector{Tuple{Int, SchurBlock, UnitRange{Int}, UnitRange{Int}}}
end
SchurManifold(sb::SchurBasis) = SchurManifold(_schur_ranges(sb))

function Optim.retract!(M::SchurManifold, x)
    for (_, blk, rX, rY) in M.ranges
        _schur_setM!(x, blk, rX, lowdin_orthonormalize(_schur_getX(x, blk, rX)))
        if !isempty(rY)
            _schur_setM!(x, blk, rY, lowdin_orthonormalize(_schur_getY(x, blk, rY)))
        end
    end
    return x
end

function Optim.project_tangent!(M::SchurManifold, g, x)
    for (_, blk, rX, rY) in M.ranges
        X = _schur_getX(x, blk, rX)
        GX = _schur_getX(g, blk, rX)
        GX .-= X * ((X' * GX .+ GX' * X) ./ 2)
        _schur_setM!(g, blk, rX, GX)
        if !isempty(rY)
            Y = _schur_getY(x, blk, rY)
            GY = _schur_getY(g, blk, rY)
            GY .-= Y * ((Y' * GY .+ GY' * Y) ./ 2)
            _schur_setM!(g, blk, rY, GY)
        end
    end
    return g
end
