export SymmetricEvaluation, FBZEvaluation, IBZEvaluation

# Evaluation strategies of the symmetry-constrained spread on a
# `SymmetricModel`: `FBZEvaluation` expands the IBZ gauge to the full mesh,
# runs the standard kernels and pulls the gradient back to the IBZ;
# `IBZEvaluation` keeps every band-dimension product on the IBZ. The
# identities they implement are listed in the header of `symmetry/constraint.jl`.

"""
Evaluation strategy for a symmetry-constrained localization problem.

The strategy is independent of the gauge [`Layout`](@ref): it changes how the
objective and canonical gauge gradient are evaluated, without changing the
optimizer variables or the map from those variables to the IBZ gauge.
"""
abstract type SymmetricEvaluation end

"""
    FBZEvaluation()

Reference evaluation that reconstructs the gauge on the full Brillouin-zone
mesh, applies the ordinary full-mesh objective, and pulls its canonical gauge
gradient back to the irreducible mesh.
"""
struct FBZEvaluation <: SymmetricEvaluation end

"""
    IBZEvaluation()

Production evaluation that keeps every band-dimensional product on the
irreducible mesh and evaluates full-mesh star contributions through the
symmetry-reconstruction identities.
"""
struct IBZEvaluation <: SymmetricEvaluation end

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
# (via `FullMeshWorkspace(model)` and `compute_MU_Mt!`/`_omega_grad!`). Everything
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
        _omega_grad!(penalty, ws.full.GU, kneighbors, overlaps, ws.full)
        pullback_gauges!(G_ibz, ws.full.GU, sc)
    end

    F === nothing && return nothing
    # value of the *plain* spread; penalty terms are the objective's to add
    # (the WF centers are left in `ws.full.r` for it)
    return _omega!(kneighbors, overlaps, ws.full).Ω
end

# -----------------------------------------------------------------------------
# IBZ-factorized evaluation: all band-dimension products stay on the IBZ; star
# members are reached through the nw×nw star expansion matrices (factorization
# identity, SM Theorem "overlap reconstruction")
#   M̃^{(kf,bf)} = phase · 𝒦_f[ L† M̃_i R ],
# and the gradient seeds are accumulated back onto the IBZ links,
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

    """centers of the Fréchet spread ([`Frechet`](@ref)) carried from one
    evaluation to the next, Cartesian (Å), length `n_wann`; `r` holds the
    Marzari–Vanderbilt centers of every sweep"""
    frechet_centers::Vector{Vec3{T}}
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
        zeros(CT, nw, nbv, nkf), zeros(Vec3{T}, nw), zeros(Vec3{T}, nw), zeros(Vec3{T}, nw),
    )
end

"""
IBZ-factorized core: value and (unprojected) canonical gradient `dΩ/dU*(ki)` for the
covariant gauge already stored in `ws.U_ibz`. Writes the gradient into
`G_ibz` when given. The `penalty` function hooks a WF-center penalty into the
gradient seeds' `q_n`, exactly as in the penalty-aware `_omega_grad!` of
src/spread.jl (the value of the penalty term is the objective's to add; the
WF centers are left in `ws.r` for it). The identity default is a no-op.
"""
_fg_factorized_core!(
    F, G_ibz,
    M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint,
    ws::IBZFactorizedWorkspace,
) = _fg_factorized_core!(F, G_ibz, (r, _) -> r, M_ibz, sc, ws)

"""
Per IBZ link `(ibi, iki)`, whether the factorized kernels *derive* its overlap
from its Hermiticity partner instead of computing it: the member with the
larger linear key of a true 2-cycle of the partner map
`P(iki, ibi) = (first(fbz2ibz[ikpb]), ibi_of[minus_b[ibi], ikpb])`,
`ikpb = ikpb_fbz[ibi, iki]` (see the pass-0 comment of
[`_factorized_diagonals!`](@ref)). The IBZ data of a derived link must equal
the adjoint of its partner's reconstruction exactly; a model whose IBZ overlaps
are sliced from a full mesh enforces that ([`SymmetricModel(sm, operations)`](@ref)).
"""
function _derived_links(sc::SymmetryConstraint)
    nki, nbv = n_kpoints(sc), n_bvectors(sc)
    (; fbz2ibz) = sc.kpoint_stars
    (; ibi_of, ikpb_fbz, minus_b) = sc.neighbor_stars
    link_key(jki, jbi) = (jki - 1) * nbv + jbi
    function partner_of(jki, jbi)
        ikpb = ikpb_fbz[jbi, jki]
        return (first(fbz2ibz[ikpb]), ibi_of[minus_b[jbi], ikpb])
    end
    derived = falses(nbv, nki)
    for jki in 1:nki, jbi in 1:nbv
        kb, jbi2 = partner_of(jki, jbi)
        derived[jbi, jki] = link_key(kb, jbi2) < link_key(jki, jbi) && partner_of(kb, jbi2) == (jki, jbi)
    end
    return derived
end

"""
Pass 0 and sweep 1 of the IBZ-factorized kernels, shared by the spread and the
quartic energy: the IBZ products `Ukb`, `MU` (when `gradient` is requested)
and `M̃_i` of the gauge in `ws.U_ibz`, then the reconstructed full-mesh
diagonals `ws.tdiag` and the WF centers `ws.r` (with the branch guides
`ws.guiding_centers`).
"""
function _factorized_diagonals!(
        gradient::Bool, M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint{T},
        ws::IBZFactorizedWorkspace{T},
    ) where {T}
    nw, nki, nkf, nbv = n_wannier(sc), n_kpoints(sc), n_kpoints_fbz(sc), n_bvectors(sc)
    (; fbz2ibz) = sc.kpoint_stars
    (; ibi_of, ikpb_fbz, minus_b, phase) = sc.neighbor_stars
    trev_f = sc.kpoint_stars.trev
    (; Lmat) = sc.kpoint_star_reps
    (; Rmat) = sc.neighbor_star_reps
    bvecs, wb = sc.neighbor_stars.kstencil.bvectors, sc.neighbor_stars.kstencil.bweights
    G_ibz = gradient ? true : nothing   # the loops below test it against `nothing`

    # Pass 0 (heavy, IBZ only): U(ki+bi), MU_i, M̃_i — with Hermiticity-pair
    # halving of the band-dimension GEMMs. The link (ki, bi) has its dagger
    # member at the FBZ point ikpb = ikpb_fbz[ibi, iki] with b-vector −bi:
    # in the fixed gauge M̃^{(ikpb, −bi)} = (M̃_i^{(iki,ibi)})† exactly. The
    # star tables at (ib2, ikpb), ib2 = minus_b[ibi], map that same object
    # to the IBZ link p = (kb, ibi2) = (first(fbz2ibz[ikpb]), ibi_of[ib2,ikpb]):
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
    # on Si2_hse). Only 2-cycle links are therefore *derived* (the member
    # with the larger linear key (iki−1)·nbv + ibi); everything else —
    # including self-paired links — is *canonical* and computed directly,
    # which keeps the IBZ-factorized value/gradient identical to the full-mesh path instead of
    # only data-noise-close.
    derived = _derived_links(sc)
    link_derived(jki, jbi) = derived[jbi, jki]
    function partner_of(jki, jbi)
        ikpb = ikpb_fbz[jbi, jki]
        return (first(fbz2ibz[ikpb]), ibi_of[minus_b[jbi], ikpb])
    end

    # Loop A (all links): U(ki+bi); and MU_i when the gradient is requested —
    # the gradient assembly needs MU for every link, so there is no halving
    # there. The value-only path skips MU here entirely and skips U(ki+bi)
    # for the derived links (unused there) — that is where the pass-0 gain
    # lives.
    link_chunks = _link_chunks(nki, nbv)
    _foreach_chunk(link_chunks) do _, links
        for l in links
            iki, ibi = _link(l, nbv)
            G_ibz === nothing && link_derived(iki, ibi) && continue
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
    end
    # Loop B (canonical links only): M̃_i = U(ki)† (M·U(ki+bi)); on the
    # value-only path the M·U product is formed here, for the canonical
    # links only, reusing the MU slice as scratch.
    _foreach_chunk(link_chunks) do _, links
        for l in links
            iki, ibi = _link(l, nbv)
            link_derived(iki, ibi) && continue
            MUv = view(ws.MU, :, :, ibi, iki)
            if G_ibz === nothing
                mul!(MUv, view(M_ibz, :, :, ibi, iki), view(ws.Ukb, :, :, ibi, iki))
            end
            mul!(view(ws.Mt, :, :, ibi, iki), view(ws.U_ibz, :, :, iki)', MUv)
        end
    end
    # Loop C (derived links): M̃ from the canonical partner via the
    # Hermiticity-pair identity (HP) — no band-dimension GEMM. The partner of a derived link is the
    # smaller-key member of a 2-cycle, hence canonical and already computed
    # (by loop B, which has finished).
    _foreach_chunk(link_chunks) do _, links
        tmp1, tmp2 = zeros(Complex{T}, nw, nw), zeros(Complex{T}, nw, nw)
        for l in links
            iki, ibi = _link(l, nbv)
            link_derived(iki, ibi) || continue
            kb, ibi2 = partner_of(iki, ibi)
            ikpb = ikpb_fbz[ibi, iki]
            ib2 = minus_b[ibi]
            Mq = view(ws.Mt, :, :, ibi, iki)
            tmp1 .= view(ws.Mt, :, :, ibi2, kb)'
            mul!(tmp2, Rmat[ib2, ikpb]', tmp1)
            mul!(Mq, tmp2, Lmat[ikpb])
            trev_f[ikpb] && (Mq .= conj.(Mq))
            Mq .*= conj(phase[ib2, ikpb])
        end
    end

    # Sweep 1 (light, full mesh): reconstructed diagonals and centers.
    # `ws.guiding_centers` fixes the Im-log branches (cf. spread.jl; zeros by default).
    # The centers are summed from one partial per kpoint, in kpoint order.
    rg = ws.guiding_centers
    r_k = zeros(Vec3{T}, nw, nkf)
    _foreach_chunk(_kpoint_chunks(nkf)) do _, kfs
        for ikf in kfs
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
                    r_k[n, ikf] -= gl * (wb[ibf] * bvecs[ibf])
                end
            end
        end
    end
    fill!(ws.r, zero(Vec3{T}))
    for ikf in 1:nkf, n in 1:nw
        ws.r[n] += r_k[n, ikf]
    end
    ws.r ./= nkf
    return ws
end

"""
`Kv += R diag(Tn) L† = Σ_n Tn[n] (R e_n)(L e_n)†`: the seed of one full-mesh
mesh link accumulated on its IBZ link, O(s²) outer products over the sparse
columns of the block-monomial expansion matrices.
"""
function _add_seed!(Kv, R, L, Tn)
    Lrv, Lnz = rowvals(L), nonzeros(L)
    Rrv, Rnz = rowvals(R), nonzeros(R)
    @inbounds for n in eachindex(Tn)
        for iR in nzrange(R, n)
            rt = Rnz[iR] * Tn[n]
            m = Rrv[iR]
            for iL in nzrange(L, n)
                Kv[m, Lrv[iL]] += rt * conj(Lnz[iL])
            end
        end
    end
    return Kv
end

"""
    _assemble_ibz_gradient!(seed!, G_ibz, sc, ws)

Sweep 2 of the IBZ-factorized kernels and the assembly behind it. The seed
`diag(T)` of every full-mesh link `(kf, bf)`, written into `Tn` by
`seed!(Tn, ikf, ibf)`, is accumulated on the IBZ link `(ki, ibi_of[bf, kf])`
of its star as `R diag(T) L†` ([`_add_seed!`](@ref)), and then
`dΩ/dU*(ki) = Σ_bi MU_i 𝒦` is written into `G_ibz`. The links are grouped
by the IBZ kpoint they accumulate on, with the star members in ascending
order, so the IBZ kpoints run independently over threads and every seed is
summed in the order of a loop over the full mesh.
"""
function _assemble_ibz_gradient!(
        seed!, G_ibz, sc::SymmetryConstraint{T}, ws::IBZFactorizedWorkspace{T},
    ) where {T}
    nw, nki, nbv = n_wannier(sc), n_kpoints(sc), n_bvectors(sc)
    (; members) = sc.kpoint_stars
    (; ibi_of) = sc.neighbor_stars
    (; Lmat) = sc.kpoint_star_reps
    (; Rmat) = sc.neighbor_star_reps
    fill!(ws.K, 0)
    fill!(G_ibz, 0)
    _foreach_chunk(_kpoint_chunks(nki)) do _, kis
        Tn = zeros(Complex{T}, nw)
        for iki in kis
            for ikf in members[iki], ibf in 1:nbv
                seed!(Tn, ikf, ibf)
                _add_seed!(view(ws.K, :, :, ibi_of[ibf, ikf], iki), Rmat[ibf, ikf], Lmat[ikf], Tn)
            end
            for ibi in 1:nbv
                _blocked_mul!(
                    view(G_ibz, :, :, iki), view(ws.MU, :, :, ibi, iki),
                    view(ws.K, :, :, ibi, iki), true, true,
                )
            end
        end
    end
    return G_ibz
end

function _fg_factorized_core!(
        F, G_ibz, penalty::Function,
        M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint{T},
        ws::IBZFactorizedWorkspace{T},
    ) where {T}
    nw, nkf, nbv = n_wannier(sc), n_kpoints_fbz(sc), n_bvectors(sc)
    (; phase) = sc.neighbor_stars
    trev_f = sc.kpoint_stars.trev
    bvecs, wb = sc.neighbor_stars.kstencil.bvectors, sc.neighbor_stars.kstencil.bweights
    rg = ws.guiding_centers
    _factorized_diagonals!(G_ibz !== nothing, M_ibz, sc, ws)

    Ω = nothing
    if F !== nothing
        # one partial per kpoint, summed in kpoint order
        Ω_k = zeros(T, nkf)
        _foreach_chunk(_kpoint_chunks(nkf)) do _, kfs
            @inbounds for ikf in kfs, ibf in 1:nbv, n in 1:nw
                t = ws.tdiag[n, ibf, ikf]
                gl = imaglog_guided(t, bvecs[ibf] ⋅ rg[n])
                Ω_k[ikf] += wb[ibf] * (1 - abs2(t) + gl^2)
            end
        end
        Ω = zero(T)
        for ikf in 1:nkf
            Ω += Ω_k[ikf]
        end
        Ω = Ω / nkf - sum(r -> sum(abs2, r), ws.r)
    end

    if G_ibz !== nothing
        # Sweep 2: the seeds 𝒦 on the IBZ links, then the assembly
        _assemble_ibz_gradient!(G_ibz, sc, ws) do Tn, ikf, ibf
            trev = trev_f[ikf]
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
            return Tn
        end
    end

    return Ω
end

"""
IBZ-factorized quartic energy: value and (unprojected) canonical gradient
`dQ4/dU*(ki)` of the covariant gauge in `ws.U_ibz`. The density ρ, the
centers and the center derivative B live on the full mesh, built from the
reconstructed diagonals of [`_factorized_diagonals!`](@ref); the seeds are
the Hermiticity-pair symmetrized Wirtinger derivative
`K^sym_nn = −(w_b/N_k)(ρ_k + ρ_{k+b}) e^{−i b·c_n} − i w_b (b·B_n)/(2 N_k conj t)`
(Q4 note Eq. (Ksym-explicit)), which the bra-only assembly
`dQ4/dU*(ki) = Σ_bi MU_i 𝒦` of the spread then handles exactly. Returns
`(Q4, ρ, c)` as [`quartic_fg!`](@ref) does, `Q4 = nothing` when `F` is;
the Wannier centers of the gauge are left in `ws.r`.
"""
function _fg_factorized_quartic!(
        F, G_ibz, obj::Quartic,
        M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint{T},
        ws::IBZFactorizedWorkspace{T},
    ) where {T}
    nw, nkf, nbv = n_wannier(sc), n_kpoints_fbz(sc), n_bvectors(sc)
    (; phase, kpb_fbz) = sc.neighbor_stars
    trev_f = sc.kpoint_stars.trev
    bvecs, wb = sc.neighbor_stars.kstencil.bvectors, sc.neighbor_stars.kstencil.bweights
    _check_positive_bweights(wb)
    _factorized_diagonals!(G_ibz !== nothing, M_ibz, sc, ws)
    c = _quartic_centers(obj.centering, obj.references, ws.r)
    length(c) == nw || throw(DimensionMismatch("$(length(c)) centers for $nw Wannier functions"))

    full_chunks = _kpoint_chunks(nkf)
    ρ = zeros(T, nkf)
    _foreach_chunk(full_chunks) do _, kfs
        @inbounds for ikf in kfs, ibf in 1:nbv
            b = bvecs[ibf]
            for n in 1:nw
                ρ[ikf] += 2 * wb[ibf] * (1 - real(cis(b ⋅ c[n]) * ws.tdiag[n, ibf, ikf]))
            end
        end
    end
    Q4 = F === nothing ? nothing : sum(abs2, ρ) / nkf
    G_ibz === nothing && return Q4, ρ, c

    # B from one partial per kpoint, summed in kpoint order
    chain = obj.centering == :actual
    B = zeros(Vec3{T}, nw)
    if chain
        B_k = zeros(Vec3{T}, nw, nkf)
        _foreach_chunk(full_chunks) do _, kfs
            @inbounds for ikf in kfs, ibf in 1:nbv
                b = bvecs[ibf]
                for n in 1:nw
                    z = cis(b ⋅ c[n]) * ws.tdiag[n, ibf, ikf]
                    B_k[n, ikf] += (4 / nkf) * wb[ibf] * ρ[ikf] * imag(z) * b
                end
            end
        end
        for ikf in 1:nkf, n in 1:nw
            B[n] += B_k[n, ikf]
        end
    end

    _assemble_ibz_gradient!(G_ibz, sc, ws) do Tn, ikf, ibf
        trev = trev_f[ikf]
        b = bvecs[ibf]
        ikpb = kpb_fbz[ibf, ikf]
        ph = _kconj(phase[ibf, ikf], trev)
        @inbounds for n in 1:nw
            t = ws.tdiag[n, ibf, ikf]
            Ks = -(wb[ibf] / nkf) * (ρ[ikf] + ρ[ikpb]) * cis(-(b ⋅ c[n]))
            if chain
                isfinite(1 / abs(t)) || throw(_vanishing_overlap_error(abs(t), n, ikf, ibf))
                Ks -= im * wb[ibf] * (b ⋅ B[n]) / (2 * nkf * conj(t))
            end
            # real gradient 2 × Wirtinger, both kpoints of the link folded by
            # the Hermiticity pairing of K^sym: 4 conj(K) per link
            s = 4 * conj(Ks)
            trev && (s = conj(s))
            Tn[n] = ph * s
        end
        return Tn
    end
    return Q4, ρ, c
end

# -----------------------------------------------------------------------------
# Functionals of the zone-averaged diagonals: the Stengel–Spaldin and Fréchet
# spreads (stengel_spaldin.jl, frechet.jl). They read z_nb = ⟨t_n^{(kf,bf)}⟩_kf
# alone, which sweep 1 already reconstructs, and their Wirtinger seed K_nb is
# the same at every kpoint.
# -----------------------------------------------------------------------------

"""
The zone averages `z[n, ib]` of the reconstructed full-mesh diagonals
`ws.tdiag` of the last sweep, the `z` of `_zone_average_overlaps` for the
full-mesh gauge.
"""
function _zone_average_diagonals(ws::IBZFactorizedWorkspace)
    nkf = size(ws.tdiag, 3)
    return dropdims(sum(ws.tdiag; dims = 3); dims = 3) ./ nkf
end

"""
Canonical gradient `dΩ/dU*(ki)` at the IBZ kpoints of a functional of the
diagonal overlaps whose Wirtinger derivative
`K[n, ibf] = ∂Ω/∂conj(t_n^{(kf,bf)})` is the same at every kpoint, from the
`MU` products of the last sweep. The assembly is bra-only, as for the spread:
the ket end of the link `(kf, bf)` is the bra end of its reverse
`(kf+bf, −bf)`, whose diagonal is `conj(t)`, and it carries the same seed
because `K[n, −b] = conj(K[n, b])` (true of the Stengel–Spaldin and Fréchet
seeds), so every link contributes `4 conj(K)`.
"""
function _factorized_diagonal_grad!(
        G_ibz, K::AbstractMatrix, sc::SymmetryConstraint{T}, ws::IBZFactorizedWorkspace{T},
    ) where {T}
    (; phase) = sc.neighbor_stars
    trev_f = sc.kpoint_stars.trev
    return _assemble_ibz_gradient!(G_ibz, sc, ws) do Tn, ikf, ibf
        trev = trev_f[ikf]
        ph = _kconj(phase[ibf, ikf], trev)
        for n in eachindex(Tn)
            Tn[n] = ph * _kconj(4 * conj(K[n, ibf]), trev)
        end
        return Tn
    end
end

"""
IBZ-factorized Stengel–Spaldin spread: value and (unprojected) canonical
gradient `dΩ/dU*(ki)` of the covariant gauge in `ws.U_ibz`. Returns `(Ω, z)`,
`Ω = nothing` when `F` is. `penalty = (targets, λ)` adds the gradient of a
center penalty ([`_stengel_spaldin_center_penalty_seed`](@ref)), not its value.
"""
function _fg_factorized_stengel_spaldin!(
        F, G_ibz, M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint{T},
        ws::IBZFactorizedWorkspace{T}; penalty = nothing,
    ) where {T}
    _factorized_diagonals!(G_ibz !== nothing, M_ibz, sc, ws)
    ks = sc.neighbor_stars.kstencil
    z = _zone_average_diagonals(ws)
    if G_ibz !== nothing
        nk = n_kpoints_fbz(sc)
        K = _stengel_spaldin_seed(ks, z, nk)
        penalty === nothing || (K .+= _stengel_spaldin_center_penalty_seed(ks, z, penalty, nk))
        _factorized_diagonal_grad!(G_ibz, K, sc, ws)
    end
    F === nothing && return nothing, z
    wb = ks.bweights
    return 2 * sum(wb[ib] * (1 - abs(z[n, ib])) for n in axes(z, 1), ib in axes(z, 2)), z
end

"""
IBZ-factorized Fréchet spread: value and (unprojected) canonical gradient
`dΩ/dU*(ki)` of the covariant gauge in `ws.U_ibz`, with the centers solved
from `start` (default: those of [`_frechet_start`](@ref)) by
`solve_centers(z, start)`. Returns `(Ω, z, r)`, `Ω = nothing` when `F` is.
`penalty = (targets, λ, groups)` adds the gradient of a center penalty
([`_frechet_center_penalty_seed`](@ref)), not its value.
"""
function _fg_factorized_frechet!(
        F, G_ibz, obj::Frechet, M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint{T},
        ws::IBZFactorizedWorkspace{T}, start::Union{Nothing, AbstractVector{<:Vec3}} = nothing;
        solve_centers::Function, penalty = nothing,
    ) where {T}
    _factorized_diagonals!(G_ibz !== nothing, M_ibz, sc, ws)
    ks = sc.neighbor_stars.kstencil
    z = _zone_average_diagonals(ws)
    r = solve_centers(z, something(start, _frechet_start(obj, ks, z)))
    if G_ibz !== nothing
        nk = n_kpoints_fbz(sc)
        K = _frechet_seed(ks, r, nk)
        penalty === nothing || (K .+= _frechet_center_penalty_seed(ks, z, r, penalty, nk))
        _factorized_diagonal_grad!(G_ibz, K, sc, ws)
    end
    F === nothing && return nothing, z, r
    return sum(_omega_frechet_wf(ks, z, r)), z, r
end

"""
    spread_ibz(M_ibz, U_ibz, sc) -> Spread

The full-mesh MV spread of the covariant IBZ gauge `U_ibz`, evaluated on the
IBZ: the value sweep of [`_fg_factorized_core!`](@ref) followed by the
decomposition of `_omega!` (src/spread.jl). The full-mesh overlaps
`M̃^{(kf,bf)} = phase · 𝒦_f[L† M̃_i R]` have the Frobenius norm of their IBZ
source `M̃_i`, since the expansion matrices `L`, `R` are unitary and `|phase| = 1`; so
ΩI and the off-diagonal sum come from the IBZ `M̃`, and the diagonal parts
from the reconstructed diagonals `t_n^{(kf,bf)}` of the sweep.
"""
function spread_ibz(
        M_ibz::AbstractArray{<:Complex, 4}, U_ibz::AbstractArray{<:Complex, 3},
        sc::SymmetryConstraint{T}; guiding_centers = nothing,
    ) where {T}
    nb, nw, nki, nkf, nbv = n_bands(sc), n_wannier(sc), n_kpoints(sc), n_kpoints_fbz(sc), n_bvectors(sc)
    (; fbz2ibz) = sc.kpoint_stars
    (; ibi_of) = sc.neighbor_stars
    bvecs = sc.neighbor_stars.kstencil.bvectors
    # the masks only shape the gradient layout, not the value
    ws = IBZFactorizedWorkspace(falses(nb, nki), sc)
    ws.guiding_centers .= _guiding_centers_vector(_check_guiding_centers(guiding_centers), nw, T)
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
