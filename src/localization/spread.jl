using LinearAlgebra

export spread, center

# -----------------------------------------------------------------------------
# Gradient convention
#
# Internally, every spread-related gradient follows the physics convention
#     df(x) = 2 Re⟨∇f, dx⟩
# i.e. `_omega_grad!` and `_omega_updn_grad` both return ∇f *in this convention*
# (hence the explicit factor of 2 and the factor of 4 inside `_omega_grad!`).
#
# That is a statement about the *derivation*, not about a mismatch to correct:
# the explicit factors of 2 and 4 inside `_omega_grad!` are exactly what make the
# emitted gradient the true derivative of the spread in the real-inner-product
# convention Optim.jl / NLSolversBase.jl consume. No rescaling is applied — or
# needed — at the solver boundary, and the finite-difference gradient checks in
# the test suite verify precisely that (analytic == FD, elementwise).
# -----------------------------------------------------------------------------

"""
    imaglog_guided(z, θ)

Branch-stable `Im log z`: evaluates `imaglog(z⋅cis(θ)) − θ`, i.e. picks the
branch of the logarithm closest to `−θ`. With `θ = b ⋅ r_guide` (guiding
centers, as in wannier90) the phases stay continuous across iterations even
when a diagonal overlap approaches the negative real axis. `θ = 0` reproduces
the principal branch.
"""
imaglog_guided(z::Complex, θ::Real) = imaglog(z * cis(θ)) - θ

"""
Threshold of the vanishing-overlap stop of [`OptimLBFGS`](@ref) for the
diagonal overlaps `⟨u_n(k)|u_n(k+b)⟩`. The phase term `Im ln M_nn` of the
discretized spread is undefined where `M_nn = 0` and jumps across it, so the
spread is discontinuous there and its gradient grows like `1/|M_nn|`. A smooth
gauge keeps these overlaps of order one; a Gaussian Wannier function of
spread `ω` has `|M_nn| = exp(−b²ω/6)`, which reaches `10⁻³` only at
`ω ≈ 41/b²` (hundreds of Å² on typical meshes).
An optimization that drives an overlap below it approaches a vanishing
overlap: the mesh is too coarse for these Wannier functions, or the
(constrained) target cannot be realized by a smooth gauge.
"""
const DIAGONAL_OVERLAP_TOL = 1.0e-3

abstract type AbstractSpread end

"""
    struct Spread

The Marzari-Vanderbilt (MV) spread functional.

From MV:
- ``\\Omega = \\sum_n \\langle r^2 \\rangle_n - | \\langle r \\rangle_n |^2``
- ``\\langle r \\rangle_n = -\\frac{1}{N} \\sum_{\\bm{k},\\bm{b}} w_{\\bm{b}} \\bm{b}
    \\Im \\log M_{nn}^{\\bm{k},\\bm{b}}``
- ``\\langle r^2 \\rangle_n = \\frac{1}{N} \\sum_{\\bm{k},\\bm{b}} w_{\\bm{b}} \\bm{b}
    \\left[ \\left( 1 - | M_{nn}^{\\bm{k},\\bm{b}} |^2 \\right) +
    \\left( \\Im \\log M_{nn}^{\\bm{k},\\bm{b}} \\right)^2 \\right]``

# Fields
$(FIELDS)
"""
struct Spread{T <: Real} <: AbstractSpread
    """total spread, unit Å², `Ω = ΩI + Ωtilde`"""
    Ω::T

    """gauge-invariant part, unit Å²"""
    ΩI::T

    """off-diagonal part, unit Å²"""
    ΩOD::T

    """diagonal part, unit Å²"""
    ΩD::T

    # Spelled `tilde` rather than the combining character U+0303 (Ω̃), which is
    # neither typeable nor greppable; the remaining Greek names are the MV
    # paper's own notation (anchor rule).
    """`Ωtilde = ΩOD + ΩD`, unit Å²"""
    Ωtilde::T

    """Ω of each WF, unit Å², length-`n_wann` vector"""
    ω::Vector{T}

    """WF centers, Cartesian coordinates, unit Å, length-`n_wann` vector of
    `Vec3`"""
    r::Vector{Vec3{T}}
end

"""
    $(TYPEDEF)

The breakdown of a [`ConstrainedCenters`](@ref) objective, the result of
[`evaluate`](@ref): that of its objective, the center penalty
``\\Omega_c = \\lambda \\sum_n |\\mathbf{r}_n - \\mathbf{t}_n|^2`` and their sum.

# Fields
$(FIELDS)
"""
struct ConstrainedCentersSpread{T <: Real, S <: AbstractSpread} <: AbstractSpread
    """breakdown of the constrained objective, e.g. a [`Spread`](@ref)"""
    spread::S

    """center penalty, unit Å²"""
    Ωc::T

    """penalty of each WF, unit Å², length-`n_wann` vector"""
    ωc::Vector{T}

    """total `Ωtotal = Ω + Ωc`, unit Å², with `Ω` the value of the objective"""
    Ωtotal::T
end

center_penalty(r0, λ) = (r, n) -> (r - λ * (r - r0[n]))

"""The value of the objective a breakdown reports, the first progress column."""
_objective_value(Ω::AbstractSpread) = Ω.Ω
_objective_value(Ω::ConstrainedCentersSpread) = Ω.Ωtotal

function _omega!(
        r::Vector{<:Vec3{FT}},
        kneighbors::KpointNeighbors{FT},
        M,
        Mt::AbstractArray{<:Complex, 4},
        MU::AbstractArray{<:Complex, 4};
        guide::AbstractVector{<:Vec3} = zeros(Vec3{FT}, length(r)),
    ) where {FT <: Real}
    rg = guide

    nw = length(r)
    nk = size(Mt, 4)
    n_bvecs = size(Mt, 3)

    # the b-vectors are the same at every kpoint (see the note on kpoint
    # coordinate precision in the `KSpaceStencil` docstring)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights

    # Threaded over kpoints with one partial per kpoint, summed in kpoint order
    # on this task, so that the result does not depend on the thread count
    # (`_foreach_chunk`).
    chunks = _kpoint_chunks(nk)
    r_k = zeros(eltype(r), nw, nk)
    r²_k = zeros(FT, nw, nk)
    ΩI_k = zeros(FT, nk)
    ΩOD_k = zeros(FT, nk)
    ΩD_k = zeros(FT, nk)

    _foreach_chunk(chunks) do _, ks
        @inbounds for ik in ks, ib in 1:n_bvecs
            Mtkb = view(Mt, :, :, ib, ik)
            b = bvecs[ib]

            wᵇ = wb[ib]
            wb_b = wᵇ * b

            ts = zero(FT)
            ts2 = zero(FT)
            for i in axes(Mtkb, 2)
                for j in axes(Mtkb, 1)
                    nt = Mtkb[j, i]
                    a2 = abs2(nt)
                    ts += a2

                    if i == j
                        imlogN = imaglog_guided(nt, b ⋅ rg[i])

                        r_k[i, ik] -= imlogN * wb_b
                        r²_k[i, ik] += wᵇ * (1 - a2 + imlogN^2)
                    else
                        ts2 += a2
                    end
                end
            end

            ΩI_k[ik] += wᵇ * (nw - ts)
            ΩOD_k[ik] += wᵇ * ts2
        end
    end

    # in place: the caller's workspace keeps the true centers (they seed the
    # Im-log branch guides of the next evaluation)
    fill!(r, zero(eltype(r)))
    r² = zeros(FT, nw)
    for ik in 1:nk, n in 1:nw
        r[n] += r_k[n, ik]
        r²[n] += r²_k[n, ik]
    end
    r .= r ./ nk
    r² ./= nk
    ΩI = sum(ΩI_k) / nk
    ΩOD = sum(ΩOD_k) / nk

    _foreach_chunk(chunks) do _, ks
        @inbounds for ik in ks, ib in 1:n_bvecs
            Mtkb = view(Mt, :, :, ib, ik)
            b = bvecs[ib]
            wᵇ = wb[ib]

            for n in 1:nw
                ΩD_k[ik] += wᵇ * (-imaglog_guided(Mtkb[n, n], b ⋅ rg[n]) - b' * r[n])^2
            end
        end
    end

    ΩD = sum(ΩD_k) / nk
    Ωtilde = ΩOD + ΩD
    ω = r² - map(x -> sum(abs.(x .^ 2)), r)
    Ω = ΩI + Ωtilde

    return Spread(Ω, ΩI, ΩOD, ΩD, Ωtilde, ω, r)
end

function _omega!(kneighbors::KpointNeighbors{FT}, M, ws::FullMeshWorkspace) where {FT <: Real}
    return _omega!(ws.r, kneighbors, M, ws.Mt, ws.MU; guide = ws.guiding_centers)
end

"""
    spread(model, [U]; guiding_centers = nothing)
    spread(kneighbors, M, U; guiding_centers = nothing)

Compute WF spread for a [`Model`](@ref), potentially for a given gauge `U`, or by explicitely giving
`kneighbors` and `M`; for a model these are `model.kneighbors` and `model.overlaps`.
`guiding_centers` fixes the branches of the center term as the objective
does, see [`guiding_centers`](@ref): pass the objective's guides to evaluate
the same functional the optimizer minimized.
"""
spread(model::Model; guiding_centers = nothing) = spread(model, model.gauges; guiding_centers)
spread(model::Model, gauges; guiding_centers = nothing) =
    spread(model.kneighbors, model.overlaps, gauges; guiding_centers)

function spread(
        kneighbors::KpointNeighbors, M::AbstractArray{<:Complex, 4}, U::AbstractArray{<:Complex, 3};
        guiding_centers = nothing,
    )
    n_kpts = size(M, 4)
    n_bvecs = size(M, 3)
    n_bands = size(U, 1)
    n_wann = size(U, 2)
    FT = real(eltype(M))
    MU, Mt = _alloc_mu_mt_packed(FT, n_kpts, n_bvecs, n_bands, n_wann)
    r = zeros(Vec3{FT}, n_wann)
    guide = _guiding_centers_vector(_check_guiding_centers(guiding_centers), n_wann, FT)

    compute_MU_Mt!(MU, Mt, kneighbors, M, U)
    return _omega!(r, kneighbors, M, Mt, MU; guide)
end

function Base.show(io::IO, ::MIME"text/plain", Ω::Spread)
    fmt = CrystalBase._fmt_aligned
    header = ["center [rx, ry, rz] (Å)", "spread (Å²)"]
    columns = [fmt_vec3_column(Ω.r), fmt(Ω.ω)]
    show_indexed_table(io, header, columns; index_header = "WF")
    println(io, "Sum spread: Ω = ΩI + Ω̃, Ω̃ = ΩOD + ΩD")
    labels = ["ΩI", "Ω̃", "ΩOD", "ΩD", "Ω"]
    values = [Ω.ΩI, Ω.Ωtilde, Ω.ΩOD, Ω.ΩD, Ω.Ω]
    return show_labelled_values(io, labels, values)
end

function Base.show(io::IO, ::MIME"text/plain", Ω::ConstrainedCentersSpread)
    fmt = CrystalBase._fmt_aligned
    inner = Ω.spread
    header = ["center [rx, ry, rz] (Å)", "spread (Å²)", "ωc (Å²)", "ω + ωc (Å²)"]
    columns = [fmt_vec3_column(inner.r), fmt(inner.ω), fmt(Ω.ωc), fmt(inner.ω .+ Ω.ωc)]
    show_indexed_table(io, header, columns; index_header = "WF")
    println(io, "Sum spread: Ωtotal = Ω + Ωc")
    return show_labelled_values(io, ["Ωtotal", "Ωc", "Ω"], [Ω.Ωtotal, Ω.Ωc, _objective_value(inner)])
end

_omega_grad!(kneighbors, M, ws::FullMeshWorkspace) = _omega_grad!((r, _) -> r, kneighbors, M, ws)

"""Gradient with an externally-provided buffer `G`; leaves `ws.GU` untouched."""
_omega_grad!(G::AbstractArray{<:Complex, 3}, kneighbors, M, ws::FullMeshWorkspace) =
    _omega_grad!((r, _) -> r, G, ws.r, kneighbors, M, ws.Mt, ws.MU; rg = ws.guiding_centers)

_omega_grad!(penalty::Function, G::AbstractArray{<:Complex, 3}, kneighbors, M, ws::FullMeshWorkspace) =
    _omega_grad!(penalty, G, ws.r, kneighbors, M, ws.Mt, ws.MU; rg = ws.guiding_centers)

function _omega_grad!(
        penalty::Function,
        G::AbstractArray{<:Complex, 3},
        r,
        kneighbors,
        M,
        Mt::AbstractArray{<:Complex, 4},
        MU::AbstractArray{<:Complex, 4};
        rg::AbstractVector{<:Vec3} = zeros(eltype(r), length(r)),
    )
    n_bands, n_wann, n_kpts = size(G)
    n_bvecs = size(Mt, 3)

    center!(r, kneighbors, Mt; guide = rg)

    # the b-vectors are the same at every kpoint (see the note on kpoint
    # coordinate precision in the `KSpaceStencil` docstring)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights

    # each kpoint writes only its own G(k): threaded with no reduction
    _foreach_chunk(_kpoint_chunks(n_kpts)) do _, ks
        @inbounds for ik in ks
            Gk = view(G, :, :, ik)
            fill!(Gk, 0)
            for ib in 1:n_bvecs
                MUkb = view(MU, :, :, ib, ik)
                Mtkb = view(Mt, :, :, ib, ik)
                b = bvecs[ib]
                w4 = 4 * wb[ib]
                for n in 1:n_wann
                    t = Mtkb[n, n]
                    q = imaglog_guided(t, b ⋅ rg[n]) + penalty(r[n], n) ⋅ b
                    # c = −i q / t − conj(t), the conjugate of the bracket −t + i q / conj(t)
                    # of SM Lemma "Local overlap-space gradient" (∂Ω/∂conj(M̃) there,
                    # conjugated here because `G` is dΩ/dU*).
                    c = -im * q / t - conj(t)
                    # the phase term −i q / t is undefined where the diagonal overlap
                    # vanishes exactly (e.g. an s-orbital projection of a band-inverted
                    # manifold): the spread is not differentiable there, so refuse
                    # instead of propagating NaN. Small but nonzero overlaps are kept:
                    # the gradient then matches the value, and `OptimLBFGS` stops or
                    # backtracks before they vanish (see `DIAGONAL_OVERLAP_TOL`).
                    isfinite(c) || throw(
                        DomainError(
                            abs(t),
                            "spread gradient: the diagonal overlap ⟨u_$n(k)|u_$n(k+b)⟩ vanishes at kpoint $ik, \
                            b-vector $ib; the spread is not differentiable in this gauge. Start the localization \
                            from a gauge whose diagonal overlaps do not vanish (a projection onto orbitals that \
                            overlap every band, a perturbed projection, or parallel transport)."
                        )
                    )
                    for m in 1:n_bands
                        Gk[m, n] += w4 * (MUkb[m, n] * c)
                    end
                end
            end
            Gk ./= n_kpts
        end
    end

    return G
end

function _omega_grad!(penalty::Function, kneighbors, M, ws::FullMeshWorkspace{T}) where {T}
    return _omega_grad!(penalty, ws.GU, ws.r, kneighbors, M, ws.Mt, ws.MU; rg = ws.guiding_centers)
end

"""
    _omega_grad(kneighbors, M, U, r)

Compute gradient of WF spread.

Size of output `dΩ/dU` = `n_bands * n_wann * n_kpts`.

# Arguments
- `kneighbors`: the kpoints and their b-vector neighbors, see [`KpointNeighbors`](@ref)
- `M`: `n_bands * n_bands * * n_bvecs * n_kpts` overlap array
- `U`: `n_wann * n_wann * n_kpts` array
- `r`: `3 * n_wann`, the current WF centers in cartesian coordinates
"""
function _omega_grad(penalty::Function, kneighbors::KpointNeighbors, M::AbstractArray{<:Complex, 4}, U::AbstractArray{<:Complex, 3})
    n_kpts = size(M, 4)
    n_bvecs = size(M, 3)
    n_bands = size(U, 1)
    n_wann = size(U, 2)
    FT = real(eltype(M))
    MU, Mt = _alloc_mu_mt_packed(FT, n_kpts, n_bvecs, n_bands, n_wann)
    r = zeros(Vec3{FT}, n_wann)
    G = zeros(Complex{FT}, n_bands, n_wann, n_kpts)

    compute_MU_Mt!(MU, Mt, kneighbors, M, U)
    return _omega_grad!(penalty, G, r, kneighbors, M, Mt, MU)
end
_omega_grad(kneighbors::KpointNeighbors, M, U) = _omega_grad((r, _) -> r, kneighbors, M, U)

"""
    center(kneighbors, M, U; fractional = false)

Compute the WF centers ``\\bar{\\mathbf{r}}_n = ⟨w_n|\\mathbf{r}|w_n⟩`` from the
overlaps, by the finite-difference formula of Marzari and Vanderbilt. They are
in Cartesian coordinates (Å), or in fractional coordinates of the real lattice
with `fractional = true`.

# Arguments
- `kneighbors`: the kpoints and their b-vector neighbors, see [`KpointNeighbors`](@ref)
- `M`: `n_bands * n_bands * * n_bvecs * n_kpts` overlap array
- `U`: `n_wann * n_wann * n_kpts` array
"""
function center(
        kneighbors::KpointNeighbors, M::AbstractArray{<:Complex, 4}, U::AbstractArray{<:Complex, 3};
        fractional::Bool = false,
    )
    n_kpts = size(M, 4)
    n_bvecs = size(M, 3)
    n_bands = size(U, 1)
    n_wann = size(U, 2)
    FT = real(eltype(M))
    MU, Mt = _alloc_mu_mt_packed(FT, n_kpts, n_bvecs, n_bands, n_wann)
    r = zeros(Vec3{FT}, n_wann)

    compute_MU_Mt!(MU, Mt, kneighbors, M, U)
    center!(r, kneighbors, Mt)
    fractional || return r
    inverse_lattice = inv(real_lattice(kneighbors))
    return [inverse_lattice * c for c in r]
end

function center!(
        r::Vector{<:Vec3}, kneighbors, Mt::AbstractArray{<:Complex, 4};
        guide::AbstractVector{<:Vec3} = zeros(eltype(r), length(r)),
    )
    rg = guide
    n_wann = length(r)

    # the b-vectors are the same at every kpoint (see the note on kpoint
    # coordinate precision in the `KSpaceStencil` docstring)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights

    nk = size(Mt, 4)
    nb = size(Mt, 3)

    # one partial per kpoint, summed in kpoint order on this task: the result
    # does not depend on the thread count
    r_k = zeros(eltype(r), n_wann, nk)
    _foreach_chunk(_kpoint_chunks(nk)) do _, ks
        @inbounds for ik in ks, ib in 1:nb
            Mtkb = view(Mt, :, :, ib, ik)
            b = bvecs[ib]
            w = wb[ib]

            for n in 1:n_wann
                fac = w * imaglog_guided(Mtkb[n, n], b ⋅ rg[n])
                r_k[n, ik] -= b * fac
            end
        end
    end

    fill!(r, zero(eltype(r)))
    for ik in 1:nk, n in 1:n_wann
        r[n] += r_k[n, ik]
    end
    r ./= nk

    return r
end

"""
    center(model; fractional = false)

Compute the WF centers of the gauge stored in `model`, in Cartesian
coordinates (Å) or, with `fractional = true`, in fractional coordinates of the
real lattice. See [`center(kneighbors, M, U)`](@ref center).
"""
center(model::Model; fractional::Bool = false) =
    center(model.kneighbors, model.overlaps, model.gauges; fractional)

"""
    center(model, U; fractional = false)

Compute the WF centers of `model` in the gauge `U`, in Cartesian coordinates
(Å) or, with `fractional = true`, in fractional coordinates of the real
lattice.

# Arguments
- `model`: the `Model`
- `U`: `n_bands × n_wann × n_kpts` array
"""
function center(model::Model, U::AbstractArray{<:Complex, 3}; fractional::Bool = false)
    return center(model.kneighbors, model.overlaps, U; fractional)
end

"""
    position_operator(kneighbors, M, U)

Compute WF postion operator matrix in reciprocal space.

# Arguments
- `kneighbors`: the kpoints and their b-vector neighbors, see [`KpointNeighbors`](@ref)
- `M`: `n_bands * n_bands * * n_bvecs * n_kpts` overlap array
- `U`: `n_wann * n_wann * n_kpts` array
"""
@views function position_operator(
        kneighbors::KpointNeighbors{FT},
        M::AbstractArray{Complex{FT}, 4},
        U::AbstractArray{Complex{FT}, 3},
    ) where {FT <: Real}
    n_bands = size(U, 1)
    n_wann = size(U, 2)
    n_kpts = size(U, 3)
    n_bvecs = size(M, 3)

    kpb_k = kneighbors.kpb_k
    # the b-vectors are the same at every kpoint (see the note on kpoint
    # coordinate precision in the `KSpaceStencil` docstring)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights

    # along x, y, z directions
    R = zeros(Vec3{Complex{FT}}, n_wann, n_wann)

    Mtkb = zeros(Complex{FT}, n_wann, n_wann)

    for ik in 1:n_kpts
        for ib in 1:n_bvecs
            ikpb = kpb_k[ib, ik]

            Mtkb .= view(U, :, :, ik)' * M[:, :, ib, ik] * view(U, :, :, ikpb)
            b = bvecs[ib]

            wᵇ = wb[ib]

            for m in 1:n_wann
                for n in 1:n_wann
                    R[m, n] += wᵇ * Mtkb[m, n] * b

                    if m == n
                        R[m, n] -= wᵇ * b
                    end
                end
            end
        end
    end

    R /= -im * n_kpts

    return R
end

"""
    position_operator(model)

Compute WF postion operator matrix in reciprocal space for `Model`.
"""
position_operator(model::Model) = position_operator(model.kneighbors, model.overlaps, model.gauges)

"""
    position_operator(model, U)

Compute WF postion operator matrix in reciprocal space for `Model` with given `U` gauge.

# Arguments
- `model`: the `Model`
- `U`: `n_bands × n_wann × n_kpts` array
"""
function position_operator(model::Model, U::AbstractArray{<:Complex, 3})
    return position_operator(model.kneighbors, model.overlaps, U)
end

"""
    _omega_local(kneighbors, M, U)

Local part of the contribution to `r^2`.

# Arguments
- `kneighbors`: the kpoints and their b-vector neighbors, see [`KpointNeighbors`](@ref)
- `M`: `n_bands * n_bands * n_bvecs * n_kpts` overlap array
- `U`: `n_bands × n_wann × n_kpts` array
"""
function _omega_local(
        kneighbors::KpointNeighbors{FT},
        M::AbstractArray{Complex{FT}, 4},
        U::AbstractArray{Complex{FT}, 3},
    ) where {FT <: Real}
    n_bands = size(U, 1)
    n_wann = size(U, 2)
    n_kpts = size(U, 3)
    n_bvecs = size(M, 3)

    kpb_k = kneighbors.kpb_k
    wb = kneighbors.kstencil.bweights

    loc = zeros(FT, n_kpts)

    Mtkb = zeros(Complex{FT}, n_wann, n_wann)

    for ik in 1:n_kpts
        for ib in 1:n_bvecs
            ikpb = kpb_k[ib, ik]
            Mtkb .= view(U, :, :, ik)' * M[:, :, ib, ik] * view(U, :, :, ikpb)

            for n in 1:n_wann
                loc[ik] += wb[ib] * (1 - abs(Mtkb[n, n])^2 + imaglog(Mtkb[n, n])^2)
            end
        end
    end

    return loc
end

# ---- MU = M·U and Mt = U†·MU, shared by every spread kernel -------------
function compute_MU_Mt!(
        MU::AbstractArray{<:Number, 4},
        Mt::AbstractArray{<:Number, 4},
        kneighbors,
        M::AbstractArray{<:Number, 4},
        U::AbstractArray{<:Number, 3},
    )
    kpb_k = kneighbors.kpb_k
    n_bvecs = size(kpb_k, 1)

    # each kpoint writes only its own links
    _foreach_chunk(_kpoint_chunks(size(U, 3))) do _, ks
        @inbounds for ik in ks
            Uk = view(U, :, :, ik)
            for ib in 1:n_bvecs
                ikpb = kpb_k[ib, ik]
                Ukpb = view(U, :, :, ikpb)
                MUkb = view(MU, :, :, ib, ik)
                Mtkb = view(Mt, :, :, ib, ik)
                mul!(MUkb, view(M, :, :, ib, ik), Ukpb)
                mul!(Mtkb, Uk', MUkb)
            end
        end
    end
    return MU, Mt
end

function compute_MU_Mt!(workspace, kneighbors, M, U)
    return compute_MU_Mt!(workspace.MU, workspace.Mt, kneighbors, M, U)
end
