using LinearAlgebra

export spread, center

# -----------------------------------------------------------------------------
# Gradient convention
#
# Internally, every spread-related gradient follows the physics convention
#     df(x) = 2 Re⟨∇f, dx⟩
# i.e. `omega_grad!` and `omega_updn_grad` both return ∇f *in this convention*
# (hence the explicit factor of 2 and the factor of 4 inside `omega_grad!`).
#
# That is a statement about the *derivation*, not about a mismatch to correct:
# the explicit factors of 2 and 4 inside `omega_grad!` are exactly what make the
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

The last four fields are the optional center-penalty terms, the additional
variables of the penalty term; they are `nothing` when no center penalty is
applied.

# Fields
$(FIELDS)
"""
struct Spread{T <: Real, C <: Union{Nothing, T}, V <: Union{Nothing, Vector{T}}} <: AbstractSpread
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

    """center penalty, unit Å²; `nothing` when no center penalty is applied"""
    Ωc::C

    """total spread `Ωt = Ω + Ωc`; `nothing` when no center penalty is
    applied"""
    Ωt::C

    """penalty of each WF, unit Å², length-`n_wann` vector; `nothing` when no
    center penalty is applied"""
    ωc::V

    """total spread of each WF, `ωt = ω + ωc`, unit Å², length-`n_wann`
    vector; `nothing` when no center penalty is applied"""
    ωt::V
end

function Spread(
        Ω::T, ΩI::T, ΩOD::T, ΩD::T, Ωtilde::T, ω::Vector{T}, r::Vector{Vec3{T}}
    ) where {T <: Real}
    return Spread{T, Nothing, Nothing}(Ω, ΩI, ΩOD, ΩD, Ωtilde, ω, r, nothing, nothing, nothing, nothing)
end

has_center_penalty(Ω::Spread) = Ω.Ωc !== nothing

"""
    Workspace

Preallocated scratch of one localization run: what `allocate_workspace`
returns and a [`Problem`](@ref) carries. Each subtype owns the buffers of one
`(model, objective, layout, evaluation)` combination, sized once at
construction and reused across optimizer iterations. Its first type parameter
is the floating-point type of those buffers.
"""
abstract type Workspace end

# One line: the concrete type, its real float type, and the memory it holds.
# Every workspace owns its buffers (none points back into the model), so
# `summarysize` counts exactly the scratch of the run.
function Base.show(io::IO, ws::Workspace)
    T = real(typeof(ws).parameters[1])
    return print(io, nameof(typeof(ws)), "{", T, "} (", Base.format_bytes(Base.summarysize(ws)), ")")
end

"""
The [`Workspace`](@ref) of a plain `Model`: dense spread/gradient buffers over
every kpoint of the mesh.

`GU` holds the gradient in canonical gauge coordinates, `dΩ/dU*`. It is sized
`(n_bands, n_wannier, n_kpoints)` at construction and never reassigned;
sub-functions that need their own gradient accumulator allocate a separate
buffer and pass it explicitly.

# Fields
$(FIELDS)
"""
struct FullMeshWorkspace{T} <: Workspace
    """dense `X` factor of the [`XYLayout`](@ref) gauge assembly,
    `n_wannier × n_wannier × n_kpoints`"""
    X::Array{Complex{T}, 3}

    """dense `Y` factor of the [`XYLayout`](@ref) gauge assembly,
    `n_bands × n_wannier × n_kpoints`. Gauge-assembly scratch only;
    `XYLayout` stores just Y's active blocks in `x`."""
    Y::Array{Complex{T}, 3}

    """compact `(X, Y)` storage of the `XYLayout` parameters at every kpoint,
    built from the frozen and included masks"""
    xy::_XYStructure

    """canonical gauge assembled from the optimizer parameters,
    `n_bands × n_wannier × n_kpoints`"""
    U::Array{Complex{T}, 3}

    """gradient in canonical coordinates, `dΩ/dU*`,
    `n_bands × n_wannier × n_kpoints`"""
    GU::Array{Complex{T}, 3}

    """WF centers of the last evaluated gauge, Cartesian coordinates in Å,
    length-`n_wannier` vector"""
    r::Vector{Vec3{T}}

    """fixed guiding centers for the Im-log branch choice (see
    `imaglog_guided`); zeros = principal branch (the default). Set them
    explicitly (e.g. to the trial-orbital centers) when WFs sit far from
    the origin — like wannier90's `guiding_centres`, they are constants of
    the run, NOT updated from the current iterate (a self-updating guide
    would make the objective history-dependent)."""
    guiding_centers::Vector{Vec3{T}}

    """`Mt` = M̃ = U(k)†·M·U(k+b), the Wannier-gauge overlaps,
    `n_wannier × n_wannier × n_bvectors × n_kpoints`"""
    Mt::Array{Complex{T}, 4}

    """`MU` = M·U(k+b), the product shared by the spread kernels and `Mt`,
    `n_bands × n_wannier × n_bvectors × n_kpoints`"""
    MU::Array{Complex{T}, 4}
end

"""
Smallest modulus of the diagonal overlaps `⟨u_n(k)|u_n(k+b)⟩` of the gauge last
evaluated in the workspace, read from the kernels' own bookkeeping; used by the
vanishing-overlap stop of [`OptimLBFGS`](@ref). Workspaces without that
bookkeeping report `Inf` (no vanishing overlap known).
"""
_smallest_diagonal_overlap(ws) = Inf
function _smallest_diagonal_overlap(ws::FullMeshWorkspace)
    Mt = ws.Mt
    smallest = Inf
    @inbounds for ik in axes(Mt, 4), ib in axes(Mt, 3), n in 1:min(size(Mt, 1), size(Mt, 2))
        smallest = min(smallest, abs(Mt[n, n, ib, ik]))
    end
    return smallest
end

function FullMeshWorkspace(
        kneighbors::KpointNeighbors{FT}, M::AbstractArray{<:Complex, 4},
        U::AbstractArray{<:Complex, 3},
        frozen::AbstractMatrix{Bool} = falses(size(U, 1), size(U, 3)),
        included::AbstractMatrix{Bool} = trues(size(frozen)),
    ) where {FT}
    n_kpts = size(M, 4)
    n_bands = size(M, 1)
    n_wann = size(U, 2)
    n_bvecs = size(M, 3)

    X = zeros(Complex{FT}, n_wann, n_wann, n_kpts)
    Y = zeros(Complex{FT}, n_bands, n_wann, n_kpts)
    xy = _xy_structure(frozen, n_wann, included)
    _initialize_compact_y!(Y, xy)
    Ucopy = zeros(Complex{FT}, n_bands, n_wann, n_kpts)
    GU = zeros(Complex{FT}, n_bands, n_wann, n_kpts)
    r = zeros(Vec3{FT}, n_wann)

    MU = zeros(Complex{FT}, n_bands, n_wann, n_bvecs, n_kpts)
    Mt = zeros(Complex{FT}, n_wann, n_wann, n_bvecs, n_kpts)

    return FullMeshWorkspace(X, Y, xy, Ucopy, GU, r, zeros(Vec3{FT}, n_wann), Mt, MU)
end

FullMeshWorkspace(model::Model) = FullMeshWorkspace(
    model.kneighbors, model.overlaps, model.gauges, model.frozen_states, model.included_states
)

n_bands(w::FullMeshWorkspace) = size(w.GU, 1)
n_wannier(w::FullMeshWorkspace) = size(w.GU, 2)
n_kpoints(w::FullMeshWorkspace) = size(w.GU, 3)

function _alloc_mu_mt_packed(::Type{FT}, n_kpts, n_bvecs, n_bands, n_wann) where {FT}
    MU = zeros(Complex{FT}, n_bands, n_wann, n_bvecs, n_kpts)
    Mt = zeros(Complex{FT}, n_wann, n_wann, n_bvecs, n_kpts)
    return MU, Mt
end

center_penalty(r0, λ) = (r, n) -> (r - λ * (r - r0[n]))

"""
    omega_center(Ω::Spread; r0, λ)

Add the WF-center penalty `ωc = λ |r - r0|²` to the spread `Ω`; the public
entry point is `spread(model, CenteredVariance(r0, λ), U)`.
"""
function omega_center(Ω::Spread; r0::Vector{Vec3{T}}, λ::T) where {T <: Real}
    ωc = λ .* map(i -> (t = Ω.r[i] - r0[i]; sum(t .^ 2)), 1:length(r0))
    ωt = Ω.ω + ωc
    Ωc = sum(ωc)
    Ωt = Ω.Ω + Ωc
    return Spread(Ω.Ω, Ω.ΩI, Ω.ΩOD, Ω.ΩD, Ω.Ωtilde, Ω.ω, Ω.r, Ωc, Ωt, ωc, ωt)
end

function omega!(
        r::Vector{<:Vec3{FT}},
        kneighbors::KpointNeighbors{FT},
        M,
        Mt::AbstractArray{<:Complex, 4},
        MU::AbstractArray{<:Complex, 4};
        guide::AbstractVector{<:Vec3} = zeros(Vec3{FT}, length(r)),
    ) where {FT <: Real}
    rg = guide
    fill!(r, zero(eltype(r)))

    nw = length(r)
    nk = size(Mt, 4)
    n_bvecs = size(Mt, 3)

    # the b-vectors are the same at every kpoint (see the note on kpoint
    # coordinate precision in the `KSpaceStencil` docstring)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights

    r² = zeros(FT, nw)

    ΩI::FT = 0.0
    ΩOD::FT = 0.0
    ΩD::FT = 0.0

    @inbounds for ik in 1:nk
        for ib in 1:n_bvecs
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

                        r[i] -= imlogN * wb_b
                        r²[i] += wᵇ * (1 - a2 + imlogN^2)
                    else
                        ts2 += a2
                    end
                end
            end

            ΩI += wᵇ * (nw - ts)
            ΩOD += wᵇ * ts2
        end
    end

    # in place: the caller's workspace keeps the true centers (they seed the
    # Im-log branch guides of the next evaluation)
    r .= r ./ nk
    r² /= nk
    ΩI /= nk
    ΩOD /= nk

    @inbounds for ik in 1:nk
        for ib in 1:n_bvecs
            Mtkb = view(Mt, :, :, ib, ik)
            b = bvecs[ib]
            wᵇ = wb[ib]

            for n in 1:nw
                ΩD += wᵇ * (-imaglog_guided(Mtkb[n, n], b ⋅ rg[n]) - b' * r[n])^2
            end
        end
    end

    ΩD /= nk
    Ωtilde = ΩOD + ΩD
    ω = r² - map(x -> sum(abs.(x .^ 2)), r)
    Ω = ΩI + Ωtilde

    return Spread(Ω, ΩI, ΩOD, ΩD, Ωtilde, ω, r)
end

function omega!(kneighbors::KpointNeighbors{FT}, M, ws::FullMeshWorkspace) where {FT <: Real}
    return omega!(ws.r, kneighbors, M, ws.Mt, ws.MU; guide = ws.guiding_centers)
end

"""
    spread(model, [U])
    spread(kneighbors, M, U)

Compute WF spread for a [`Model`](@ref), potentially for a given gauge `U`, or by explicitely giving
`kneighbors` and `M`; for a model these are `model.kneighbors` and `model.overlaps`.
"""
spread(model::Model) = spread(model, model.gauges)
spread(model::Model, gauges) = spread(model.kneighbors, model.overlaps, gauges)

function spread(kneighbors::KpointNeighbors, M::AbstractArray{<:Complex, 4}, U::AbstractArray{<:Complex, 3})
    n_kpts = size(M, 4)
    n_bvecs = size(M, 3)
    n_bands = size(U, 1)
    n_wann = size(U, 2)
    FT = real(eltype(M))
    MU, Mt = _alloc_mu_mt_packed(FT, n_kpts, n_bvecs, n_bands, n_wann)
    r = zeros(Vec3{FT}, n_wann)

    compute_MU_Mt!(MU, Mt, kneighbors, M, U)
    return omega!(r, kneighbors, M, Mt, MU)
end

function Base.show(io::IO, ::MIME"text/plain", Ω::Spread)
    fmt = CrystalBase._fmt_aligned
    header = ["center [rx, ry, rz] (Å)", "spread (Å²)"]
    columns = [fmt_vec3_column(Ω.r), fmt(Ω.ω)]
    if has_center_penalty(Ω)
        push!(header, "ωc (Å²)", "ωt (Å²)")
        push!(columns, fmt(Ω.ωc), fmt(Ω.ωt))
    end
    show_indexed_table(io, header, columns; index_header = "WF")

    if has_center_penalty(Ω)
        println(io, "Sum spread: Ωt = Ω + Ωc, Ω = ΩI + Ω̃, Ω̃ = ΩOD + ΩD")
        labels = ["Ωt", "Ωc", "Ω", "ΩI", "ΩOD", "ΩD", "Ω̃"]
        values = [Ω.Ωt, Ω.Ωc, Ω.Ω, Ω.ΩI, Ω.ΩOD, Ω.ΩD, Ω.Ωtilde]
    else
        println(io, "Sum spread: Ω = ΩI + Ω̃, Ω̃ = ΩOD + ΩD")
        labels = ["ΩI", "Ω̃", "ΩOD", "ΩD", "Ω"]
        values = [Ω.ΩI, Ω.Ωtilde, Ω.ΩOD, Ω.ΩD, Ω.Ω]
    end
    return show_labelled_values(io, labels, values)
end

omega_grad!(kneighbors, M, ws::FullMeshWorkspace) = omega_grad!((r, _) -> r, kneighbors, M, ws)

"""Gradient with an externally-provided buffer `G`; leaves `ws.GU` untouched."""
omega_grad!(G::AbstractArray{<:Complex, 3}, kneighbors, M, ws::FullMeshWorkspace) =
    omega_grad!((r, _) -> r, G, ws.r, kneighbors, M, ws.Mt, ws.MU; rg = ws.guiding_centers)

omega_grad!(penalty::Function, G::AbstractArray{<:Complex, 3}, kneighbors, M, ws::FullMeshWorkspace) =
    omega_grad!(penalty, G, ws.r, kneighbors, M, ws.Mt, ws.MU; rg = ws.guiding_centers)

function omega_grad!(
        penalty::Function,
        G::AbstractArray{<:Complex, 3},
        r,
        kneighbors,
        M,
        Mt::AbstractArray{<:Complex, 4},
        MU::AbstractArray{<:Complex, 4};
        rg::AbstractVector{<:Vec3} = zeros(eltype(r), length(r)),
    )
    fill!(G, 0)

    n_bands, n_wann, n_kpts = size(G)
    scratch = zeros(eltype(G), n_bands, n_wann)

    n_bvecs = size(Mt, 3)

    center!(r, kneighbors, Mt; guide = rg)

    # the b-vectors are the same at every kpoint (see the note on kpoint
    # coordinate precision in the `KSpaceStencil` docstring)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights

    @inbounds for ik in 1:n_kpts
        for ib in 1:n_bvecs
            MUkb = view(MU, :, :, ib, ik)
            Mtkb = view(Mt, :, :, ib, ik)
            b = bvecs[ib]

            wᵇ = wb[ib]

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
                    scratch[m, n] = MUkb[m, n] * c
                end
            end

            view(G, :, :, ik) .+= 4 .* wᵇ .* scratch
        end
    end

    G ./= n_kpts

    return G
end

function omega_grad!(penalty::Function, kneighbors, M, ws::FullMeshWorkspace{T}) where {T}
    return omega_grad!(penalty, ws.GU, ws.r, kneighbors, M, ws.Mt, ws.MU; rg = ws.guiding_centers)
end

"""
    omega_grad(kneighbors, M, U, r)

Compute gradient of WF spread.

Size of output `dΩ/dU` = `n_bands * n_wann * n_kpts`.

# Arguments
- `kneighbors`: the kpoints and their b-vector neighbors, see [`KpointNeighbors`](@ref)
- `M`: `n_bands * n_bands * * n_bvecs * n_kpts` overlap array
- `U`: `n_wann * n_wann * n_kpts` array
- `r`: `3 * n_wann`, the current WF centers in cartesian coordinates
"""
function omega_grad(penalty::Function, kneighbors::KpointNeighbors, M::AbstractArray{<:Complex, 4}, U::AbstractArray{<:Complex, 3})
    n_kpts = size(M, 4)
    n_bvecs = size(M, 3)
    n_bands = size(U, 1)
    n_wann = size(U, 2)
    FT = real(eltype(M))
    MU, Mt = _alloc_mu_mt_packed(FT, n_kpts, n_bvecs, n_bands, n_wann)
    r = zeros(Vec3{FT}, n_wann)
    G = zeros(Complex{FT}, n_bands, n_wann, n_kpts)

    compute_MU_Mt!(MU, Mt, kneighbors, M, U)
    return omega_grad!(penalty, G, r, kneighbors, M, Mt, MU)
end
omega_grad(kneighbors::KpointNeighbors, M, U) = omega_grad((r, _) -> r, kneighbors, M, U)

"""
    center(kneighbors, M, U)

Compute WF center in reciprocal space.

# Arguments
- `kneighbors`: the kpoints and their b-vector neighbors, see [`KpointNeighbors`](@ref)
- `M`: `n_bands * n_bands * * n_bvecs * n_kpts` overlap array
- `U`: `n_wann * n_wann * n_kpts` array
"""
function center(kneighbors::KpointNeighbors, M::AbstractArray{<:Complex, 4}, U::AbstractArray{<:Complex, 3})
    n_kpts = size(M, 4)
    n_bvecs = size(M, 3)
    n_bands = size(U, 1)
    n_wann = size(U, 2)
    FT = real(eltype(M))
    MU, Mt = _alloc_mu_mt_packed(FT, n_kpts, n_bvecs, n_bands, n_wann)
    r = zeros(Vec3{FT}, n_wann)

    compute_MU_Mt!(MU, Mt, kneighbors, M, U)
    return center!(r, kneighbors, Mt)
end

function center!(
        r::Vector{<:Vec3}, kneighbors, Mt::AbstractArray{<:Complex, 4};
        guide::AbstractVector{<:Vec3} = zeros(eltype(r), length(r)),
    )
    rg = guide
    fill!(r, zero(eltype(r)))
    n_wann = length(r)

    # the b-vectors are the same at every kpoint (see the note on kpoint
    # coordinate precision in the `KSpaceStencil` docstring)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights

    nk = size(Mt, 4)
    nb = size(Mt, 3)

    @inbounds for ik in 1:nk
        for ib in 1:nb
            Mtkb = view(Mt, :, :, ib, ik)
            b = bvecs[ib]
            w = wb[ib]

            for n in 1:n_wann
                fac = w * imaglog_guided(Mtkb[n, n], b ⋅ rg[n])
                r[n] -= b * fac
            end
        end
    end

    r ./= nk

    return r
end

"""
    center(model)

Compute WF center in reciprocal space for `Model`.
"""
center(model::Model) = center(model.kneighbors, model.overlaps, model.gauges)

"""
    center(model, U)

Compute WF center in reciprocal space for `Model` with given `U` gauge.

# Arguments
- `model`: the `Model`
- `U`: `n_bands × n_wann × n_kpts` array
"""
function center(model::Model, U::AbstractArray{<:Complex, 3})
    return center(model.kneighbors, model.overlaps, U)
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
    $(SIGNATURES)

Wannier-gauge Berry connection in kspace, WYSV Eq. 44 or MV Eq. C14

# Keyword arguments
- `imlog_diag`: use imaginary part of logrithm for diagonal elements,
    MV1997 Eq. 31. wannier90 default is true.
"""
function compute_berry_connection_kspace(
        kneighbors::KpointNeighbors,
        overlaps::AbstractArray{<:Complex, 4},
        gauges::AbstractArray{<:Complex, 3};
        imlog_diag::Bool = true,
        force_hermiticity::Bool = default_w90_berry_position_force_hermiticity(),
    )
    nkpts = size(gauges, 3)
    @assert nkpts > 0 "empty gauges"
    nwann = size(gauges, 2)
    nbvecs = size(overlaps, 3)

    # the b-vectors are the same at every kpoint (see the note on kpoint
    # coordinate precision in the `KSpaceStencil` docstring)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights

    # Aᵂ can be indexed by Aᵂ[ik][m, n][α], where
    # - ik: kpoint index
    # - m, n: WF indices
    # - α ∈ {1, 2, 3} for x, y, z directions
    Aᵂ = map(1:nkpts) do ik
        Uₖ = view(gauges, :, :, ik)
        Aᵂₖ = zeros(Vec3{eltype(Uₖ)}, nwann, nwann)
        for ib in 1:nbvecs
            ik2 = kneighbors.kpb_k[ib, ik]
            Mᴴ = view(overlaps, :, :, ib, ik)
            Uₖ₂ = view(gauges, :, :, ik2)
            Mᵂ = Uₖ' * Mᴴ * Uₖ₂
            # b isa Vec3, along x, y, z directions
            b = bvecs[ib]
            if imlog_diag
                N = im * (Mᵂ - I)
                N[diagind(N)] .= -imaglog.(diag(Mᵂ))
                Aᵂₖ .+= wb[ib] .* Ref(b) .* N
            else
                Aᵂₖ .+= im * wb[ib] .* Ref(b) .* (Mᵂ - I)
            end
        end
        if force_hermiticity
            # cannot use adjoint which recursively transpose the inner Vec3
            Aᵂₖ = (Aᵂₖ + conj(permutedims(Aᵂₖ))) / 2
        end
        return Aᵂₖ
    end
    return Aᵂ
end

@inline function compute_berry_connection_kspace(
        model::Model, gauges::AbstractArray{<:Complex, 3} = model.gauges; kwargs...
    )
    return compute_berry_connection_kspace(
        model.kneighbors, model.overlaps, gauges; kwargs...
    )
end

"""
    omega_local(kneighbors, M, U)

Local part of the contribution to `r^2`.

# Arguments
- `kneighbors`: the kpoints and their b-vector neighbors, see [`KpointNeighbors`](@ref)
- `M`: `n_bands * n_bands * n_bvecs * n_kpts` overlap array
- `U`: `n_bands × n_wann × n_kpts` array
"""
function omega_local(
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
