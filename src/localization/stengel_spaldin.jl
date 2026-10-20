# The Stengel–Spaldin spread functional and the `StengelSpaldin` objective that
# minimizes it. The k-average is taken before the modulus, so the spread is a
# function of the zone-averaged diagonal overlaps alone:
#
#   t_n^{(k,b)} = [U(k)† M^{(k,b)} U(k+b)]_nn                                    (diagonal of M̃)
#   z_nb        = (1/N_k) Σ_k t_n^{(k,b)}                                         (zone average)
#   Ω_SS        = 2 Σ_b w_b Σ_n (1 − |z_nb|)
#   r_n         = −Σ_b w_b b Im ln z_nb                                           (centers)
#   K_nb        = ∂Ω_SS/∂conj(t_n^{(k,b)}) = −(w_b/N_k) z_nb/|z_nb|               (seed)
#
# Stengel and Spaldin, Phys. Rev. B 73, 075121 (2006); Berghold et al., Phys.
# Rev. B 61, 10040 (2000). `z` is the S_nb of Stengel and Spaldin. The form
# 2(1 − |z|) is the chord spread maximized over a separate phase at every b,
# and agrees with their 1 − |z|² to first order in 1 − |z|. K is the Wirtinger
# derivative ∂Ω/∂conj(M̃_nn); the canonical gradient `GU` of this package is
# the real gradient 2 ∂Ω/∂conj(U) (see "Gradient convention" in spread.jl),
# hence the factor 2 of `_diagonal_overlap_grad!`. The seed K is the same at
# every kpoint: the k-average is linear.

export StengelSpaldin, StengelSpaldinSpread

"""
    $(TYPEDEF)

The Stengel–Spaldin spread of a gauge, the result of [`evaluate`](@ref) with
[`StengelSpaldin`](@ref):
``\\Omega_{\\rm SS} = 2 \\sum_{\\mathbf{b}} w_{\\mathbf{b}} \\sum_n
(1 - |z_{n\\mathbf{b}}|)`` with the zone-averaged diagonal overlaps
``z_{n\\mathbf{b}} = \\langle \\langle u_{n\\mathbf{k}} |
u_{n,\\mathbf{k}+\\mathbf{b}} \\rangle \\rangle_{\\mathbf{k}}``. Unit Å².

# Fields
$(FIELDS)
"""
struct StengelSpaldinSpread{T <: Real} <: AbstractSpread
    """total spread ``\\Omega_{\\rm SS}``, Å²"""
    Ω::T

    """spread of each WF, Å², length-`n_wann` vector"""
    ω::Vector{T}

    """WF centers ``\\mathbf{r}_n = -\\sum_{\\mathbf{b}} w_{\\mathbf{b}}
    \\mathbf{b}\\, \\mathrm{Im} \\ln z_{n\\mathbf{b}}``, Cartesian, Å,
    length-`n_wann` vector of `Vec3`"""
    r::Vector{Vec3{T}}

    """zone-averaged diagonal overlaps ``z_{n\\mathbf{b}}``,
    `n_wann × n_bvectors` matrix in the b-vector order of the stencil"""
    z::Matrix{Complex{T}}
end

function Base.show(io::IO, ::MIME"text/plain", Ω::StengelSpaldinSpread)
    header = ["center [rx, ry, rz] (Å)", "spread (Å²)"]
    columns = [fmt_vec3_column(Ω.r), CrystalBase._fmt_aligned(Ω.ω)]
    show_indexed_table(io, header, columns; index_header = "WF")
    println(io, "Stengel-Spaldin spread: Ω = 2 Σ_b w_b Σ_n (1 - |z_nb|)")
    return show_labelled_values(io, ["Ω"], [Ω.Ω])
end

"""
    StengelSpaldin()

The Stengel–Spaldin spread ([`StengelSpaldinSpread`](@ref)) as an
[`Objective`](@ref): the k-average of the diagonal overlaps is taken before
their modulus, so the spread is size consistent and has no branch of a
logarithm to choose. It agrees with the Marzari–Vanderbilt spread
([`MarzariVanderbilt`](@ref)) in the limit of a fine mesh. Runs on `Model` with every
gauge layout. The stencil may have negative weights (higher-order stencils of
[`kspace_stencil`](@ref)).
"""
struct StengelSpaldin <: Objective end

"""The zone averages `z[n, ib]` of the diagonal overlaps `Mt[n, n, ib, :]`."""
function _zone_average_overlaps(Mt::AbstractArray{Complex{T}, 4}) where {T}
    nw, _, nbv, nk = size(Mt)
    z = zeros(Complex{T}, nw, nbv)
    @inbounds for ik in 1:nk, ib in 1:nbv, n in 1:nw
        z[n, ib] += Mt[n, n, ib, ik]
    end
    return z ./= nk
end

"""
    _diagonal_overlap_grad!(GU, kneighbors, M, U, MU, K)

Add to `GU` the canonical gradient ``2\\,∂Ω/∂\\bar U`` of a functional of the
diagonal overlaps ``t_n^{(\\mathbf{k},\\mathbf{b})} = \\tilde
M_{nn}^{(\\mathbf{k},\\mathbf{b})}`` whose Wirtinger derivative
``∂Ω/∂\\bar t_n^{(\\mathbf{k},\\mathbf{b})} = K_{n\\mathbf{b}}`` is the same at
every kpoint. Both endpoints of every link are assembled, ``G_{\\mathbf{k}}
\\mathrel{+}= 2\\, MU\\, \\bar K`` and ``G_{\\mathbf{k}+\\mathbf{b}}
\\mathrel{+}= 2\\, M^\\dagger U_{\\mathbf{k}} K``, so the stencil need not be
closed under ``\\mathbf{b} \\to -\\mathbf{b}``.
"""
function _diagonal_overlap_grad!(
        GU, kneighbors::KpointNeighbors, M, U, MU, K::AbstractMatrix{<:Complex}
    )
    nb, nw, nk = size(U)
    kpb_k = kneighbors.kpb_k
    MdU = zeros(eltype(GU), nb, nw)
    @inbounds for ik in 1:nk, ib in axes(K, 2)
        Gk = view(GU, :, :, ik)
        for n in 1:nw
            Kc = 2 * conj(K[n, ib])
            for m in 1:nb
                Gk[m, n] += MU[m, n, ib, ik] * Kc
            end
        end
        mul!(MdU, view(M, :, :, ib, ik)', view(U, :, :, ik))
        Gkb = view(GU, :, :, kpb_k[ib, ik])
        for n in 1:nw
            Kn = 2 * K[n, ib]
            for m in 1:nb
                Gkb[m, n] += MdU[m, n] * Kn
            end
        end
    end
    return GU
end

_vanishing_zone_average_error(n, ib) = DomainError(
    0,
    "Stengel-Spaldin spread gradient: the zone-averaged overlap z of WF $n vanishes at \
    b-vector $ib; the spread is not differentiable in this gauge"
)

"""
Value and canonical gradient of the Stengel–Spaldin spread at the gauge `U`
whose ``MU`` and ``\\tilde M`` products are in `MU` and `Mt`. Returns
`(Ω, z)`, the spread and the zone-averaged overlaps, and writes the real
gradient ``2\\,∂Ω/∂\\bar U`` into `GU` unless it is `nothing`. See the header
of this file for the formulas.
"""
function _omega_stengel_spaldin_fg!(
        GU, kneighbors::KpointNeighbors{T}, M, U, Mt, MU
    ) where {T <: Real}
    wb = kneighbors.kstencil.bweights
    z = _zone_average_overlaps(Mt)
    Ω = 2 * sum(wb[ib] * (1 - abs(z[n, ib])) for n in axes(z, 1), ib in axes(z, 2))
    GU === nothing && return Ω, z

    nk = size(U, 3)
    K = similar(z)
    for ib in axes(z, 2), n in axes(z, 1)
        a = abs(z[n, ib])
        iszero(a) && throw(_vanishing_zone_average_error(n, ib))
        K[n, ib] = -(wb[ib] / nk) * z[n, ib] / a
    end
    fill!(GU, 0)
    _diagonal_overlap_grad!(GU, kneighbors, M, U, MU, K)
    return Ω, z
end

"""
    _parallel_multiples(bvecs) -> (base, multiple)

`bvecs[ib] ≈ multiple[ib] * bvecs[base[ib]]` with `bvecs[base[ib]]` the
shortest b-vector of the stencil parallel to it at an integer ratio
(`multiple = 1`, `base = ib` for the first-order ones).
"""
function _parallel_multiples(bvecs::AbstractVector{<:Vec3})
    base, multiple = collect(eachindex(bvecs)), ones(Int, length(bvecs))
    # the largest multiple finds the shortest parallel b-vector
    for (ib, b) in enumerate(bvecs), (jb, b1) in enumerate(bvecs)
        m = round(Int, norm(b) / norm(b1))
        if m > multiple[ib] && isapprox(b, m * b1; atol = default_w90_kmesh_tol())
            base[ib], multiple[ib] = jb, m
        end
    end
    return base, multiple
end

"""
    _unwrapped_phases(bvecs, z) -> θ

The phases `θ[n, ib]` of `z[n, ib]`, each b-vector that is an integer
multiple ``m \\geq 2`` of a shorter one of the stencil (the multiples of a
higher-order stencil) on the branch that continues ``m`` times the phase of
the shortest parallel one: ``θ_{m\\mathbf{b}} = m θ_{\\mathbf{b}} +
\\mathrm{wrap}(\\arg z_{m\\mathbf{b}} - m θ_{\\mathbf{b}})``. The principal
branch of ``\\arg z_{m\\mathbf{b}} ≈ -m \\mathbf{b}\\cdot\\mathbf{r}_n`` wraps
already where ``|\\mathbf{b}\\cdot\\mathbf{r}_n| > π/m``, which would make the
centers of a Wannier function a few Å from the origin wrong. Other b-vectors
keep the principal branch.
"""
function _unwrapped_phases(bvecs::AbstractVector{<:Vec3}, z::AbstractMatrix)
    base, multiple = _parallel_multiples(bvecs)
    θ = angle.(z)
    for ib in eachindex(bvecs)
        m = multiple[ib]
        m == 1 && continue
        θ1 = view(θ, :, base[ib])
        θ[:, ib] .= m .* θ1 .+ rem2pi.(angle.(view(z, :, ib)) .- m .* θ1, RoundNearest)
    end
    return θ
end

"""
The centers ``\\mathbf{r}_n = -\\sum_{\\mathbf{b}} w_{\\mathbf{b}} \\mathbf{b}\\,
\\mathrm{Im} \\ln z_{n\\mathbf{b}}``, with the phases of multiples unwrapped
([`_unwrapped_phases`](@ref)).
"""
function _zone_average_centers(kneighbors::KpointNeighbors{T}, z::AbstractMatrix) where {T}
    bvecs, wb = kneighbors.kstencil.bvectors, kneighbors.kstencil.bweights
    θ = _unwrapped_phases(bvecs, z)
    return [-sum(wb[ib] * bvecs[ib] * θ[n, ib] for ib in axes(z, 2)) for n in axes(z, 1)]
end

function evaluate(model::Model, ::StengelSpaldin, U::AbstractArray{<:Complex, 3})
    kneighbors = model.kneighbors
    ws = FullMeshWorkspace(model)
    compute_MU_Mt!(ws, kneighbors, model.overlaps, U)
    Ω, z = _omega_stengel_spaldin_fg!(nothing, kneighbors, model.overlaps, U, ws.Mt, ws.MU)
    wb = kneighbors.kstencil.bweights
    ω = [2 * sum(wb[ib] * (1 - abs(z[n, ib])) for ib in axes(z, 2)) for n in axes(z, 1)]
    return StengelSpaldinSpread(Ω, ω, _zone_average_centers(kneighbors, z), z)
end
evaluate(model::Model, obj::StengelSpaldin) = evaluate(model, obj, model.gauges)

default_layout(model::Model, ::StengelSpaldin) = isentangled(model) ? XYLayout() : ULayout()

allocate_workspace(model::Model, ::StengelSpaldin, ::Layout; backend = CPU()) = FullMeshWorkspace(model)

function fg!(F, GU, model::Model, ::StengelSpaldin, U::AbstractArray{<:Complex, 3}, ws::FullMeshWorkspace)
    compute_MU_Mt!(ws, model.kneighbors, model.overlaps, U)
    Ω, _ = _omega_stengel_spaldin_fg!(GU, model.kneighbors, model.overlaps, U, ws.Mt, ws.MU)
    return F === nothing ? nothing : Ω
end

# no logarithm of an overlap: smooth where one vanishes
_stops_on_vanishing_overlap(::StengelSpaldin) = false

_progress_columns(Ω::StengelSpaldinSpread, value) = ("Ω" => Ω.Ω,)
