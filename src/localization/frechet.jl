# The Fréchet spread with one center per Wannier function and the `Frechet`
# objective that minimizes it. With the zone-averaged diagonal overlaps
# z_nb of the Stengel–Spaldin spread (stengel_spaldin.jl),
#
#   Ω_F  = 2 Σ_b w_b Σ_n [1 − Re(e^{i b·r̄_n} z_nb)]
#   F_n  = Σ_b w_b b Im(e^{i b·r̄_n} z_nb) = ½ ∂Ω_F/∂r̄_n = 0                    (center condition)
#   J_n  = Σ_b w_b b bᵀ Re(e^{i b·r̄_n} z_nb) = ½ ∂²Ω_F/∂r̄_n²
#   K_nb = ∂Ω_F/∂conj(t_n^{(k,b)}) = −(w_b/N_k) e^{−i b·r̄_n}                    (seed)
#
# 2[1 − Re(e^{iθ} z)] = |1 − e^{iθ} z|² + (1 − |z|²) is a squared chord when
# |z| = 1. The center r̄_n, a Fréchet mean of the phases, is the stationary
# point of Ω_F next to the starting guess, found by Newton's method
# r̄ ← r̄ − J⁻¹F (`center_solver = :newton`) or by the fixed-point iteration
# r̄ ← r̄ − F of Lihm et al. (`:fixed_point`, gradient descent with step ½,
# exact for Σ_b w_b b bᵀ = I and |z| = 1). The seed holds the centers fixed:
# F = 0 makes the derivative through r̄ vanish (envelope theorem), so the
# gradient is exact only at converged centers. Maximizing over a separate
# phase at every b instead of one center gives the Stengel–Spaldin spread,
# hence Ω_F ≥ Ω_SS for positive weights; negative weights of higher-order
# stencils lift the bound. The seed is the same at every kpoint and goes
# through `_diagonal_overlap_grad!`.

export Frechet, FrechetSpread

"""
    $(TYPEDEF)

The Fréchet spread of a gauge, the result of [`evaluate`](@ref) with
[`Frechet`](@ref): ``\\Omega_{\\rm F} = 2 \\sum_{\\mathbf{b}} w_{\\mathbf{b}} \\sum_n
[1 - \\mathrm{Re}(e^{i\\mathbf{b}\\cdot\\bar{\\mathbf{r}}_n}
z_{n\\mathbf{b}})]`` with the zone-averaged diagonal overlaps
``z_{n\\mathbf{b}}`` of [`StengelSpaldinSpread`](@ref) and the centers
``\\bar{\\mathbf{r}}_n`` stationary. Unit Å².

# Fields
$(FIELDS)
"""
struct FrechetSpread{T <: Real} <: AbstractSpread
    """total spread ``\\Omega_{\\rm F}``, Å²"""
    Ω::T

    """spread of each WF, Å², length-`n_wann` vector"""
    ω::Vector{T}

    """WF centers ``\\bar{\\mathbf{r}}_n``, the stationary points of
    ``\\Omega_{\\rm F}``, Cartesian, Å, length-`n_wann` vector of `Vec3`"""
    r::Vector{Vec3{T}}

    """zone-averaged diagonal overlaps ``z_{n\\mathbf{b}}``,
    `n_wann × n_bvectors` matrix in the b-vector order of the stencil"""
    z::Matrix{Complex{T}}

    """center margin of each WF, Å²: a lower bound on the extra
    ``\\Omega_{{\\rm F},n}`` of a center of any other branch class, minus the gap
    ``\\Omega_{{\\rm F},n} - \\Omega_{{\\rm SS},n}``. Positive: ``\\bar{\\mathbf{r}}_n``
    is provably the global minimum over the centers. Zero or negative: not
    certified — an ambiguous or delocalized Wannier function, or negative
    weights too large for the bound (see `_center_margin`); `NaN` for stencils
    without three independent first-order pairs. It certifies the center for
    the given overlaps, not the gauge: a gauge-space local minimum, or a gauge
    whose phases of the multiples are inconsistent (the phase mismatch
    ``\\arg z_{2\\mathbf{b}} - 2 \\arg z_{\\mathbf{b}}``), can be certified"""
    center_margin::Vector{T}
end

function Base.show(io::IO, ::MIME"text/plain", Ω::FrechetSpread)
    header = ["center [rx, ry, rz] (Å)", "spread (Å²)"]
    columns = [fmt_vec3_column(Ω.r), CrystalBase._fmt_aligned(Ω.ω)]
    show_indexed_table(io, header, columns; index_header = "WF")
    println(io, "Fréchet spread: Ω = 2 Σ_b w_b Σ_n [1 - Re(exp(i b·r_n) z_nb)]")
    return show_labelled_values(io, ["Ω"], [Ω.Ω])
end

"""
    Frechet(; center_solver = :newton, multiplets = :common, guiding_centers = nothing)

The Fréchet spread ([`FrechetSpread`](@ref)) as an [`Objective`](@ref): the
Stengel–Spaldin zone averages ``z_{n\\mathbf{b}}`` measured against one
center ``\\bar{\\mathbf{r}}_n`` per Wannier function, re-solved at every
evaluation. `center_solver` selects the center solver, `:newton` (Newton's method)
or `:fixed_point` (Lihm et al.'s iteration ``\\bar{\\mathbf{r}} \\leftarrow
\\bar{\\mathbf{r}} - F``, slower). Both start from `guiding_centers`, one
Cartesian position (Å) per Wannier function, or by default from the
Stengel–Spaldin centers of the gauge, and stop at the minimum next to the
start. Within one minimization ([`Problem`](@ref)) every evaluation starts
from the centers of the previous one, the first from those of the starting
gauge, so that the centers follow the gauge continuously; [`evaluate`](@ref)
has no such history and starts from the Stengel–Spaldin centers. Runs on
`Model` with every gauge layout and on `SymmetricModel` with both
evaluations, where the centers are solved for one Wannier function of each
orbit of the symmetry and mapped to the others; the stencil may have negative
weights.

`multiplets` matters on a `SymmetricModel` only: the members of a multiplet,
Wannier functions that some symmetry operation mixes (a two-dimensional site
irrep, e.g. ``e_g`` on a threefold site), are not images of one another, so
their individual centers are not symmetry objects. With `:common` (default)
they share one center, the minimizer of their summed Fréchet spread, which the
operations map into each other; the spread is then invariant under every
operation and the midpoint references of the position matrix built from the
centers are covariant. It is the per-orbital spread plus the spread of the
members' own centers about the common one. `:separate` keeps one center per
Wannier function, as on a `Model`.

# Fields
$(FIELDS)
"""
struct Frechet{G <: Union{Nothing, Vector{<:Vec3}}} <: Chord
    """center solver, `:newton` or `:fixed_point`"""
    center_solver::Symbol

    """centers of multiplets on a `SymmetricModel`, `:common` (one per
    multiplet) or `:separate` (one per Wannier function)"""
    multiplets::Symbol

    """starting centers of the center solver, `nothing` for the
    Stengel–Spaldin centers of the gauge, see [`guiding_centers`](@ref)"""
    guiding_centers::G

    function Frechet(; center_solver::Symbol = :newton, multiplets::Symbol = :common, guiding_centers = nothing)
        center_solver in (:newton, :fixed_point) ||
            throw(ArgumentError("center_solver must be :newton or :fixed_point, got :$center_solver"))
        multiplets in (:common, :separate) ||
            throw(ArgumentError("multiplets must be :common or :separate, got :$multiplets"))
        guides = _check_guiding_centers(guiding_centers)
        return new{typeof(guides)}(center_solver, multiplets, guides)
    end
end
guiding_centers(obj::Frechet) = obj.guiding_centers

"""
    _frechet_centers(kstencil, z, start; center_solver = :newton, atol = 1e-10, max_iter)

The centers ``\\bar{\\mathbf{r}}_n`` of the Fréchet spread, the solutions of
``F_n = 0`` next to `start`, by Newton's method or the fixed-point iteration
(see the header of this file). Newton's method is saddle free: it divides by the absolute values of
the eigenvalues of ``J_n``, which is the Newton step where ``J_n`` is positive
definite, and backtracks, so it converges to a minimum of ``\\Omega_{\\rm F}`` over the centers;
a stationary point where ``J_n`` has a negative eigenvalue, a saddle, is left
along that eigenvector. Stops when ``|F_n| < `` `atol` (Å) at a point without
negative curvature for every WF; throws if `max_iter` iterations do not get
there. With negative stencil weights ``\\Omega_{\\rm F}`` can
have degenerate saddles in ``\\bar{\\mathbf{r}}``, near which the iteration
converges only linearly before it escapes along the direction of negative
curvature (about 50 steps from some random gauges), hence the Newton default
of 500.
"""
function _frechet_centers(
        kstencil::KSpaceStencil{T}, z::AbstractMatrix, start::AbstractVector{<:Vec3};
        center_solver::Symbol = :newton, atol::Real = 1.0e-10,
        max_iter::Integer = center_solver == :newton ? 500 : 10_000,
    ) where {T}
    bvecs, wb = kstencil.bvectors, kstencil.bweights
    # φ = Ω_F,n / 2 up to a constant; F = ∇φ, J = ∇²φ
    φ(n, x) = -sum(wb[ib] * real(cis(bvecs[ib] ⋅ x) * z[n, ib]) for ib in eachindex(bvecs))
    smax = π / maximum(norm, bvecs)
    r = Vector{Vec3{T}}(start)
    for n in eachindex(r)
        converged = false
        for _ in 1:max_iter
            F = zero(Vec3{T})
            J = zero(Mat3{T})
            for ib in eachindex(bvecs)
                ζ = cis(bvecs[ib] ⋅ r[n]) * z[n, ib]
                F += wb[ib] * imag(ζ) * bvecs[ib]
                center_solver == :newton && (J += wb[ib] * real(ζ) * (bvecs[ib] * bvecs[ib]'))
            end
            if norm(F) < atol
                center_solver == :fixed_point && (converged = true; break)
                # a stationary point with negative curvature is a saddle of
                # Ω_F (negative weights): leave it along the most negative
                # direction, to the side and by the length that lower φ
                λ, V = eigen(Symmetric(Matrix(J)))
                λ[1] >= -sqrt(eps(T)) * maximum(abs, λ) && (converged = true; break)
                v, φ0, step = Vec3{T}(V[:, 1]), φ(n, r[n]), smax
                while step > 1.0e-6 * smax && min(φ(n, r[n] + step * v), φ(n, r[n] - step * v)) >= φ0
                    step /= 2
                end
                r[n] += φ(n, r[n] + step * v) < φ(n, r[n] - step * v) ? step * v : -step * v
                continue
            end
            center_solver == :fixed_point && (r[n] -= F; continue)
            # saddle-free Newton: the Newton step with the curvatures |λ| of
            # J, the Newton step itself where φ is convex; backtrack until φ
            # decreases, so that the iteration ends on a minimum of Ω_F
            λ, V = eigen(Symmetric(Matrix(J)))
            λ = max.(abs.(λ), 1.0e-8 * maximum(abs, λ))
            s = Vec3{T}(V * ((V' * F) ./ λ))
            # where J nearly vanishes the step is capped at half the shortest
            # wavelength π/|b|, so that r stays near the start and the phases
            # b·r stay small enough to keep their roundoff below `atol`
            norm(s) > smax && (s *= smax / norm(s))
            φ0, step = φ(n, r[n]), one(T)
            # below roundoff of φ the Newton step is taken as it is
            while F ⋅ s > 100 * eps(T) * abs(φ0) && step > 1.0e-10 &&
                    φ(n, r[n] - step * s) > φ0 - 1.0e-4 * step * (F ⋅ s)
                step /= 2
            end
            r[n] -= step * s
        end
        converged || error(
            "the Fréchet center of WF $n did not converge in $max_iter $center_solver iterations"
        )
    end
    return r
end

"""
    _group_frechet_centers(kstencil, z, start, groups; center_solver = :newton) -> Vector{Vec3}

The Fréchet centers of the Wannier functions when those of each of `groups`
share one center, the minimizer of the Fréchet spread of their summed zone
averages ``\\sum_{n \\in a} z_{n\\mathbf{b}}``, solved from the start of
the first member. Returns the center of every Wannier function.
"""
function _group_frechet_centers(
        kstencil::KSpaceStencil{T}, z::AbstractMatrix, start::AbstractVector{<:Vec3},
        groups::AbstractVector; center_solver::Symbol = :newton,
    ) where {T}
    zg = reduce(vcat, (sum(z[g, :]; dims = 1) for g in groups))
    c = _frechet_centers(kstencil, zg, [start[first(g)] for g in groups]; center_solver)
    r = Vector{Vec3{T}}(undef, size(z, 1))
    for (a, g) in enumerate(groups)
        r[g] .= Ref(c[a])
    end
    return r
end

"""
    _frechet_start(obj, kstencil, z) -> Vector{Vec3}

The start of the center iteration: `obj.guiding_centers` when given, else the
Stengel–Spaldin centers on consistent branches ([`_consistent_phases`](@ref)),
the minimizer of the linearized one-center fit, so that Newton starts in the
basin of the global minimum of ``\\Omega_{\\rm F}`` over the centers whenever the
fit residuals are small (a localized Wannier function).
"""
_frechet_start(obj::Frechet, kstencil::KSpaceStencil, z::AbstractMatrix) =
    obj.guiding_centers === nothing ? _zone_average_centers(kstencil, z) : obj.guiding_centers

"""
    _center_margin(kstencil, z, r) -> Vector

The center margin of each WF, Å²: a lower bound on ``\\Omega_{{\\rm F},n}`` at any
center of another branch class (see [`_consistent_phases`](@ref)) minus
``\\Omega_{{\\rm F},n}`` at `r[n]`. Positive means `r[n]` is provably the global
minimum of ``\\Omega_{{\\rm F},n}`` over the centers among the branch classes.

For a loop ``\\sum_j m_j \\mathbf{b}_j = 0`` of the first-order pairs, the
sum ``\\sum_j m_j ε_j`` of the wrapped fit residuals ``ε_j =
\\mathbf{b}_j\\cdot\\bar{\\mathbf{r}} + \\arg z_j`` takes the same values
``Φ + 2π\\mathbb{Z}`` at every center, the class fixing which one; another
class moves it by at least ``δ = \\min_{k \\neq 0} |Φ + 2πk|``. With
``2w|z|(1 - \\cos ε) \\geq (4/π^2) w |z| ε^2`` on the positive-weight links of
each pair (curvature ``κ_j``) and Cauchy–Schwarz, that costs at least
``δ^2 / \\sum_j m_j^2/κ_j`` above ``\\Omega_{SS,n}``; a pair without positive
weight absorbs up to ``π |m_j|`` of ``δ``, and the negative-weight links can
lower ``\\Omega_{{\\rm F},n}`` below ``\\Omega_{SS,n}`` by at most ``\\sum 4|w||z|``.
The partner ``-\\mathbf{b}`` of a pair is taken to have the residual ``-ε``,
exact for ``z_{-\\mathbf{b}} = \\bar z_{\\mathbf{b}}``. Classes not separated
by any loop (``D > 1``) are not covered: the margin is then `-Inf`. `NaN`
for stencils without three independent pairs.
"""
function _center_margin(ks::KSpaceStencil{T}, z::AbstractMatrix, r::AbstractVector{<:Vec3}) where {T}
    bvecs, wb = ks.bvectors, ks.bweights
    nw = size(z, 1)
    bs = _branch_structure(ks)
    bs === nothing && return fill(T(NaN), nw)
    length(bs.classes) > 1 && return fill(T(-Inf), nw)
    (; reps, partner, loops) = bs
    links = [[j; findall(==(j), partner)] for j in reps]
    neg = findall(<(0), wb)
    ωc = _omega_frechet_wf(ks, z, r)
    return map(1:nw) do n
        ωss = 2 * sum(wb[ib] * (1 - abs(z[n, ib])) for ib in eachindex(bvecs))
        gain = sum((4 * abs(wb[ib]) * abs(z[n, ib]) for ib in neg); init = zero(T))
        ε = [rem2pi(bvecs[j] ⋅ r[n] + angle(z[n, j]), RoundNearest) for j in reps]
        κ = [(4 / π^2) * sum((wb[ib] * abs(z[n, ib]) for ib in l if wb[ib] > 0); init = zero(T)) for l in links]
        Δ = T(Inf)
        for m in eachcol(loops)
            Φ = sum(m .* ε)
            δ = min(abs(Φ + 2π), abs(Φ - 2π))
            δ = max(zero(T), δ - π * sum((abs(m[j]) for j in eachindex(reps) if κ[j] <= 0); init = 0))
            denominator = sum((m[j]^2 / κ[j] for j in eachindex(reps) if κ[j] > 0 && m[j] != 0); init = zero(T))
            Δ = min(Δ, denominator > 0 ? δ^2 / denominator : zero(T))
        end
        return Δ - gain - (ωc[n] - ωss)
    end
end

"""The Fréchet spread of each WF at the centers `r`."""
function _omega_frechet_wf(kstencil::KSpaceStencil, z::AbstractMatrix, r::AbstractVector{<:Vec3})
    bvecs, wb = kstencil.bvectors, kstencil.bweights
    return [
        2 * sum(wb[ib] * (1 - real(cis(bvecs[ib] ⋅ r[n]) * z[n, ib])) for ib in eachindex(bvecs))
            for n in axes(z, 1)
    ]
end

"""
The Wirtinger seed ``K_{n\\mathbf{b}} = -(w_{\\mathbf{b}}/N_k)
e^{-i\\mathbf{b}\\cdot\\bar{\\mathbf{r}}_n}`` of the Fréchet spread at the
centers `r`, the same at every kpoint (see the header of this file).
"""
function _frechet_seed(kstencil::KSpaceStencil, r::AbstractVector{<:Vec3}, nk::Integer)
    bvecs, wb = kstencil.bvectors, kstencil.bweights
    return [-(wb[ib] / nk) * cis(-(bvecs[ib] ⋅ r[n])) for n in eachindex(r), ib in eachindex(bvecs)]
end

"""
    _frechet_center_penalty_seed(kstencil, z, r, (targets, λ, groups), nk)

The Wirtinger seed of the center penalty ``P = \\lambda \\sum_n
|\\bar{\\mathbf{r}}_n - \\mathbf{t}_n|^2`` of a [`ConstrainedCenters`](@ref)
Fréchet spread, the Wannier functions of each of `groups` sharing their
center ``\\bar{\\mathbf{r}}_a``. The center solves
``\\sum_{n \\in a} F_n = 0``, so ``d\\bar{\\mathbf{r}}_a = -J_a^{-1}
\\sum_{n \\in a} dF_n`` with ``J_a = \\sum_{n \\in a} J_n`` (implicit
function theorem), and ``F_n`` is linear in the diagonal overlaps,
``\\partial F_n / \\partial \\bar t_n^{(\\mathbf{k},\\mathbf{b})} =
i w_{\\mathbf{b}} \\mathbf{b}\\, e^{-i\\mathbf{b}\\cdot\\bar{\\mathbf{r}}_a} / 2N_k``:
``K_{n\\mathbf{b}} = -i\\lambda (w_{\\mathbf{b}}/N_k)
e^{-i\\mathbf{b}\\cdot\\bar{\\mathbf{r}}_a}\\, \\mathbf{b}\\cdot
J_a^{-1} \\sum_{m \\in a}(\\bar{\\mathbf{r}}_a - \\mathbf{t}_m)``, the
same at every kpoint and with ``K_{n,-\\mathbf{b}} = \\overline{K_{n\\mathbf{b}}}``.
"""
function _frechet_center_penalty_seed(kstencil::KSpaceStencil, z::AbstractMatrix, r::AbstractVector{<:Vec3}, penalty, nk::Integer)
    targets, λ, groups = penalty
    bvecs, wb = kstencil.bvectors, kstencil.bweights
    K = zeros(eltype(z), size(z))
    for g in groups
        c = r[first(g)]
        J = sum(wb[ib] * real(cis(bvecs[ib] ⋅ c) * z[n, ib]) * (bvecs[ib] * bvecs[ib]') for n in g, ib in eachindex(bvecs))
        v = J \ sum(c - targets[m] for m in g)
        for n in g, ib in eachindex(bvecs)
            K[n, ib] = -im * λ * (wb[ib] / nk) * cis(-(bvecs[ib] ⋅ c)) * (bvecs[ib] ⋅ v)
        end
    end
    return K
end

"""
Value and canonical gradient of the Fréchet spread at the gauge `U` whose
``MU`` and ``\\tilde M`` products are in `MU` and `Mt`. Returns `(Ω, z, r)`,
the spread, the zone-averaged overlaps and the centers, and writes the real
gradient ``2\\,∂Ω/∂\\bar U`` into `GU` unless it is `nothing`. See the header
of this file for the formulas. `solve_centers(z, start)` returns the centers
from the zone averages, [`_frechet_centers`](@ref) by default; a symmetric model
maps them over the orbits of the Wannier functions instead. `penalty =
(targets, λ, groups)` adds the gradient of a center penalty
([`_frechet_center_penalty_seed`](@ref)), not its value.
"""
function _omega_frechet_fg!(
        GU, obj::Frechet, kneighbors::KpointNeighbors{T}, M, U, Mt, MU,
        start::Union{Nothing, AbstractVector{<:Vec3}} = nothing;
        solve_centers::Function = (z, start) -> _frechet_centers(kneighbors.kstencil, z, start; obj.center_solver),
        penalty = nothing,
    ) where {T <: Real}
    ks = kneighbors.kstencil
    z = _zone_average_overlaps(Mt)
    r = solve_centers(z, something(start, _frechet_start(obj, ks, z)))
    Ω = sum(_omega_frechet_wf(ks, z, r))
    GU === nothing && return Ω, z, r

    nk = size(U, 3)
    K = _frechet_seed(ks, r, nk)
    penalty === nothing || (K .+= _frechet_center_penalty_seed(ks, z, r, penalty, nk))
    fill!(GU, 0)
    _diagonal_overlap_grad!(GU, kneighbors, M, U, MU, K)
    return Ω, z, r
end

"""
The [`FrechetSpread`](@ref) of the zone averages `z` at the centers `r`, with
their center margin; warns about the centers it does not certify. The
Wannier functions of each of `groups` share one center, and their margin is
that of their summed zone averages.
"""
function _frechet_spread(
        kstencil::KSpaceStencil, z::AbstractMatrix, r::AbstractVector{<:Vec3},
        groups::AbstractVector = [[n] for n in axes(z, 1)],
    )
    ω = _omega_frechet_wf(kstencil, z, r)
    margin = similar(ω)
    for g in groups
        margin[g] .= only(_center_margin(kstencil, sum(z[g, :]; dims = 1), r[g[1:1]]))
    end
    uncertified = findall(m -> !(m > 0), margin)
    isempty(uncertified) || all(isnan, margin) || @warn(
        "Fréchet centers of WF $(uncertified) are not certified as the global minimum over the centers \
        (center margin $(round.(margin[uncertified]; sigdigits = 3)) Å²): an ambiguous or delocalized \
        Wannier function, or negative stencil weights too large for the bound"
    )
    return FrechetSpread(sum(ω), ω, Vector(r), Matrix(z), margin)
end

function evaluate(model::Model, obj::Frechet, U::AbstractArray{<:Complex, 3})
    kneighbors = model.kneighbors
    ws = FullMeshWorkspace(model)
    compute_MU_Mt!(ws, kneighbors, model.overlaps, U)
    _, z, r = _omega_frechet_fg!(nothing, obj, kneighbors, model.overlaps, U, ws.Mt, ws.MU)
    return _frechet_spread(kneighbors.kstencil, z, r)
end
evaluate(model::Model, obj::Frechet) = evaluate(model, obj, model.gauges)

# The centers persist in `ws.r` across the evaluations of one minimization:
# each starts from those of the previous one, so that the selected minimum of
# Ω_F over r̄ follows the gauge instead of being re-chosen from the
# Stengel-Spaldin centers, which can switch basins between nearby gauges
# (negative weights). The first start: the centers of the starting gauge.
function allocate_workspace(model::Model, obj::Frechet, ::Layout; backend = CPU())
    ws = FullMeshWorkspace(model)
    compute_MU_Mt!(ws, model.kneighbors, model.overlaps, model.gauges)
    _, _, r = _omega_frechet_fg!(nothing, obj, model.kneighbors, model.overlaps, model.gauges, ws.Mt, ws.MU)
    ws.r .= r
    return ws
end

function fg!(F, GU, model::Model, obj::Frechet, U::AbstractArray{<:Complex, 3}, ws::FullMeshWorkspace)
    compute_MU_Mt!(ws, model.kneighbors, model.overlaps, U)
    Ω, _, r = _omega_frechet_fg!(GU, obj, model.kneighbors, model.overlaps, U, ws.Mt, ws.MU, ws.r)
    ws.r .= r
    return F === nothing ? nothing : Ω
end

# the center penalty of `ConstrainedCenters`, through the derivative of the
# centers (`_frechet_center_penalty_seed`)
allocate_workspace(model::Model, obj::ConstrainedCenters{<:Frechet}, layout::Layout; backend = CPU()) =
    allocate_workspace(model, obj.objective, layout; backend)

function fg!(
        F, GU, model::Model, obj::ConstrainedCenters{<:Frechet}, U::AbstractArray{<:Complex, 3},
        ws::FullMeshWorkspace,
    )
    compute_MU_Mt!(ws, model.kneighbors, model.overlaps, U)
    penalty = (obj.targets, obj.λ, [[n] for n in eachindex(obj.targets)])
    Ω, _, r = _omega_frechet_fg!(GU, obj.objective, model.kneighbors, model.overlaps, U, ws.Mt, ws.MU, ws.r; penalty)
    ws.r .= r
    return F === nothing ? nothing : Ω + _center_penalty_value(r, obj.targets, obj.λ)
end

_progress_columns(Ω::FrechetSpread, value) = ("Ω" => Ω.Ω,)
