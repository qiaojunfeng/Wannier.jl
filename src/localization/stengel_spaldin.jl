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
# 2(1 − |z|) is the Fréchet spread maximized over a separate phase at every b,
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
gauge layout and on `SymmetricModel` with both evaluations. The stencil may
have negative weights (higher-order stencils of [`kspace_stencil`](@ref)).
"""
struct StengelSpaldin <: Chord end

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
M_{nn}^{(\\mathbf{k},\\mathbf{b})}`` with the Wirtinger derivative
``∂Ω/∂\\bar t_n^{(\\mathbf{k},\\mathbf{b})} = K_{n\\mathbf{b}}``, the same at
every kpoint (`K[n, ib]`, the Stengel–Spaldin and Fréchet spreads), or
``K_{n\\mathbf{b}}(\\mathbf{k})`` per link (`K[n, ib, ik]`, the quartic
energy). Both endpoints of every link get their term,
``G_{\\mathbf{k}} \\mathrel{+}= 2\\, MU\\, \\bar K`` and
``G_{\\mathbf{k}+\\mathbf{b}} \\mathrel{+}= 2\\, M^\\dagger U_{\\mathbf{k}} K``,
so the stencil need not be closed under ``\\mathbf{b} \\to -\\mathbf{b}``.
Each kpoint gathers the terms of its own links and of the links that end at it
([`_link_sources`](@ref)), so the kpoints run independently over threads.
"""
function _diagonal_overlap_grad!(
        GU, kneighbors::KpointNeighbors, M, U, MU, K::AbstractArray{<:Complex}
    )
    nb, nw, nk = size(U)
    nbv = size(MU, 3)
    source = _link_sources(kneighbors)
    _foreach_chunk(_kpoint_chunks(nk)) do _, ks
        MdU = zeros(eltype(GU), nb, nw)
        @inbounds for ik in ks
            Gk = view(GU, :, :, ik)
            for ib in 1:nbv
                # the link (k, b) at its start k
                for n in 1:nw
                    Kc = 2 * conj(_link_seed(K, n, ib, ik))
                    for m in 1:nb
                        Gk[m, n] += MU[m, n, ib, ik] * Kc
                    end
                end
                # the link (k', b) at its end k = k' + b
                jk = source[ib, ik]
                mul!(MdU, view(M, :, :, ib, jk)', view(U, :, :, jk))
                for n in 1:nw
                    Kn = 2 * _link_seed(K, n, ib, jk)
                    for m in 1:nb
                        Gk[m, n] += MdU[m, n] * Kn
                    end
                end
            end
        end
    end
    return GU
end

_link_seed(K::AbstractMatrix, n, ib, ik) = K[n, ib]
_link_seed(K::AbstractArray{<:Any, 3}, n, ib, ik) = K[n, ib, ik]

"""
    _link_sources(kneighbors) -> Matrix{Int}

`source[ib, ik]`: the kpoint `k'` whose neighbor along b-vector `ib` is `ik`,
`kpb_k[ib, k'] == ik`, the inverse of `k' → k' + b`, which permutes the
kpoints of a uniform mesh.
"""
function _link_sources(kneighbors::KpointNeighbors)
    kpb_k = kneighbors.kpb_k
    source = zeros(Int, size(kpb_k))
    for ik in axes(kpb_k, 2), ib in axes(kpb_k, 1)
        source[ib, kpb_k[ib, ik]] = ik
    end
    all(>(0), source) || throw(ArgumentError("k → k + b does not permute the kpoints: not a uniform mesh"))
    return source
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
        GU, kneighbors::KpointNeighbors{T}, M, U, Mt, MU; penalty = nothing,
    ) where {T <: Real}
    ks = kneighbors.kstencil
    wb = ks.bweights
    z = _zone_average_overlaps(Mt)
    Ω = 2 * sum(wb[ib] * (1 - abs(z[n, ib])) for n in axes(z, 1), ib in axes(z, 2))
    GU === nothing && return Ω, z

    nk = size(U, 3)
    K = _stengel_spaldin_seed(ks, z, nk)
    penalty === nothing || (K .+= _stengel_spaldin_center_penalty_seed(ks, z, penalty, nk))
    fill!(GU, 0)
    _diagonal_overlap_grad!(GU, kneighbors, M, U, MU, K)
    return Ω, z
end

"""
The Wirtinger seed ``K_{n\\mathbf{b}} = -(w_{\\mathbf{b}}/N_k)
z_{n\\mathbf{b}}/|z_{n\\mathbf{b}}|`` of the Stengel–Spaldin spread, the same
at every kpoint (see the header of this file).
"""
function _stengel_spaldin_seed(kstencil::KSpaceStencil, z::AbstractMatrix, nk::Integer)
    wb = kstencil.bweights
    K = similar(z)
    for ib in axes(z, 2), n in axes(z, 1)
        a = abs(z[n, ib])
        iszero(a) && throw(_vanishing_zone_average_error(n, ib))
        K[n, ib] = -(wb[ib] / nk) * z[n, ib] / a
    end
    return K
end

"""
    _stengel_spaldin_center_penalty_seed(kstencil, z, (targets, λ), nk)

The Wirtinger seed of the center penalty ``P = \\lambda \\sum_n
|\\mathbf{r}_n - \\mathbf{t}_n|^2`` of a [`ConstrainedCenters`](@ref)
Stengel–Spaldin spread, at its centers ``\\mathbf{r}_n = -\\sum_{\\mathbf{b}}
w_{\\mathbf{b}} \\mathbf{b}\\, \\theta_{n\\mathbf{b}}``
([`_zone_average_centers`](@ref)). The branches ``\\theta - \\arg z`` are
locally constant, so ``\\partial\\theta_{n\\mathbf{b}} / \\partial \\bar
t_n^{(\\mathbf{k},\\mathbf{b})} = i / 2N_k \\bar z_{n\\mathbf{b}}`` and
``K_{n\\mathbf{b}} = -i\\lambda (w_{\\mathbf{b}}/N_k)\\, \\mathbf{b}\\cdot
(\\mathbf{r}_n - \\mathbf{t}_n) / \\bar z_{n\\mathbf{b}}``, the same at every
kpoint and with ``K_{n,-\\mathbf{b}} = \\overline{K_{n\\mathbf{b}}}``. The
centers, and the penalty with them, jump where the consistent branches or
the fold into the supercell switch, as the MV center term does at a branch
flip of its logarithm.
"""
function _stengel_spaldin_center_penalty_seed(kstencil::KSpaceStencil, z::AbstractMatrix, penalty, nk::Integer)
    targets, λ = penalty
    bvecs, wb = kstencil.bvectors, kstencil.bweights
    r = _zone_average_centers(kstencil, z)
    K = similar(z)
    for ib in axes(z, 2), n in axes(z, 1)
        iszero(z[n, ib]) && throw(_vanishing_zone_average_error(n, ib))
        K[n, ib] = -im * λ * (wb[ib] / nk) * (bvecs[ib] ⋅ (r[n] - targets[n])) / conj(z[n, ib])
    end
    return K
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
    _branch_structure(kstencil)

The stencil data of [`_consistent_phases`](@ref) and of the center margin of
the Fréchet spread, `nothing` for stencils with fewer than three independent
first-order pairs (Γ-only meshes): `base`, `multiple` of
[`_parallel_multiples`](@ref); `reps`, one first-order b-vector of each ±b
pair, and `partner[ib]`, the pair of a `-b` (0 otherwise); `ω`, the summed
`|w|` of each pair; `Q`, the quadratic of the branch shifts; the three pairs
`S` of smallest nonzero determinant `D`, the other pairs `rest`, the `D`
`classes` of shifts of `S`; and `loops`, an integer basis (columns) of the
relations `Σ_j m_j b_j = 0` among the pairs, one per pair of `rest`.
"""
function _branch_structure(kstencil::KSpaceStencil{T}) where {T}
    bvecs, wb = kstencil.bvectors, kstencil.bweights
    atol = default_w90_kmesh_tol()
    base, multiple = _parallel_multiples(bvecs)
    reps, partner = Int[], zeros(Int, length(bvecs))
    for ib in findall(==(1), multiple)
        j = findfirst(jb -> isapprox(bvecs[jb], -bvecs[ib]; atol), reps)
        j === nothing ? push!(reps, ib) : (partner[ib] = reps[j])
    end
    P = length(reps)
    ω = [abs(wb[j]) + sum((abs(wb[ib]) for ib in eachindex(bvecs) if partner[ib] == j); init = zero(T)) for j in reps]
    A = T[bvecs[j][k] for j in reps, k in 1:3]
    # weighted residual quadratic of the branch shifts: min_r Σ ω (A r + θ - 2πn)² = (2π)² (n - y)ᵀ Q (n - y)
    W = Diagonal(ω)
    Q = Matrix(W) - W * A * ((A' * W * A) \ (A' * W))
    Q = (Q + Q') / 2
    # integer coordinates of the pairs in the reciprocal basis of the supercell
    g = [round.(Int, kstencil.kgrid .* (inv(Matrix(kstencil.recip_lattice)) * bvecs[j])) for j in reps]
    triples = [collect(S) for S in Iterators.product(1:P, 1:P, 1:P) if S[1] < S[2] < S[3]]
    dets = [abs(round(Int, det(Float64.(reduce(hcat, g[S]))))) for S in triples]
    (isempty(dets) || all(iszero, dets)) && return nothing
    k = argmin([d == 0 ? typemax(Int) : d for d in dets])
    S, D = triples[k], dets[k]
    GS = Float64.(reduce(hcat, g[S])')           # rows g_j, j ∈ S: shifts n_S = GS d for a supercell vector d
    classes = Vector{Vector{Int}}()
    for m in Iterators.product(0:(D - 1), 0:(D - 1), 0:(D - 1))
        v = collect(m)
        any(c -> all(x -> abs(x - round(x)) < 1.0e-8, GS \ (v - c)), classes) || push!(classes, v)
    end
    rest = setdiff(1:P, S)
    # the loop of pair k ∈ rest: D b_k = Σ_{j∈S} D c_j b_j with D c integer
    loops = zeros(Int, P, length(rest))
    for (l, k) in enumerate(rest)
        loops[k, l] = D
        loops[S, l] = round.(Int, -D .* (GS' \ Float64.(g[k])))
    end
    return (; base, multiple, reps, partner, ω, Q, S, rest, classes, loops)
end

"""
    _consistent_phases(kstencil, z) -> θ

The phases `θ[n, ib]` of `z[n, ib]` on mutually consistent branches, the ones
a single center ``\\bar{\\mathbf{r}}_n`` fits best. The principal branches
are not: the center is fixed only modulo the supercell of the mesh, and once
it lies more than ``π/|\\mathbf{b}|`` from the origin along some
``\\mathbf{b}`` the principal phases wrap independently per b-vector. The
branches are found deterministically.

1. **First-order b-vectors**, one of each ±b pair (`P` pairs): the branch
   shifts ``n \\in \\mathbb{Z}^P`` minimize the linearized fit
   ``\\min_{\\mathbf{r}} \\sum_j ω_j (\\mathbf{b}_j\\cdot\\mathbf{r} + θ_j - 2π
   n_j)^2`` with ``ω_j`` the summed ``|w|`` of the pair, a mixed integer
   least-squares problem (as in carrier-phase ambiguity resolution). Shifts
   that translate ``\\mathbf{r}`` by a supercell vector are equivalent; with
   three pairs `S` whose integer coordinates (in the reciprocal basis of the
   supercell) have the smallest nonzero determinant ``D``, every class has a
   representative with ``n_S`` in the ``D`` classes of ``\\mathbb{Z}^3 / G_S
   \\mathbb{Z}^3``, and for each of them the other ``P - 3`` shifts (the
   loops ``\\sum_j m_j \\mathbf{b}_j = 0`` of the stencil) are the exact
   minimizer of a positive definite quadratic over ``\\mathbb{Z}^{P-3}``,
   found by enumerating the box that bounds the ellipsoid through the
   rounded point. The cubic stencil has no loop (the circular mean), the
   fcc and hexagonal ones one.
2. **The partner** ``-\\mathbf{b}`` of a pair: the branch of ``-θ_j``.
3. **Multiples** ``m\\mathbf{b}`` of a higher-order stencil: the branch of
   ``m θ_{\\mathbf{b}}``, i.e. ``\\arg z_{m\\mathbf{b}} - m θ_{\\mathbf{b}}``
   on the principal branch, small for a smooth Wannier function.
"""
function _consistent_phases(kstencil::KSpaceStencil{T}, z::AbstractMatrix) where {T}
    bs = _branch_structure(kstencil)
    # fewer than three independent pairs (Γ-only meshes): principal branches
    bs === nothing && return angle.(z)
    (; base, multiple, reps, partner, Q, S, rest, classes) = bs
    bvecs, P = kstencil.bvectors, length(reps)
    Grr = Q[rest, rest]
    Ginv = isempty(rest) ? zeros(T, 0, 0) : inv(Grr)
    θ = angle.(z)
    for n in axes(z, 1)
        y = [angle(z[n, j]) for j in reps] ./ 2π
        best, nbest = T(Inf), zeros(Int, P)
        for nS in classes
            nfull = zeros(Int, P)
            nfull[S] = nS
            if !isempty(rest)
                c = y[rest] - Grr \ (Q[rest, S] * (nS - y[S]))
                x0 = round.(Int, c)
                ρ = dot(x0 - c, Grr * (x0 - c))
                h = [sqrt(ρ * Ginv[i, i]) for i in eachindex(rest)]
                xbest, qbest = x0, ρ
                for x in Iterators.product((floor(Int, c[i] - h[i]):ceil(Int, c[i] + h[i]) for i in eachindex(rest))...)
                    q = dot(collect(x) - c, Grr * (collect(x) - c))
                    q < qbest && ((xbest, qbest) = (collect(x), q))
                end
                nfull[rest] = xbest
            end
            q = dot(nfull - y, Q * (nfull - y))
            q < best - sqrt(eps(T)) && ((best, nbest) = (q, nfull))
        end
        for (j, ib) in enumerate(reps)
            θ[n, ib] = 2π * (y[j] - nbest[j])
        end
        for ib in eachindex(bvecs)
            partner[ib] == 0 && continue
            θ[n, ib] = -θ[n, partner[ib]] + rem2pi(angle(z[n, ib]) + θ[n, partner[ib]], RoundNearest)
        end
        for ib in eachindex(bvecs)
            m = multiple[ib]
            m == 1 && continue
            θ1 = θ[n, base[ib]]
            θ[n, ib] = m * θ1 + rem2pi(angle(z[n, ib]) - m * θ1, RoundNearest)
        end
    end
    return θ
end

"""
The centers ``\\mathbf{r}_n = -\\sum_{\\mathbf{b}} w_{\\mathbf{b}} \\mathbf{b}\\,
\\mathrm{Im} \\ln z_{n\\mathbf{b}}``, with the phases on consistent branches
([`_consistent_phases`](@ref)), folded into the cell of the supercell of the
mesh nearest the origin (the center is fixed only modulo the supercell).
"""
function _zone_average_centers(ks::KSpaceStencil{T}, z::AbstractMatrix) where {T}
    bvecs, wb = ks.bvectors, ks.bweights
    θ = _consistent_phases(ks, z)
    supercell = 2π * inv(Matrix(ks.recip_lattice))' * Diagonal(ks.kgrid)
    fold(x) = Vec3{T}(supercell * ((f = supercell \ x); f .- round.(f)))
    return [fold(-sum(wb[ib] * bvecs[ib] * θ[n, ib] for ib in axes(z, 2))) for n in axes(z, 1)]
end

function evaluate(model::Model, ::StengelSpaldin, U::AbstractArray{<:Complex, 3})
    kneighbors = model.kneighbors
    ws = FullMeshWorkspace(model)
    compute_MU_Mt!(ws, kneighbors, model.overlaps, U)
    Ω, z = _omega_stengel_spaldin_fg!(nothing, kneighbors, model.overlaps, U, ws.Mt, ws.MU)
    wb = kneighbors.kstencil.bweights
    ω = [2 * sum(wb[ib] * (1 - abs(z[n, ib])) for ib in axes(z, 2)) for n in axes(z, 1)]
    return StengelSpaldinSpread(Ω, ω, _zone_average_centers(kneighbors.kstencil, z), z)
end
evaluate(model::Model, obj::StengelSpaldin) = evaluate(model, obj, model.gauges)

allocate_workspace(model::Model, ::StengelSpaldin, ::Layout; backend = CPU()) = FullMeshWorkspace(model)

function fg!(F, GU, model::Model, ::StengelSpaldin, U::AbstractArray{<:Complex, 3}, ws::FullMeshWorkspace)
    compute_MU_Mt!(ws, model.kneighbors, model.overlaps, U)
    Ω, _ = _omega_stengel_spaldin_fg!(GU, model.kneighbors, model.overlaps, U, ws.Mt, ws.MU)
    return F === nothing ? nothing : Ω
end

# the center penalty of `ConstrainedCenters`, through the derivative of the
# centers (`_stengel_spaldin_center_penalty_seed`)
allocate_workspace(model::Model, obj::ConstrainedCenters{<:StengelSpaldin}, layout::Layout; backend = CPU()) =
    allocate_workspace(model, obj.objective, layout; backend)

function fg!(
        F, GU, model::Model, obj::ConstrainedCenters{<:StengelSpaldin}, U::AbstractArray{<:Complex, 3},
        ws::FullMeshWorkspace,
    )
    compute_MU_Mt!(ws, model.kneighbors, model.overlaps, U)
    Ω, z = _omega_stengel_spaldin_fg!(
        GU, model.kneighbors, model.overlaps, U, ws.Mt, ws.MU; penalty = (obj.targets, obj.λ),
    )
    F === nothing && return nothing
    return Ω + _center_penalty_value(_zone_average_centers(model.kneighbors.kstencil, z), obj.targets, obj.λ)
end

_progress_columns(Ω::StengelSpaldinSpread, value) = ("Ω" => Ω.Ω,)
