export parallel_transport, plaquette_flux

include("contraction.jl")
include("flux_tree.jl")
include("coulomb_gauge.jl")
include("constant_rotation.jl")

"""
Löwdin-orthonormalized obstruction matrix between kpoints `k1` and `k2` that are
separated by `dk` (fractional coordinates).

`b` is recomputed from the kpoint coordinates rather than assumed to be a unit
vector, so that grids with negative coordinates (e.g. `-0.25` instead of `0.75`,
as produced by `qe/open_grid.x`) are handled correctly.
"""
function overlap_obstruction(U, M, kneighbors, k1::Integer, k2::Integer, dk)
    b = round.(Int, kneighbors.kpoints[k1] + dk - kneighbors.kpoints[k2])
    ib = index_bvector(kneighbors, k1, k2, b)
    Mtkb = view(U, :, :, k1)' * view(M, :, :, ib, k1) * view(U, :, :, k2)
    return lowdin_orthonormalize(Mtkb)
end

"""
Right-multiply the gauge at kpoint `ik` by the pulled-back corner obstruction
`exp(t · log O) = V · diag(exp(t · logd)) · V'`, where `(V, logd)` come from
[`eig_log`](@ref).
"""
function pullback!(U, ik::Integer, V, logd, t::Real)
    Oₖ = V * Diagonal(exp.(t .* logd)) * V'
    view(U, :, :, ik) .= view(U, :, :, ik) * Oₖ
    return nothing
end

"""
Factor the U(1) determinant winding out of an edge obstruction path
`O_path[:, :, i]`, so that the SU(N) contraction ([`matrix_transport`](@ref) or
[`powm`](@ref)) only deals with the special-unitary part. Return
`(O_normalized, logD)`, where `logD` is the continuous (unwrapped) phase of
`det(O_path)` along the path.

The winding is spread *equally over all `n_col` bands* (an `n_col`-th root),
rather than dumped onto a single band, and is reattached afterwards with
[`det_winding_phase`](@ref). This is applied identically to every edge (xy, xz,
yz), so no edge is treated specially.
"""
function factor_det_winding(
        O_path::AbstractArray{Complex{T}, 3}; grid::Union{Nothing, NTuple{2, Int}} = nothing,
    ) where {T <: Real}
    n_col = size(O_path, 1)
    n_k = size(O_path, 3)
    logD = [imag(log(det(view(O_path, :, :, i)))) for i in 1:n_k]
    unwrap_phase!(logD, grid; what = "factor_det_winding: det(O)")
    O_norm = similar(O_path)
    for i in 1:n_k
        O_norm[:, :, i] = exp(-im * logD[i] / n_col) * view(O_path, :, :, i)
    end
    return O_norm, logD
end

"""
Scalar phase reattaching the U(1) determinant winding removed by
[`factor_det_winding`](@ref), spread equally over the `n_col` bands, for
unwrapped determinant phase `logD_i` and interpolation parameter `t`.
"""
det_winding_phase(logD_i::Real, t::Real, n_col::Integer) = exp(im * logD_i * t / n_col)

"""
    plaquette_flux(model, U = model.gauges) -> Array{T, 4}

Non-Abelian Berry flux through every plaquette of the k-mesh, as the largest
absolute eigenphase of the plaquette Wilson loop `O₁₂ O₂₃ O₃₄ O₄₁`, where the
`O` are the polar factors of the link overlaps `U(k)† M(k, b) U(k + b)` around
the four corners. The eigenphases are gauge invariant, so `U` only needs to
be unitary; `model.gauges` is used by default. The result is indexed
`[i, j, k, plane]` by the plaquette's lower corner and the plane `1:3`
(`k₂k₃`, `k₃k₁`, `k₁k₂`); a plane with a single mesh point along one of its
directions is left at zero.

Parallel transport puts the whole flux of a strip onto the link that closes
it (the along-line links are made exactly trivial), so a plaquette flux
approaching π means the mesh cannot resolve the transported gauge: the
frames of neighbouring lines differ by a rotation the discrete contractions
cannot interpret. [`parallel_transport`](@ref) warns above 1 rad (Kane–Mele
on a 6 × 6 mesh, 0.92 rad, still localizes; Bi₂Se₃ on 6³ with 1.9 rad does not).
"""
function plaquette_flux(model::Model{T}, U::AbstractArray{Complex{T}, 3} = model.gauges) where {T <: Real}
    n = kgrid(model)
    _, xyz_k = kpoint_mappings(kpoints(model), n)
    M = model.overlaps
    kneighbors = model.kneighbors
    flux = zeros(T, n[1], n[2], n[3], 3)
    for plane in 1:3
        a, b = mod1(plane + 1, 3), mod1(plane + 2, 3)
        (n[a] > 1 && n[b] > 1) || continue
        da = [c == a ? 1 / n[a] : 0.0 for c in 1:3]
        db = [c == b ? 1 / n[b] : 0.0 for c in 1:3]
        for idx in CartesianIndices((n[1], n[2], n[3]))
            i = collect(Tuple(idx))
            i2 = copy(i); i2[a] = mod1(i[a] + 1, n[a])
            i3 = copy(i2); i3[b] = mod1(i[b] + 1, n[b])
            i4 = copy(i); i4[b] = i3[b]
            k1, k2, k3, k4 = (xyz_k[c...] for c in (i, i2, i3, i4))
            P = overlap_obstruction(U, M, kneighbors, k1, k2, da) *
                overlap_obstruction(U, M, kneighbors, k2, k3, db) *
                overlap_obstruction(U, M, kneighbors, k3, k4, -da) *
                overlap_obstruction(U, M, kneighbors, k4, k1, -db)
            flux[idx, plane] = maximum(abs, angle.(eigvals(P)))
        end
    end
    return flux
end

"""
GLS2019 comb on the `k3 = 0` face: transport along `k1`, corner pullback,
transport along `k2` from every point of the `k1` line, corner pullback, and
the 1-homotopy of the `k2 = 1` seam loop. Overwrites the face of `U`.
"""
function _transport_face_comb!(U, model::Model{T}, xyz_k, tx, ty, log_interp::Bool) where {T <: Real}
    n_kx, n_ky, _ = kgrid(model)
    n_wann = size(U, 2)
    M = model.overlaps
    kneighbors = model.kneighbors
    # 1. propagate along kx
    dk = [1 / n_kx, 0.0, 0.0]
    propagate!(U, kneighbors, M, [xyz_k[i, 1, 1] for i in 1:n_kx], dk)

    # Corner obstruction for dimension d = 1.
    # In GLS2019 paper, ũ(1) = ( τ₁ ũ(0) ) Vₒ, where Vₒ is the obstruction matrix.
    # Here we compute Vₒ = U(nkx)' * M(nkx,1) * U(0), which is the inverse of the
    # Vₒ in the paper, so no minus sign is needed when pulling it back.
    O1 = overlap_obstruction(U, M, kneighbors, xyz_k[end, 1, 1], xyz_k[1, 1, 1], dk)
    V, logd = eig_log(O1)
    for i in 1:n_kx
        pullback!(U, xyz_k[i, 1, 1], V, logd, tx[i])
    end

    # 2. propagate along ky
    dk = [0.0, 1 / n_ky, 0.0]
    for ik in 1:n_kx
        propagate!(U, kneighbors, M, [xyz_k[ik, j, 1] for j in 1:n_ky], dk)
    end

    # corner obstruction
    O2 = overlap_obstruction(U, M, kneighbors, xyz_k[1, end, 1], xyz_k[1, 1, 1], dk)
    V, logd = eig_log(O2)
    for i in 1:n_kx, j in 1:n_ky
        pullback!(U, xyz_k[i, j, 1], V, logd, ty[j])
    end

    # Line obstruction, at ky = 1 along kx = 0 -> 1
    Oxy = zeros(Complex{T}, n_wann, n_wann, n_kx)
    for i in 1:n_kx
        Oxy[:, :, i] = overlap_obstruction(U, M, kneighbors, xyz_k[i, n_ky, 1], xyz_k[i, 1, 1], dk)
    end
    Oxy, logDxy = factor_det_winding(Oxy)

    Uxy = log_interp ? zeros(Complex{T}, n_wann, n_wann, n_kx, n_ky) : matrix_transport(Oxy, ty)
    for i in 1:n_kx, j in 1:n_ky
        base = log_interp ? powm(Oxy[:, :, i], ty[j]) : Uxy[:, :, i, j]
        ik = xyz_k[i, j, 1]
        view(U, :, :, ik) .= view(U, :, :, ik) * (det_winding_phase(logDxy[i], ty[j], n_wann) * base)
    end
    return U
end

"""
Spanning tree of the open `n_a × n_b` rectangle whose faces are the interior
plaquettes `Φbox[a, b]` (`(n_a - 1) × (n_b - 1)`, indexed by the lower corner)
plus the outer face, as the planar complement of the dual spanning tree grown
from the plaquette `root` by Prim's rule "attach the adjacent face of largest
flux" (the outer face last). Returns the primal tree links `(:h, a, b)` joining
`(a, b)–(a+1, b)` and `(:v, a, b)` joining `(a, b)–(a, b+1)`.
"""
function _face_dual_tree(Φbox::AbstractMatrix, root::NTuple{2, Int})
    nfa, nfb = size(Φbox)
    tol = _flux_tolerance(eltype(Φbox))
    n_a, n_b = nfa + 1, nfb + 1
    face(a, b) = (1 <= a <= nfa && 1 <= b <= nfb) ? a + (b - 1) * nfa : nfa * nfb + 1
    outer = nfa * nfb + 1
    flux(f) = f == outer ? -Inf : Φbox[(f - 1) % nfa + 1, (f - 1) ÷ nfa + 1]
    # interior links: (:h, a, b) separates faces (a, b-1) | (a, b); (:v, a, b) separates (a-1, b) | (a, b)
    links = Tuple{Symbol, Int, Int, Int, Int}[]
    for a in 1:(n_a - 1), b in 1:n_b
        push!(links, (:h, a, b, face(a, b - 1), face(a, b)))
    end
    for a in 1:n_a, b in 1:(n_b - 1)
        push!(links, (:v, a, b, face(a - 1, b), face(a, b)))
    end
    intree = falses(outer)
    intree[face(root...)] = true
    dual = falses(length(links))
    for _ in 1:(outer - 1)
        best, bestflux = 0, -Inf
        for (ib, link) in enumerate(links)
            f1, f2 = link[4], link[5]
            xor(intree[f1], intree[f2]) || continue
            f = intree[f1] ? f2 : f1
            if flux(f) > bestflux + tol || best == 0
                best, bestflux = ib, flux(f)
            end
        end
        dual[best] = true
        intree[links[best][4]] = intree[links[best][5]] = true
    end
    return [(kind, a, b) for (ib, (kind, a, b, _, _)) in enumerate(links) if !dual[ib]]
end

"""
Flux-adapted spanning tree on the `k3 = 0` face (Algorithm A of the
coarse-mesh notes). The torus face is cut open into a rectangle whose seams
are placed so that the plaquette of largest [`plaquette_flux`](@ref) sits at
the centre. On the planar rectangle every spanning tree of the vertices has
a complementary spanning tree of the faces (interior plaquettes plus the
outer face), and a closing link carries exactly the flux of the dual subtree
hanging from it. The dual tree is grown from the hottest plaquette by Prim's
rule "attach the adjacent face of largest flux", so hot plaquettes end up
near the dual root and every subtree is cold; the primal tree is its
complement, and the gauge is transported along it from the hot corner. The
seams then carry the non-contractible holonomies and are treated exactly as
in the comb: corner pullbacks and the 1-homotopy of the `k2` seam loop,
which is resolved because neighbouring seam links differ only by the flux
of the plaquette between them.
"""
function _transport_face_flux!(U, model::Model{T}, xyz_k, tx, ty, log_interp::Bool) where {T <: Real}
    n_kx, n_ky, _ = kgrid(model)
    (n_kx >= 2 && n_ky >= 2) || return _transport_face_comb!(U, model, xyz_k, tx, ty, log_interp)
    n_wann = size(U, 2)
    M = model.overlaps
    kneighbors = model.kneighbors
    kpts = kpoints(model)

    # 1. flux map of the k1k2 plane, indexed by the lower corner of each plaquette
    Φ = plaquette_flux(model, U)[:, :, 1, 3]
    ih, jh = Tuple(_hottest_plaquette(Φ))
    # rectangle coordinates (a, b) ↦ mesh indices, with the hottest plaquette at the centre
    ah, bh = n_kx ÷ 2, n_ky ÷ 2
    mi(a) = mod1(a + ih - ah, n_kx)
    mj(b) = mod1(b + jh - bh, n_ky)
    at(a, b) = xyz_k[mi(a), mj(b), 1]

    # 2.–3. dual spanning tree of the faces, primal tree = complement, breadth-first
    #       transport from the hot corner
    Φbox = [Φ[mi(a), mj(b)] for a in 1:(n_kx - 1), b in 1:(n_ky - 1)]
    tree_links = _face_dual_tree(Φbox, (ah, bh))
    neighbours = [Tuple{Int, Int, Vector{Float64}}[] for _ in 1:n_kx, _ in 1:n_ky]
    dkx, dky = [1 / n_kx, 0.0, 0.0], [0.0, 1 / n_ky, 0.0]
    for (kind, a, b) in tree_links
        if kind === :h
            push!(neighbours[a, b], (a + 1, b, dkx)); push!(neighbours[a + 1, b], (a, b, -dkx))
        else
            push!(neighbours[a, b], (a, b + 1, dky)); push!(neighbours[a, b + 1], (a, b, -dky))
        end
    end
    visited = falses(n_kx, n_ky)
    queue = [(ah, bh)]
    visited[ah, bh] = true
    while !isempty(queue)
        a, b = popfirst!(queue)
        for (a2, b2, dk) in neighbours[a, b]
            visited[a2, b2] && continue
            propagate!(U, kneighbors, M, [at(a, b), at(a2, b2)], dk)
            visited[a2, b2] = true
            push!(queue, (a2, b2))
        end
    end
    all(visited) || error("flux-adapted tree does not span the face")

    # 4. seams: corner pullbacks (k1 seam at row 1, k2 seam at column 1) and the
    #    1-homotopy of the k2 seam loop, as in the comb, in rectangle coordinates
    O1 = overlap_obstruction(U, M, kneighbors, at(n_kx, 1), at(1, 1), dkx)
    V, logd = eig_log(O1)
    for a in 1:n_kx, b in 1:n_ky
        pullback!(U, at(a, b), V, logd, tx[a])
    end
    O2 = overlap_obstruction(U, M, kneighbors, at(1, n_ky), at(1, 1), dky)
    V, logd = eig_log(O2)
    for a in 1:n_kx, b in 1:n_ky
        pullback!(U, at(a, b), V, logd, ty[b])
    end
    Oxy = zeros(Complex{T}, n_wann, n_wann, n_kx)
    for a in 1:n_kx
        Oxy[:, :, a] = overlap_obstruction(U, M, kneighbors, at(a, n_ky), at(a, 1), dky)
    end
    Oxy, logDxy = factor_det_winding(Oxy)
    Uxy = log_interp ? nothing : matrix_transport(Oxy, ty)
    for a in 1:n_kx, b in 1:n_ky
        base = log_interp ? powm(Oxy[:, :, a], ty[b]) : Uxy[:, :, a, b]
        ik = at(a, b)
        view(U, :, :, ik) .= view(U, :, :, ik) * (det_winding_phase(logDxy[a], ty[b], n_wann) * base)
    end
    return U
end

"""
    parallel_transport(model::Model{T}; initial_frame=:identity, log_interp=false, tree=:comb, flux_weight=3.0)

Construct a continuous Bloch frame by parallel transport from the first
kpoint along `k1`, then `k2`, then `k3` (`tree = :comb`), or along a
flux-adapted spanning tree of the `k3 = 0` face and then along `k3`
(`tree = :flux_adapted`, the flux-adapted tree of `_transport_face_flux!`), followed by
the obstruction pullbacks of GLS2019 (Gontier, Levitt, Siraj-dine, J. Math. Phys. 60,
031901 (2019)): corner obstructions by the matrix logarithm, edge
obstructions (loops in U(N)) by the column-interpolation 1-homotopy
([`matrix_transport`](@ref)), and the `k3 = 1` face obstruction (a map
`T² → U(N)`) by the torus 2-homotopy of Sec. 4.2.1 (`matrix_transport` with
`grid`). The determinant winding is factored out of every edge and of the
face first ([`factor_det_winding`](@ref)); nonzero windings are the Chern
numbers and are reported with `@warn`, as is a phase jump above π between
neighbouring points (a mesh too coarse to resolve the obstruction).

With `tree = :flux_adapted_3d` (recommended) the whole mesh is transported
along one flux-adapted spanning tree of the open cube and the three torus
seams are each contracted by one face 2-homotopy (`_transport_cube_flux!`),
which replaces the corner/edge/face sequence.

Assumptions:
- the kpoints are contained in a `N1 * N2 * N3` cartesian grid
- the neighbor list must contain the six cartesian neighbors along x, y, z directions

The comb starts at the mesh origin (Γ on a Γ-centered mesh). Flux-adapted
trees start at a corner of a plaquette with maximum flux. Transport propagates
the starting frame along the tree, and the obstruction contractions make the
result periodic. Use this gauge as the start of a maximal localization.

# Keyword arguments
- `initial_frame` selects the frame at the starting k-point `ik`. With
  `:identity` (default), the columns are the Bloch states as supplied. With
  `:model`, the columns are the combinations given by `model.gauges[:, :, ik]`.
- `tree`: `:comb` transports along straight lines (GLS2019); every
  transverse link then carries the Berry flux of a whole strip, which is
  aliased when it exceeds π (see [`plaquette_flux`](@ref)). `:flux_adapted`
  transports the `k3 = 0` face along a spanning tree whose fundamental cycles
  enclose little flux, built from the plaquette-flux map, so the link
  rotations are set by the local curvature; the non-contractible holonomies
  are spread by the same homotopies as for the comb. `:flux_adapted_3d` does
  the same on the whole cube (the layered `:flux_adapted` still transports
  the third direction as a comb): a Dijkstra shortest-path tree with link cost
  `1 + flux_weight · Φ` avoids the hot plaquettes in all three planes, and
  the seam faces `k_d = 1`, `d = 1, 2, 3`, are contracted one after another by
  the torus 2-homotopy with the coordinate along `d` as parameter. On the
  3D BHZ model this leaves no torn link where the layered tree leaves 10 of
  1536 (8³) and the comb 36; see the coarse-mesh notes.
- `flux_weight`: the weight α of the link cost `1 + α·Φ_link` of
  `:flux_adapted_3d`, where `Φ_link` is the largest [`plaquette_flux`](@ref)
  of the plaquettes containing the link. `α = 0` is a breadth-first tree
  from the hot corner; `α ≈ 3` makes a link next to a plaquette of 1 rad as
  expensive as four cold links, which is enough to route the tree around the
  hot region without lengthening every path.
- `log_interp`: contract the edge and face obstructions by a pointwise
  matrix logarithm instead of the homotopies. It is not a homotopy when an
  eigenvalue of the obstruction crosses −1 between neighbouring points,
  which is generic for Kramers pairs and for many bands; kept for
  comparison with the algorithm of Cancès et al. (2017).
"""
function parallel_transport(
        model::Model; initial_frame::Symbol = :identity, log_interp::Bool = false,
        tree::Symbol = :comb, flux_weight::Real = 3.0,
    )
    return _parallel_transport(model, ParallelTransport(; initial_frame, log_interp, tree, flux_weight))
end

function _parallel_transport(model::Model{T}, pt::ParallelTransport) where {T <: Real}
    (; initial_frame, log_interp, tree, flux_weight) = pt
    n_kx, n_ky, n_kz = kgrid(model)
    n_kpts = n_kpoints(model)
    n_wann = n_wannier(model)
    kpts = kpoints(model)

    # start from 0
    tx = collect(0:(n_kx - 1)) / n_kx
    ty = collect(0:(n_ky - 1)) / n_ky
    tz = collect(0:(n_kz - 1)) / n_kz

    k_xyz, xyz_k = kpoint_mappings(kpts, kgrid(model))

    # for overlap matrices
    M = model.overlaps
    kneighbors = model.kneighbors

    # the new gauge
    if initial_frame === :model
        U = deepcopy(model.gauges)
    else
        U = identity_gauge(Complex{T}, n_wann, n_kpts)
    end

    Φ = maximum(plaquette_flux(model, U))
    Φ > 1 && tree === :comb && @warn "parallel_transport: a plaquette carries a Berry flux of \
        $(round(Φ; digits = 2)) rad; the straight-line transport will not be resolved by this k-mesh (see \
        `plaquette_flux`). Use `tree = :flux_adapted`, a denser mesh, or start the localization from a \
        projection gauge instead."

    # the full 3D tree handles the cube and its three seams by itself
    if tree === :flux_adapted_3d
        _transport_cube_flux!(U, model, xyz_k, (tx, ty, tz), log_interp, flux_weight)
        return U, nothing
    end

    # 1.–2. the k3 = 0 face: comb (GLS) or flux-adapted tree, then the face seams
    if tree === :comb
        _transport_face_comb!(U, model, xyz_k, tx, ty, log_interp)
    elseif tree === :flux_adapted
        _transport_face_flux!(U, model, xyz_k, tx, ty, log_interp)
    else
        throw(ArgumentError("tree must be :comb, :flux_adapted or :flux_adapted_3d, got $tree"))
    end

    # 3. Propagate along the third dimension
    dk = [0.0, 0.0, 1 / n_kz]
    for i in 1:n_kx, j in 1:n_ky
        propagate!(U, kneighbors, M, [xyz_k[i, j, k] for k in 1:n_kz], dk)
    end

    # Fix corner
    O4 = overlap_obstruction(U, M, kneighbors, xyz_k[1, 1, n_kz], xyz_k[1, 1, 1], dk)
    V, logd = eig_log(O4)
    for k in 1:n_kz, i in 1:n_kx, j in 1:n_ky
        pullback!(U, xyz_k[i, j, k], V, logd, tz[k])
    end

    # Fix first edge, in x-z plane, at kz = 1 along kx = 0 -> 1
    Oxz = zeros(Complex{T}, n_wann, n_wann, n_kx)
    for i in 1:n_kx
        Oxz[:, :, i] = overlap_obstruction(U, M, kneighbors, xyz_k[i, 1, n_kz], xyz_k[i, 1, 1], dk)
    end
    Oxz, logDxz = factor_det_winding(Oxz)
    Uxz = log_interp ? zeros(Complex{T}, n_wann, n_wann, n_kx, n_kz) : matrix_transport(Oxz, tz)
    for i in 1:n_kx, k in 1:n_kz
        base = log_interp ? powm(Oxz[:, :, i], tz[k]) : Uxz[:, :, i, k]
        W = det_winding_phase(logDxz[i], tz[k], n_wann) * base
        for j in 1:n_ky
            ik = xyz_k[i, j, k]
            view(U, :, :, ik) .= view(U, :, :, ik) * W
        end
    end

    # Fix second edge, in y-z plane, at kz = 1 along ky = 0 -> 1
    Oyz = zeros(Complex{T}, n_wann, n_wann, n_ky)
    for j in 1:n_ky
        Oyz[:, :, j] = overlap_obstruction(U, M, kneighbors, xyz_k[1, j, n_kz], xyz_k[1, j, 1], dk)
    end
    Oyz, logDyz = factor_det_winding(Oyz)
    Uyz = log_interp ? zeros(Complex{T}, n_wann, n_wann, n_ky, n_kz) : matrix_transport(Oyz, tz)
    for j in 1:n_ky, k in 1:n_kz
        base = log_interp ? powm(Oyz[:, :, j], tz[k]) : Uyz[:, :, j, k]
        W = det_winding_phase(logDyz[j], tz[k], n_wann) * base
        for i in 1:n_kx
            ik = xyz_k[i, j, k]
            view(U, :, :, ik) .= view(U, :, :, ik) * W
        end
    end

    # Fix whole surface: the face obstruction (k1, k2) ↦ Vobs(k1, k2) ∈ U(N) at kz = 1
    # is contracted to the identity by a 2-homotopy (GLS2019 Sec. 3.2.3 and 4.2.1),
    # the torus version of the column interpolation used for the edges. A pointwise
    # logarithm (`log_interp`) is not a homotopy when eigenvalues of Vobs cross −1
    # between neighbouring points, which is generic for N ≳ 10 and for Kramers pairs.
    face = zeros(Complex{T}, n_wann, n_wann, n_kx * n_ky)
    flat(i, j) = i + (j - 1) * n_kx
    for i in 1:n_kx, j in 1:n_ky
        face[:, :, flat(i, j)] = overlap_obstruction(U, M, kneighbors, xyz_k[i, j, n_kz], xyz_k[i, j, 1], dk)
    end
    face, logDface = factor_det_winding(face; grid = (n_kx, n_ky))
    Uface = log_interp ? nothing : matrix_transport(face, tz; grid = (n_kx, n_ky))
    for i in 1:n_kx, j in 1:n_ky, k in 1:n_kz
        base = log_interp ? powm(face[:, :, flat(i, j)], tz[k]) : Uface[:, :, flat(i, j), k]
        ik = xyz_k[i, j, k]
        view(U, :, :, ik) .= view(U, :, :, ik) * (det_winding_phase(logDface[flat(i, j)], tz[k], n_wann) * base)
    end

    return U, nothing
end

"""
    compute_error(model, U::Array{Complex{T},3})

Smoothness errors `(ϵ0, ϵ1)` of the model's own gauge and of `U`: the root of
the summed squared deviation from the identity of the overlaps between
neighboring kpoints along each lattice direction, per kpoint.
"""
function compute_error(model::Model{T}, U::AbstractArray{Complex{T}, 3}) where {T <: Real}
    # initial (ϵ0) and final (ϵ1) error
    ϵ0 = 0.0
    ϵ1 = 0.0

    n_kx, n_ky, n_kz = kgrid(model)
    kpts = kpoints(model)
    k_xyz, xyz_k = kpoint_mappings(kpts, kgrid(model))

    M = model.overlaps
    U0 = model.gauges
    kneighbors = model.kneighbors

    epsilon(k1, k2, dk, B) = norm(overlap_obstruction(B, M, kneighbors, k1, k2, dk) - I)^2

    dkx = [1 / n_kx, 0.0, 0.0]
    dky = [0.0, 1 / n_ky, 0.0]
    dkz = [0.0, 0.0, 1 / n_kz]

    for i in 1:n_kx, j in 1:n_ky, k in 1:n_kz
        k1 = xyz_k[i, j, k]

        k2 = xyz_k[i == n_kx ? 1 : i + 1, j, k]
        ϵ0 += epsilon(k1, k2, dkx, U0)
        ϵ1 += epsilon(k1, k2, dkx, U)

        k2 = xyz_k[i, j == n_ky ? 1 : j + 1, k]
        ϵ0 += epsilon(k1, k2, dky, U0)
        ϵ1 += epsilon(k1, k2, dky, U)

        k2 = xyz_k[i, j, k == n_kz ? 1 : k + 1]
        ϵ0 += epsilon(k1, k2, dkz, U0)
        ϵ1 += epsilon(k1, k2, dkz, U)
    end

    ϵ0 = sqrt(ϵ0) / n_kpoints(model)
    ϵ1 = sqrt(ϵ1) / n_kpoints(model)

    return ϵ0, ϵ1
end
