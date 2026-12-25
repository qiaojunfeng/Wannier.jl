# Full three-dimensional flux-adapted transport tree (Algorithm A, weighted-tree
# variant of the coarse-mesh notes, Sec. 4.2) and the uniform treatment of the
# three torus seams by face 2-homotopies.
#
# Notation (open-cube coordinates): the torus mesh is cut open along the three
# seams `k_d = 1` into a box `a = (a₁, a₂, a₃)`, `1 ≤ a_d ≤ N_d`, placed so that
# the plaquette of largest flux sits at the centre; `at(a)` is the k-point index
# of a box vertex. A link along `d` from `a` with `a_d < N_d` is an interior link;
# the link `a_d = N_d → 1` is a seam link. The transport tree spans the interior
# links only, so every seam link is a closing link whose rotation is a
# non-contractible holonomy, and the seam face `O_d : T² → U(N)` collected over
# the transverse torus is contracted by one 2-homotopy per seam.

# Symmetry-related plaquettes can differ by roundoff in the polar factors
# and eigenphases. Keep the first in mesh order within this angular tolerance.
_flux_tolerance(::Type{T}) where {T} = 128 * eps(T)

function _hottest_plaquette(Φ)
    cutoff = maximum(Φ) - _flux_tolerance(eltype(Φ))
    return findfirst(>=(cutoff), Φ)
end

"""
Dijkstra shortest-path tree of the open box `(n1, n2, n3)` from the vertex `root`,
with the link cost `1 + flux_weight * Φ_link` where `Φ_link` is the largest
[`plaquette_flux`](@ref) of the plaquettes containing the link, `link_flux(a, d)`.
Returns the parent vertex and the parent link direction for every vertex
(`0` for the root), in visiting order of increasing distance.
"""
function _flux_dijkstra(
        n::NTuple{3, Int}, root::CartesianIndex{3}, link_flux, flux_weight::Real;
        tol = _flux_tolerance(Float64),
    )
    dist = fill(Inf, n)
    parent = fill(CartesianIndex(0, 0, 0), n)
    parent_dir = zeros(Int, n)
    done = falses(n)
    dist[root] = 0.0
    order = CartesianIndex{3}[]
    unit(d) = CartesianIndex(ntuple(e -> e == d ? 1 : 0, 3))
    # The cost includes one per link. Scale the comparison by the path
    # cost so equal routes keep the first vertex and parent encountered.
    shorter(a, b) = a + tol * a < b
    for _ in 1:prod(n)
        # O(V²) selection: the meshes are a few thousand points at most
        best, bestdist = CartesianIndex(0, 0, 0), Inf
        for v in CartesianIndices(n)
            if !done[v] && shorter(dist[v], bestdist)
                best, bestdist = v, dist[v]
            end
        end
        isinf(bestdist) && error("flux-adapted tree does not span the mesh")
        done[best] = true
        push!(order, best)
        for d in 1:3, s in (-1, 1)
            w = best + s * unit(d)
            (1 <= w[d] <= n[d]) || continue          # seam links are excluded
            done[w] && continue
            lower = s == 1 ? best : w                 # the link is `lower → lower + ê_d`
            c = bestdist + 1 + flux_weight * link_flux(lower, d)
            if shorter(c, dist[w])
                dist[w] = c
                parent[w] = best
                parent_dir[w] = d
            end
        end
    end
    return order, parent, parent_dir
end

"""
Layered spanning tree of the open box: the planar dual tree of
[`_face_dual_tree`](@ref) on the layer `a₃ = root[3]` (the layer of the hottest
plaquette, with the flux map `Φbox` of that layer) and a comb along `k₃` from
every vertex of that layer in both directions. Its fundamental cycles are
local: the dual subtrees in the layer and the `k₃` strips between the layer
and the closing link. Same return values as [`_flux_dijkstra`](@ref).
"""
function _box_tree_layered(n::NTuple{3, Int}, root::CartesianIndex{3}, Φbox::AbstractMatrix)
    parent = fill(CartesianIndex(0, 0, 0), n)
    parent_dir = zeros(Int, n)
    order = CartesianIndex{3}[]
    c0 = root[3]
    neighbours = [Tuple{Int, Int, Int}[] for _ in 1:n[1], _ in 1:n[2]]
    for (kind, a, b) in _face_dual_tree(Φbox, (root[1], root[2]))
        if kind === :h
            push!(neighbours[a, b], (a + 1, b, 1)); push!(neighbours[a + 1, b], (a, b, 1))
        else
            push!(neighbours[a, b], (a, b + 1, 2)); push!(neighbours[a, b + 1], (a, b, 2))
        end
    end
    visited = falses(n[1], n[2])
    queue = [(root[1], root[2])]
    visited[root[1], root[2]] = true
    push!(order, root)
    while !isempty(queue)
        a, b = popfirst!(queue)
        for (a2, b2, d) in neighbours[a, b]
            visited[a2, b2] && continue
            visited[a2, b2] = true
            v = CartesianIndex(a2, b2, c0)
            parent[v] = CartesianIndex(a, b, c0)
            parent_dir[v] = d
            push!(order, v)
            push!(queue, (a2, b2))
        end
    end
    all(visited) || error("flux-adapted tree does not span the layer")
    layer = copy(order)
    for c in [c0 .+ (1:(n[3] - c0)); c0 .- (1:(c0 - 1))]
        for v0 in layer
            v = CartesianIndex(v0[1], v0[2], c)
            parent[v] = CartesianIndex(v0[1], v0[2], c - sign(c - c0))
            parent_dir[v] = 3
            push!(order, v)
        end
    end
    return order, parent, parent_dir
end

"""
Contract the seam face of direction `d`: the obstruction `O_d(x)` of the seam
links `a_d = N_d → 1`, a periodic map over the transverse torus `x = (a_e, a_f)`,
is factored into its determinant winding and its `SU(N)` part, the latter is
contracted by the column-interpolation 2-homotopy ([`matrix_transport`](@ref)
with `grid`) parametrized by the coordinate along `d`, and `U` is multiplied by
the homotopy so that the seam holonomy is spread uniformly over the `N_d`
links along `d`. Returns the largest link eigenphase left on the seam.
"""
function _contract_seam!(U, model::Model{T}, at, d::Integer, t::AbstractVector{T}, log_interp::Bool) where {T <: Real}
    n = Tuple(kgrid(model))
    n_wann = size(U, 2)
    M = model.overlaps
    kneighbors = model.kneighbors
    e, f = filter(!=(d), 1:3)
    dk = [c == d ? 1 / n[d] : 0.0 for c in 1:3]
    flat(x) = x[e] + (x[f] - 1) * n[e]
    O = zeros(Complex{T}, n_wann, n_wann, n[e] * n[f])
    seam(x) = CartesianIndex(ntuple(c -> c == d ? n[d] : x[c], 3))
    head(x) = CartesianIndex(ntuple(c -> c == d ? 1 : x[c], 3))
    for x in CartesianIndices(n)
        x[d] == 1 || continue
        O[:, :, flat(x)] = overlap_obstruction(U, M, kneighbors, at(seam(x)), at(head(x)), dk)
    end
    O, logD = factor_det_winding(O; grid = (n[e], n[f]))
    W = log_interp ? nothing : matrix_transport(O, t; grid = (n[e], n[f]))
    for a in CartesianIndices(n)
        ix = flat(a)
        base = log_interp ? powm(O[:, :, ix], t[a[d]]) : W[:, :, ix, a[d]]
        ik = at(a)
        view(U, :, :, ik) .= view(U, :, :, ik) * (det_winding_phase(logD[ix], t[a[d]], n_wann) * base)
    end
    θ = 0.0
    for x in CartesianIndices(n)
        x[d] == 1 || continue
        Ox = overlap_obstruction(U, M, kneighbors, at(seam(x)), at(head(x)), dk)
        θ = max(θ, maximum(abs, angle.(eigvals(Ox))))
    end
    return θ
end

"""
Resolution of the seam-face map of direction `d` in the gauge `U`: the largest
eigenphase of `O_d(x)† O_d(x′)` over neighbouring points `x, x′` of the
transverse torus. In a tree gauge this is the holonomy of the interior closing
links joining the two seam links, and the 2-homotopy of
[`_contract_seam!`](@ref) is a homotopy only if it stays well below π.
"""
function _seam_resolution(U, model::Model, at, d::Integer)
    n = Tuple(kgrid(model))
    M = model.overlaps
    kneighbors = model.kneighbors
    dk = [c == d ? 1 / n[d] : 0.0 for c in 1:3]
    seam(x) = CartesianIndex(ntuple(c -> c == d ? n[d] : x[c], 3))
    head(x) = CartesianIndex(ntuple(c -> c == d ? 1 : x[c], 3))
    O = Dict{CartesianIndex{3}, Matrix{eltype(U)}}()
    for x in CartesianIndices(n)
        x[d] == 1 || continue
        O[x] = overlap_obstruction(U, M, kneighbors, at(seam(x)), at(head(x)), dk)
    end
    r = 0.0
    for x in keys(O), e in 1:3
        (e != d && n[e] > 1) || continue
        x2 = CartesianIndex(ntuple(c -> c == e ? mod1(x[e] + 1, n[e]) : x[c], 3))
        r = max(r, maximum(abs, angle.(eigvals(O[x]' * O[x2]))))
    end
    return r
end

"""
    link_eigenphases(model, U; threshold = 2.0) -> (θmax, n_torn, n_links)

Largest eigenphase of any link rotation of the gauge `U`, the number of links
whose rotation has an eigenphase above `threshold` (the *torn* links of the
coarse-mesh notes: a rotation the mesh does not resolve), and the number of
links. The eigenphases are those of the polar factors `overlap_obstruction`
of the nearest-neighbour links `k → k + ê_d` of the mesh.
"""
function link_eigenphases(model::Model{T}, U::AbstractArray{Complex{T}, 3}; threshold::Real = 2.0) where {T <: Real}
    n = Tuple(kgrid(model))
    _, xyz_k = kpoint_mappings(kpoints(model), collect(n))
    θmax, n_torn, n_links = zero(T), 0, 0
    for d in 1:3
        n[d] > 1 || continue
        dk = [c == d ? 1 / n[d] : 0.0 for c in 1:3]
        for idx in CartesianIndices(n)
            jdx = CartesianIndex(ntuple(c -> c == d ? mod1(idx[d] + 1, n[d]) : idx[c], 3))
            O = overlap_obstruction(U, model.overlaps, model.kneighbors, xyz_k[idx], xyz_k[jdx], dk)
            θ = maximum(abs, angle.(eigvals(O)))
            θmax = max(θmax, θ)
            n_torn += θ > threshold
            n_links += 1
        end
    end
    return θmax, n_torn, n_links
end

"""
Flux-adapted spanning tree of the whole open cube (all three seams excluded),
followed by the three seam-face 2-homotopies. Two trees rooted at the lower
corner of the hottest plaquette are available (`cube_tree`):

- `:dijkstra`: the shortest-path tree with link cost `1 + flux_weight * Φ_link`
  ([`_flux_dijkstra`](@ref)), whose paths avoid the hot plaquettes in all
  three planes. Its fundamental cycles are not local (the paths to two
  neighbouring far vertices may separate near the root), which is harmless
  when every plaquette is resolved and fatal when a hot spot is not.
- `:layered`: the planar dual tree on the hot layer and a comb along `k₃`
  ([`_box_tree_layered`](@ref)); local cycles, but the `k₃` strips through
  the hot spot accumulate its flux.
- `:auto` (default): run the whole construction for both and keep the gauge
  with fewer torn links ([`link_eigenphases`](@ref) above 2 rad; ties by the
  largest eigenphase). Neither tree wins everywhere: on the 3D BHZ model and
  Kane–Mele the Dijkstra tree leaves no or fewer torn links, on Bi₂Se₃ on 6³
  (a 1.9 rad plaquette at Γ) its seam maps are not resolved and the layered
  tree is far better (16 against 230 torn links). The choice, the resolution
  of the seam-face maps ([`_seam_resolution`](@ref)) and the largest
  interior closing-link eigenphase are logged.

By the flux-dumping lemma of the notes a closing link carries the holonomy of
its fundamental cycle, which is checked a posteriori and reported (`@debug`) as
the largest interior closing-link eigenphase. The seams `d = 1, 2, 3` are then
contracted one after the other by [`_contract_seam!`](@ref); each contraction
keeps the other seam faces periodic maps, so no corner or edge step is needed.
"""
function _transport_cube_flux!(
        U, model::Model{T}, xyz_k, t, log_interp::Bool, flux_weight::Real; cube_tree::Symbol = :auto,
    ) where {T <: Real}
    if cube_tree === :auto
        best, bestkey = nothing, (typemax(Int), Inf)
        for kind in (:dijkstra, :layered)
            Uk = copy(U)
            _transport_cube_flux!(Uk, model, xyz_k, t, log_interp, flux_weight; cube_tree = kind)
            θmax, n_torn, n_links = link_eigenphases(model, Uk)
            @debug "flux-adapted 3D tree: $kind tree leaves $n_torn of $n_links links above 2 rad (largest $(round(θmax; digits = 3)) rad)"
            if n_torn < bestkey[1] || (n_torn == bestkey[1] && θmax + _flux_tolerance(T) < bestkey[2])
                best, bestkey = (kind, Uk), (n_torn, θmax)
            end
        end
        @debug "flux-adapted 3D tree: keeping the $(best[1]) tree"
        U .= best[2]
        return U
    end
    n = Tuple(kgrid(model))
    M = model.overlaps
    kneighbors = model.kneighbors

    # 1. flux map and the placement of the cut: hottest plaquette at the centre of the box
    Φ = plaquette_flux(model, U)
    hot = _hottest_plaquette(Φ)
    ih = CartesianIndex(Tuple(hot)[1:3])
    centre = CartesianIndex(ntuple(d -> max(n[d] ÷ 2, 1), 3))
    shift = ih - centre
    mesh(a) = CartesianIndex(ntuple(d -> mod1(a[d] + shift[d], n[d]), 3))
    at(a) = xyz_k[mesh(a)]
    # largest flux of the (up to four) plaquettes containing the interior link `a → a + ê_d`
    function link_flux(a, d)
        m = mesh(a)
        φ = 0.0
        for e in 1:3
            e == d && continue
            n[e] > 1 || continue
            plane = 6 - d - e
            me = CartesianIndex(ntuple(c -> c == e ? mod1(m[e] - 1, n[e]) : m[c], 3))
            φ = max(φ, Φ[m, plane], Φ[me, plane])
        end
        return φ
    end

    # 2. spanning tree of the open box from the hot corner, and the transport along it
    if cube_tree === :layered && n[1] > 1 && n[2] > 1
        Φbox = [Φ[mesh(CartesianIndex(a, b, centre[3])), 3] for a in 1:(n[1] - 1), b in 1:(n[2] - 1)]
        order, parent, parent_dir = _box_tree_layered(n, centre, Φbox)
    elseif cube_tree === :dijkstra || cube_tree === :layered
        order, parent, parent_dir = _flux_dijkstra(n, centre, link_flux, flux_weight; tol = _flux_tolerance(T))
    else
        throw(ArgumentError("cube_tree must be :auto, :dijkstra or :layered, got $cube_tree"))
    end
    for v in order
        d = parent_dir[v]
        d == 0 && continue
        p = parent[v]
        dk = [c == d ? sign(v[d] - p[d]) / n[d] : 0.0 for c in 1:3]
        propagate!(U, kneighbors, M, [at(p), at(v)], dk)
    end
    r = maximum(_seam_resolution(U, model, at, d) for d in 1:3 if n[d] > 1)
    @debug "flux-adapted 3D tree ($cube_tree): seam-face maps resolved to $(round(r; digits = 3)) rad"

    # 3. a posteriori check: eigenphases of the interior closing links
    θ_close, n_close = 0.0, 0
    for a in CartesianIndices(n), d in 1:3
        a[d] < n[d] || continue
        b = a + CartesianIndex(ntuple(c -> c == d ? 1 : 0, 3))
        (parent[b] == a && parent_dir[b] == d) && continue
        (parent[a] == b && parent_dir[a] == d) && continue
        dk = [c == d ? 1 / n[d] : 0.0 for c in 1:3]
        O = overlap_obstruction(U, M, kneighbors, at(a), at(b), dk)
        θ_close = max(θ_close, maximum(abs, angle.(eigvals(O))))
        n_close += 1
    end
    @debug "flux-adapted 3D tree ($cube_tree): $n_close interior closing links, largest eigenphase $(round(θ_close; digits = 3)) rad"

    # 4. the three seam faces, one 2-homotopy each
    for d in 1:3
        n[d] > 1 || continue
        θ = _contract_seam!(U, model, at, d, t[d], log_interp)
        @debug "seam k$d contracted; largest seam eigenphase $(round(θ; digits = 3)) rad"
    end
    return U
end
