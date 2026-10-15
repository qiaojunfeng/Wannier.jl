# Principal angles between the Wannier subspaces at a kpoint and its neighbor,
# for every mesh pair (k, b): the gauge-invariant resolution test of a mesh
# (SI of the IBZ paper, Remark "Local feasibility and global Wannier
# representability", case (ii) of the vanishing-overlap discussion). The
# singular values of M̃(k,b) = U(k)† M(k,b) U(k+b) are the cosines of these
# angles; for an isolated group they are those of M(k,b) itself and do not
# depend on the gauge, and Σ_b w_b Σ_i sin²θ_i averaged over k is the
# gauge-invariant spread Ω_I.

export PrincipalAngles, subspace_angles

"""
    $(TYPEDEF)

The principal angles between the Wannier subspaces at the kpoint and the
neighbor of every pair ``(\\mathbf{k}, \\mathbf{b})`` of the
finite-difference stencil, the result of [`subspace_angles`](@ref). With
``\\sigma_i`` the singular values of ``\\widetilde{M}^{(\\mathbf{k},\\mathbf{b})} = U(\\mathbf{k})^\\dagger
M^{(\\mathbf{k},\\mathbf{b})} U(\\mathbf{k}+\\mathbf{b})``,
``\\theta_i = \\arccos \\sigma_i`` with ``0 \\le \\theta_1 \\le \\dots \\le
\\theta_{N_W} \\le \\pi/2``.

# Fields
$(FIELDS)
"""
struct PrincipalAngles{T <: Real}
    """the angles in radians, `n_wannier × n_bvectors × n_kpoints`, sorted in
    increasing order along the first dimension"""
    θ::Array{T, 3}
end

"""
    subspace_angles(kneighbors, M, U) -> PrincipalAngles
    subspace_angles(model::Model, U = model.gauges)
    subspace_angles(model::SymmetricModel)

The principal angles between the Wannier subspaces at the kpoint and the
neighbor of every mesh pair, see [`PrincipalAngles`](@ref).

For an isolated group (`n_bands == n_wannier`) the angles are those between
the occupied subspaces at ``\\mathbf{k}`` and ``\\mathbf{k}+\\mathbf{b}``:
independent of the gauge, a property of the overlaps `M` alone. For an
entangled window they are the angles between the subspaces the gauge `U`
selects, bounded below by those of the window.

The angles are a resolution test of the mesh that needs no optimization and
no threshold: once the mesh resolves the subspace, the largest angle of every
pair shrinks in proportion to the mesh spacing, and a pair whose angle does
not, or approaches ``\\pi/2``, is unresolved; there every gauge has small
diagonal overlaps and a localization can stop on a vanishing one whatever
its initial gauge. The gauge-invariant spread is ``\\Omega_I = N_k^{-1}
\\sum_{\\mathbf{k},\\mathbf{b}} w_{\\mathbf{b}} \\sum_i \\sin^2
\\theta_i``, see [`spread`](@ref). The angles also decide whether the
parallel-transport construction, which takes the polar factor of these
overlaps along a path, is well defined.

# Arguments
- `kneighbors`: the kpoints and their neighbors, see [`KpointNeighbors`](@ref)
- `M`: the overlaps, `n_bands × n_bands × n_bvectors × n_kpoints`
- `U`: the gauge, `n_bands × n_wannier × n_kpoints`

A `SymmetricModel` is expanded to the full mesh first.
"""
function subspace_angles(
        kneighbors::KpointNeighbors, M::AbstractArray{<:Complex, 4}, U::AbstractArray{<:Complex, 3}
    )
    Mt = transform_gauge(M, kneighbors.kpb_k, U)
    nw, _, n_bvecs, nk = size(Mt)
    T = real(eltype(Mt))
    θ = zeros(T, nw, n_bvecs, nk)
    for ik in 1:nk, ib in 1:n_bvecs
        σ = svdvals(view(Mt, :, :, ib, ik))
        # svdvals returns descending singular values: ascending angles
        θ[:, ib, ik] .= acos.(clamp.(σ, -one(T), one(T)))
    end
    return PrincipalAngles(θ)
end

subspace_angles(model::Model, U::AbstractArray{<:Complex, 3} = model.gauges) =
    subspace_angles(model.kneighbors, model.overlaps, U)

subspace_angles(model::SymmetricModel) = subspace_angles(Model(model))

"""
    pair_maximum(angles::PrincipalAngles) -> Matrix

The largest principal angle of every pair, `n_bvectors × n_kpoints`.
"""
pair_maximum(angles::PrincipalAngles) = dropdims(maximum(angles.θ; dims = 1); dims = 1)

"""
    Base.maximum(angles::PrincipalAngles)

The largest principal angle of the whole mesh.
"""
Base.maximum(angles::PrincipalAngles) = maximum(angles.θ)

function Base.show(io::IO, ::MIME"text/plain", angles::PrincipalAngles)
    θmax = pair_maximum(angles)
    ib, ik = Tuple(argmax(θmax))
    println(io, "PrincipalAngles of $(size(angles.θ, 1)) Wannier subspaces on $(size(angles.θ, 3)) kpoints, $(size(angles.θ, 2)) b-vectors")
    @printf(io, "  largest angle: %.4f rad (%.1f°) at kpoint %d, b-vector %d\n", θmax[ib, ik], rad2deg(θmax[ib, ik]), ik, ib)
    sorted = sort(vec(θmax))
    @printf(io, "  median of the per-pair largest angle: %.4f rad\n", sorted[(length(sorted) + 1) ÷ 2])
    return nothing
end
