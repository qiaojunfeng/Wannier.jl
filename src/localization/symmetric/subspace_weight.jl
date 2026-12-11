# SubspaceWeight: an objective plus a penalty on the weighted states that the
# Wannier subspace leaves out. Unexported prototype of a soft frozen window.
#
# With the subspace S(k) spanned by the columns of U(k), the state m at k
# lies inside it by the fraction s_m(k) = Σ_n |U_mn(k)|², which is 1 for a
# frozen state. The penalty
#
#     L[U] = (1/N_k) Σ_k Σ_m w_m(k) (1 - s_m(k))
#
# over the full mesh, in units of states per kpoint, pulls the states into
# the subspace in proportion to their weights w_m(k) ≥ 0 instead of forcing
# a chosen set of them. The weights are given at the IBZ kpoints and must be
# equal within a multiplet, so that L is a function of the subspace alone
# and takes the same value at every kpoint of a star.

"""
    SubspaceWeight(objective, weights, μ)

`objective` plus ``\\mu L[U]``, with ``L`` the number of states per kpoint,
weighted by `weights` (`n_bands × n_kpoints` at the IBZ kpoints), that the
subspace of the gauge leaves out. `μ` (Å²) is the price of one left-out
state in units of spread. On a [`SymmetricModel`](@ref).

# Fields
$(FIELDS)
"""
struct SubspaceWeight{O <: Objective, T <: Real} <: Objective
    """the objective to which the penalty is added"""
    objective::O

    """weight of each state at the IBZ kpoints, `n_bands × n_kpoints`"""
    weights::Matrix{T}

    """price of one left-out state, Å²"""
    μ::T
end
guiding_centers(obj::SubspaceWeight) = guiding_centers(obj.objective)
_stops_on_vanishing_overlap(obj::SubspaceWeight) = _stops_on_vanishing_overlap(obj.objective)

default_layout(sm::SymmetricModel, obj::SubspaceWeight) = default_layout(sm, obj.objective)
default_evaluation(sm::SymmetricModel, obj::SubspaceWeight, layout::Layout) =
    default_evaluation(sm, obj.objective, layout)
allocate_workspace(
    sm::SymmetricModel, obj::SubspaceWeight, layout::Layout, evaluation::SymmetricEvaluation; backend = CPU(),
) = allocate_workspace(sm, obj.objective, layout, evaluation; backend)

# the share of each IBZ kpoint in the mesh average: the size of its star
function _star_weights(sc::SymmetryConstraint{T}) where {T}
    members = sc.kpoint_stars.members
    return T[length(m) for m in members] ./ sum(length, members)
end

# L[U] of the covariant IBZ gauge
function subspace_leakage(sm::SymmetricModel, weights::AbstractMatrix{<:Real}, U_ibz::AbstractArray{<:Complex, 3})
    wk = _star_weights(sm.constraint)
    L = zero(eltype(wk))
    @inbounds for ik in axes(U_ibz, 3), m in axes(U_ibz, 1)
        w = weights[m, ik]
        iszero(w) && continue
        s = zero(L)
        for n in axes(U_ibz, 2)
            s += abs2(U_ibz[m, n, ik])
        end
        L += wk[ik] * w * (1 - s)
    end
    return L
end

# The canonical gradient at an IBZ kpoint is that of the mesh sum with respect
# to the gauges of its whole star, as for the spread: -2 μ w_m(k) U_mn(k) times
# the share of the star in the mesh average.
function fg!(F, G_ibz, sm::SymmetricModel, obj::SubspaceWeight, U_ibz::AbstractArray{<:Complex, 3}, ws::Workspace)
    Ω = fg!(F, G_ibz, sm, obj.objective, U_ibz, ws)
    if G_ibz !== nothing
        wk = _star_weights(sm.constraint)
        c = 2 * obj.μ
        @inbounds for ik in axes(U_ibz, 3), n in axes(U_ibz, 2), m in axes(U_ibz, 1)
            G_ibz[m, n, ik] -= c * wk[ik] * obj.weights[m, ik] * U_ibz[m, n, ik]
        end
    end
    F === nothing && return nothing
    return Ω + obj.μ * subspace_leakage(sm, obj.weights, U_ibz)
end
