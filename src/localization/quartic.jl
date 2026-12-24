# The quartic gradient energy Q4 of a Bloch frame and the `Quartic` objective
# that minimizes it. Notation follows the quartic-energy note
# (overleaf wannier_ibz, review/q4_functional.tex, "the Q4 note" below),
# whose equation labels anchor the formulas:
#
#   ρ_k   = 2 Σ_{b,n} w_b (1 − Re z_kbn),   z_kbn = e^{i b·c_n} t_n^{(k,b)}     (actual-discrete)
#   Q4    = (1/N_k) Σ_k ρ_k²
#   c_n   = −(1/N_k) Σ_{k,b} w_b b Im ln t_n^{(k,b)}                             (discrete-centers)
#   B_n   = (4/N_k) Σ_{k,b} w_b ρ_k b Im z_kbn                                   (B)
#   K_nn  = −(2 w_b ρ_k/N_k) e^{−i b·c_n} − i w_b (b·B_n)/(2 N_k conj t)         (total-K)
#   G_k  += MU K†,   G_{k+b} += M† U_k K                                         (endpoints)
#
# `t` is the diagonal of M̃ = U(k)† M U(k+b) (`ws.Mt`), `c` the centers of the
# chosen centering (actual: the MV centers of the current gauge; fixed:
# reference positions; raw: zero), `ρ` the per-kpoint density, `B` the
# derivative of Q4 through the moving centers. K is the Wirtinger derivative
# ∂Q4/∂conj(M̃); the canonical gradient `GU` of this package is the real
# gradient 2 ∂Q4/∂conj(U) (see "Gradient convention" in the architecture
# docs), hence the factor 2 on the endpoint assembly. Both endpoints are
# assembled: the bra-only shortcut of `_omega_grad!` needs K paired across
# the Hermiticity pair (k, b), (k+b, −b), which Q4's is not (Q4 note, Sec. "Reverse links").
#
# Bridge: `Quartic.centering` ∈ (:actual, :raw, :fixed) are the modes of the
# Q4 note's implementation plan; `QuarticEnergy.Q4` = Q_{4,c,h}, Q_{4,0,h} or
# Q_{4,a,h} of its Eqs. (actual-discrete) and (centered-discrete).

export Quartic, QuarticEnergy, quartic_energy

"""
    $(TYPEDEF)

The quartic gradient energy of a gauge, the result of [`quartic_energy`](@ref):
the mesh average of the squared first-derivative density of the Bloch frame,
``Q_4 = \\langle \\rho_{\\mathbf{k}}^2 \\rangle`` with
``\\rho_{\\mathbf{k}} = 2 \\sum_{\\mathbf{b},n} w_{\\mathbf{b}}
\\,[1 - \\mathrm{Re}\\, e^{i \\mathbf{b}\\cdot\\mathbf{c}_n}
\\langle u_{n\\mathbf{k}} | u_{n,\\mathbf{k}+\\mathbf{b}} \\rangle]``, which
discretizes ``\\sum_n \\lVert (\\nabla_{\\mathbf{k}} + i\\mathbf{c}_n)
u_{n\\mathbf{k}} \\rVert^2``. In the continuum ``Q_4 = \\Omega^2 +
\\mathrm{Var}(\\rho)`` for the actual centers, with ``\\Omega`` the
Marzari–Vanderbilt spread; a finite value controls the ``W^{1,4}`` norm of the
frame and hence its continuity in three dimensions, which the spread does
not. Units Å⁴.

# Fields
$(FIELDS)
"""
struct QuarticEnergy{T <: Real}
    """the quartic energy ``Q_4 = \\langle \\rho_{\\mathbf{k}}^2 \\rangle``, Å⁴"""
    Q4::T

    """the density ``\\rho_{\\mathbf{k}}`` at every kpoint of the mesh, Å²"""
    ρ::Vector{T}

    """the centers ``\\mathbf{c}_n`` the density is taken about (Cartesian, Å):
    the Wannier centers of the gauge (`:actual`), the references (`:fixed`)
    or zeros (`:raw`)"""
    r::Vector{Vec3{T}}

    """the centering, `:actual`, `:raw` or `:fixed`"""
    centering::Symbol
end

function Base.show(io::IO, ::MIME"text/plain", Q::QuarticEnergy)
    show_indexed_table(
        io, ["center [rx, ry, rz] (Å)"], [fmt_vec3_column(Q.r)]; index_header = "WF"
    )
    println(io, "Quartic energy, $(Q.centering) centering: Q4 = ⟨ρ²⟩")
    labels = ["⟨ρ⟩", "max ρ", "Q4"]
    return show_labelled_values(io, labels, [sum(Q.ρ) / length(Q.ρ), maximum(Q.ρ), Q.Q4])
end

"""
    Quartic(; centering = :actual, references = nothing)

The quartic gradient energy ([`QuarticEnergy`](@ref)) as an [`Objective`](@ref):
its minimizer is the gauge of smallest fourth-power derivative norm. On a
symmetry-constrained target ([`SymmetricModel`](@ref)) its minimum stays
bounded under mesh refinement when a continuous, hence analytic, frame
realizing the target exists, and grows at least like the inverse mesh spacing
when none does, which makes it the refinement test of a Wannier obstruction in
three dimensions, where the spread of an obstructed frame can stay finite.

- `centering = :actual`: the density is taken about the Wannier centers of
  the current gauge, recomputed at every evaluation and differentiated
  through. The centers use the fixed branch guides of the workspace, as the
  spread does.
- `centering = :raw`: about the origin; invariant under constant unitary
  mixing of the Wannier functions, so it need not select compact individual
  orbitals.
- `centering = :fixed`: about `references`, one Cartesian position (Å) per
  Wannier function.

Runs on `Model` with every gauge layout and on `SymmetricModel` with either
evaluation ([`IBZEvaluation`](@ref) by default, with the gradient
seeds symmetrized over Hermiticity pairs). The stencil must have positive weights.

!!! tip "Warm start from the spread minimizer"

    Minimize [`MarzariVanderbilt`](@ref) first, on the same model and constraint, and
    start the quartic minimization from its gauge. At a spread minimizer the
    gradient of ``Q_4 = Ω^2 + \\mathrm{Var}(ρ)`` is that of the variance
    alone, the part specific to this objective, and the quartic minimizer
    lies in the same basin (its spread is within a fraction of a percent of
    the minimum): on the ``8^3`` mesh of Bi₂Se₃ under time reversal the
    constrained quartic minimum is reached in 84 iterations from the
    constrained spread minimizer against 1731 from the projection start.
    The constraints must match: the covariant projection of an unconstrained
    MLWF gauge is a poor start for a constrained run. When the spread
    minimization stops on a vanishing overlap (coarse meshes), start from the
    projection, as `localize(sm, Quartic())` does by default.

    ```julia
    U_ibz = localize(sm)                                   # MarzariVanderbilt
    U_ibz = localize(SymmetricModel(sm; gauges = U_ibz), Quartic())
    ```
"""
struct Quartic{R <: Union{Nothing, Vector{<:Vec3}}, G <: Union{Nothing, Vector{<:Vec3}}} <: Objective
    centering::Symbol
    references::R
    """fixed guiding centers of the center term (actual centering), `nothing`
    for the principal branch, see [`guiding_centers`](@ref)"""
    guiding_centers::G

    function Quartic(; centering::Symbol = :actual, references = nothing, guiding_centers = nothing)
        centering in (:actual, :raw, :fixed) ||
            throw(ArgumentError("centering must be :actual, :raw or :fixed, got :$centering"))
        if centering == :fixed
            references isa Vector{<:Vec3} ||
                throw(ArgumentError("centering = :fixed needs `references`, one Vec3 per Wannier function"))
        elseif references !== nothing
            throw(ArgumentError("`references` are only used with centering = :fixed"))
        end
        guides = _check_guiding_centers(guiding_centers)
        return new{typeof(references), typeof(guides)}(centering, references, guides)
    end
end

"""The quartic energy is a sum of squared neighbor distances only for positive stencil weights."""
function _check_positive_bweights(wb)
    all(>(0), wb) && return nothing
    throw(
        ArgumentError(
            "the quartic energy needs a stencil with positive weights, got $(minimum(wb)); \
            choose a kpoint grid whose finite-difference shells have positive weights"
        )
    )
end

_vanishing_overlap_error(t::Real, n, ik, ib) = DomainError(
    t,
    "quartic energy gradient: the diagonal overlap ⟨u_$n(k)|u_$n(k+b)⟩ vanishes at kpoint $ik, \
    b-vector $ib; the actual-center energy is not differentiable in this gauge. Start from a \
    gauge whose diagonal overlaps do not vanish, or use `Quartic(; centering = :raw)`."
)

"""Centers of the density of `centering`: `r` (the Wannier centers), `references`, or zeros."""
function _quartic_centers(centering::Symbol, references, r::Vector{Vec3{T}}) where {T}
    centering == :actual && return r
    centering == :fixed && return Vec3{T}.(references)
    return zeros(Vec3{T}, length(r))
end

"""
Value and canonical gradient of the quartic energy at the gauge `U` whose
``MU`` and ``\\tilde M`` products are in `MU` and `Mt`. Returns
`(Q4, ρ, c)`: the energy, the per-kpoint densities and the centers of the
density. Writes the Wannier centers of the gauge into `r` (with the branch
guides `guide`), and the real gradient ``2\\,∂Q_4/∂\\bar U`` into `GU` unless
it is `nothing`. `chain = false` omits the derivative through the moving
centers (a test control, never a valid gradient). Q4 note Eqs.
(actual-discrete), (B), (total-K) and (endpoints).
"""
function quartic_fg!(
        GU, r::Vector{Vec3{T}}, kneighbors::KpointNeighbors{T}, M, U, Mt, MU;
        centering::Symbol = :actual, references = nothing,
        guide::AbstractVector{<:Vec3} = zeros(Vec3{T}, length(r)), chain::Bool = true,
    ) where {T <: Real}
    _, nw, nk = size(U)
    bvecs = kneighbors.kstencil.bvectors
    wb = kneighbors.kstencil.bweights
    nbv = length(bvecs)
    _check_positive_bweights(wb)

    center!(r, kneighbors, Mt; guide)
    c = _quartic_centers(centering, references, r)
    length(c) == nw || throw(DimensionMismatch("$(length(c)) centers for $nw Wannier functions"))

    chunks = _kpoint_chunks(nk)
    ρ = zeros(T, nk)
    _foreach_chunk(chunks) do _, ks
        @inbounds for ik in ks, ib in 1:nbv
            b = bvecs[ib]
            for n in 1:nw
                ρ[ik] += 2 * wb[ib] * (1 - real(cis(b ⋅ c[n]) * Mt[n, n, ib, ik]))
            end
        end
    end
    Q4 = sum(abs2, ρ) / nk
    GU === nothing && return Q4, ρ, c

    # derivative through the moving centers, Eq. (B); zero unless the centers
    # move. One partial per kpoint, summed in kpoint order.
    B = zeros(Vec3{T}, nw)
    if centering == :actual && chain
        Bk = zeros(Vec3{T}, nw, nk)
        _foreach_chunk(chunks) do _, ks
            @inbounds for ik in ks, ib in 1:nbv
                b = bvecs[ib]
                for n in 1:nw
                    z = cis(b ⋅ c[n]) * Mt[n, n, ib, ik]
                    Bk[n, ik] += (4 / nk) * wb[ib] * ρ[ik] * imag(z) * b
                end
            end
        end
        for ik in 1:nk, n in 1:nw
            B[n] += Bk[n, ik]
        end
    end

    # the Wirtinger seed K[n, ib, ik] of every link
    K = zeros(Complex{T}, nw, nbv, nk)
    _foreach_chunk(chunks) do _, ks
        @inbounds for ik in ks, ib in 1:nbv
            b = bvecs[ib]
            for n in 1:nw
                t = Mt[n, n, ib, ik]
                K[n, ib, ik] = -(2 * wb[ib] * ρ[ik] / nk) * cis(-(b ⋅ c[n]))
                if centering == :actual && chain
                    # the phase term is undefined where the diagonal overlap
                    # vanishes, as for the spread (see `_omega_grad!`)
                    isfinite(1 / abs(t)) || throw(_vanishing_overlap_error(abs(t), n, ik, ib))
                    K[n, ib, ik] -= im * wb[ib] * (b ⋅ B[n]) / (2 * nk * conj(t))
                end
            end
        end
    end
    # real gradient = 2 × Wirtinger, both kpoints of the link (k and k+b)
    fill!(GU, 0)
    _diagonal_overlap_grad!(GU, kneighbors, M, U, MU, K)
    return Q4, ρ, c
end

"""
    quartic_energy(model, [U]; centering = :actual, references = nothing)
    quartic_energy(sm::SymmetricModel, [U_ibz]; kwargs...)
    quartic_energy(kneighbors, M, U; kwargs...)

The quartic gradient energy ([`QuarticEnergy`](@ref)) of the gauge `U`
(default: the gauge stored in the model) on the overlaps `M` of `model`, with
the density about the Wannier centers of `U` (`centering = :actual`), the
origin (`:raw`) or `references` (`:fixed`); see [`Quartic`](@ref). The branch
guides of the centers are zeros (the principal branch). For a
`SymmetricModel` the covariant IBZ gauge is reconstructed on the full mesh.
"""
function quartic_energy(
        kneighbors::KpointNeighbors{T}, M::AbstractArray{<:Complex, 4}, U::AbstractArray{<:Complex, 3};
        centering::Symbol = :actual, references = nothing,
    ) where {T}
    nb, nw, nk, nbv = size(U, 1), size(U, 2), size(U, 3), n_bvectors(kneighbors)
    MU = zeros(Complex{T}, nb, nw, nbv, nk)
    Mt = zeros(Complex{T}, nw, nw, nbv, nk)
    compute_MU_Mt!(MU, Mt, kneighbors, M, U)
    r = zeros(Vec3{T}, nw)
    Q4, ρ, c = quartic_fg!(nothing, r, kneighbors, M, U, Mt, MU; centering, references)
    return QuarticEnergy(Q4, ρ, c, centering)
end
quartic_energy(model::Model, U::AbstractArray{<:Complex, 3} = model.gauges; kwargs...) =
    quartic_energy(model.kneighbors, model.overlaps, U; kwargs...)

# -------------------------------------------------------------------------
# Quartic objective on a Model
# -------------------------------------------------------------------------

default_layout(model::Model, ::Quartic) = isentangled(model) ? XYLayout() : ULayout()
guiding_centers(obj::Quartic) = obj.guiding_centers

allocate_workspace(model::Model, ::Quartic, ::Layout; backend = CPU()) = FullMeshWorkspace(model)

function fg!(F, GU, model::Model, obj::Quartic, U::AbstractArray{<:Complex, 3}, ws::FullMeshWorkspace)
    compute_MU_Mt!(ws, model.kneighbors, model.overlaps, U)
    Q4, _, _ = quartic_fg!(
        GU, ws.r, model.kneighbors, model.overlaps, U, ws.Mt, ws.MU;
        obj.centering, obj.references, guide = ws.guiding_centers,
    )
    return F === nothing ? nothing : Q4
end

evaluate(model::Model, obj::Quartic, U::AbstractArray{<:Complex, 3}) =
    quartic_energy(model, U; obj.centering, obj.references)
evaluate(model::Model, obj::Quartic) = evaluate(model, obj, model.gauges)

_progress_columns(Q::QuarticEnergy, value) =
    ("Q4" => Q.Q4, "⟨ρ⟩" => sum(Q.ρ) / length(Q.ρ), "max ρ" => maximum(Q.ρ))
