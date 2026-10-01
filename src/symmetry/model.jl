export SymmetricModel, SymmetricXYLayout, SchurLayout
export SymmetricEvaluation, FullMeshEvaluation, IBZFactorizedEvaluation
export ConstraintRelease, constraint_release

# -----------------------------------------------------------------------------
# Framework integration of symmetry-constrained (SAWF) localization.
#
# `SymmetricModel` bundles everything the IBZ-constrained problem needs; the
# two layouts below pack its IBZ variables; the evaluation objects select
# between the existing full-mesh and IBZ-factorized kernels of
# src/symmetry/localization.jl. This file is plumbing only — all numerics
# live in the kernels it reuses.
# -----------------------------------------------------------------------------

# `SymmetricModel` is the IBZ counterpart of `Model`: the same Bloch data, on the
# IBZ kpoints only, plus the constraint that relates them to the full mesh. The
# spin *product* `SpinModel` sits outside it (`SpinModel{SymmetricModel}`, one
# constraint per channel, per-channel layouts composed by `ProductLayout`),
# never the other way round — see the header of src/spin_model.jl for the
# composition rule and its physics caveat.
"""
    SymmetricModel(model::Model, constraint)

Input of symmetry-constrained (SAWF) localization: the Bloch data of a
[`Model`](@ref) at the IBZ kpoints only, together with the
[`SymmetryConstraint`](@ref) that relates them to the full mesh.

Every array field is indexed by the IBZ kpoints `kpoints`, in the order of
`constraint.kpoint_stars.ibz2fbz`, and the b-vectors follow the global order of
the stencil `kstencil`, the same [`KSpaceStencil`](@ref) as that of the
full-mesh [`Model`](@ref). The accessors ([`n_kpoints`](@ref),
[`kpoints`](@ref), ...) describe the IBZ as well; `kgrid`, `n_bvectors` and
`bweights` describe the mesh and its b shell. There is no `kpb_k`/`kpb_G`: the
neighbor `k + b` of an IBZ kpoint is in general outside the IBZ, and the
kernels reach it through the `neighbor_stars` of the constraint.

`SymmetricModel(model, constraint)` restricts a full-mesh `model` to the IBZ;
[`Model(::SymmetricModel)`](@ref) reconstructs the full mesh, e.g. for
interpolation or a comparison with an unconstrained Wannierization.

Works with [`localize`](@ref) / [`Problem`](@ref) + [`solve`](@ref) like any
other model; the optimization variables are the gauges at the IBZ kpoints, and
the result is the optimized covariant IBZ gauge (expand it to the full mesh
with [`reconstruct_gauges`](@ref)).

# Fields
$(FIELDS)
"""
struct SymmetricModel{T <: Real}
    """crystal structure, see [`Crystal`](@ref)"""
    crystal::Crystal{T}

    """finite-difference stencil, the b-vectors and weights of the full mesh,
    see [`KSpaceStencil`](@ref)"""
    kstencil::KSpaceStencil{T}

    """fractional coordinates of the IBZ kpoints"""
    kpoints::Vector{Vec3{T}}

    """overlap matrices ``M_{\\bm{k},\\bm{b}}`` at the IBZ kpoints (the `.immn`
    data), `n_bands × n_bands × n_bvectors × n_kpoints`"""
    overlaps::Array{Complex{T}, 4}

    """initial gauge at the IBZ kpoints, `n_bands × n_wannier × n_kpoints`"""
    gauges::Array{Complex{T}, 3}

    """energy eigenvalues at the IBZ kpoints, `n_bands × n_kpoints`, in eV"""
    eigenvalues::Matrix{T}

    """mask of frozen states at the IBZ kpoints, see [`Model`](@ref)"""
    frozen_states::BitMatrix

    """mask of the states that may enter the disentangled subspace at the IBZ
    kpoints, see [`Model`](@ref)"""
    included_states::BitMatrix

    """the symmetry tables relating the IBZ to the full mesh, see
    [`SymmetryConstraint`](@ref)"""
    constraint::SymmetryConstraint{T}

    function SymmetricModel{T}(
            crystal::Crystal, kstencil::KSpaceStencil{T}, overlaps::AbstractArray{<:Complex, 4},
            gauges::AbstractArray{<:Complex, 3}, eigenvalues::AbstractMatrix{<:Real},
            frozen_states::AbstractMatrix{Bool}, included_states::AbstractMatrix{Bool},
            constraint::SymmetryConstraint{T},
        ) where {T <: Real}
        sc = constraint
        isapprox(kstencil, sc.neighbor_stars.kstencil) || throw(
            ArgumentError("the stencil is not the one the symmetry constraint was built on")
        )
        nb, nw, nki, nbv = n_bands(sc), n_wannier(sc), n_kpoints(sc), n_bvectors(sc)
        size(overlaps) == (nb, nb, nbv, nki) || throw(
            DimensionMismatch("overlaps must have size ($nb, $nb, $nbv, $nki), got $(size(overlaps))")
        )
        size(gauges) == (nb, nw, nki) || throw(
            DimensionMismatch("gauges must have size ($nb, $nw, $nki), got $(size(gauges))")
        )
        for (name, A) in (
                ("eigenvalues", eigenvalues), ("frozen_states", frozen_states),
                ("included_states", included_states),
            )
            size(A) == (nb, nki) ||
                throw(DimensionMismatch("$name must have size ($nb, $nki), got $(size(A))"))
        end
        check_frozen_states(frozen_states, nw)
        check_included_states(included_states, frozen_states, nw)
        _check_included_multiplets(included_states, sc)
        # as the Model constructor: every state of an isolated manifold is frozen
        frozen = nb == nw ? trues(size(frozen_states)) : BitMatrix(frozen_states)
        kpts = sc.kpoint_stars.kpoints_fbz[sc.kpoint_stars.ibz2fbz]
        return new{T}(
            Crystal{T}(crystal), kstencil, kpts, Array{Complex{T}, 4}(overlaps),
            Array{Complex{T}, 3}(gauges), Matrix{T}(eigenvalues), frozen,
            BitMatrix(included_states), sc,
        )
    end
end

"""
    SymmetricModel(crystal, kstencil, overlaps, gauges, eigenvalues, frozen_states,
                   included_states, constraint)

A `SymmetricModel` from its IBZ arrays, see [`SymmetricModel`](@ref).
`kstencil` must be the stencil `constraint` was built on.
"""
SymmetricModel(
    crystal::Crystal, kstencil::KSpaceStencil, overlaps::AbstractArray{<:Complex, 4},
    gauges::AbstractArray{<:Complex, 3}, eigenvalues::AbstractMatrix{<:Real},
    frozen_states::AbstractMatrix{Bool}, included_states::AbstractMatrix{Bool},
    constraint::SymmetryConstraint{T},
) where {T} = SymmetricModel{T}(
    crystal, kstencil, overlaps, gauges, eigenvalues, frozen_states, included_states, constraint
)

# restriction of a full-mesh model to the IBZ: the constraint pins the operation of
# each star representative to the identity, so the IBZ data are index slices
function SymmetricModel(model::Model, constraint::SymmetryConstraint)
    sc = constraint
    n_kpoints(model) == n_kpoints_fbz(sc) ||
        error("model must live on the full mesh of the symmetry constraint")
    isapprox(kpoints(model), sc.kpoint_stars.kpoints_fbz) ||
        error("model and symmetry constraint have different kpoints")
    iks = sc.kpoint_stars.ibz2fbz
    return SymmetricModel(
        model.crystal, model.kneighbors.kstencil,
        model.overlaps[:, :, :, iks], model.gauges[:, :, iks],
        model.eigenvalues[:, iks], model.frozen_states[:, iks],
        model.included_states[:, iks], sc,
    )
end

"""
    Model(sm::SymmetricModel)

The full-mesh [`Model`](@ref) of `sm`: overlaps from
[`reconstruct_overlaps`](@ref), gauges from [`reconstruct_gauges`](@ref), and
eigenvalues and masks copied along each star. The inverse of
`SymmetricModel(model, sm.constraint)` for a model whose data are symmetric.
"""
function Model(sm::SymmetricModel)
    sc = sm.constraint
    iki = [first(pair) for pair in sc.kpoint_stars.fbz2ibz]
    kneighbors = KpointNeighbors(sm.kstencil, sc.kpoint_stars.kpoints_fbz)
    return Model(
        sm.crystal, kneighbors,
        reconstruct_overlaps(sm.overlaps, sc), reconstruct_gauges(sm.gauges, sc),
        reconstruct_eigenvalues(sm.eigenvalues, sc),
        sm.frozen_states[:, iki], sm.included_states[:, iki],
    )
end

# The covariance projector mixes bands within each little-group multiplet, so
# the included states must be a union of multiplets at every IBZ kpoint:
# otherwise projecting a gauge refills the rows of the excluded states.
function _check_included_multiplets(included_ibz::AbstractMatrix{Bool}, sc::SymmetryConstraint)
    all(included_ibz) && return nothing
    for iki in 1:n_kpoints(sc)
        inc = included_ibz[:, iki]
        exc = .!inc
        any(exc) || continue
        for (d, _, _) in sc.projector.entries[iki]
            norm(d[inc, exc]) < 1.0e-5 * max(1, norm(d)) || throw(
                ArgumentError(
                    "included states cut a degenerate multiplet at IBZ kpoint $iki; " *
                        "move the window or projectability boundary off the degeneracy",
                ),
            )
        end
    end
    return nothing
end

n_atoms(sm::SymmetricModel) = n_atoms(sm.crystal)
n_kpoints(sm::SymmetricModel) = n_kpoints(sm.constraint)
n_kpoints_fbz(sm::SymmetricModel) = n_kpoints_fbz(sm.constraint)
n_bvectors(sm::SymmetricModel) = n_bvectors(sm.constraint)
n_bands(sm::SymmetricModel) = n_bands(sm.constraint)
n_wannier(sm::SymmetricModel) = n_wannier(sm.constraint)
kpoints(sm::SymmetricModel) = sm.kpoints
kgrid(sm::SymmetricModel) = kgrid(sm.kstencil)
bweights(sm::SymmetricModel) = bweights(sm.kstencil)
isentangled(sm::SymmetricModel) = n_bands(sm) > n_wannier(sm)
isisolated(sm::SymmetricModel) = n_bands(sm) == n_wannier(sm)
CrystalBase.real_lattice(sm::SymmetricModel) = sm.crystal.lattice
CrystalBase.reciprocal_lattice(sm::SymmetricModel) = reciprocal_lattice(sm.kstencil)

# the ↑↓ overlaps of a `SpinModel` stay on the full mesh
_n_kpoints_mesh(sm::SymmetricModel) = n_kpoints_fbz(sm)

_same_system(up::SymmetricModel, dn::SymmetricModel) =
    isapprox(up.crystal, dn.crystal) &&
    isapprox(up.kstencil, dn.kstencil) &&
    isapprox(up.constraint.kpoint_stars.kpoints_fbz, dn.constraint.kpoint_stars.kpoints_fbz) &&
    up.constraint.kpoint_stars.ibz2fbz == dn.constraint.kpoint_stars.ibz2fbz

"""
    set_disentanglement_states!(sm::SymmetricModel; kwargs...)

As [`set_disentanglement_states!(::Model)`](@ref), at the IBZ kpoints. The
projectability of `sm.gauges` is averaged over each degenerate multiplet, whose
states are related by symmetry, and the included states must not cut a
multiplet.
"""
function set_disentanglement_states!(sm::SymmetricModel; kwargs...)
    projectability = _multiplet_average(total_projectability(sm.gauges), sm.eigenvalues)
    frozen, included = disentanglement_states(sm.eigenvalues, projectability; kwargs...)
    nw = n_wannier(sm)
    check_frozen_states(frozen, nw)
    check_included_states(included, frozen, nw)
    _check_included_multiplets(included, sm.constraint)
    isisolated(sm) && fill!(frozen, true)
    sm.frozen_states .= frozen
    sm.included_states .= included
    return sm
end

"""
    feasibility_report(sm::SymmetricModel; rtol = 1e-3)

Pointwise feasibility counts `m_f ≤ m_w ≤ m_b` for the model's constraint and
frozen subspace; see [`feasibility_report(::SymmetryConstraint, ::AbstractMatrix{Bool})`](@ref).
"""
feasibility_report(sm::SymmetricModel; kwargs...) = feasibility_report(
    sm.constraint, sm.frozen_states; kpoints_ibz = kpoints(sm), kwargs...,
)

"""
    feasibility_report(sm::SymmetricModel, isym, projections; frozen_ibz = nothing, rtol = 1e-3)

[`feasibility_report(::KpointNeighbors, ::WannierIO.Isym, projections, lattice)`](@ref)
of the candidate `projections` on the full mesh and the lattice of `sm`.
"""
feasibility_report(sm::SymmetricModel, isym::WannierIO.Isym, projections; kwargs...) =
    feasibility_report(
    KpointNeighbors(sm.kstencil, sm.constraint.kpoint_stars.kpoints_fbz), isym, projections,
    real_lattice(sm); kwargs...,
)

"""
    TightBindingModel(sm::SymmetricModel, U_ibz; real_space = MinimumDistance(),
                      centers = :gauge, atol = 1e-4, operators = (;))

Tight-binding model of the symmetry-constrained IBZ gauge `U_ibz`, expanded
with [`reconstruct_gauges`](@ref) on the full mesh of [`Model(sm)`](@ref), with
one-shot real-space symmetry closure under the constraint's own
[`WannierSymmetry`](@ref); no separate symmetry argument.

`centers` selects the Wannier centers that define the real-space replica
selection and the closure mapping. `:gauge` (default) computes them from the
gauged model, so the domain is built around where the WFs actually are, as
the plain `TightBindingModel(::Model)` does; the symmetry translations are
recomputed from those centers and checked within `atol`, which fails loudly
for a gauge that is covariant only to a loose optimizer tolerance. `:target`
keeps the constraint's prescribed centers. The two agree exactly when every
target sits on a Wyckoff position without free parameters; otherwise a
covariant gauge may place a center anywhere along the free direction and
`:gauge` follows it.
"""
function TightBindingModel(
        sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3};
        real_space::RealSpaceScheme = MinimumDistance(),
        centers::Symbol = :gauge,
        atol::Real = 1.0e-4,
        operators::NamedTuple = (;),
    )
    sc = sm.constraint
    size(U_ibz, 3) == n_kpoints(sc) || throw(
        DimensionMismatch("gauge has $(size(U_ibz, 3)) kpoints; expected the $(n_kpoints(sc)) IBZ kpoints")
    )
    full = Model(sm)
    gauged = Model(full, full.kneighbors, full.overlaps, reconstruct_gauges(U_ibz, sc))
    symmetry = sc.wannier_symmetry
    if centers === :gauge
        inverse_lattice = inv(real_lattice(gauged))
        fractional = [Vec3(inverse_lattice * c) for c in center(gauged)]
        symmetry = WannierSymmetry(symmetry.symops, symmetry.orbital_reps, fractional; symmetry.spinors, atol)
    elseif centers !== :target
        throw(ArgumentError("centers must be :gauge or :target, got :$centers"))
    end
    return TightBindingModel(gauged; real_space, symmetry, operators)
end

"""
    covariance_residual(U_ibz, sm::SymmetricModel)
    reconstruction_residual(U_fbz, U_ibz, sm::SymmetricModel)
    symmetry_residual(U_fbz, sm::SymmetricModel)
    symmetry_overlap(U_fbz, sm::SymmetricModel, isym)
    kramers_overlap(U_fbz, sm::SymmetricModel)

Forward to the [`SymmetryConstraint`](@ref) methods with `sm.constraint`.
"""
covariance_residual(U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel) =
    covariance_residual(U_ibz, sm.constraint)
reconstruction_residual(
    U_fbz::AbstractArray{<:Complex, 3}, U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel,
) = reconstruction_residual(U_fbz, U_ibz, sm.constraint)
symmetry_residual(U_fbz::AbstractArray{<:Complex, 3}, sm::SymmetricModel) =
    symmetry_residual(U_fbz, sm.constraint)
symmetry_overlap(U_fbz::AbstractArray{<:Complex, 3}, sm::SymmetricModel, isym::Integer) =
    symmetry_overlap(U_fbz, sm.constraint, isym)
kramers_overlap(U_fbz::AbstractArray{<:Complex, 3}, sm::SymmetricModel) =
    kramers_overlap(U_fbz, sm.constraint)

"""
Result of [`constraint_release`](@ref): how strongly a covariant gauge would
lower its spread if the symmetry constraint were released.

Gradients are measured in the kpoint-averaged metric
`⟨X, Y⟩ = (1/N_k) Σ_k Re tr(X(k)† Y(k))`, so a unit step is a gauge change of
unit root-mean-square Frobenius norm per kpoint, and the numbers do not scale
with the mesh.

# Fields
$(FIELDS)
"""
struct ConstraintRelease{T <: Real}
    """spread of the covariant gauge (Å²)"""
    omega::T

    """escape force `f_sb`: norm of the part of the unconstrained Riemannian
    spread gradient that the symmetry constraint forbids (Å² per unit step),
    i.e. the initial rate at which the spread decreases when the constraint is
    released"""
    force::T

    """norm of the symmetry-allowed part of the same gradient, in the same
    units: the stationarity residual of the constrained problem, small at a
    converged symmetric gauge"""
    residual::T

    """spread decrease `ΔΩ₁` of a line search along the escape direction
    (Å²): a lower bound on how far the spread lies above the unconstrained
    minimum, `omega - gain ≥ min Ω`"""
    gain::T

    """length of that line-search step, in the metric above"""
    step::T
end

function Base.show(io::IO, ::MIME"text/plain", r::ConstraintRelease)
    println(io, "ConstraintRelease:")
    return show_labelled_values(
        io, ["Ω (Å²)", "escape force (Å²)", "allowed residual (Å²)", "one-step gain ΔΩ₁ (Å²)", "step"],
        [r.omega, r.force, r.residual, r.gain, r.step],
    )
end

"""
    constraint_release(sm::SymmetricModel, U_ibz; max_step = 1.0) -> ConstraintRelease

Diagnose how strongly the covariant IBZ gauge `U_ibz` is held by the
symmetry constraint, without running an unconstrained localization.

The gauge is expanded to the full mesh, where the unconstrained problem
lives: orthonormal gauges containing the frozen states, with no relation
between kpoints. Bands whose degenerate multiplet the state selection cuts
(those the covariance projector masks) stay excluded, because the IBZ data do
not reconstruct their overlaps on the full mesh; invariant subspaces kept
inside such multiplets are excluded as well. The spread gradient is projected onto the tangent space of
that manifold (the Riemannian gradient) and split into the part generated by
covariant IBZ variations and the rest. The first is the gradient of the
constrained problem ([`ConstraintRelease`](@ref) `residual`); the second, the
escape direction, is what the constraint forbids, and its norm is the escape
force. The component normal to the orthonormal manifold, which the ambient
ratio of `symmetry_breaking_force!` includes, is discarded: no admissible
gauge change can follow it.

The escape force is first order. `gain` adds the curvature: the spread
decrease of a line search along the escape direction, with steps up to
`max_step` (retracted onto the admissible gauges by the `XYLayout`
frozen-subspace repair). It costs a few spread evaluations and bounds the
gap to the unconstrained minimum from below; a small force with a small gain
means the symmetric gauge is close to a stationary point of the free problem.
"""
function constraint_release(
        sm::SymmetricModel{T}, U_ibz::AbstractArray{<:Complex, 3}; max_step::Real = 1.0,
    ) where {T}
    sc = sm.constraint
    size(U_ibz) == (n_bands(sc), n_wannier(sc), n_kpoints(sc)) || throw(
        DimensionMismatch("gauge has size $(size(U_ibz)); expected $((n_bands(sc), n_wannier(sc), n_kpoints(sc)))")
    )
    model = Model(sm)
    U = reconstruct_gauges(U_ibz, sc)
    nk = size(U, 3)
    # Bands whose multiplet the window cuts (masked by the covariance
    # projector) stay excluded: their reconstructed overlaps on the star
    # members come from non-unitary d(ĥ) and belong to no consistent band
    # basis, so the IBZ data do not define a free problem on them.
    covariant_ibz = reduce(hcat, sc.projector.covariant_bands)
    included_ibz = sm.included_states .& covariant_ibz
    iki = [first(pair) for pair in sc.kpoint_stars.fbz2ibz]
    frozen, included = model.frozen_states, model.included_states .& covariant_ibz[:, iki]

    # Riemannian gradient on the full-mesh admissible manifold, in the
    # kpoint-averaged metric (hence the factor nk)
    G = omega_grad(model.kneighbors, model.overlaps, U)
    g = similar(G)
    for ik in 1:nk
        view(g, :, :, ik) .= nk .* _admissible_tangent(
            view(U, :, :, ik), view(G, :, :, ik), view(frozen, :, ik), view(included, :, ik)
        )
    end
    allowed = _symmetric_part(g, U_ibz, sc, sm.frozen_states, included_ibz)
    escape = g .- allowed
    rms(X) = sqrt(sum(abs2, X) / nk)
    omega = spread(model, U).Ω
    force, residual = rms(escape), rms(allowed)
    # an escape part at roundoff level relative to the whole gradient has no
    # direction to search (e.g. when symmetric criticality makes it vanish)
    force > sqrt(eps(T)) * rms(g) || return ConstraintRelease{T}(omega, force, residual, zero(T), zero(T))

    # line search along the unit escape direction
    direction = escape ./ (-force)
    xy = _xy_structure(frozen, n_wannier(model), included)
    release(s) = spread(model, _xy_retract(U .+ s .* direction, frozen, xy)).Ω
    # halve the step from `max_step` until the spread has decreased and the
    # next smaller step is worse again, which brackets the minimum
    steps, values = T[], T[]
    s = T(max_step)
    ibest = 0
    while s > T(max_step) * sqrt(eps(T))
        push!(steps, s)
        push!(values, release(s))
        ibest = argmin(values)
        values[ibest] < omega && ibest < lastindex(values) && break
        s /= 2
    end
    values[ibest] < omega || return ConstraintRelease{T}(omega, force, residual, zero(T), zero(T))
    lo = ibest == lastindex(steps) ? zero(T) : steps[ibest + 1]
    hi = ibest == firstindex(steps) ? steps[ibest] : steps[ibest - 1]
    opt = Optim.optimize(release, lo, hi, Optim.Brent())
    step, best = Optim.minimum(opt) < values[ibest] ?
        (Optim.minimizer(opt), Optim.minimum(opt)) : (steps[ibest], values[ibest])
    return ConstraintRelease{T}(omega, force, residual, omega - best, step)
end

function Base.show(io::IO, ::MIME"text/plain", sm::SymmetricModel{T}) where {T}
    println(
        io, "SymmetricModel{", T, "}: ", formula_prefix(sm.crystal), n_bands(sm), " bands → ",
        n_wannier(sm), " WFs, ", n_kpoints(sm), " of ", n_kpoints_fbz(sm),
        " kpoints in the IBZ (", join(kgrid(sm), " × "), "), ", n_bvectors(sm), " b-vectors",
    )
    show_nested(io, sm.crystal)
    println(io)
    show_nested(io, sm.kstencil)
    println(io)

    symops = sm.constraint.wannier_symmetry.symops
    n_antiunitary = count(op -> op.time_reversal, symops)
    print(io, "  symmetry: ", length(symops), " operations")
    n_antiunitary > 0 && print(io, ", ", n_antiunitary, " with time reversal")
    return nothing
end

function Base.show(io::IO, sm::SymmetricModel)
    return print(
        io, "SymmetricModel(", formula_prefix(sm.crystal), n_bands(sm), " bands, ",
        n_wannier(sm), " WFs, ", n_kpoints(sm), "/", n_kpoints_fbz(sm), " kpoints)",
    )
end

# starting IBZ gauge: the model's gauge projected onto the covariant subspace
_initial_U_ibz(sm::SymmetricModel) = project_covariant(sm.gauges, sm.constraint)

# -----------------------------------------------------------------------------
# SymmetricXYLayout — (X, Y) blocks at the IBZ kpoints
# -----------------------------------------------------------------------------

"""
Evaluation strategy for a symmetry-constrained localization problem.

The strategy is independent of the gauge [`Layout`](@ref): it changes how the
objective and canonical gauge gradient are evaluated, without changing the
optimizer variables or the map from those variables to the IBZ gauge.
"""
abstract type SymmetricEvaluation end

"""
    FullMeshEvaluation()

Reference evaluation that reconstructs the gauge on the full Brillouin-zone
mesh, applies the ordinary full-mesh objective, and pulls its canonical gauge
gradient back to the irreducible mesh.
"""
struct FullMeshEvaluation <: SymmetricEvaluation end

"""
    IBZFactorizedEvaluation()

Production evaluation that keeps every band-dimensional product on the
irreducible mesh and evaluates full-mesh star contributions through the
symmetry-reconstruction identities.
"""
struct IBZFactorizedEvaluation <: SymmetricEvaluation end

"""
    SymmetricXYLayout()

[`Layout`](@ref) for [`SymmetricModel`](@ref): `x` packs the `(X, Y)`
disentanglement blocks at the IBZ kpoints as one contiguous vector. Every
`X` is stored in full; each `Y` stores only its active
`(n_bands-n_frozen) × (n_wannier-n_frozen)` block. Gauge assembly applies
the covariance projector [`project_covariant!`](@ref); gradient pullback
applies the (self-adjoint) projector before the compact `XY` chain rule.
"""
struct SymmetricXYLayout <: Layout end

function SymmetricXYLayout(path::Symbol)
    throw(
        ArgumentError(
            "SymmetricXYLayout no longer selects the evaluation strategy; " *
                "use SymmetricXYLayout() with evaluation=FullMeshEvaluation() or " *
                "evaluation=IBZFactorizedEvaluation() (received :$path)",
        )
    )
end

function initial_parameters(sm::SymmetricModel, ::SymmetricXYLayout)
    frozen = sm.frozen_states
    xy = _xy_structure(frozen, n_wannier(sm), sm.included_states)
    return _initial_xy_parameters(_initial_U_ibz(sm), frozen, xy)
end

# Both symmetric workspaces expose the same `U_ibz`/`G_ibz`/`X_ibz`/`Y_ibz`/
# `frozen_ibz` fields, so one assembly/pullback pair serves both evaluation paths.
function assemble_gauge!(sm::SymmetricModel, ::SymmetricXYLayout, x::AbstractVector, ws)
    assemble_gauge!(ws.U_ibz, ws.X_ibz, ws.Y_ibz, ws.xy, x)
    return project_covariant!(ws.U_ibz, sm.constraint)
end

function pullback_gradient!(
        g::AbstractVector, sm::SymmetricModel, ::SymmetricXYLayout, ws
    )
    project_covariant!(ws.G_ibz, sm.constraint)
    return pullback_gradient!(g, ws.xy, ws.X_ibz, ws.Y_ibz, ws.G_ibz)
end

function finalize_result(sm::SymmetricModel, ::SymmetricXYLayout, x)
    sc = sm.constraint
    xy = _xy_structure(sm.frozen_states, n_wannier(sc), sm.included_states)
    T = eltype(x)
    X = zeros(T, n_wannier(sc), n_wannier(sc), n_kpoints(sc))
    Y = zeros(T, n_bands(sc), n_wannier(sc), n_kpoints(sc))
    U_ibz = similar(Y)
    _initialize_compact_y!(Y, xy)
    assemble_gauge!(U_ibz, X, Y, xy, x)
    return project_covariant!(U_ibz, sc)
end

function manifold(sm::SymmetricModel, ::SymmetricXYLayout)
    return XYManifold(_xy_structure(sm.frozen_states, n_wannier(sm), sm.included_states))
end

# -----------------------------------------------------------------------------
# SchurLayout — flat real Schur-block parameter vector
# -----------------------------------------------------------------------------

"""
    SchurLayout(sm::SymmetricModel; rtol = 1e-3)

[`Layout`](@ref) for [`SymmetricModel`](@ref), and its default: `x` is the
flat REAL vector of per-(IBZ kpoint, irrep class) Schur block parameters. The
layout owns the [`SchurBasis`](@ref) of `sm`, built once by
[`schur_basis`](@ref) from the constraint and the IBZ frozen mask. Fewer
parameters than [`SymmetricXYLayout`](@ref), no projector calls, and exact
little-group covariance (including anti-unitary elements) by construction;
optimized on the [`SchurManifold`](@ref). Irrep matching is deterministic.
An infeasible constraint, inconsistent representation data or a failed
magnetic-corepresentation classification raise an error at construction; no
linear-averaging fallback is used to bypass the gauge constraints. Pass
[`SymmetricXYLayout`](@ref) explicitly to optimize through the covariance
projector instead.

# Fields
$(FIELDS)
"""
struct SchurLayout{T <: Real} <: Layout
    """the [`SchurBasis`](@ref) of `sm`, built once by
    [`schur_basis`](@ref) from the constraint and the IBZ frozen mask"""
    basis::SchurBasis{T}
end

SchurLayout(sm::SymmetricModel; rtol::Real = 1.0e-3) =
    SchurLayout(
    schur_basis(
        sm.constraint, sm.frozen_states; rtol, included_ibz = sm.included_states
    )
)

Base.show(io::IO, layout::SchurLayout) =
    print(io, "SchurLayout(", layout.basis.nx, " parameters)")

"""
Workspace for the [`SchurLayout`](@ref): the scratch space selected by the
independent [`SymmetricEvaluation`](@ref), plus a copy of the current parameter
vector. The latter is stashed by `assemble_gauge!` because the Schur-gradient
pullback needs the parameters again.

# Fields
$(FIELDS)
"""
struct SchurWorkspace{T, W} <: Workspace
    """the scratch space selected by the [`SymmetricEvaluation`](@ref)
    (the workspace of [`SymmetricXYLayout`](@ref) for that evaluation)"""
    inner::W

    """copy of the current flat real Schur parameter vector, stashed by
    `assemble_gauge!` for the Schur-gradient pullback"""
    x::Vector{T}
end

_smallest_diagonal_overlap(ws::SchurWorkspace) = _smallest_diagonal_overlap(ws.inner)

initial_parameters(sm::SymmetricModel, layout::SchurLayout) =
    initial_parameters(_initial_U_ibz(sm), layout.basis)

function assemble_gauge!(
        sm::SymmetricModel, layout::SchurLayout, x::AbstractVector, ws::SchurWorkspace
    )
    copyto!(ws.x, x)
    return assemble_gauge!(ws.inner.U_ibz, layout.basis, x)
end

pullback_gradient!(
    g::AbstractVector, sm::SymmetricModel, layout::SchurLayout, ws::SchurWorkspace
) = pullback_gradient!(g, layout.basis, ws.x, ws.inner.G_ibz)

function finalize_result(sm::SymmetricModel{T}, layout::SchurLayout, x) where {T}
    sc = sm.constraint
    U_ibz = zeros(Complex{T}, n_bands(sc), n_wannier(sc), n_kpoints(sc))
    return assemble_gauge!(U_ibz, layout.basis, x)
end

manifold(sm::SymmetricModel, layout::SchurLayout) = SchurManifold(layout.basis)

# -----------------------------------------------------------------------------
# Variance objective on a SymmetricModel
# -----------------------------------------------------------------------------

"""
    spread(sm::SymmetricModel, [obj], U_ibz)

The spread of the covariant IBZ gauge `U_ibz` on the full mesh, i.e. that of
`reconstruct_gauges(U_ibz, sm.constraint)` on [`Model(sm)`](@ref), evaluated on
the IBZ. Without `U_ibz`, the spread of the starting gauge: `sm.gauges`
projected onto the covariant subspace.

This is the value the IBZ-factorized objective minimizes. It agrees with the
full-mesh spread to the precision of the little-group representations of the
`.isym` data (typically ``10^{-7}`` relative), which limits how covariant
`U_ibz` can be.
"""
spread(sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3}) =
    spread_ibz(sm.overlaps, U_ibz, sm.constraint)
spread(sm::SymmetricModel) = spread(sm, _initial_U_ibz(sm))
spread(sm::SymmetricModel, ::Variance, U_ibz::AbstractArray{<:Complex, 3}) = spread(sm, U_ibz)
spread(sm::SymmetricModel, obj::CenteredVariance, U_ibz::AbstractArray{<:Complex, 3}) =
    omega_center(spread(sm, U_ibz); obj.r0, obj.λ)
spread(sm::SymmetricModel, obj::Union{Variance, CenteredVariance}) =
    spread(sm, obj, _initial_U_ibz(sm))

# the canonical gradient of the constrained problem lives at the IBZ kpoints
_canonical_gradient(ws::SymmetricFullMeshWorkspace) = ws.G_ibz
_canonical_gradient(ws::IBZFactorizedWorkspace) = ws.G_ibz
_canonical_gradient(ws::SchurWorkspace) = ws.inner.G_ibz

default_layout(sm::SymmetricModel, ::Union{Variance, CenteredVariance}) = SchurLayout(sm)

default_evaluation(
    ::SymmetricModel, ::Union{Variance, CenteredVariance},
    ::Layout,
) = IBZFactorizedEvaluation()

function allocate_workspace(
        sm::SymmetricModel, ::Union{Variance, CenteredVariance},
        ::SymmetricXYLayout, ::FullMeshEvaluation; backend = CPU(),
    )
    return SymmetricFullMeshWorkspace(Model(sm), sm.constraint)
end

function allocate_workspace(
        sm::SymmetricModel, ::Union{Variance, CenteredVariance},
        ::SymmetricXYLayout, ::IBZFactorizedEvaluation; backend = CPU(),
    )
    return IBZFactorizedWorkspace(
        sm.frozen_states, sm.constraint, sm.included_states
    )
end

function allocate_workspace(
        sm::SymmetricModel{T}, obj::Union{Variance, CenteredVariance},
        layout::SchurLayout, evaluation::SymmetricEvaluation; backend = CPU(),
    ) where {T}
    inner = allocate_workspace(sm, obj, SymmetricXYLayout(), evaluation; backend)
    return SchurWorkspace(inner, zeros(T, layout.basis.nx))
end

# `U_ibz` is the covariant IBZ gauge assembled by the layout (normally aliasing the
# workspace buffer the kernels read); `G_ibz` receives the *unprojected*
# canonical gradient dΩ/dU*(ki) — projecting is the layout's job.
function fg!(
        F, G_ibz, sm::SymmetricModel,
        ::Variance, U_ibz::AbstractArray{<:Complex, 3},
        ws::IBZFactorizedWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    return _fg_transport_core!(F, G_ibz, sm.overlaps, sm.constraint, ws)
end

fg!(
    F, G_ibz, sm::SymmetricModel,
    obj::Variance, U_ibz::AbstractArray{<:Complex, 3}, ws::SchurWorkspace,
) = fg!(F, G_ibz, sm, obj, U_ibz, ws.inner)

function fg!(
        F, G_ibz, sm::SymmetricModel,
        ::Variance, U_ibz::AbstractArray{<:Complex, 3},
        ws::SymmetricFullMeshWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    return _fg_fullmesh_core!(F, G_ibz, ws.model, sm.constraint, ws)
end

# -----------------------------------------------------------------------------
# CenteredVariance objective on a SymmetricModel
# -----------------------------------------------------------------------------

# The center penalty rides along inside the penalty-aware gradient kernels
# (the same hook as `omega_grad!` in src/spread.jl); its value term is the
# same `Ωc = λ Σₙ |rₙ − r0ₙ|²` as `omega_center`, computed from the WF
# centers the core leaves behind.
_omega_center_value(r, r0, λ) = λ * sum(n -> sum(abs2, r[n] - r0[n]), eachindex(r0))

function fg!(
        F, G_ibz, sm::SymmetricModel,
        obj::CenteredVariance, U_ibz::AbstractArray{<:Complex, 3},
        ws::IBZFactorizedWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    pen = center_penalty(obj.r0, obj.λ)
    Ω = _fg_transport_core!(F, G_ibz, pen, sm.overlaps, sm.constraint, ws)
    F === nothing && return nothing
    return Ω + _omega_center_value(ws.r, obj.r0, obj.λ)
end

fg!(
    F, G_ibz, sm::SymmetricModel,
    obj::CenteredVariance, U_ibz::AbstractArray{<:Complex, 3}, ws::SchurWorkspace,
) = fg!(F, G_ibz, sm, obj, U_ibz, ws.inner)

function fg!(
        F, G_ibz, sm::SymmetricModel,
        obj::CenteredVariance, U_ibz::AbstractArray{<:Complex, 3},
        ws::SymmetricFullMeshWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    pen = center_penalty(obj.r0, obj.λ)
    Ω = _fg_fullmesh_core!(F, G_ibz, pen, ws.model, sm.constraint, ws)
    F === nothing && return nothing
    return Ω + _omega_center_value(ws.full.r, obj.r0, obj.λ)
end
