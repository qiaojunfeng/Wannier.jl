export SymmetricModel, SymmetricXYLayout, SchurLayout
export SymmetricEvaluation, FullMeshEvaluation, IBZFactorizedEvaluation

# -----------------------------------------------------------------------------
# Framework integration of symmetry-constrained (SAWF) localization.
#
# `SymmetricModel` bundles everything the IBZ-constrained problem needs; the
# two layouts below pack its IBZ variables; the evaluation objects select
# between the existing full-mesh and IBZ-factorized kernels of
# src/symmetry/localization.jl. This file is plumbing only — all numerics
# live in the kernels it reuses.
# -----------------------------------------------------------------------------

# The wrapped-model type `M` is a free parameter, today always `Model`.
# `SymmetricModel` is a *decorator* (one gauge + one constraint); the spin
# *product* `SpinModel` sits outside it (`SpinModel{SymmetricModel}`, one
# constraint per channel, per-channel layouts composed by `ProductLayout`),
# never the other way round — see the header of src/spin_model.jl for the
# composition rule and its physics caveat.
"""
    SymmetricModel(model, constraint)

Model-side bundle for symmetry-constrained (SAWF) localization.

Wraps a full-mesh [`Model`](@ref) whose stencil uses the *global* b-vector
ordering (see [`globalize_bvector_ordering`](@ref)) and whose overlaps were
reconstructed from the IBZ, together with the [`SymmetryConstraint`](@ref)
tables. The IBZ data (`.immn` overlaps, gauges, eigenvalues, frozen mask) are
index slices of the full-mesh arrays at `constraint.ibz2fbz`; see
[`overlaps_ibz`](@ref).

The wrapper is parametric on the wrapped model type (`SymmetricModel{M}`,
today `M = Model`); see the comment above for the composition rule and its
physics caveat.

Works with [`localize`](@ref) / [`Problem`](@ref) + [`solve`](@ref) like any
other model; the optimization variables are the gauges at the IBZ kpoints
only, and the returned gauge is the `(U_fbz, U_ibz)` pair of the optimized
covariant gauge reconstructed on the full mesh plus its IBZ representative.
"""
struct SymmetricModel{M, T <: Real}
    model::M
    constraint::SymmetryConstraint{T}

    # suppress the default constructor, which is more specific than the
    # validating one below and would bypass it
    SymmetricModel{M, T}(model::M, constraint::SymmetryConstraint{T}) where {M, T <: Real} =
        new{M, T}(model, constraint)
end

function SymmetricModel(model, constraint::SymmetryConstraint{T}) where {T}
    n_bands(model) == constraint.nbands && n_wannier(model) == constraint.nwann ||
        error("model and symmetry constraint sizes do not match")
    n_kpoints(model) == constraint.nk_fbz ||
        error("model must live on the full mesh of the symmetry constraint")
    n_bvectors(model) == constraint.nbvecs ||
        error("model stencil must carry the global b shell of the symmetry constraint")
    _check_included_multiplets(model.included_states, constraint)
    return SymmetricModel{typeof(model), T}(model, constraint)
end

# The covariance projector mixes bands within each little-group multiplet, so
# the included states must be a union of multiplets at every IBZ kpoint:
# otherwise projecting a gauge refills the rows of the excluded states.
function _check_included_multiplets(included::AbstractMatrix{Bool}, sc::SymmetryConstraint)
    all(included) && return nothing
    for iki in 1:sc.nk_ibz
        inc = included[:, sc.ibz2fbz[iki]]
        exc = .!inc
        any(exc) || continue
        for (d, _, _) in sc.projector[iki]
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

# accessors forward to the inner full-mesh model; generic in the wrapped
# type — any `M` supporting `MODEL_ACCESSORS` works
for f in MODEL_ACCESSORS
    @eval $f(sm::SymmetricModel) = $f(sm.model)
end

"""Number of IBZ kpoints (the kpoints carrying optimization variables)."""
n_kpoints_ibz(sm::SymmetricModel) = sm.constraint.nk_ibz

"""
    overlaps_ibz(sm::SymmetricModel)

The IBZ overlaps `M(k_i, b)` (the `.immn` data, `n_bands × n_bands ×
n_bvectors × n_kpoints_ibz`, global b ordering) as a view of the full-mesh
`overlaps` at the star representatives `constraint.ibz2fbz`. The constraint
pins the representative's symmetry operation to the identity, so this slice is
what `reconstruct_overlaps` copied there verbatim.
"""
overlaps_ibz(sm::SymmetricModel) = view(sm.model.overlaps, :, :, :, sm.constraint.ibz2fbz)

"""Frozen-band mask restricted to the IBZ kpoints."""
frozen_states_ibz(sm::SymmetricModel) = sm.model.frozen_states[:, sm.constraint.ibz2fbz]
"""Included-state mask restricted to the IBZ kpoints."""
included_states_ibz(sm::SymmetricModel) = sm.model.included_states[:, sm.constraint.ibz2fbz]

"""
    feasibility_report(sm::SymmetricModel; rtol = 1e-3)

Pointwise feasibility counts `m_f ≤ m_w ≤ m_b` for the model's constraint and
frozen subspace; see [`feasibility_report(::SymmetryConstraint, ::AbstractMatrix{Bool})`](@ref).
"""
feasibility_report(sm::SymmetricModel; kwargs...) = feasibility_report(
    sm.constraint, frozen_states_ibz(sm);
    kpoints_ibz = kpoints(sm)[sm.constraint.ibz2fbz], kwargs...,
)

"""
    TightBindingModel(sm::SymmetricModel, U; real_space = MinimumDistance(),
                      centers = :gauge, atol = 1e-4, operators = (;))

Tight-binding model of the symmetry-constrained gauge `U`, either the IBZ
gauge (`n_kpoints_ibz` kpoints, expanded with [`reconstruct_gauges`](@ref)) or
the full-mesh gauge, with one-shot real-space symmetry closure under the
constraint's own [`WannierSymmetry`](@ref); no separate symmetry argument.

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
        sm::SymmetricModel, U::AbstractArray{<:Complex, 3};
        real_space::RealSpaceScheme = MinimumDistance(),
        centers::Symbol = :gauge,
        atol::Real = 1.0e-4,
        operators::NamedTuple = (;),
    )
    sc = sm.constraint
    U_fbz = if size(U, 3) == sc.nk_fbz
        U
    elseif size(U, 3) == sc.nk_ibz
        reconstruct_gauges(U, sc)
    else
        throw(
            DimensionMismatch(
                "gauge has $(size(U, 3)) kpoints; expected $(sc.nk_ibz) (IBZ) or $(sc.nk_fbz) (full mesh)"
            )
        )
    end
    gauged = Model(sm.model, sm.model.kstencil, sm.model.overlaps, U_fbz)
    symmetry = sc.wannier_symmetry
    if centers === :gauge
        inverse_lattice = inv(real_lattice(gauged))
        fractional = [Vec3(inverse_lattice * c) for c in center(gauged)]
        symmetry = WannierSymmetry(symmetry.symops, symmetry.orbital_reps, fractional; atol)
    elseif centers !== :target
        throw(ArgumentError("centers must be :gauge or :target, got :$centers"))
    end
    return TightBindingModel(gauged; real_space, symmetry, operators)
end

"""
    constraint_residual(U_fbz, sm::SymmetricModel)
    reconstruction_residual(U_fbz, U_ibz, sm::SymmetricModel)

Forward to the [`SymmetryConstraint`](@ref) methods with `sm.constraint`.
"""
constraint_residual(U_fbz::AbstractArray{<:Complex, 3}, sm::SymmetricModel) =
    constraint_residual(U_fbz, sm.constraint)
reconstruction_residual(
    U_fbz::AbstractArray{<:Complex, 3}, U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel,
) = reconstruction_residual(U_fbz, U_ibz, sm.constraint)
covariance_residual(U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel) =
    covariance_residual(U_ibz, sm.constraint)

function Base.show(io::IO, ::MIME"text/plain", sm::SymmetricModel)
    println(io, "SymmetricModel:")
    println(io, "  n_bands        =  ", n_bands(sm))
    println(io, "  n_wannier      =  ", n_wannier(sm))
    println(io, "  n_kpoints      =  ", n_kpoints(sm), " (FBZ)")
    print(io, "  n_kpoints_ibz  =  ", n_kpoints_ibz(sm))
    return nothing
end

# starting IBZ gauge: the model's IBZ slices projected onto the covariant subspace
function _initial_U_ibz(sm::SymmetricModel)
    U0 = extract_ibz_gauges(sm.model.gauges, sm.constraint)
    return project_covariant!(U0, sm.constraint)
end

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

function initial_parameters(::SymmetricXYLayout, sm::SymmetricModel)
    frozen = frozen_states_ibz(sm)
    xy = _xy_structure(frozen, n_wannier(sm), included_states_ibz(sm))
    return _initial_xy_parameters(_initial_U_ibz(sm), frozen, xy)
end

# Both symmetric workspaces expose the same `U_ibz`/`G_ibz`/`X_ibz`/`Y_ibz`/
# `frozen_ibz` fields, so one assembly/pullback pair serves both evaluation paths.
function assemble_gauge!(::SymmetricXYLayout, x::AbstractVector, sm::SymmetricModel, ws)
    assemble_gauge!(ws.U_ibz, ws.X_ibz, ws.Y_ibz, x, ws.xy)
    return project_covariant!(ws.U_ibz, sm.constraint)
end

function pullback_gradient!(
        g::AbstractVector, ::SymmetricXYLayout, sm::SymmetricModel, ws
    )
    project_covariant!(ws.G_ibz, sm.constraint)
    return pullback_gradient!(g, ws.G_ibz, ws.X_ibz, ws.Y_ibz, ws.xy)
end

function finalize_result(::SymmetricXYLayout, x, sm::SymmetricModel)
    sc = sm.constraint
    xy = _xy_structure(frozen_states_ibz(sm), sc.nwann, included_states_ibz(sm))
    T = eltype(x)
    X = zeros(T, sc.nwann, sc.nwann, sc.nk_ibz)
    Y = zeros(T, sc.nbands, sc.nwann, sc.nk_ibz)
    U_ibz = similar(Y)
    _initialize_compact_y!(Y, xy)
    assemble_gauge!(U_ibz, X, Y, x, xy)
    project_covariant!(U_ibz, sc)
    return reconstruct_gauges(U_ibz, sc), U_ibz
end

function manifold(::SymmetricXYLayout, sm::SymmetricModel)
    return XYManifold(_xy_structure(frozen_states_ibz(sm), n_wannier(sm), included_states_ibz(sm)))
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
"""
struct SchurLayout{T <: Real} <: Layout
    basis::SchurBasis{T}
end

SchurLayout(sm::SymmetricModel; rtol::Real = 1.0e-3) =
    SchurLayout(
    schur_basis(
        sm.constraint, frozen_states_ibz(sm); rtol, included_ibz = included_states_ibz(sm)
    )
)

Base.show(io::IO, layout::SchurLayout) =
    print(io, "SchurLayout(", layout.basis.nx, " parameters)")

"""
Workspace for the [`SchurLayout`](@ref): the scratch space selected by the
independent [`SymmetricEvaluation`](@ref), plus a copy of the current parameter
vector. The latter is stashed by `assemble_gauge!` because the Schur-gradient
pullback needs the parameters again.
"""
struct SchurWorkspace{T, W}
    inner::W
    x::Vector{T}
end

_smallest_diagonal_overlap(ws::SchurWorkspace) = _smallest_diagonal_overlap(ws.inner)

initial_parameters(layout::SchurLayout, sm::SymmetricModel) =
    initial_parameters(_initial_U_ibz(sm), layout.basis)

function assemble_gauge!(
        layout::SchurLayout, x::AbstractVector, sm::SymmetricModel, ws::SchurWorkspace
    )
    copyto!(ws.x, x)
    return assemble_gauge!(ws.inner.U_ibz, x, layout.basis)
end

pullback_gradient!(
    g::AbstractVector, layout::SchurLayout, sm::SymmetricModel, ws::SchurWorkspace
) = pullback_gradient!(g, ws.inner.G_ibz, ws.x, layout.basis)

function finalize_result(layout::SchurLayout, x, sm::SymmetricModel{<:Any, T}) where {T}
    sc = sm.constraint
    U_ibz = zeros(Complex{T}, sc.nbands, sc.nwann, sc.nk_ibz)
    assemble_gauge!(U_ibz, x, layout.basis)
    return reconstruct_gauges(U_ibz, sc), U_ibz
end

manifold(layout::SchurLayout, sm::SymmetricModel) = SchurManifold(layout.basis)

# -----------------------------------------------------------------------------
# Variance objective on a SymmetricModel
# -----------------------------------------------------------------------------

# `show_every` reports the full-mesh spread of the reconstructed gauge
_progress_spread(obj::Union{Variance, CenteredVariance}, sm::SymmetricModel, (U_fbz, _)::Tuple) =
    _progress_spread(obj, sm.model, U_fbz)
_input_spread(obj::Union{Variance, CenteredVariance}, sm::SymmetricModel) =
    _input_spread(obj, sm.model)

# the canonical gradient of the constrained problem lives at the IBZ kpoints
_canonical_gradient(ws::SymmetricFullMeshWorkspace) = ws.G_ibz
_canonical_gradient(ws::SymmetricTransportWorkspace) = ws.G_ibz
_canonical_gradient(ws::SchurWorkspace) = ws.inner.G_ibz

default_layout(::Union{Variance, CenteredVariance}, sm::SymmetricModel) = SchurLayout(sm)

default_evaluation(
    ::Union{Variance, CenteredVariance}, ::SymmetricModel,
    ::Layout,
) = IBZFactorizedEvaluation()

function allocate_workspace(
        ::Union{Variance, CenteredVariance}, sm::SymmetricModel,
        ::SymmetricXYLayout, ::FullMeshEvaluation; backend = CPU(),
    )
    return SymmetricFullMeshWorkspace(sm.model, sm.constraint)
end

function allocate_workspace(
        ::Union{Variance, CenteredVariance}, sm::SymmetricModel,
        ::SymmetricXYLayout, ::IBZFactorizedEvaluation; backend = CPU(),
    )
    return SymmetricTransportWorkspace(
        sm.model.eigenvalues, sm.model.frozen_states, sm.constraint, sm.model.included_states
    )
end

function allocate_workspace(
        obj::Union{Variance, CenteredVariance}, sm::SymmetricModel{<:Any, T},
        layout::SchurLayout, evaluation::SymmetricEvaluation; backend = CPU(),
    ) where {T}
    inner = allocate_workspace(obj, sm, SymmetricXYLayout(), evaluation; backend)
    return SchurWorkspace(inner, zeros(T, layout.basis.nx))
end

# `U_ibz` is the covariant IBZ gauge assembled by the layout (normally aliasing the
# workspace buffer the kernels read); `G_ibz` receives the *unprojected*
# canonical gradient dΩ/dU*(ki) — projecting is the layout's job.
function fg!(
        F, G_ibz, ::Variance,
        U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel,
        ws::SymmetricTransportWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    return _fg_transport_core!(F, G_ibz, overlaps_ibz(sm), sm.constraint, ws)
end

fg!(
    F, G_ibz, obj::Variance,
    U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel, ws::SchurWorkspace,
) = fg!(F, G_ibz, obj, U_ibz, sm, ws.inner)

function fg!(
        F, G_ibz, ::Variance,
        U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel,
        ws::SymmetricFullMeshWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    return _fg_fullmesh_core!(F, G_ibz, sm.model, sm.constraint, ws)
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
        F, G_ibz, obj::CenteredVariance,
        U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel,
        ws::SymmetricTransportWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    pen = center_penalty(obj.r0, obj.λ)
    Ω = _fg_transport_core!(F, G_ibz, pen, overlaps_ibz(sm), sm.constraint, ws)
    F === nothing && return nothing
    return Ω + _omega_center_value(ws.r, obj.r0, obj.λ)
end

fg!(
    F, G_ibz, obj::CenteredVariance,
    U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel, ws::SchurWorkspace,
) = fg!(F, G_ibz, obj, U_ibz, sm, ws.inner)

function fg!(
        F, G_ibz, obj::CenteredVariance,
        U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel,
        ws::SymmetricFullMeshWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    pen = center_penalty(obj.r0, obj.λ)
    Ω = _fg_fullmesh_core!(F, G_ibz, pen, sm.model, sm.constraint, ws)
    F === nothing && return nothing
    return Ω + _omega_center_value(ws.full.r, obj.r0, obj.λ)
end

"""
    localize(sm::SymmetricModel; evaluation=IBZFactorizedEvaluation(), kwargs...)

Symmetry-constrained (SAWF) localization: minimize the MV spread over
covariant gauges parameterized at the IBZ kpoints only, via [`Variance`](@ref)
+ [`SchurLayout`](@ref), evaluated with [`IBZFactorizedEvaluation`](@ref) by
default. Returns `(U_fbz, U_ibz)`. `kwargs` forward to [`OptimLBFGS`](@ref).
The layout and evaluation can be selected independently, for example
`localize(Variance(), sm, SymmetricXYLayout())` (covariance projector instead
of the exact Schur parameterization) or
`localize(Variance(), sm, SchurLayout(sm); evaluation=FullMeshEvaluation())`.
"""
function localize(
        sm::SymmetricModel;
        evaluation::SymmetricEvaluation = IBZFactorizedEvaluation(),
        kwargs...,
    )
    return localize(Variance(), sm; evaluation, kwargs...)
end

function localize(
        objective::Union{Variance, CenteredVariance},
        sm::SymmetricModel;
        evaluation::SymmetricEvaluation = IBZFactorizedEvaluation(),
        kwargs...,
    )
    layout = default_layout(objective, sm)
    return localize(objective, sm, layout; evaluation, kwargs...)
end

function localize(
        objective::Union{Variance, CenteredVariance},
        sm::SymmetricModel,
        layout::Layout;
        evaluation::SymmetricEvaluation = default_evaluation(objective, sm, layout),
        warmup::Bool = false,
        kwargs...,
    )
    problem = Problem(objective, sm, layout; evaluation)
    return _checked_solution(solve(problem, OptimLBFGS(; kwargs...); warmup))
end
