# `Variance` and `CenteredVariance` on a `SymmetricModel`: the spread, the
# default layout, the workspaces of each evaluation and `fg!`.

# -----------------------------------------------------------------------------
# Variance objective on a SymmetricModel
# -----------------------------------------------------------------------------

"""
    spread(sm::SymmetricModel, [U_ibz])

The spread of the covariant IBZ gauge `U_ibz` on the full mesh, i.e. that of
`reconstruct_gauges(U_ibz, sm.constraint)` on [`Model(sm)`](@ref), evaluated on
the IBZ. Without `U_ibz`, the spread of the starting gauge: `sm.gauges`
projected onto the covariant subspace.

This is the value the IBZ-factorized `Variance` objective minimizes. It agrees
with the full-mesh spread to the precision of the little-group representations
of the `.isym` data (typically ``10^{-7}`` relative), which limits how
covariant `U_ibz` can be. [`evaluate`](@ref) reports the breakdown of any
objective at `U_ibz`.
"""
spread(sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3}; guiding_centers = nothing) =
    spread_ibz(sm.overlaps, U_ibz, sm.constraint; guiding_centers)
spread(sm::SymmetricModel; guiding_centers = nothing) = spread(sm, _initial_U_ibz(sm); guiding_centers)

evaluate(sm::SymmetricModel, obj::Variance, U_ibz::AbstractArray{<:Complex, 3}) =
    spread(sm, U_ibz; guiding_centers = obj.guiding_centers)
evaluate(sm::SymmetricModel, obj::CenteredVariance, U_ibz::AbstractArray{<:Complex, 3}) =
    _omega_center(spread(sm, U_ibz; guiding_centers = obj.guiding_centers); obj.r0, obj.λ)

# the guides of the symmetric workspaces (`Problem` applies them, see `objective.jl`)
_apply_guiding_centers!(ws::SymmetricFullMeshWorkspace, obj::Objective) = _apply_guiding_centers!(ws.full, obj)
function _apply_guiding_centers!(ws::IBZFactorizedWorkspace, obj::Objective)
    ws.guiding_centers .= _guiding_centers_vector(guiding_centers(obj), length(ws.guiding_centers), eltype(eltype(ws.guiding_centers)))
    return nothing
end
_apply_guiding_centers!(ws::SchurWorkspace, obj::Objective) = _apply_guiding_centers!(ws.inner, obj)
evaluate(sm::SymmetricModel, obj::Union{Variance, CenteredVariance}) =
    evaluate(sm, obj, _initial_U_ibz(sm))

# the canonical gradient of the constrained problem lives at the IBZ kpoints
_canonical_gradient(ws::SymmetricFullMeshWorkspace) = ws.G_ibz
_canonical_gradient(ws::IBZFactorizedWorkspace) = ws.G_ibz
_canonical_gradient(ws::SchurWorkspace) = ws.inner.G_ibz

default_layout(sm::SymmetricModel, ::Union{Variance, CenteredVariance}) = SchurLayout(sm)

default_evaluation(
    ::SymmetricModel, ::Union{Variance, CenteredVariance},
    ::Layout,
) = IBZEvaluation()

function allocate_workspace(
        sm::SymmetricModel, ::Union{Variance, CenteredVariance},
        ::SymmetricXYLayout, ::FBZEvaluation; backend = CPU(),
    )
    return SymmetricFullMeshWorkspace(Model(sm), sm.constraint)
end

function allocate_workspace(
        sm::SymmetricModel, ::Union{Variance, CenteredVariance},
        ::SymmetricXYLayout, ::IBZEvaluation; backend = CPU(),
    )
    return IBZFactorizedWorkspace(
        sm.frozen_states, sm.constraint, sm.included_states
    )
end

function allocate_workspace(
        sm::SymmetricModel, obj::Union{Variance, CenteredVariance},
        layout::SchurLayout, evaluation::SymmetricEvaluation; backend = CPU(),
    )
    inner = allocate_workspace(sm, obj, SymmetricXYLayout(), evaluation; backend)
    return SchurWorkspace(inner, layout.basis)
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
    return _fg_factorized_core!(F, G_ibz, sm.overlaps, sm.constraint, ws)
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
# (the same hook as `_omega_grad!` in src/spread.jl); its value term is the
# same `Ωc = λ Σₙ |rₙ − r0ₙ|²` as `_omega_center`, computed from the WF
# centers the core leaves behind.
_omega_center_value(r, r0, λ) = λ * sum(n -> sum(abs2, r[n] - r0[n]), eachindex(r0))

function fg!(
        F, G_ibz, sm::SymmetricModel,
        obj::CenteredVariance, U_ibz::AbstractArray{<:Complex, 3},
        ws::IBZFactorizedWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    pen = center_penalty(obj.r0, obj.λ)
    Ω = _fg_factorized_core!(F, G_ibz, pen, sm.overlaps, sm.constraint, ws)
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

# -----------------------------------------------------------------------------
# Quartic objective on a SymmetricModel: both evaluations. The IBZ-factorized
# kernels assemble the gradient bra-only, which needs the overlap derivative
# paired across Hermiticity pairs; the quartic kernel symmetrizes its K first
# (`_fg_factorized_quartic!`, Q4 note Sec. "Reverse links").
# -----------------------------------------------------------------------------

default_layout(sm::SymmetricModel, ::Quartic) = SchurLayout(sm)
default_evaluation(::SymmetricModel, ::Quartic, ::Layout) = IBZEvaluation()

allocate_workspace(sm::SymmetricModel, ::Quartic, ::SymmetricXYLayout, ::FBZEvaluation; backend = CPU()) =
    SymmetricFullMeshWorkspace(Model(sm), sm.constraint)

allocate_workspace(sm::SymmetricModel, ::Quartic, ::SymmetricXYLayout, ::IBZEvaluation; backend = CPU()) =
    IBZFactorizedWorkspace(sm.frozen_states, sm.constraint, sm.included_states)

function allocate_workspace(
        sm::SymmetricModel, obj::Quartic, layout::SchurLayout, evaluation::SymmetricEvaluation; backend = CPU(),
    )
    inner = allocate_workspace(sm, obj, SymmetricXYLayout(), evaluation; backend)
    return SchurWorkspace(inner, layout.basis)
end

function fg!(
        F, G_ibz, sm::SymmetricModel, obj::Quartic, U_ibz::AbstractArray{<:Complex, 3},
        ws::IBZFactorizedWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    Q4, _, _ = _fg_factorized_quartic!(F, G_ibz, obj, sm.overlaps, sm.constraint, ws)
    return Q4
end

function fg!(
        F, G_ibz, sm::SymmetricModel, obj::Quartic, U_ibz::AbstractArray{<:Complex, 3},
        ws::SymmetricFullMeshWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    reconstruct_gauges!(ws.full.U, ws.U_ibz, sm.constraint)
    model, full = ws.model, ws.full
    compute_MU_Mt!(full, model.kneighbors, model.overlaps, full.U)
    Q4, _, _ = quartic_fg!(
        G_ibz === nothing ? nothing : full.GU, full.r, model.kneighbors, model.overlaps,
        full.U, full.Mt, full.MU; obj.centering, obj.references, guide = full.guiding_centers,
    )
    G_ibz === nothing || pullback_gauges!(G_ibz, full.GU, sm.constraint)
    return F === nothing ? nothing : Q4
end

fg!(
    F, G_ibz, sm::SymmetricModel, obj::Quartic, U_ibz::AbstractArray{<:Complex, 3}, ws::SchurWorkspace,
) = fg!(F, G_ibz, sm, obj, U_ibz, ws.inner)

"""
    quartic_energy(sm::SymmetricModel, [U_ibz]; centering = :actual, references = nothing)

The quartic energy of the covariant IBZ gauge `U_ibz` on the full mesh
(default: the starting gauge), evaluated on the IBZ as the factorized
objective does.
"""
function quartic_energy(
        sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3} = _initial_U_ibz(sm);
        centering::Symbol = :actual, references = nothing,
    )
    obj = Quartic(; centering, references)
    ws = IBZFactorizedWorkspace(sm.frozen_states, sm.constraint, sm.included_states)
    copyto!(ws.U_ibz, U_ibz)
    Q4, ρ, c = _fg_factorized_quartic!(true, nothing, obj, sm.overlaps, sm.constraint, ws)
    return QuarticEnergy(Q4, ρ, c, centering)
end

evaluate(sm::SymmetricModel, obj::Quartic, U_ibz::AbstractArray{<:Complex, 3}) =
    quartic_energy(sm, U_ibz; obj.centering, obj.references)
evaluate(sm::SymmetricModel, obj::Quartic) = evaluate(sm, obj, _initial_U_ibz(sm))
