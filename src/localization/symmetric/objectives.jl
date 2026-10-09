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
spread(sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3}) =
    spread_ibz(sm.overlaps, U_ibz, sm.constraint)
spread(sm::SymmetricModel) = spread(sm, _initial_U_ibz(sm))

evaluate(sm::SymmetricModel, ::Variance, U_ibz::AbstractArray{<:Complex, 3}) = spread(sm, U_ibz)
evaluate(sm::SymmetricModel, obj::CenteredVariance, U_ibz::AbstractArray{<:Complex, 3}) =
    omega_center(spread(sm, U_ibz); obj.r0, obj.λ)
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
