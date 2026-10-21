# `MarzariVanderbilt` and `ConstrainedCenters(MarzariVanderbilt(), …)` on a
# `SymmetricModel`: the spread, the default layout, the workspaces of each
# evaluation and `fg!`.

# -----------------------------------------------------------------------------
# MarzariVanderbilt objective on a SymmetricModel
# -----------------------------------------------------------------------------

"""
    spread(sm::SymmetricModel, [U_ibz])

The spread of the covariant IBZ gauge `U_ibz` on the full mesh, i.e. that of
`reconstruct_gauges(U_ibz, sm.constraint)` on [`Model(sm)`](@ref), evaluated on
the IBZ. Without `U_ibz`, the spread of the starting gauge: `sm.gauges`
projected onto the covariant subspace.

This is the value the IBZ-factorized `MarzariVanderbilt` objective minimizes. It agrees
with the full-mesh spread to the precision of the little-group representations
of the `.isym` data (typically ``10^{-7}`` relative), which limits how
covariant `U_ibz` can be. [`evaluate`](@ref) reports the breakdown of any
objective at `U_ibz`.
"""
spread(sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3}; guiding_centers = nothing) =
    spread_ibz(sm.overlaps, U_ibz, sm.constraint; guiding_centers)
spread(sm::SymmetricModel; guiding_centers = nothing) = spread(sm, _initial_U_ibz(sm); guiding_centers)

evaluate(sm::SymmetricModel, obj::MarzariVanderbilt, U_ibz::AbstractArray{<:Complex, 3}) =
    spread(sm, U_ibz; guiding_centers = obj.guiding_centers)

# the guides of the symmetric workspaces (`Problem` applies them, see `objective.jl`)
_apply_guiding_centers!(ws::SymmetricFullMeshWorkspace, obj::Objective) = _apply_guiding_centers!(ws.full, obj)
function _apply_guiding_centers!(ws::IBZFactorizedWorkspace, obj::Objective)
    ws.guiding_centers .= _guiding_centers_vector(guiding_centers(obj), length(ws.guiding_centers), eltype(eltype(ws.guiding_centers)))
    return nothing
end
_apply_guiding_centers!(ws::SchurWorkspace, obj::Objective) = _apply_guiding_centers!(ws.inner, obj)
evaluate(sm::SymmetricModel, obj::Union{MarzariVanderbilt, ConstrainedCenters}) =
    evaluate(sm, obj, _initial_U_ibz(sm))

# the canonical gradient of the constrained problem lives at the IBZ kpoints
_canonical_gradient(ws::SymmetricFullMeshWorkspace) = ws.G_ibz
_canonical_gradient(ws::IBZFactorizedWorkspace) = ws.G_ibz
_canonical_gradient(ws::SchurWorkspace) = ws.inner.G_ibz

default_layout(sm::SymmetricModel, ::MarzariVanderbilt) = SchurLayout(sm)
default_evaluation(::SymmetricModel, ::MarzariVanderbilt, ::Layout) = IBZEvaluation()

# The MV workspaces, shared with its center-constrained form; one method per
# objective type, as a `Union` would be ambiguous against the generic
# `ConstrainedCenters` fallback
_mv_workspace(sm::SymmetricModel, ::FBZEvaluation) = SymmetricFullMeshWorkspace(Model(sm), sm.constraint)
_mv_workspace(sm::SymmetricModel, ::IBZEvaluation) =
    IBZFactorizedWorkspace(sm.frozen_states, sm.constraint, sm.included_states)

allocate_workspace(sm::SymmetricModel, ::MarzariVanderbilt, ::SymmetricXYLayout, evaluation::SymmetricEvaluation; backend = CPU()) =
    _mv_workspace(sm, evaluation)
allocate_workspace(
    sm::SymmetricModel, ::ConstrainedCenters{<:MarzariVanderbilt}, ::SymmetricXYLayout, evaluation::SymmetricEvaluation;
    backend = CPU(),
) = _mv_workspace(sm, evaluation)
allocate_workspace(sm::SymmetricModel, obj::ConstrainedCenters, ::Layout, ::SymmetricEvaluation; backend = CPU()) =
    _unsupported_center_penalty(obj)

allocate_workspace(sm::SymmetricModel, obj::MarzariVanderbilt, layout::SchurLayout, evaluation::SymmetricEvaluation; backend = CPU()) =
    SchurWorkspace(allocate_workspace(sm, obj, SymmetricXYLayout(), evaluation; backend), layout.basis)
allocate_workspace(
    sm::SymmetricModel, obj::ConstrainedCenters{<:MarzariVanderbilt}, layout::SchurLayout, evaluation::SymmetricEvaluation;
    backend = CPU(),
) = SchurWorkspace(allocate_workspace(sm, obj, SymmetricXYLayout(), evaluation; backend), layout.basis)

# `U_ibz` is the covariant IBZ gauge assembled by the layout (normally aliasing the
# workspace buffer the kernels read); `G_ibz` receives the *unprojected*
# canonical gradient dΩ/dU*(ki) — projecting is the layout's job.
function fg!(
        F, G_ibz, sm::SymmetricModel,
        ::MarzariVanderbilt, U_ibz::AbstractArray{<:Complex, 3},
        ws::IBZFactorizedWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    return _fg_factorized_core!(F, G_ibz, sm.overlaps, sm.constraint, ws)
end

fg!(
    F, G_ibz, sm::SymmetricModel,
    obj::Union{MarzariVanderbilt, ConstrainedCenters{<:MarzariVanderbilt}}, U_ibz::AbstractArray{<:Complex, 3},
    ws::SchurWorkspace,
) = fg!(F, G_ibz, sm, obj, U_ibz, ws.inner)

function fg!(
        F, G_ibz, sm::SymmetricModel,
        ::MarzariVanderbilt, U_ibz::AbstractArray{<:Complex, 3},
        ws::SymmetricFullMeshWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    return _fg_fullmesh_core!(F, G_ibz, ws.model, sm.constraint, ws)
end

# -----------------------------------------------------------------------------
# ConstrainedCenters(MarzariVanderbilt(), …) on a SymmetricModel
# -----------------------------------------------------------------------------

# The center penalty rides along inside the penalty-aware gradient kernels
# (the same hook as `_omega_grad!` in src/spread.jl); its value term is the
# same `Ωc = λ Σₙ |r_n − t_n|²` as `_constrained_centers_spread`, computed
# from the WF centers the core leaves behind.
_center_penalty_value(r, targets, λ) = λ * sum(n -> sum(abs2, r[n] - targets[n]), eachindex(targets))

function fg!(
        F, G_ibz, sm::SymmetricModel,
        obj::ConstrainedCenters{<:MarzariVanderbilt}, U_ibz::AbstractArray{<:Complex, 3},
        ws::IBZFactorizedWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    pen = center_penalty(obj.targets, obj.λ)
    Ω = _fg_factorized_core!(F, G_ibz, pen, sm.overlaps, sm.constraint, ws)
    F === nothing && return nothing
    return Ω + _center_penalty_value(ws.r, obj.targets, obj.λ)
end

function fg!(
        F, G_ibz, sm::SymmetricModel,
        obj::ConstrainedCenters{<:MarzariVanderbilt}, U_ibz::AbstractArray{<:Complex, 3},
        ws::SymmetricFullMeshWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    pen = center_penalty(obj.targets, obj.λ)
    Ω = _fg_fullmesh_core!(F, G_ibz, pen, ws.model, sm.constraint, ws)
    F === nothing && return nothing
    return Ω + _center_penalty_value(ws.full.r, obj.targets, obj.λ)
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

# -----------------------------------------------------------------------------
# Stengel–Spaldin and chord spreads on a SymmetricModel: both evaluations. The
# IBZ-factorized kernels read the zone averages of the reconstructed diagonals
# of sweep 1 and assemble the gradient bra-only (`_factorized_diagonal_grad!`).
# -----------------------------------------------------------------------------

default_layout(sm::SymmetricModel, ::Union{StengelSpaldin, Chord}) = SchurLayout(sm)
default_evaluation(::SymmetricModel, ::Union{StengelSpaldin, Chord}, ::Layout) = IBZEvaluation()

allocate_workspace(sm::SymmetricModel, ::StengelSpaldin, ::SymmetricXYLayout, ::FBZEvaluation; backend = CPU()) =
    SymmetricFullMeshWorkspace(Model(sm), sm.constraint)

allocate_workspace(sm::SymmetricModel, ::StengelSpaldin, ::SymmetricXYLayout, ::IBZEvaluation; backend = CPU()) =
    IBZFactorizedWorkspace(sm.frozen_states, sm.constraint, sm.included_states)

function allocate_workspace(
        sm::SymmetricModel, obj::Union{StengelSpaldin, Chord}, layout::SchurLayout,
        evaluation::SymmetricEvaluation; backend = CPU(),
    )
    inner = allocate_workspace(sm, obj, SymmetricXYLayout(), evaluation; backend)
    return SchurWorkspace(inner, layout.basis)
end

function fg!(
        F, G_ibz, sm::SymmetricModel, ::StengelSpaldin, U_ibz::AbstractArray{<:Complex, 3},
        ws::IBZFactorizedWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    Ω, _ = _fg_factorized_stengel_spaldin!(F, G_ibz, sm.overlaps, sm.constraint, ws)
    return Ω
end

function fg!(
        F, G_ibz, sm::SymmetricModel, ::StengelSpaldin, U_ibz::AbstractArray{<:Complex, 3},
        ws::SymmetricFullMeshWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    reconstruct_gauges!(ws.full.U, ws.U_ibz, sm.constraint)
    model, full = ws.model, ws.full
    compute_MU_Mt!(full, model.kneighbors, model.overlaps, full.U)
    GU = G_ibz === nothing ? nothing : full.GU
    Ω, _ = _omega_stengel_spaldin_fg!(GU, model.kneighbors, model.overlaps, full.U, full.Mt, full.MU)
    G_ibz === nothing || pullback_gauges!(G_ibz, full.GU, sm.constraint)
    return F === nothing ? nothing : Ω
end

fg!(
    F, G_ibz, sm::SymmetricModel, obj::Union{StengelSpaldin, Chord}, U_ibz::AbstractArray{<:Complex, 3},
    ws::SchurWorkspace,
) = fg!(F, G_ibz, sm, obj, U_ibz, ws.inner)

function evaluate(sm::SymmetricModel, ::StengelSpaldin, U_ibz::AbstractArray{<:Complex, 3})
    ws = IBZFactorizedWorkspace(sm.frozen_states, sm.constraint, sm.included_states)
    copyto!(ws.U_ibz, U_ibz)
    Ω, z = _fg_factorized_stengel_spaldin!(true, nothing, sm.overlaps, sm.constraint, ws)
    ks = sm.constraint.neighbor_stars.kstencil
    wb = ks.bweights
    ω = [2 * sum(wb[ib] * (1 - abs(z[n, ib])) for ib in axes(z, 2)) for n in axes(z, 1)]
    return StengelSpaldinSpread(Ω, ω, _zone_average_centers(ks, z), z)
end
evaluate(sm::SymmetricModel, obj::StengelSpaldin) = evaluate(sm, obj, _initial_U_ibz(sm))

"""
    _center_images(symmetry::WannierSymmetry; atol = 1e-6) -> Vector{Tuple{Int, Int}}

The orbits of the Wannier functions under the operations that map one of
them to one other: `(m, ig)` for Wannier function `n` when column `m` of
`D(ĝ_ig)` has the single unit entry in row `n`, so that
``\\hat g w_m = e^{iφ} w_n(\\mathbf{r} - \\mathbf{t})`` with
``\\mathbf{t}`` = `symmetry.translations[ig][m]`, and `(n, 0)` for the
representative of each orbit. Each orbit is reached in one step from its
representative, the group being closed. The members of a multiplet, which
some operation mixes, are their own representatives unless a monomial column
reaches them.
"""
function _center_images(symmetry::WannierSymmetry; atol::Real = 1.0e-6)
    images = fill((0, 0), n_wannier(symmetry))
    for m in eachindex(images)
        first(images[m]) == 0 || continue
        images[m] = (m, 0)
        for (ig, rep) in enumerate(symmetry.orbital_reps)
            column = view(rep.D, :, m)
            rows = findall(x -> abs(x) > atol, column)
            length(rows) == 1 && abs(abs(column[only(rows)]) - 1) <= atol || continue
            n = only(rows)
            first(images[n]) == 0 && (images[n] = (m, ig))
        end
    end
    return images
end

"""
    _symmetric_chord_centers(obj::Chord, kstencil, z, start, symmetry) -> Vector{Vec3}

The chord centers of a covariant gauge, equivariant by construction: solved by
[`_chord_centers`](@ref) for the representative of each orbit of
[`_center_images`](@ref) only, and mapped to the other members as
``\\bar{\\mathbf{r}}_n = \\hat g \\bar{\\mathbf{r}}_m - \\mathbf{t}``. In a
covariant gauge the density of ``w_n`` is that of ``w_m`` moved by
``\\hat g`` and ``-\\mathbf{t}``, and so is the chord spread as a function of
the center, since the stencil is closed under the point group with equal
weights on each orbit; the image of the selected minimum is the minimum the
solver would select from the image of the start.
"""
function _symmetric_chord_centers(
        obj::Chord, kstencil::KSpaceStencil{T}, z::AbstractMatrix, start::AbstractVector{<:Vec3},
        symmetry::WannierSymmetry,
    ) where {T}
    images = _center_images(symmetry)
    reps = [n for n in eachindex(images) if last(images[n]) == 0]
    r = Vector{Vec3{T}}(start)
    r[reps] = _chord_centers(kstencil, z[reps, :], r[reps]; obj.centers)
    lattice = 2π * inv(Matrix(kstencil.recip_lattice))'
    for (n, (m, ig)) in enumerate(images)
        ig == 0 && continue
        op = symmetry.symops[ig]
        f = lattice \ r[m]
        r[n] = Vec3{T}(lattice * (op.W * f + op.v - symmetry.translations[ig][m]))
    end
    return r
end

_symmetric_chord_centers(obj::Chord, sc::SymmetryConstraint) =
    (z, start) -> _symmetric_chord_centers(obj, sc.neighbor_stars.kstencil, z, start, sc.wannier_symmetry)

# The chord centers persist across the evaluations of one minimization, as on
# a `Model` (chord.jl): in `ws.chord_centers` of the IBZ workspace, in the
# `r` of the full-mesh workspace. The first start: the centers of the
# starting gauge.
function allocate_workspace(sm::SymmetricModel, obj::Chord, ::SymmetricXYLayout, ::FBZEvaluation; backend = CPU())
    ws = SymmetricFullMeshWorkspace(Model(sm), sm.constraint)
    ws.full.r .= evaluate(sm, obj).r
    return ws
end

function allocate_workspace(sm::SymmetricModel, obj::Chord, ::SymmetricXYLayout, ::IBZEvaluation; backend = CPU())
    ws = IBZFactorizedWorkspace(sm.frozen_states, sm.constraint, sm.included_states)
    ws.chord_centers .= evaluate(sm, obj).r
    return ws
end

function fg!(
        F, G_ibz, sm::SymmetricModel, obj::Chord, U_ibz::AbstractArray{<:Complex, 3},
        ws::IBZFactorizedWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    sc = sm.constraint
    Ω, _, r = _fg_factorized_chord!(
        F, G_ibz, obj, sm.overlaps, sc, ws, ws.chord_centers;
        solve_centers = _symmetric_chord_centers(obj, sc),
    )
    ws.chord_centers .= r
    return Ω
end

function fg!(
        F, G_ibz, sm::SymmetricModel, obj::Chord, U_ibz::AbstractArray{<:Complex, 3},
        ws::SymmetricFullMeshWorkspace,
    )
    U_ibz === ws.U_ibz || copyto!(ws.U_ibz, U_ibz)
    sc = sm.constraint
    reconstruct_gauges!(ws.full.U, ws.U_ibz, sc)
    model, full = ws.model, ws.full
    compute_MU_Mt!(full, model.kneighbors, model.overlaps, full.U)
    GU = G_ibz === nothing ? nothing : full.GU
    Ω, _, r = _omega_chord_fg!(
        GU, obj, model.kneighbors, model.overlaps, full.U, full.Mt, full.MU, full.r;
        solve_centers = _symmetric_chord_centers(obj, sc),
    )
    full.r .= r
    G_ibz === nothing || pullback_gauges!(G_ibz, full.GU, sc)
    return F === nothing ? nothing : Ω
end

"""
    evaluate(sm::SymmetricModel, obj::Chord, [U_ibz])

The [`ChordSpread`](@ref) of the covariant IBZ gauge `U_ibz` (default: the
starting gauge) on the full mesh, evaluated on the IBZ. The centers are
solved for one Wannier function of each orbit and mapped to the others by
the symmetry operations, so they are equivariant.
"""
function evaluate(sm::SymmetricModel, obj::Chord, U_ibz::AbstractArray{<:Complex, 3})
    ws = IBZFactorizedWorkspace(sm.frozen_states, sm.constraint, sm.included_states)
    copyto!(ws.U_ibz, U_ibz)
    sc = sm.constraint
    _, z, r = _fg_factorized_chord!(nothing, nothing, obj, sm.overlaps, sc, ws; solve_centers = _symmetric_chord_centers(obj, sc))
    return _chord_spread(sc.neighbor_stars.kstencil, z, r)
end
evaluate(sm::SymmetricModel, obj::Chord) = evaluate(sm, obj, _initial_U_ibz(sm))
