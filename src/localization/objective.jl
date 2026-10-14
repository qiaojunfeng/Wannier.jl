export Variance, CenteredVariance, SpinCoupledVariance, CenteredSpinCoupledVariance, guiding_centers
export Problem, default_objective, default_layout, default_evaluation, evaluate

"""
    CPU()

Backend sentinel. `allocate_workspace(model, obj, layout, evaluation; backend=CPU())`
is the single abstraction point for swapping array storage; a future GPU
backend (e.g. `CUDA()`) would dispatch `allocate_workspace` to return a
`Workspace` parameterized on device arrays. No GPU implementation yet —
the sentinel only encodes the seam.
"""
struct CPU end

"""
A concrete `Objective` is the scalar functional being minimized, together with
its gradient, for one localization variant.

Each subtype implements one kernel,

    fg!(F, GU, model, obj, U, ws) :: Real

plus three traits consumed when a [`Problem`](@ref) is built, each taking the
result of the previous one:

    default_layout(model, obj)             :: Layout
    default_evaluation(model, obj, layout)
    allocate_workspace(model, obj, layout, evaluation) :: Workspace

`fg!` works in **canonical coordinates** — it never sees the layout. Pulling
the gradient back to layout-native variables is [`pullback_gradient!`](@ref)'s job,
which keeps the objective and layout axes independent. An evaluation strategy,
when a model provides more than one, selects the corresponding workspace
without changing either interface.

Finite-difference gradient checks for each subtype live in the test suite:
`test/localization/disentangle.jl` (Variance),
`test/localization/constrain_center/disentangle.jl` (CenteredVariance),
`test/localization/spin_overlap.jl` (SpinCoupledVariance), and
`test/localization/constrain_center/coopt.jl` (CenteredSpinCoupledVariance).
"""
abstract type Objective end

"""
    fg!(F, GU, model, obj, U, ws) -> Ω

Fused value-and-gradient evaluation for `obj` in canonical coordinates.

`U` is the gauge array (`n_bands × n_wannier × n_kpoints`); the gradient
`dΩ/dU*` is written into `GU`. Both slots follow the Optim.jl convention: pass
`nothing` for `GU` to skip the gradient, and `nothing` for `F` to skip the
value, in which case `nothing` is returned.

Value and gradient share the expensive `MU` and `Mt` products held in `ws`,
which is why they are computed in one call rather than two.
"""
function fg! end

"""
    default_objective(model)

Return the [`Objective`](@ref) that [`localize`](@ref) minimizes on `model`
when none is given: [`Variance`](@ref) on a `Model` or `SymmetricModel`,
[`SpinCoupledVariance`](@ref) with `λ_spin = 1` on a `SpinModel`.
"""
default_objective(model) = Variance()
default_objective(::SpinModel) = SpinCoupledVariance(1.0)

"""
    default_layout(model, obj)

Return the [`Layout`](@ref) that `obj` expects the variable array to use
for this `model`. For `Variance` / `CenteredVariance` this is `ULayout()`
when the manifold is isolated and `XYLayout()` when entangled.
"""
function default_layout end

"""
    default_evaluation(model, obj, layout)

Return the objective-evaluation strategy for `(obj, model, layout)`. Most
models have only one evaluation and therefore return `nothing`.
[`SymmetricModel`](@ref) instead defaults to
[`IBZEvaluation`](@ref), independently of its gauge `layout`.
"""
default_evaluation(model, ::Objective, layout::Layout) = nothing

"""
    allocate_workspace(model, obj, layout, evaluation; backend=CPU())

Construct the preallocated scratch [`Workspace`](@ref) used during
optimization for `(obj, model, layout, evaluation)`. `backend` is the single GPU
seam — a future device backend would dispatch here to return a workspace
holding device arrays. No GPU implementation yet.
"""
function allocate_workspace end

# Most objectives have a single evaluation strategy. Keeping their existing
# three-argument workspace methods behind this forwarding method makes the
# extra Problem axis cost-free for those callers.
allocate_workspace(model, obj::Objective, layout::Layout, ::Nothing; backend = CPU()) =
    allocate_workspace(model, obj, layout; backend)

# -------------------------------------------------------------------------
# Variance (commit N): Marzari-Vanderbilt spread, max_localize / disentangle
# -------------------------------------------------------------------------

"""
    guiding_centers(objective) -> Union{Nothing, Vector{Vec3}}

The fixed guiding centers of an objective's Marzari-Vanderbilt center term,
`nothing` for the principal branch. The branch of ``\\mathrm{Im}\\ln
\\widetilde{M}_{nn}`` is chosen nearest to ``\\mathbf{b}\\cdot\\mathbf{r}_n^{\\rm
guide}`` (`imaglog_guided`), so an objective with guides is a different
functional from the same objective without them whenever a Wannier function
sits farther than half a lattice vector from the origin; like wannier90's
`guiding_centres`, the guides are constants of the run and are never updated
from the iterate. Objectives without a center term return `nothing`.
[`Problem`](@ref) copies the guides into the workspace it allocates, for
every model and evaluation; [`spread`](@ref) takes the same keyword.
"""
guiding_centers(::Objective) = nothing

# the workspace buffer that holds the guides, zeros when `nothing`
function _guiding_centers_vector(guides, n_wann::Integer, ::Type{T}) where {T <: Real}
    guides === nothing && return zeros(Vec3{T}, n_wann)
    length(guides) == n_wann || throw(
        DimensionMismatch("guiding_centers must have one Vec3 per Wannier function ($n_wann), got $(length(guides))")
    )
    return Vector{Vec3{T}}(guides)
end

_check_guiding_centers(guides) = (guides === nothing || guides isa AbstractVector{<:Vec3}) ? guides :
    throw(ArgumentError("guiding_centers must be `nothing` or a vector of Vec3 (Cartesian Å), got $(typeof(guides))"))

"""
    _apply_guiding_centers!(workspace, objective)

Copy [`guiding_centers`](@ref) of `objective` into every center-term buffer
of `workspace`; a no-op for `nothing`. Called by [`Problem`](@ref).
"""
_apply_guiding_centers!(::Workspace, ::Objective) = nothing
function _apply_guiding_centers!(ws::FullMeshWorkspace, obj::Objective)
    ws.guiding_centers .= _guiding_centers_vector(guiding_centers(obj), length(ws.guiding_centers), eltype(eltype(ws.guiding_centers)))
    return nothing
end

"""
    Variance(; guiding_centers = nothing)

Marzari-Vanderbilt variance spread functional. Works on `Model` for both
the isolated (`ULayout`) and entangled (`XYLayout`) cases.
`guiding_centers`, one `Vec3` per Wannier function in Cartesian Å, fixes the
branches of the center term, see [`guiding_centers`](@ref).
"""
struct Variance{G <: Union{Nothing, Vector{<:Vec3}}} <: Objective
    guiding_centers::G
end
Variance(; guiding_centers = nothing) = Variance(_check_guiding_centers(guiding_centers))
guiding_centers(obj::Variance) = obj.guiding_centers

default_layout(model::Model, ::Variance) = isentangled(model) ? XYLayout() : ULayout()

allocate_workspace(model::Model, ::Variance, ::Layout; backend = CPU()) =
    FullMeshWorkspace(model)

function fg!(
        F,
        GU,
        model::Model,
        ::Variance,
        U::AbstractArray{<:Complex, 3},
        ws::FullMeshWorkspace,
    )
    kneighbors, overlaps = model.kneighbors, model.overlaps
    compute_MU_Mt!(ws, kneighbors, overlaps, U)
    GU === nothing || _omega_grad!(GU, kneighbors, overlaps, ws)
    F === nothing && return nothing
    return _omega!(kneighbors, overlaps, ws).Ω
end

# -------------------------------------------------------------------------
# CenteredVariance (commit O): variance + WF-center penalty on a Model
# -------------------------------------------------------------------------

"""
    CenteredVariance(r0, λ; guiding_centers = nothing)

Marzari-Vanderbilt variance with a per-WF center penalty
`Ωc = λ · Σₙ |r_n − r0[n]|²`. `r0` is a length-`n_wann` vector of target
centers (Cartesian, Å); `λ` is the penalty strength. `guiding_centers`
fixes the branches of the center term, see [`guiding_centers`](@ref); it is
a separate choice from `r0`, which only enters the penalty.

# Fields
$(FIELDS)
"""
struct CenteredVariance{T <: Real, G <: Union{Nothing, Vector{<:Vec3}}} <: Objective
    """target WF centers, length-`n_wann` vector, Cartesian coordinates in Å"""
    r0::Vector{Vec3{T}}

    """strength of the center penalty `Ωc = λ · Σₙ |r_n − r0[n]|²`"""
    λ::T

    """fixed guiding centers of the center term, `nothing` for the principal branch"""
    guiding_centers::G
end
CenteredVariance(r0::Vector{Vec3{T}}, λ::T; guiding_centers = nothing) where {T <: Real} =
    CenteredVariance(r0, λ, _check_guiding_centers(guiding_centers))
CenteredVariance(r0::AbstractVector, λ::Real; guiding_centers = nothing) =
    CenteredVariance(Vector{Vec3{float(typeof(λ))}}(r0), float(λ); guiding_centers)
guiding_centers(obj::CenteredVariance) = obj.guiding_centers

default_layout(model::Model, ::CenteredVariance) = isentangled(model) ? XYLayout() : ULayout()

allocate_workspace(model::Model, ::CenteredVariance, ::Layout; backend = CPU()) =
    FullMeshWorkspace(model)

function fg!(
        F,
        GU,
        model::Model,
        obj::CenteredVariance,
        U::AbstractArray{<:Complex, 3},
        ws::FullMeshWorkspace,
    )
    kneighbors, overlaps = model.kneighbors, model.overlaps
    compute_MU_Mt!(ws, kneighbors, overlaps, U)
    # The center penalty rides along inside the penalty-aware `_omega_grad!`
    # kernel, so it costs no extra sweep over the b-vectors.
    GU === nothing || _omega_grad!(center_penalty(obj.r0, obj.λ), GU, kneighbors, overlaps, ws)
    F === nothing && return nothing
    return _omega_center(_omega!(kneighbors, overlaps, ws); r0 = obj.r0, λ = obj.λ).Ωtotal
end

# -------------------------------------------------------------------------
# SpinCoupledVariance / CenteredSpinCoupledVariance (commit P): SpinModel objectives
# -------------------------------------------------------------------------

"""
    SpinWorkspace{T}(up, dn, overlaps_updn)

Paired workspace for `SpinModel` objectives. Up/down channels get
independent [`Workspace`](@ref)s; `overlaps_updn` holds the Bloch-basis
``\\uparrow\\downarrow`` overlap that the coupling term needs, copied out of
the `SpinModel` when the workspace is allocated.

# Fields
$(FIELDS)
"""
struct SpinWorkspace{T, WU, WD, C} <: Workspace
    """[`Workspace`](@ref) of the spin-up channel"""
    up::WU

    """[`Workspace`](@ref) of the spin-down channel"""
    dn::WD

    """Bloch-basis ``\\uparrow\\downarrow`` overlap needed by the coupling term,
    copied out of the `SpinModel` when the workspace is allocated"""
    overlaps_updn::Array{Complex{T}, 3}

    """number of optimizer variables of the `up` channel; the `ProductLayout`
    split"""
    nvariables_up::Int

    """extra scratch of the ↑↓ coupling term; `nothing` for full-mesh channels"""
    coupling::C
end

function _apply_guiding_centers!(ws::SpinWorkspace, obj::Objective)
    _apply_guiding_centers!(ws.up, obj)
    _apply_guiding_centers!(ws.dn, obj)
    return nothing
end

_smallest_diagonal_overlap(ws::SpinWorkspace) = min(_smallest_diagonal_overlap(ws.up), _smallest_diagonal_overlap(ws.dn))

# One channel workspace per factor of the `ProductLayout`, allocated by the
# per-channel `Variance` objective so any (channel model, channel layout) pair
# that `Variance` supports works here too.
function SpinWorkspace(model::SpinModel, layout::ProductLayout)
    up = allocate_workspace(
        model.up, Variance(), layout.first,
        default_evaluation(model.up, Variance(), layout.first),
    )
    dn = allocate_workspace(
        model.dn, Variance(), layout.second,
        default_evaluation(model.dn, Variance(), layout.second),
    )
    nup = length(initial_variables(model.up, layout.first))
    T = real(eltype(model.overlaps_updn))
    return SpinWorkspace(
        up, dn, Array{Complex{T}, 3}(model.overlaps_updn), nup, _coupling_workspace(model)
    )
end

# Full-mesh channels evaluate the ↑↓ term directly on the canonical gauges;
# symmetry-constrained channels add a method in src/localization/symmetric/spin.jl.
_coupling_workspace(::SpinModel) = nothing

"""
    SpinCoupledVariance(λ_spin; guiding_centers = nothing)

Co-optimization of two spin channels: `Ω = Ωup + Ωdn + λ_spin · Ωupdn` where
`Ωupdn = n_wann − tr(|⟨u↑|u↓⟩|²)` is the ↑↓ overlap penalty (see
`_omega_updn`). Operates on a `SpinModel`. `guiding_centers`, shared by
both channels, fixes the branches of the center terms, see
[`guiding_centers`](@ref).

# Fields
$(FIELDS)
"""
struct SpinCoupledVariance{T <: Real, G <: Union{Nothing, Vector{<:Vec3}}} <: Objective
    """weight of the ↑↓ overlap penalty `Ωupdn` in the total spread"""
    λ_spin::T

    """fixed guiding centers of both center terms, `nothing` for the principal branch"""
    guiding_centers::G
end
SpinCoupledVariance(λ_spin::Real; guiding_centers = nothing) =
    SpinCoupledVariance(λ_spin, _check_guiding_centers(guiding_centers))
guiding_centers(obj::SpinCoupledVariance) = obj.guiding_centers

default_layout(::SpinModel, ::SpinCoupledVariance) = ProductLayout(XYLayout(), XYLayout())

allocate_workspace(model::SpinModel, ::SpinCoupledVariance, layout::ProductLayout; backend = CPU()) =
    SpinWorkspace(model, layout)

"""
    CenteredSpinCoupledVariance(r0, λ, λ_spin; guiding_centers = nothing)

`SpinCoupledVariance` plus a shared-center penalty applied on both spin
channels (see `CenteredVariance`).

# Fields
$(FIELDS)
"""
struct CenteredSpinCoupledVariance{T <: Real, G <: Union{Nothing, Vector{<:Vec3}}} <: Objective
    """target WF centers shared by both spin channels, length-`n_wann` vector,
    Cartesian coordinates in Å"""
    r0::Vector{Vec3{T}}

    """strength of the center penalty, applied on both spin channels"""
    λ::T

    """weight of the ↑↓ overlap penalty `Ωupdn` in the total spread"""
    λ_spin::T

    """fixed guiding centers of both center terms, `nothing` for the principal branch"""
    guiding_centers::G
end
CenteredSpinCoupledVariance(r0::Vector{Vec3{T}}, λ::T, λ_spin::T; guiding_centers = nothing) where {T <: Real} =
    CenteredSpinCoupledVariance(r0, λ, λ_spin, _check_guiding_centers(guiding_centers))
CenteredSpinCoupledVariance(r0::AbstractVector, λ::Real, λ_spin::Real; guiding_centers = nothing) =
    (T = float(promote_type(typeof(λ), typeof(λ_spin))); CenteredSpinCoupledVariance(Vector{Vec3{T}}(r0), T(λ), T(λ_spin); guiding_centers))
guiding_centers(obj::CenteredSpinCoupledVariance) = obj.guiding_centers

default_layout(::SpinModel, ::CenteredSpinCoupledVariance) = ProductLayout(XYLayout(), XYLayout())

allocate_workspace(model::SpinModel, ::CenteredSpinCoupledVariance, layout::ProductLayout; backend = CPU()) =
    SpinWorkspace(model, layout)

# -------------------------------------------------------------------------
# Problem (commit Q): solver-agnostic run bundle
# -------------------------------------------------------------------------

"""
    Problem(model, objective)
    Problem(model, objective, layout)
    Problem(model, objective, layout; evaluation)

Solver-agnostic bundle carrying a `Model` (or `SpinModel`, `SymmetricModel`),
the `Objective` minimized on it, the `Layout` implementing the gauge
parameterization, the objective-evaluation strategy, and the preallocated
`Workspace`. For models with only one evaluation strategy,
`evaluation === nothing`.

Constructed per optimization run; reused across iterations but discarded once
the run returns. No solver options live inside: solver
choice/tolerances/linesearch belong to an
[`Solver`](@ref) passed separately to [`solve`](@ref).

# Fields
$(FIELDS)
"""
struct Problem{M, O <: Objective, L <: Layout, E, W}
    """the model: a `Model`, `SpinModel` or `SymmetricModel`"""
    model::M

    """the [`Objective`](@ref) minimized on `model`"""
    objective::O

    """the [`Layout`](@ref) implementing the gauge parameterization"""
    layout::L

    """the objective-evaluation strategy; `nothing` for models with only one
    evaluation strategy"""
    evaluation::E

    """the preallocated [`Workspace`](@ref), reused across iterations"""
    workspace::W
end

function Problem(
        model,
        objective::Objective,
        layout::Layout = default_layout(model, objective);
        evaluation = default_evaluation(model, objective, layout),
    )
    ws = allocate_workspace(model, objective, layout, evaluation)
    _apply_guiding_centers!(ws, objective)
    return Problem(model, objective, layout, evaluation, ws)
end

# `WLayout` optimizes one rotation shared by all kpoints, which only makes sense
# against a model whose gauge has been folded into the overlaps. Doing that here
# rather than in `solve` keeps every solver method generic, and leaves the
# caller's model untouched.
function Problem(
        model::Model,
        objective::Objective,
        layout::WLayout;
        evaluation = default_evaluation(model, objective, layout),
    )
    nw = n_wannier(model)
    n_bands(model) == nw ||
        error("WLayout needs n_bands == n_wannier; run disentanglement first")
    rotated = deepcopy(model)
    rotated.overlaps .= transform_gauge(rotated.overlaps, rotated.kneighbors.kpb_k, rotated.gauges)
    rotated.gauges .= identity_gauge(eltype(rotated.gauges), nw, n_kpoints(rotated))
    ws = allocate_workspace(rotated, objective, layout, evaluation)
    _apply_guiding_centers!(ws, objective)
    return Problem(rotated, objective, layout, evaluation, ws)
end

"""Real optimizer coordinates of `prob.layout` on `prob.model`; see [`n_real_variables`](@ref)."""
n_real_variables(prob::Problem) = n_real_variables(prob.model, prob.layout)

"""
    initial_variables(prob) -> x

Starting optimizer variables of `prob`, in the native format of
`prob.layout`, built from the gauge of `prob.model`; the point at which
[`objective_and_gradient!`](@ref) is evaluated first.
"""
initial_variables(prob::Problem) = initial_variables(prob.model, prob.layout)

function Base.show(io::IO, ::MIME"text/plain", prob::Problem)
    println(io, "Problem:")
    println(io, "  objective  =  ", nameof(typeof(prob.objective)))
    println(
        io, "  model      =  ", nameof(typeof(prob.model)), " (", n_bands(prob.model),
        " bands, ", n_wannier(prob.model), " WFs, ", n_kpoints(prob.model), " kpoints)"
    )
    println(io, "  layout     =  ", prob.layout)
    isnothing(prob.evaluation) || println(io, "  evaluation =  ", prob.evaluation)
    println(io, "  variables  =  ", n_real_variables(prob), " real")
    return print(io, "  workspace  =  ", prob.workspace)
end

# --- SpinModel objectives, in canonical coordinates -----------------------
#
# `U` is the `(up, dn)` gauge pair and `GU` the matching gradient pair. The
# ↑↓ coupling gradient is added here, in canonical coordinates; converting the
# sum once is equivalent to converting each term separately because the
# layout's gradient encoding is linear — and it is one conversion cheaper.

function fg!(F, GU, model::SpinModel, obj::SpinCoupledVariance, U::Tuple, ws::SpinWorkspace)
    Uup, Udn = U
    λ = obj.λ_spin
    compute_MU_Mt!(ws.up, model.up.kneighbors, model.up.overlaps, Uup)
    compute_MU_Mt!(ws.dn, model.dn.kneighbors, model.dn.overlaps, Udn)

    if GU !== nothing
        GUup, GUdn = GU
        _omega_grad!(GUup, model.up.kneighbors, model.up.overlaps, ws.up)
        _omega_grad!(GUdn, model.dn.kneighbors, model.dn.overlaps, ws.dn)
        if λ != 0
            Cup, Cdn = _omega_updn_grad(ws.overlaps_updn, Uup, Udn)
            GUup .+= λ .* Cup
            GUdn .+= λ .* Cdn
        end
    end

    F === nothing && return nothing
    Ωup = _omega!(model.up.kneighbors, model.up.overlaps, ws.up).Ω
    Ωdn = _omega!(model.dn.kneighbors, model.dn.overlaps, ws.dn).Ω
    Ωupdn = λ == 0 ? 0.0 : _omega_updn(ws.overlaps_updn, Uup, Udn)
    return Ωup + Ωdn + λ * Ωupdn
end

function fg!(F, GU, model::SpinModel, obj::CenteredSpinCoupledVariance, U::Tuple, ws::SpinWorkspace)
    Uup, Udn = U
    λ = obj.λ_spin
    pen = center_penalty(obj.r0, obj.λ)
    compute_MU_Mt!(ws.up, model.up.kneighbors, model.up.overlaps, Uup)
    compute_MU_Mt!(ws.dn, model.dn.kneighbors, model.dn.overlaps, Udn)

    if GU !== nothing
        GUup, GUdn = GU
        _omega_grad!(pen, GUup, model.up.kneighbors, model.up.overlaps, ws.up)
        _omega_grad!(pen, GUdn, model.dn.kneighbors, model.dn.overlaps, ws.dn)
        if λ != 0
            Cup, Cdn = _omega_updn_grad(ws.overlaps_updn, Uup, Udn)
            GUup .+= λ .* Cup
            GUdn .+= λ .* Cdn
        end
    end

    F === nothing && return nothing
    Ωup = _omega_center(
        _omega!(model.up.kneighbors, model.up.overlaps, ws.up); r0 = obj.r0, λ = obj.λ
    ).Ωtotal
    Ωdn = _omega_center(
        _omega!(model.dn.kneighbors, model.dn.overlaps, ws.dn); r0 = obj.r0, λ = obj.λ
    ).Ωtotal
    Ωupdn = λ == 0 ? 0.0 : _omega_updn(ws.overlaps_updn, Uup, Udn)
    return Ωup + Ωdn + λ * Ωupdn
end

# -------------------------------------------------------------------------
# evaluate: the breakdown of an objective at a gauge
# -------------------------------------------------------------------------

"""
    evaluate(model, obj, [U])

Evaluate the objective `obj` at the gauge `U` (default: the gauge stored in
`model`) and return its breakdown, a result type that depends on `obj`: a
[`Spread`](@ref) for [`Variance`](@ref), a `Spread` carrying the center
penalty for [`CenteredVariance`](@ref), and a [`SpinCoupledSpread`](@ref) for
[`SpinCoupledVariance`](@ref), whose gauge is the `(U_up, U_dn)` pair. The
objective carries its own parameters, e.g.
`evaluate(sm, SpinCoupledVariance(λ), (U_up, U_dn))`.

`evaluate` is the report that [`fg!`](@ref) is the kernel of: the same
functional, in the caller's coordinates, without a gradient or a workspace,
and with every component the objective breaks into. Like `factorize` in
LinearAlgebra, it is a verb because its return type follows its argument;
the fixed observables keep their nouns — [`spread`](@ref) is always the
Marzari–Vanderbilt spread of a gauge, whatever objective is being minimized.
It is what `show_every` prints during a run, so a new objective that defines
it gets its progress report for free.
"""
function evaluate end

evaluate(model::Model, ::Variance, U::AbstractArray{<:Complex, 3}) = spread(model, U)
evaluate(model::Model, obj::CenteredVariance, U::AbstractArray{<:Complex, 3}) =
    _omega_center(spread(model, U); obj.r0, obj.λ)

function evaluate(model::SpinModel{<:Model}, obj::SpinCoupledVariance, (Uup, Udn)::Tuple)
    up = spread(model.up, Uup)
    dn = spread(model.dn, Udn)
    M = overlap_updn(model, Uup, Udn)
    Ωupdn = _omega_updn(M)
    λ = obj.λ_spin
    return SpinCoupledSpread(up, dn, Ωupdn, up.Ω + dn.Ω + λ * Ωupdn, M, λ)
end

evaluate(model::Model, obj::Union{Variance, CenteredVariance}) = evaluate(model, obj, model.gauges)
evaluate(model::SpinModel{<:Model}, obj::SpinCoupledVariance) =
    evaluate(model, obj, (model.up.gauges, model.dn.gauges))
