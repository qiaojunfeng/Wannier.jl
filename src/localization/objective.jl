export MarzariVanderbilt, ConstrainedCenters, CoupledSpins, guiding_centers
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
`test/localization/disentangle.jl` (MarzariVanderbilt),
`test/localization/constrain_center/disentangle.jl` (ConstrainedCenters),
`test/localization/spin_overlap.jl` (CoupledSpins), and
`test/localization/constrain_center/coopt.jl` (both wrappers).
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
when none is given: [`MarzariVanderbilt`](@ref) on a `Model` or
`SymmetricModel`, `CoupledSpins(MarzariVanderbilt(), 1.0)` on a `SpinModel`.
"""
default_objective(model) = MarzariVanderbilt()
default_objective(::SpinModel) = CoupledSpins(MarzariVanderbilt(), 1.0)

"""
    default_layout(model, obj)

Return the [`Layout`](@ref) that `obj` expects the variable array to use
for this `model`. For [`MarzariVanderbilt`](@ref) on a `Model` this is
`ULayout()` when the manifold is isolated and `XYLayout()` when entangled;
the wrappers [`ConstrainedCenters`](@ref) and [`CoupledSpins`](@ref) take that
of their objective.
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
# MarzariVanderbilt: the Marzari-Vanderbilt spread, max_localize / disentangle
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
    MarzariVanderbilt(; guiding_centers = nothing)

The Marzari-Vanderbilt spread ([`Spread`](@ref), [`spread`](@ref)) as an
[`Objective`](@ref). Works on `Model` for both the isolated (`ULayout`) and
entangled (`XYLayout`) cases, and on `SymmetricModel`. `guiding_centers`,
one `Vec3` per Wannier function in Cartesian Å, fixes the branches of the
center term, see [`guiding_centers`](@ref).
"""
struct MarzariVanderbilt{G <: Union{Nothing, Vector{<:Vec3}}} <: Objective
    guiding_centers::G
end
MarzariVanderbilt(; guiding_centers = nothing) = MarzariVanderbilt(_check_guiding_centers(guiding_centers))
guiding_centers(obj::MarzariVanderbilt) = obj.guiding_centers

default_layout(model::Model, ::MarzariVanderbilt) = isentangled(model) ? XYLayout() : ULayout()

allocate_workspace(model::Model, ::MarzariVanderbilt, ::Layout; backend = CPU()) =
    FullMeshWorkspace(model)

function fg!(
        F,
        GU,
        model::Model,
        ::MarzariVanderbilt,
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
# ConstrainedCenters: an objective plus a penalty on its Wannier centers
# -------------------------------------------------------------------------

"""
    ConstrainedCenters(objective, targets, λ)

`objective` plus the center penalty
``\\Omega_c = \\lambda \\sum_n |\\mathbf{r}_n - \\mathbf{t}_n|^2``, which pulls
the Wannier centers ``\\mathbf{r}_n`` of `objective` toward the target centers
``\\mathbf{t}_n`` = `targets[n]` (Cartesian, Å), as wannier90's
`slwf_constrain`. The gradient needs the derivative of the centers with
respect to the gauge, which each objective supplies; supported:
[`MarzariVanderbilt`](@ref), whose centers are those of [`spread`](@ref), and
[`Frechet`](@ref), whose centers are defined by the stationarity of the spread
and differentiated implicitly, and [`StengelSpaldin`](@ref), whose centers
are those of [`StengelSpaldinSpread`](@ref) and jump with their phase
branches as the Marzari–Vanderbilt ones do.
[`evaluate`](@ref) returns a [`ConstrainedCentersSpread`](@ref). The
branches of the center term are fixed by the `guiding_centers` of
`objective`, a separate choice from `targets`, which only enter the penalty.

# Fields
$(FIELDS)
"""
struct ConstrainedCenters{O <: Objective, T <: Real} <: Objective
    """the objective whose centers are constrained"""
    objective::O

    """target centers, length-`n_wann` vector, Cartesian coordinates in Å"""
    targets::Vector{Vec3{T}}

    """strength of the center penalty, Å⁻² × Å² (dimensionless)"""
    λ::T
end
ConstrainedCenters(objective::Objective, targets::AbstractVector, λ::Real) =
    ConstrainedCenters(objective, Vector{Vec3{float(typeof(λ))}}(targets), float(λ))
guiding_centers(obj::ConstrainedCenters) = guiding_centers(obj.objective)

"""
    _constrained_centers_spread(Ω, obj::ConstrainedCenters)

Add the center penalty `ωc = λ |r - t|²` of `obj` to the breakdown `Ω` of its
objective; the public entry point is `evaluate(model, obj, U)`.
"""
function _constrained_centers_spread(Ω::AbstractSpread, obj::ConstrainedCenters)
    ωc = [obj.λ * sum(abs2, Ω.r[n] - obj.targets[n]) for n in eachindex(obj.targets)]
    Ωc = sum(ωc)
    return ConstrainedCentersSpread(Ω, Ωc, ωc, _objective_value(Ω) + Ωc)
end

default_layout(model, obj::ConstrainedCenters) = default_layout(model, obj.objective)
default_evaluation(model, obj::ConstrainedCenters, layout::Layout) = default_evaluation(model, obj.objective, layout)

# the value of the center penalty at the centers `r`
_center_penalty_value(r, targets, λ) = λ * sum(n -> sum(abs2, r[n] - targets[n]), eachindex(targets))

_unsupported_center_penalty(obj::ConstrainedCenters) = throw(
    ArgumentError(
        "ConstrainedCenters needs the derivative of the centers of $(nameof(typeof(obj.objective))), \
        which is not implemented; supported: MarzariVanderbilt, Frechet, StengelSpaldin"
    ),
)
allocate_workspace(model, obj::ConstrainedCenters, layout::Layout; backend = CPU()) =
    _unsupported_center_penalty(obj)

allocate_workspace(model::Model, obj::ConstrainedCenters{<:MarzariVanderbilt}, layout::Layout; backend = CPU()) =
    allocate_workspace(model, obj.objective, layout; backend)

function fg!(
        F,
        GU,
        model::Model,
        obj::ConstrainedCenters{<:MarzariVanderbilt},
        U::AbstractArray{<:Complex, 3},
        ws::FullMeshWorkspace,
    )
    kneighbors, overlaps = model.kneighbors, model.overlaps
    compute_MU_Mt!(ws, kneighbors, overlaps, U)
    # The center penalty rides along inside the penalty-aware `_omega_grad!`
    # kernel, so it costs no extra sweep over the b-vectors.
    GU === nothing || _omega_grad!(center_penalty(obj.targets, obj.λ), GU, kneighbors, overlaps, ws)
    F === nothing && return nothing
    return _constrained_centers_spread(_omega!(kneighbors, overlaps, ws), obj).Ωtotal
end

# -------------------------------------------------------------------------
# CoupledSpins: the two spin channels of a SpinModel and their ↑↓ coupling
# -------------------------------------------------------------------------

"""
    CoupledSpins(objective, λ)

Co-optimization of the two spin channels of a [`SpinModel`](@ref):
``\\Omega = \\Omega_\\uparrow + \\Omega_\\downarrow + \\lambda\\, \\Omega_{\\uparrow\\downarrow}``,
with `objective` evaluated on each channel and
``\\Omega_{\\uparrow\\downarrow} = n_{\\rm wann} - \\mathrm{tr}|\\langle u_\\uparrow | u_\\downarrow \\rangle|^2``
the ↑↓ overlap penalty (`_omega_updn`). Any objective that runs on the
channel models works, e.g. `CoupledSpins(ConstrainedCenters(MarzariVanderbilt(), targets, λc), λ)`.
[`evaluate`](@ref) returns a [`CoupledSpinsSpread`](@ref).

# Fields
$(FIELDS)
"""
struct CoupledSpins{O <: Objective, T <: Real} <: Objective
    """the objective of each spin channel"""
    objective::O

    """weight of the ↑↓ overlap penalty in the total spread"""
    λ::T
end
CoupledSpins(objective::Objective, λ::Integer) = CoupledSpins(objective, float(λ))
guiding_centers(obj::CoupledSpins) = guiding_centers(obj.objective)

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
# channel objective, so any (channel model, channel layout) pair that it
# supports works here too.
function SpinWorkspace(model::SpinModel, objective::Objective, layout::ProductLayout)
    up = allocate_workspace(
        model.up, objective, layout.first,
        default_evaluation(model.up, objective, layout.first),
    )
    dn = allocate_workspace(
        model.dn, objective, layout.second,
        default_evaluation(model.dn, objective, layout.second),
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

default_layout(::SpinModel, ::CoupledSpins) = ProductLayout(XYLayout(), XYLayout())

allocate_workspace(model::SpinModel, obj::CoupledSpins, layout::ProductLayout; backend = CPU()) =
    SpinWorkspace(model, obj.objective, layout)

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
# `U` is the `(up, dn)` gauge pair and `GU` the matching gradient pair. Each
# channel runs the `fg!` of the channel objective; the ↑↓ coupling gradient is
# added here, in canonical coordinates; converting the sum once is equivalent
# to converting each term separately because the layout's gradient encoding is
# linear — and it is one conversion cheaper.

function fg!(F, GU, model::SpinModel, obj::CoupledSpins, U::Tuple, ws::SpinWorkspace)
    Uup, Udn = U
    Gup, Gdn = GU === nothing ? (nothing, nothing) : GU
    Ωup = fg!(F, Gup, model.up, obj.objective, Uup, ws.up)
    Ωdn = fg!(F, Gdn, model.dn, obj.objective, Udn, ws.dn)
    λ = obj.λ
    if GU !== nothing && λ != 0
        Cup, Cdn = _omega_updn_grad(ws.overlaps_updn, Uup, Udn)
        Gup .+= λ .* Cup
        Gdn .+= λ .* Cdn
    end
    F === nothing && return nothing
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
[`Spread`](@ref) for [`MarzariVanderbilt`](@ref), a
[`ConstrainedCentersSpread`](@ref) for [`ConstrainedCenters`](@ref), and a
[`CoupledSpinsSpread`](@ref) for [`CoupledSpins`](@ref), whose gauge is the
`(U_up, U_dn)` pair. The objective carries its own parameters, e.g.
`evaluate(sm, CoupledSpins(MarzariVanderbilt(), λ), (U_up, U_dn))`.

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

evaluate(model::Model, ::MarzariVanderbilt, U::AbstractArray{<:Complex, 3}) = spread(model, U)
evaluate(model, obj::ConstrainedCenters, U) = _constrained_centers_spread(evaluate(model, obj.objective, U), obj)

function evaluate(model::SpinModel{<:Model}, obj::CoupledSpins, (Uup, Udn)::Tuple)
    up = evaluate(model.up, obj.objective, Uup)
    dn = evaluate(model.dn, obj.objective, Udn)
    M = overlap_updn(model, Uup, Udn)
    Ωupdn = _omega_updn(M)
    λ = obj.λ
    return CoupledSpinsSpread(up, dn, Ωupdn, _objective_value(up) + _objective_value(dn) + λ * Ωupdn, M, λ)
end

evaluate(model::Model, obj::Union{MarzariVanderbilt, ConstrainedCenters}) = evaluate(model, obj, model.gauges)
evaluate(model::SpinModel{<:Model}, obj::CoupledSpins) =
    evaluate(model, obj, (model.up.gauges, model.dn.gauges))
