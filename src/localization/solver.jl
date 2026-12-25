import Random
using Optim: Optim
using LineSearches: LineSearches
using NLSolversBase: NLSolversBase
using LinearAlgebra: I

export solve, objective_and_gradient!, LocalizationResult, LocalizationTraceEntry, OptimLBFGS, ManoptLBFGS

"""
    LocalizationTraceEntry

Backend-independent diagnostics for one localization iteration.

# Fields
$(FIELDS)
"""
struct LocalizationTraceEntry{T <: Real}
    """iteration number"""
    iteration::Int

    """objective value at this iteration"""
    objective_value::T

    """gradient norm at this iteration"""
    gradient_norm::T
end

"""
    LocalizationResult

Result returned by [`solve`](@ref). `solution` has the same form that
[`localize`](@ref) returns: a gauge, a gauge tuple for a spin model, or the
IBZ gauge for a symmetry-constrained model.

`termination_reason` is one of `:spread_tolerance`, `:gradient_tolerance`,
`:objective_tolerance`, `:variable_tolerance`, `:iteration_limit`,
`:line_search_failure`, `:vanishing_overlap` (see [`OptimLBFGS`](@ref)), or
`:unknown`. The optional `trace` contains only scalar, backend-independent
diagnostics; backend-specific optimizer state is deliberately not retained.

# Fields
$(FIELDS)
"""
struct LocalizationResult{S, T <: Real}
    """the optimized gauge, in the form [`localize`](@ref) returns: a gauge, a
    gauge tuple for a spin model, or the IBZ gauge for a symmetry-constrained
    model"""
    solution::S

    """objective value at `solution`"""
    objective_value::T

    """gradient norm at `solution`"""
    gradient_norm::T

    """number of iterations taken"""
    iterations::Int

    """number of objective evaluations the optimizer requested. With
    `OptimLBFGS` a fused value-and-gradient call counts as one objective and
    one gradient evaluation, so this differs from `gradient_calls` only by
    the line-search evaluations that ask for one of the two alone; the
    evaluation `solve` makes before handing over to the optimizer, which sets
    the vanishing-overlap threshold, is not counted"""
    objective_calls::Int

    """number of gradient evaluations the optimizer requested, counted as
    `objective_calls` is"""
    gradient_calls::Int

    """whether the run converged; a run that hit the iteration cap, a failed
    line search, or a vanishing overlap is not converged"""
    converged::Bool

    """why the run stopped: `:spread_tolerance`, `:gradient_tolerance`,
    `:objective_tolerance`, `:variable_tolerance`, `:iteration_limit`,
    `:line_search_failure`, `:vanishing_overlap`, or `:unknown`"""
    termination_reason::Symbol

    """wall-clock time of the run, in seconds"""
    elapsed_seconds::Float64

    """scalar per-iteration diagnostics, empty unless the solver was asked to
    store a trace"""
    trace::Vector{LocalizationTraceEntry{T}}
end

function Base.show(io::IO, ::MIME"text/plain", result::LocalizationResult)
    println(io, "LocalizationResult:")
    println(io, "  converged           = ", result.converged)
    println(io, "  termination_reason  = ", result.termination_reason)
    println(io, "  objective_value     = ", result.objective_value)
    println(io, "  gradient_norm       = ", result.gradient_norm)
    println(io, "  iterations          = ", result.iterations)
    println(io, "  objective_calls     = ", result.objective_calls)
    println(io, "  gradient_calls      = ", result.gradient_calls)
    println(io, "  elapsed_seconds     = ", result.elapsed_seconds)
    return print(io, "  trace entries       = ", length(result.trace))
end

"""
    Solver

Solver-side contract. `solve(prob::Problem, solver::Solver)`
is the single entry point; solvers own the backend choice, tolerances,
iteration limits, linesearch, and history size.
"""
abstract type Solver end

# Options display shared by every solver, one option per field: the one-line
# form reads as the keyword constructor, the multi-line form lists them like
# the `Problem` display. An option that is an object (the line search) shows
# as its type name.
_show_option(io::IO, v::Union{Real, Symbol}) = show(io, v)
_show_option(io::IO, v) = print(io, nameof(typeof(v)))

function Base.show(io::IO, solver::Solver)
    print(io, nameof(typeof(solver)), "(")
    for (i, name) in enumerate(fieldnames(typeof(solver)))
        i > 1 && print(io, ", ")
        print(io, name, " = ")
        _show_option(io, getfield(solver, name))
    end
    return print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", solver::Solver)
    names = fieldnames(typeof(solver))
    width = maximum(name -> length(string(name)), names)
    print(io, nameof(typeof(solver)), ":")
    for name in names
        print(io, "\n  ", rpad(string(name), width), "  =  ")
        _show_option(io, getfield(solver, name))
    end
    return nothing
end

"""
    OptimLBFGS(; spread_tol=1e-6, spread_window=5, g_tol=1e-5, f_tol=0,
                max_iter=1000, history_size=3, linesearch=LineSearches.HagerZhang(),
                store_trace=false, show_every=0,
                precondition=:none, precondition_alpha=NaN,
                perturbation=0, seed=1)

Optim.jl LBFGS driver. The run stops when any of these holds:

- the spread changed by less than `spread_tol` (Å², or the model's units) on
  each of the last `spread_window` iterations (Wannier90's `conv_tol` /
  `conv_window`; the window defeats a single stalled step). Near a minimum
  that the iterates approach slowly this can fire while the gradient is
  still well above `g_tol`; for converged values (a comparison of minima,
  a mesh-convergence study) pass `spread_tol = 0` and rely on `g_tol`;
- the gradient norm is below `g_tol`;
- Optim's relative objective-change criterion `f_tol` fires (off by default:
  with `1e-7` it halted the Bi₂Se₃ localization at 91.4 instead of 88.2 Å²
  after one short step, at a gradient norm of 12);
- `max_iter` iterations were taken, or the line search failed. A line search
  that finds no step while the gradient is above `g_tol` restarts the
  optimizer at that point with an empty history, up to three times, before
  the run stops as not converged (`:line_search_failure`, or
  `:objective_tolerance` or `:variable_tolerance` when Optim reports the
  stall as no change);
- for an objective with the phase of the overlaps (the Marzari–Vanderbilt
  spread, not [`StengelSpaldin`](@ref) or [`Frechet`](@ref)), a diagonal overlap
  `⟨u_n(k)|u_n(k+b)⟩` of an accepted iterate fell below
  `DIAGONAL_OVERLAP_TOL` (`10⁻³`) and below its value at the start
  (`:vanishing_overlap`). The discretized spread is discontinuous where such
  an overlap vanishes, so the optimizer cannot converge there: the mesh is too
  coarse for these Wannier functions, or the (constrained) target cannot be
  realized by a smooth gauge. Such runs approach the vanishing overlap
  gradually (the gradient grows like `1/|M_nn|`), so the stop fires well before
  a line search reaches the discontinuity.

The stopping reason is returned in the result (`termination_reason`); a
run that hit the iteration cap, a failed line search, or a vanishing overlap
is not converged.
`precondition = :laplacian` applies the [`LaplacianPreconditioner`](@ref)
(Wannier90's `precond`) to the gradient at every iteration, for
[`ULayout`](@ref) gauges, and to the rotations `X(k)` of [`XYLayout`](@ref)
gauges ([`XYLaplacianPreconditioner`](@ref)); `precondition_alpha` overrides its screening
parameter `α`, whose default is `10 Ω₀ / n_wann` with `Ω₀` the spread of the
starting gauge.

`perturbation > 0` adds a random perturbation of that size to the starting
variables, drawn from the random-number generator `Xoshiro(seed)`, and
retracts it back onto the optimization manifold. A starting gauge that is exactly
symmetric, such as a covariant projection, leaves the directions that break the
symmetry to roundoff: an unconstrained localization then leaves the symmetric
point in a direction set by roundoff, and the minimum it reaches can change with
the Julia or BLAS version. A perturbation far above roundoff (`1e-8`) lets
`seed` choose the direction instead, so the run is reproducible.

`show_every = n > 0` prints the progress to `stdout`: the full spread (centers,
per-WF spreads and the Ω decomposition) of the initial gauge, then one line
every `n` iterations and at the last one with the spread components, the change
`Δ` of the objective over the last iteration and the gradient norm `|g|`
(largest absolute component), and finally the stopping reason and the full
spread at the solution. The initial gauge is where the optimizer begins, i.e.
after the frozen states have been forced into the Wannier subspace; when that
changes the spread, the spread `Ω` of the input `model.gauges` is printed too.
Each report costs one spread evaluation, a fraction of one iteration;
`show_every = 0` prints nothing and costs nothing.

# Fields
Each keyword argument sets the field of the same name.
$(FIELDS)
"""
struct OptimLBFGS{LS} <: Solver
    """stop when the spread changed by less than this (Å², or the model's
    units) on each of the last `spread_window` iterations; `0` disables it"""
    spread_tol::Float64

    """number of consecutive iterations the `spread_tol` criterion must hold"""
    spread_window::Int

    """gradient-norm stopping tolerance"""
    g_tol::Float64

    """Optim's relative objective-change stopping tolerance; `0` disables it"""
    f_tol::Float64

    """iteration cap"""
    max_iter::Int

    """L-BFGS history length"""
    history_size::Int

    """line search of LineSearches.jl, e.g. `LineSearches.HagerZhang()`"""
    linesearch::LS

    """retain scalar per-iteration diagnostics in the result"""
    store_trace::Bool

    """print the progress every `n`th iteration, or remain quiet when zero"""
    show_every::Int

    """`:none`, or `:laplacian` for the [`LaplacianPreconditioner`](@ref)"""
    precondition::Symbol

    """screening parameter `α` of the Laplacian preconditioner; `NaN` selects
    Wannier90's `10 Ω₀ / n_wann`, with `Ω₀` the spread of the starting gauge"""
    precondition_alpha::Float64

    """size of the random perturbation added to the starting variables; `0`
    adds none"""
    perturbation::Float64

    """seed of the `Xoshiro` random-number generator of the perturbation"""
    seed::Int
end

function OptimLBFGS(;
        spread_tol::Real = 1.0e-6,
        spread_window::Integer = 5,
        g_tol::Real = 1.0e-5,
        f_tol::Real = 0.0,
        max_iter::Integer = 1000,
        history_size::Integer = 3,
        linesearch = LineSearches.HagerZhang(),
        store_trace::Bool = false,
        show_every::Integer = 0,
        precondition::Symbol = :none,
        precondition_alpha::Real = NaN,
        perturbation::Real = 0.0,
        seed::Integer = 1,
    )
    show_every >= 0 || throw(ArgumentError("show_every must be nonnegative"))
    perturbation >= 0 || throw(ArgumentError("perturbation must be nonnegative"))
    spread_window >= 1 || throw(ArgumentError("spread_window must be at least 1"))
    precondition in (:none, :laplacian) ||
        throw(ArgumentError("precondition must be :none or :laplacian, got $precondition"))
    return OptimLBFGS(
        Float64(spread_tol),
        Int(spread_window),
        Float64(g_tol),
        Float64(f_tol),
        Int(max_iter),
        Int(history_size),
        linesearch,
        store_trace,
        Int(show_every),
        precondition,
        Float64(precondition_alpha),
        Float64(perturbation),
        Int(seed),
    )
end

"""
Optim callback implementing the windowed spread criterion: stop (return
`true`) once the objective changed by less than `tol` on `window` consecutive
iterations. A `tol` of zero disables it.
"""
function _spread_window_callback(tol::Real, window::Integer)
    tol > 0 || return nothing
    previous = Ref(NaN)
    streak = Ref(0)
    return function (state)
        value = state.value
        streak[] = abs(value - previous[]) < tol ? streak[] + 1 : 0
        previous[] = value
        return streak[] >= window
    end
end

# -------------------------------------------------------------------------
# `show_every` progress report
# -------------------------------------------------------------------------

"""
Breakdown ([`evaluate`](@ref)) of the objective at `solution`, the user-facing
result [`finalize_result`](@ref) builds for `prob`, as reported by
`show_every`; `nothing` when the objective defines no `evaluate` for the
problem (e.g. a `WLayout` rotation, or a centered spin objective), in which
case only the objective value is reported.
"""
_progress_spread(prob::Problem, solution) = _evaluate_or_nothing(prob.model, prob.objective, solution)

"""
Breakdown of the objective at the gauge stored in `prob.model`, before
[`initial_variables`](@ref) projects it onto the constraints of the layout
(frozen and included states, symmetry); `nothing` when
[`_progress_spread`](@ref) reports none.
"""
_input_spread(prob::Problem) = _evaluate_or_nothing(prob.model, prob.objective)

_evaluate_or_nothing(args...) = applicable(evaluate, args...) ? evaluate(args...) : nothing

"""The `label => value` columns of one progress line; the first is the objective."""
_progress_columns(Ω::Spread, value) = ("Ω" => Ω.Ω, "ΩI" => Ω.ΩI, "ΩOD" => Ω.ΩOD, "ΩD" => Ω.ΩD)
_progress_columns(Ω::ConstrainedCentersSpread, value) =
    ("Ωtotal" => Ω.Ωtotal, "Ωc" => Ω.Ωc, _progress_columns(Ω.spread, value)...)
_progress_columns(Ω::CoupledSpinsSpread, value) = ("Ωtotal" => Ω.Ωtotal, "Ω↑" => Ω.up.Ω, "Ω↓" => Ω.dn.Ω, "Ω↑↓" => Ω.Ωupdn)
# constrained channels: Ω↑ and Ω↓ are the spreads, Ωc the center penalty of both
_progress_columns(Ω::CoupledSpinsSpread{<:Real, <:ConstrainedCentersSpread}, value) = (
    "Ωtotal" => Ω.Ωtotal, "Ωc" => Ω.up.Ωc + Ω.dn.Ωc,
    "Ω↑" => _objective_value(Ω.up.spread), "Ω↓" => _objective_value(Ω.dn.spread), "Ω↑↓" => Ω.Ωupdn,
)
_progress_columns(::Nothing, value) = ("objective" => value,)

const PROGRESS_WIDTH = 14   # fits a four-digit spread at 8 decimals

_progress_field(x::Real) = lpad(@sprintf("%.8f", x), PROGRESS_WIDTH)

"""
The `show_every` report of `prob`, called by Optim after every iteration; it
never stops the run. It prints the initial spread and the table header at
iteration 0, then one line every `every` iterations. The last accepted iterate
is kept in `last` until [`_progress_summary`](@ref) prints it, so the table
always ends at the final iteration. It reads the accepted iterate from Optim's
extended trace, since the workspace may hold a rejected line-search trial
point, and removes that copy again so a stored trace keeps only scalars.

# Fields
$(FIELDS)
"""
mutable struct ProgressReport{P <: Problem}
    """the problem whose progress is reported"""
    const prob::P

    """print one line every `every` iterations"""
    const every::Int

    """objective value of the previous iteration, for the `Δ` column"""
    previous::Float64

    """`(iteration, value, Δ, |g|, x)` of the last iteration"""
    last::Tuple{Int, Float64, Float64, Float64, Any}

    """whether the last iteration has been printed"""
    printed::Bool

    """iterations taken before the optimizer was last restarted
    (`STALL_RESTARTS`), added to the count of the current run"""
    offset::Int
end

ProgressReport(prob::Problem, every::Integer) =
    ProgressReport(prob, Int(every), NaN, (0, NaN, NaN, NaN, nothing), true, 0)

function (report::ProgressReport)(state)
    # the optimizer overwrites its iterate; the summary reads this one later
    x = copy(state.x)
    # the first state of a restarted run is the last one of the run before
    state.iteration == 0 && report.offset > 0 && return false
    iteration = state.iteration + report.offset
    delta = state.value - report.previous
    report.previous = state.value
    report.last = (iteration, state.value, delta, state.g_norm, x)
    report.printed = iteration % report.every == 0
    report.printed || return false

    prob = report.prob
    Ω = _progress_spread(prob, finalize_result(prob.model, prob.layout, x))
    iteration == 0 && _progress_header(stdout, prob, Ω, state.value)
    _progress_line(stdout, Ω, report.last)
    return false
end

"""Print the spread of the input gauge (if different from the initial one), the initial spread and the table header."""
function _progress_header(io::IO, prob::Problem, Ω, value)
    columns = _progress_columns(Ω, value)
    if !isnothing(Ω)
        Ω_input = _input_spread(prob)
        if !isnothing(Ω_input)
            label, initial = first(columns)
            input = last(first(_progress_columns(Ω_input, value)))
            isapprox(input, initial; rtol = 1.0e-10) ||
                @printf(io, "Input gauge: %s = %.8f (before imposing the constraints)\n", label, input)
        end
        println(io, "Initial spread:")
        show(io, MIME"text/plain"(), Ω)
        println(io)
        println(io)
    end
    labels = (first.(columns)..., "Δ")
    println(io, " iter", join(lpad.(labels, PROGRESS_WIDTH)), "       |g|")
    return nothing
end

"""Print one line of the table, for the iterate `(iteration, value, Δ, |g|, x)` of spread `Ω`."""
function _progress_line(io::IO, Ω, (iteration, value, delta, g_norm, _))
    fields = join(_progress_field.(last.(_progress_columns(Ω, value))))
    Δ = isnan(delta) ? " "^PROGRESS_WIDTH : _progress_field(delta)
    println(io, lpad(iteration, 5), fields, Δ, @sprintf("  %.3e", g_norm))
    return nothing
end

"""
Print the last table line if the report skipped it, the stopping reason and the
spread at the solution, closing the `show_every` report.
"""
function _progress_summary(report::ProgressReport, result)
    io, prob = stdout, report.prob
    Ω = _progress_spread(prob, result.solution)
    report.printed || _progress_line(
        io, _progress_spread(prob, finalize_result(prob.model, prob.layout, last(report.last))), report.last
    )
    println(io)
    @printf(
        io, "Stopped after %d iterations: %s, |g| = %.3e\n",
        result.iterations, result.termination_reason, result.gradient_norm
    )
    isnothing(Ω) && return nothing
    println(io, "Final spread:")
    show(io, MIME"text/plain"(), Ω)
    println(io)
    return nothing
end

"""The Optim `callback`: the spread-window stopping rule, plus the progress `report` when not `nothing`."""
function _optim_callback(solver, vanishing, report)
    window = _spread_window_callback(solver.spread_tol, solver.spread_window)
    # report first: it drops the iterate copy the stopping rules do not need;
    # every rule runs on every iteration (the window keeps a running state)
    # Optim calls back with its solver state after the starting point and
    # after every iteration; the rules read the iterate from this view of it
    iteration = Ref(-1)
    return function (optim_state)
        iteration[] += 1
        state = (;
            iteration = iteration[], value = optim_state.f_x,
            g_norm = Optim.g_residual(optim_state), x = optim_state.x,
        )
        isnothing(report) || report(state)
        stop_vanishing = vanishing.stop(state)
        stop_window = isnothing(window) ? false : window(state)
        return stop_vanishing || stop_window
    end
end

"""
    _stops_on_vanishing_overlap(objective) -> Bool

Whether [`OptimLBFGS`](@ref) stops on a vanishing diagonal overlap
(`:vanishing_overlap`) when minimizing `objective`: the objectives built on the
phase ``\\mathrm{Im}\\ln M_{nn}`` of the overlaps, which jumps where an overlap
vanishes, do; [`StengelSpaldin`](@ref) and [`Frechet`](@ref), which are smooth
there, do not.
"""
_stops_on_vanishing_overlap(::Objective) = true

"""
Vanishing-overlap stop of an `fg!(F, G, x)` closure evaluating in the workspace
`ws`. `fg!` is wrapped to record, per evaluated objective value, the smallest
diagonal overlap of that gauge (value and gradient are untouched); `stop(states)`
is an Optim callback that matches the accepted iterate to its evaluation by the
objective value and stops once its smallest overlap is below `threshold` (the
smaller of `DIAGONAL_OVERLAP_TOL` and the smallest overlap of the starting
gauge). `tripped[]` records that it fired, `smallest[]` the smallest overlap of
the last accepted iterate.
"""
function _vanishing_overlap_guard(fg!, threshold::Real, ws)
    evaluated = Dict{Float64, Float64}()   # objective => smallest overlap, since the last iterate
    tripped = Ref(false)
    smallest = Ref(Inf)
    recorded = function (F, G, x)
        Ω = fg!(F, G, x)
        F === nothing || (evaluated[Float64(Ω)] = _smallest_diagonal_overlap(ws))
        return Ω
    end
    stop = function (state)
        m = get(evaluated, Float64(state.value), nothing)
        empty!(evaluated)
        isnothing(m) && return false
        smallest[] = m
        state.iteration > 0 && m < threshold || return false
        tripped[] = true
        return true
    end
    return (; fg! = recorded, stop, tripped, smallest)
end

"""
    LaplacianPreconditioner(model, alpha)

Preconditioner for the spread minimization on a [`ULayout`](@ref) gauge, the
one Wannier90 applies with `precond = true` (A. Levitt): the gradient
`G(k)` is Fourier transformed over the k-mesh to the conjugate lattice
vectors `R`, divided by `1 + |R|²/α` and transformed back. Since `|R|²` is
the Fourier symbol of `−∇_k²` and the Hessian of the gauge-dependent spread
is, to leading order, the mesh Laplacian in k (Sec. 5 of the coarse-mesh
notes), this is a screened inverse Laplacian; `α` sets the screening length
and Wannier90 uses `α = 10 Ω/n_wann`. Implements the `ldiv!` and `dot`
methods that `Optim.LBFGS(; P)` expects, with `P` playing the Hessian.

# Fields
$(FIELDS)
"""
struct LaplacianPreconditioner{T <: Real}
    """`1 + |R|²/α` on the R mesh, conjugate to the k-mesh"""
    filter::Array{T, 3}

    """linear grid index → kpoint index"""
    kperm::Vector{Int}
end

function LaplacianPreconditioner(model::Model{T}, alpha::Real) where {T <: Real}
    grid = kgrid(model)
    lattice = real_lattice(model)
    filter = zeros(T, grid...)
    for idx in CartesianIndices(filter)
        m = [
            let n = grid[d], i = idx[d] - 1
                i > n ÷ 2 ? i - n : i
            end for d in 1:3
        ]
        filter[idx] = 1 + sum(abs2, lattice * m) / alpha
    end
    _, xyz_k = kpoint_mappings(kpoints(model), grid)
    return LaplacianPreconditioner{T}(filter, vec(xyz_k))
end

function _to_mesh(P::LaplacianPreconditioner, g::AbstractArray{<:Complex, 3})
    X = similar(g, size(g, 1), size(g, 2), size(P.filter)...)
    Xf = reshape(X, size(g, 1), size(g, 2), :)
    for (l, ik) in enumerate(P.kperm)
        Xf[:, :, l] = view(g, :, :, ik)
    end
    return _mesh_dft(X, false)
end

function LinearAlgebra.ldiv!(pg::AbstractArray{<:Complex, 3}, P::LaplacianPreconditioner, g::AbstractArray{<:Complex, 3})
    Ĝ = _to_mesh(P, g)
    Ĝ ./= reshape(P.filter, 1, 1, size(P.filter)...)
    Y = reshape(_mesh_dft(Ĝ, true), size(g, 1), size(g, 2), :)
    for (l, ik) in enumerate(P.kperm)
        pg[:, :, ik] = view(Y, :, :, l)
    end
    return pg
end

function LinearAlgebra.dot(x::AbstractArray{<:Complex, 3}, P::LaplacianPreconditioner, y::AbstractArray{<:Complex, 3})
    X̂, Ŷ = _to_mesh(P, x), _to_mesh(P, y)
    f = reshape(P.filter, 1, 1, size(P.filter)...)
    return real(sum(conj.(X̂) .* f .* Ŷ)) / length(P.filter)
end

"""
    XYLaplacianPreconditioner(model, alpha)

The [`LaplacianPreconditioner`](@ref) of an [`XYLayout`](@ref) gauge
`U(k) = V(k) X(k)` of entangled bands. The rotations `X(k)`, `n_wann × n_wann`
at every kpoint like the gauge of an isolated manifold, are filtered as there;
the subspace blocks `Y(k)`, whose shape changes with the number of frozen
states at `k`, are left unpreconditioned. Wannier90 likewise preconditions the
localization but not the disentanglement.

# Fields
$(FIELDS)
"""
struct XYLaplacianPreconditioner{T <: Real}
    """the filter of the rotations `X(k)`"""
    laplacian::LaplacianPreconditioner{T}

    """range of `X(k)` in the flat variable vector, per kpoint"""
    x_ranges::Vector{UnitRange{Int}}

    """number of Wannier functions, the size of `X(k)`"""
    nwann::Int
end

function XYLaplacianPreconditioner(model::Model{T}, alpha::Real) where {T <: Real}
    xy = _xy_structure(model.frozen_states, n_wannier(model), model.included_states)
    x_ranges = [block.x_range for block in xy.blocks]
    return XYLaplacianPreconditioner{T}(LaplacianPreconditioner(model, alpha), x_ranges, n_wannier(model))
end

"""The rotations `X(k)` of the flat XY variables `x`, as an `n_wann × n_wann × n_kpoints` array."""
function _gather_rotations(P::XYLaplacianPreconditioner, x::AbstractVector)
    X = similar(x, P.nwann, P.nwann, length(P.x_ranges))
    for (ik, range) in enumerate(P.x_ranges)
        vec(view(X, :, :, ik)) .= view(x, range)
    end
    return X
end

function LinearAlgebra.ldiv!(px::AbstractVector{<:Complex}, P::XYLaplacianPreconditioner, x::AbstractVector{<:Complex})
    copyto!(px, x)
    X = _gather_rotations(P, x)
    ldiv!(X, P.laplacian, copy(X))
    for (ik, range) in enumerate(P.x_ranges)
        view(px, range) .= vec(view(X, :, :, ik))
    end
    return px
end

function LinearAlgebra.dot(x::AbstractVector{<:Complex}, P::XYLaplacianPreconditioner, y::AbstractVector{<:Complex})
    X, Y = _gather_rotations(P, x), _gather_rotations(P, y)
    # Euclidean on the Y blocks, the Laplacian metric on the rotations
    return real(dot(x, y)) - real(dot(X, Y)) + dot(X, P.laplacian, Y)
end

"""The Laplacian preconditioner of `layout`; see [`OptimLBFGS`](@ref) `precondition`."""
_laplacian_preconditioner(model::Model, ::ULayout, alpha) = LaplacianPreconditioner(model, alpha)
_laplacian_preconditioner(model::Model, ::XYLayout, alpha) = XYLaplacianPreconditioner(model, alpha)
_laplacian_preconditioner(_, layout, _) = throw(
    ArgumentError("precondition = :laplacian is implemented for ULayout and XYLayout gauges of a Model, not $(nameof(typeof(layout)))"),
)

"""
    ManoptLBFGS(; g_tol=1e-5, max_iter=200, memory_size=3,
                 store_trace=false, show_every=0)

Manopt.jl L-BFGS driver on the Stiefel manifold. Requires loading
`Manopt` and `Manifolds` — the actual `solve` method lives in the
`WannierManoptExt` package extension and is only compiled once those
packages are `using`-ed.

See also [`OptimLBFGS`](@ref) for the default Optim.jl backend.

# Fields
Each keyword argument sets the field of the same name.
$(FIELDS)
"""
struct ManoptLBFGS <: Solver
    """Riemannian gradient-norm stopping tolerance"""
    g_tol::Float64

    """iteration cap"""
    max_iter::Int

    """L-BFGS history length"""
    memory_size::Int

    """retain scalar per-iteration diagnostics in the result"""
    store_trace::Bool

    """print every `n`th iteration, or remain quiet when zero"""
    show_every::Int
end

function ManoptLBFGS(;
        g_tol::Real = 1.0e-5,
        max_iter::Integer = 200,
        memory_size::Integer = 3,
        store_trace::Bool = false,
        show_every::Integer = 0,
    )
    show_every >= 0 || throw(ArgumentError("show_every must be nonnegative"))
    return ManoptLBFGS(
        Float64(g_tol), Int(max_iter), Int(memory_size), store_trace, Int(show_every)
    )
end

# Fallback. The extension in ext/WannierManoptExt registers concrete
# methods on supported (Objective, Model, Layout) combinations; anything
# not overridden lands here. Works whether the extension is loaded or not.
function solve(::Problem, ::ManoptLBFGS)
    return error(
        "ManoptLBFGS is not available for this (Objective, Model, Layout). " *
            "The current extension covers MarzariVanderbilt + ULayout (isolated " *
            "max_localize); other variants still route through OptimLBFGS. " *
            "If Manopt / Manifolds are not yet loaded, `using Manopt, " *
            "Manifolds` will activate the extension."
    )
end

"""
    solve(prob, solver)

Run `solver` against `prob` and return a [`LocalizationResult`](@ref). This
does not mutate `prob.model`. `elapsed_seconds` of the result is the wall time
of the solver loop, including any compilation in a fresh Julia session; use
BenchmarkTools.jl on the `solve` call for timings (see `benchmark/`).
"""
function solve end

# -------------------------------------------------------------------------
# Objective value and gradient at a point
# -------------------------------------------------------------------------

"""
    objective_and_gradient!(G, prob, x) -> Ω

Evaluate the objective of `prob` at the optimizer variables `x`, return its
value Ω, and write the gradient with respect to `x` into `G`; pass
`G = nothing` to compute Ω alone. This is the function every solver
minimizes, so it is the one to benchmark, to compare evaluation strategies
on, or to hand to another optimizer.

`x` and `G` are in the native format of `prob.layout`: start from
[`initial_variables(prob)`](@ref initial_variables) and allocate `G` with
`similar(x)`. Their contents are specific to the layout (the gauge array for
[`ULayout`](@ref), a packed vector for [`XYLayout`](@ref) and the symmetric
layouts), so use them only with the `prob` they came from. The gradient is
that of Ω in the real inner product the optimizer uses; see the
gradient-convention block at the top of `src/localization/spread.jl`.

The call reuses `prob.workspace`, so one `Problem` must not be evaluated
from several tasks at once.

```julia
prob = Problem(model, MarzariVanderbilt())
x = initial_variables(prob)
G = similar(x)
Ω = objective_and_gradient!(G, prob, x)
Ω = objective_and_gradient!(nothing, prob, x)   # value only
```
"""
function objective_and_gradient!(G, prob::Problem, x)
    return _objective_and_gradient!(true, G, prob, x)
end

# One bridge for every (objective, model, layout): the objective computes in
# canonical coordinates, the layout converts. `F` follows the `fg!`
# convention, so `F === nothing` skips the value when only `G` is wanted.

_canonical_gradient(ws::FullMeshWorkspace) = ws.GU
_canonical_gradient(ws::SpinWorkspace) = (_canonical_gradient(ws.up), _canonical_gradient(ws.dn))

function _objective_and_gradient!(F, G, prob::Problem, x)
    model, obj, layout, ws = prob.model, prob.objective, prob.layout, prob.workspace
    U = assemble_gauge!(model, layout, x, ws)
    Ω = fg!(F, G === nothing ? nothing : _canonical_gradient(ws), model, obj, U, ws)
    G === nothing || pullback_gradient!(G, model, layout, ws)
    return Ω
end

"""
Build an `NLSolversBase.only_fg!`-compatible `fg!(F, G, x)` closure for `prob`: the
adapter from [`objective_and_gradient!`](@ref) to the Optim.jl convention,
in which `F === nothing` asks for the gradient alone.
"""
_optimizer_callback(prob::Problem) = (F, G, x) -> _objective_and_gradient!(F, G, prob, x)

# -------------------------------------------------------------------------
# solve bindings
# -------------------------------------------------------------------------

function _run_optim(fg!, x0, man, solver::OptimLBFGS; P = nothing, callback = nothing, max_iter = solver.max_iter)
    method = isnothing(P) ?
        Optim.LBFGS(; manifold = man, linesearch = solver.linesearch, m = solver.history_size) :
        Optim.LBFGS(; manifold = man, linesearch = solver.linesearch, m = solver.history_size, P, precondprep = (P, x) -> nothing)
    options = Optim.Options(;
        f_reltol = solver.f_tol,
        g_tol = solver.g_tol,
        iterations = max_iter,
        allow_f_increases = true,
        store_trace = solver.store_trace,
        callback,
    )
    # BLAS on one thread for the whole run, not toggled around every kpoint loop
    return _with_single_threaded_blas(() -> Optim.optimize(NLSolversBase.only_fg!(fg!), x0, method, options))
end

function _optim_termination_reason(opt, vanishing)
    vanishing.tripped[] && return :vanishing_overlap
    # before the code: Optim labels a failed line search by the zero change of
    # the variables it leaves behind (`NoXChange`)
    opt.stopped_by.ls_failed && return :line_search_failure
    code = Optim.termination_code(opt)
    code == Optim.TerminationCode.Callback && return :spread_tolerance
    code == Optim.TerminationCode.GradientNorm && return :gradient_tolerance
    code in (Optim.TerminationCode.SmallObjectiveChange, Optim.TerminationCode.NoObjectiveChange) &&
        return :objective_tolerance
    code in (Optim.TerminationCode.SmallXChange, Optim.TerminationCode.NoXChange) &&
        return :variable_tolerance
    code == Optim.TerminationCode.Iterations && return :iteration_limit
    code == Optim.TerminationCode.FailedLinesearch && return :line_search_failure
    Optim.g_converged(opt) && return :gradient_tolerance
    Optim.iteration_limit_reached(opt) && return :iteration_limit
    return :unknown
end

"""
Append the trace of `opt` to `trace`, counting its iterations from `offset`,
the iterations taken before a restart, whose last state is the first of `opt`.
"""
function _append_optim_trace!(trace, opt, store_trace, offset)
    store_trace || return trace
    for state in Optim.trace(opt)
        state.iteration == 0 && !isempty(trace) && continue
        push!(trace, LocalizationTraceEntry(state.iteration + offset, Float64(state.value), Float64(state.g_norm)))
    end
    return trace
end

# A line search that finds no step leaves the variables and the objective
# where they were: the objective is rough where the branch of a center
# `Im ln M` changes, and there the step L-BFGS proposes from its history can
# fail although a descent step exists. Optim retries such a search once along
# the steepest descent and then stops; `solve` restarts the optimizer at that
# point with an empty history, as Wannier90 resets its conjugate-gradient
# direction, at most `STALL_RESTARTS` times. An accepted step that changes
# nothing is the same stall, which Optim reports as converged
# (`NoObjectiveChange`, `NoXChange`), whatever the gradient.
const STALL_RESTARTS = 3

"""
Whether `opt` stopped because its line search found no step, not because
`solver` asked for it: with `f_tol = 0` no objective change counts as
convergence, so the two no-change stops of Optim are stalls.
"""
_stalled(opt, reason, solver::OptimLBFGS) =
    (reason === :line_search_failure || (solver.f_tol == 0 && reason in (:objective_tolerance, :variable_tolerance))) &&
    Optim.g_residual(opt) > solver.g_tol

"""
Seeded perturbation of the starting variables `x` on the manifold `M`, so that
`seed`, not roundoff, picks the direction in which an exactly symmetric start
is left; see `perturbation` of [`OptimLBFGS`](@ref).
"""
function _perturb_start!(x, M, perturbation::Real, seed::Integer)
    x .+= perturbation .* randn(Random.Xoshiro(seed), eltype(x), size(x))
    Optim.retract!(M, x)
    return x
end

function solve(prob::Problem, solver::OptimLBFGS)
    model, layout = prob.model, prob.layout
    unguarded = _optimizer_callback(prob)
    initial = initial_variables(model, layout)
    M = manifold(model, layout)
    solver.perturbation > 0 && _perturb_start!(initial, M, solver.perturbation, solver.seed)
    # the starting gauge fixes the vanishing-overlap threshold
    unguarded(true, similar(initial), initial)
    threshold = _stops_on_vanishing_overlap(prob.objective) ?
        min(DIAGONAL_OVERLAP_TOL, _smallest_diagonal_overlap(prob.workspace)) : -Inf
    vanishing = _vanishing_overlap_guard(unguarded, threshold, prob.workspace)
    callback = vanishing.fg!
    P = nothing
    if solver.precondition === :laplacian
        alpha = isnan(solver.precondition_alpha) ? 10 * callback(true, similar(initial), initial) / n_wannier(model) : solver.precondition_alpha
        P = _laplacian_preconditioner(model, layout, alpha)
    end
    report = solver.show_every > 0 ? ProgressReport(prob, solver.show_every) : nothing
    start_time = time_ns()
    iterations = objective_calls = gradient_calls = restarts = 0
    trace = LocalizationTraceEntry{Float64}[]
    x = initial
    local opt, reason
    while true
        opt = _run_optim(
            callback, x, M, solver;
            P, callback = _optim_callback(solver, vanishing, report), max_iter = solver.max_iter - iterations,
        )
        reason = _optim_termination_reason(opt, vanishing)
        _append_optim_trace!(trace, opt, solver.store_trace, iterations)
        # Optim counts the iteration whose line search failed; it took no step
        iterations += Optim.iterations(opt) - (reason === :line_search_failure)
        objective_calls += Optim.f_calls(opt)
        gradient_calls += Optim.g_calls(opt)
        _stalled(opt, reason, solver) && restarts < STALL_RESTARTS && iterations < solver.max_iter || break
        restarts += 1
        x = copy(Optim.minimizer(opt))
        isnothing(report) || (report.offset = iterations)
    end
    elapsed_seconds = (time_ns() - start_time) / 1.0e9
    solution = finalize_result(model, layout, Optim.minimizer(opt))
    reason === :vanishing_overlap && @warn "localization stopped at iteration $iterations: the smallest \
        diagonal overlap ⟨u_n(k)|u_n(k+b)⟩ fell to $(round(vanishing.smallest[]; sigdigits = 2)), below \
        $(round(threshold; sigdigits = 2)). The discretized spread is discontinuous where an overlap vanishes, \
        so this is not a converged minimum: the k-mesh is too coarse for these Wannier functions, or the \
        (constrained) target cannot be realized by a smooth gauge. Refine the mesh or change the target; `subspace_angles` tells whether the mesh resolves the subspaces."
    result = LocalizationResult(
        solution,
        Float64(Optim.minimum(opt)),
        Float64(Optim.g_residual(opt)),
        iterations,
        objective_calls,
        gradient_calls,
        reason in (:spread_tolerance, :gradient_tolerance),
        reason,
        elapsed_seconds,
        trace,
    )
    isnothing(report) || _progress_summary(report, result)
    return result
end

function solve(prob::Problem; kwargs...)
    return solve(prob, OptimLBFGS(; kwargs...))
end
