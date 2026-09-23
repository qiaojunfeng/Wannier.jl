using Optim: Optim
using LinearAlgebra: I

export solve, LocalizationResult, LocalizationTraceEntry, OptimLBFGS, ManoptLBFGS

"""
    LocalizationTraceEntry

Backend-independent diagnostics for one localization iteration.
"""
struct LocalizationTraceEntry{T <: Real}
    iteration::Int
    objective_value::T
    gradient_norm::T
end

"""
    LocalizationResult

Result returned by [`solve`](@ref). `solution` has the same form that
[`localize`](@ref) returns: a gauge, a gauge tuple for a spin model, or the
`(U_fbz, U_ibz)` pair for a symmetry-constrained model.

`termination_reason` is one of `:gradient_tolerance`, `:objective_tolerance`,
`:parameter_tolerance`, `:iteration_limit`, `:line_search_failure`, or
`:unknown`. The optional `trace` contains only scalar, backend-independent
diagnostics; backend-specific optimizer state is deliberately not retained.
"""
struct LocalizationResult{S, T <: Real}
    solution::S
    objective_value::T
    gradient_norm::T
    iterations::Int
    converged::Bool
    termination_reason::Symbol
    elapsed_seconds::Float64
    trace::Vector{LocalizationTraceEntry{T}}
end

function Base.show(io::IO, ::MIME"text/plain", result::LocalizationResult)
    println(io, "LocalizationResult:")
    println(io, "  converged           = ", result.converged)
    println(io, "  termination_reason  = ", result.termination_reason)
    println(io, "  objective_value     = ", result.objective_value)
    println(io, "  gradient_norm       = ", result.gradient_norm)
    println(io, "  iterations          = ", result.iterations)
    println(io, "  elapsed_seconds     = ", result.elapsed_seconds)
    return print(io, "  trace entries       = ", length(result.trace))
end

"""
    AbstractLocalizationSolver

Solver-side contract. `solve(prob::Problem, solver::AbstractLocalizationSolver)`
is the single entry point; solvers own the backend choice, tolerances,
iteration limits, linesearch, and history size.
"""
abstract type AbstractLocalizationSolver end

"""
    OptimLBFGS(; spread_tol=1e-6, spread_window=5, g_tol=1e-5, f_tol=0,
                max_iter=1000, history_size=3, linesearch=Optim.HagerZhang(),
                store_trace=false, show_every=0,
                precondition=:none, precondition_alpha=NaN)

Optim.jl LBFGS driver. The run stops when any of these holds:

- the spread changed by less than `spread_tol` (Å², or the model's units) on
  each of the last `spread_window` iterations (Wannier90's `conv_tol` /
  `conv_window`; the window defeats a single stalled step);
- the gradient norm is below `g_tol`;
- Optim's relative objective-change criterion `f_tol` fires (off by default:
  with `1e-7` it halted the Bi₂Se₃ localization at 91.4 instead of 88.2 Å²
  after one short step, at a gradient norm of 12);
- `max_iter` iterations were taken, or the line search failed.

The stopping reason is returned in the result (`termination_reason`); a
run that hit the iteration cap or a failed line search is not converged.
`precondition = :laplacian` applies the [`LaplacianPreconditioner`](@ref)
(Wannier90's `precond`) to the gradient at every iteration, for
[`ULayout`](@ref) gauges; `precondition_alpha` overrides its screening
parameter `α`, whose default is `10 Ω₀ / n_wann` with `Ω₀` the spread of the
starting gauge.

`show_every = n > 0` prints the progress to `stdout`: the full spread (centers,
per-WF spreads and the Ω decomposition) of the starting point, then one line
every `n` iterations with the spread components, the change `Δ` of the objective
over the last iteration and the gradient norm `|g|` (largest absolute
component), and finally the stopping reason and the full spread at the
solution. The starting point is where the optimizer begins, i.e. after the
frozen states have been forced into the Wannier subspace. Each report costs one
spread evaluation, a fraction of one iteration; `show_every = 0` prints nothing
and costs nothing.
"""
struct OptimLBFGS{LS} <: AbstractLocalizationSolver
    f_tol::Float64
    g_tol::Float64
    spread_tol::Float64
    spread_window::Int
    max_iter::Int
    history_size::Int
    linesearch::LS
    store_trace::Bool
    show_every::Int
    precondition::Symbol
    precondition_alpha::Float64   # NaN: Wannier90's 10 Ω₀ / n_wann
end

function OptimLBFGS(;
        spread_tol::Real = 1.0e-6,
        spread_window::Integer = 5,
        g_tol::Real = 1.0e-5,
        f_tol::Real = 0.0,
        max_iter::Integer = 1000,
        history_size::Integer = 3,
        linesearch = Optim.HagerZhang(),
        store_trace::Bool = false,
        show_every::Integer = 0,
        precondition::Symbol = :none,
        precondition_alpha::Real = NaN,
    )
    show_every >= 0 || throw(ArgumentError("show_every must be nonnegative"))
    spread_window >= 1 || throw(ArgumentError("spread_window must be at least 1"))
    precondition in (:none, :laplacian) ||
        throw(ArgumentError("precondition must be :none or :laplacian, got $precondition"))
    return OptimLBFGS(
        Float64(f_tol),
        Float64(g_tol),
        Float64(spread_tol),
        Int(spread_window),
        Int(max_iter),
        Int(history_size),
        linesearch,
        store_trace,
        Int(show_every),
        precondition,
        Float64(precondition_alpha),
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
        # Optim hands the whole trace when `store_trace` is on, else the current state
        value = (state isa AbstractVector ? last(state) : state).value
        streak[] = abs(value - previous[]) < tol ? streak[] + 1 : 0
        previous[] = value
        return streak[] >= window
    end
end

# -------------------------------------------------------------------------
# `show_every` progress report
# -------------------------------------------------------------------------

"""
Spread of `solution`, the user-facing result [`finalize_result`](@ref) builds
for `prob`, as reported by `show_every`; `nothing` when no spread breakdown is
defined for the problem (e.g. a `WLayout` rotation, or a centered spin
objective), in which case only the objective value is reported.
"""
_progress_spread(prob::Problem, solution) = _progress_spread(prob.objective, prob.model, solution)
_progress_spread(objective, model, solution) = nothing
_progress_spread(::Variance, model::Model, U::AbstractArray{<:Complex, 3}) = spread(model, U)
_progress_spread(obj::CenteredVariance, model::Model, U::AbstractArray{<:Complex, 3}) =
    omega_center(spread(model, U); obj.r0, obj.λ)
_progress_spread(obj::SpinCoupledVariance, model::SpinModel, U::Tuple) =
    spread(model, U..., obj.λ_spin)

"""The `label => value` columns of one progress line; the first is the objective."""
function _progress_columns(Ω::Spread, value)
    has_center_penalty(Ω) &&
        return ("Ωt" => Ω.Ωt, "Ωc" => Ω.Ωc, "Ω" => Ω.Ω, "ΩI" => Ω.ΩI, "ΩOD" => Ω.ΩOD, "ΩD" => Ω.ΩD)
    return ("Ω" => Ω.Ω, "ΩI" => Ω.ΩI, "ΩOD" => Ω.ΩOD, "ΩD" => Ω.ΩD)
end
_progress_columns(Ω::SpreadMag, value) = ("Ωt" => Ω.Ωt, "Ω↑" => Ω.up.Ω, "Ω↓" => Ω.dn.Ω, "Ω↑↓" => Ω.Ωupdn)
_progress_columns(::Nothing, value) = ("objective" => value,)

const PROGRESS_WIDTH = 14   # fits a four-digit spread at 8 decimals

_progress_field(x::Real) = lpad(@sprintf("%.8f", x), PROGRESS_WIDTH)

"""
Optim callback printing the `show_every` report of `prob` every `every`
iterations; it never stops the run. It reads the accepted iterate from
Optim's extended trace, since the workspace may hold a rejected line-search
trial point, and removes that copy again so a stored trace keeps only scalars.
"""
function _progress_callback(prob::Problem, every::Integer)
    previous = Ref(NaN)
    return function (states)
        state = states isa AbstractVector ? last(states) : states
        x = pop!(state.metadata, "x", nothing)
        pop!(state.metadata, "g(x)", nothing)
        delta = state.value - previous[]
        previous[] = state.value
        state.iteration % every == 0 || return false

        Ω = _progress_spread(prob, finalize_result(prob.layout, x, prob.model))
        columns = _progress_columns(Ω, state.value)
        io = stdout
        if state.iteration == 0
            if !isnothing(Ω)
                println(io, "Starting spread:")
                show(io, MIME"text/plain"(), Ω)
                println(io, "\n")
            end
            labels = (first.(columns)..., "Δ")
            println(io, " iter", join(lpad.(labels, PROGRESS_WIDTH)), "       |g|")
        end
        fields = join(_progress_field.(last.(columns)))
        Δ = isnan(delta) ? " "^PROGRESS_WIDTH : _progress_field(delta)
        println(io, lpad(state.iteration, 5), fields, Δ, @sprintf("  %.3e", state.g_norm))
        return false
    end
end

"""Print the stopping reason and the spread at the solution, closing the `show_every` report."""
function _progress_summary(prob::Problem, result)
    io = stdout
    println(io)
    @printf(
        io, "Stopped after %d iterations: %s, |g| = %.3e\n",
        result.iterations, result.termination_reason, result.gradient_norm
    )
    Ω = _progress_spread(prob, result.solution)
    isnothing(Ω) && return nothing
    println(io, "Final spread:")
    show(io, MIME"text/plain"(), Ω)
    println(io)
    return nothing
end

"""The Optim `callback`: the spread-window stopping rule, plus the progress report when `show_every > 0`."""
function _optim_callback(prob::Problem, solver)
    stop = _spread_window_callback(solver.spread_tol, solver.spread_window)
    solver.show_every > 0 || return stop
    report = _progress_callback(prob, solver.show_every)
    isnothing(stop) && return report
    # report first: it drops the iterate copy the stopping rule does not need
    return states -> (report(states); stop(states))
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
"""
struct LaplacianPreconditioner{T <: Real}
    filter::Array{T, 3}       # 1 + |R|²/α on the R mesh, conjugate to the k-mesh
    kperm::Vector{Int}        # linear grid index → kpoint index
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
    _, xyz_k = get_kpoint_mappings(kpoints(model), grid)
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
    ManoptLBFGS(; g_tol=1e-5, max_iter=200, memory_size=3,
                 store_trace=false, show_every=0)

Manopt.jl L-BFGS driver on the Stiefel manifold. Requires loading
`Manopt` and `Manifolds` — the actual `solve` method lives in the
`WannierManoptExt` package extension and is only compiled once those
packages are `using`-ed.

# Keyword arguments
- `g_tol`: Riemannian gradient-norm stopping tolerance.
- `max_iter`: iteration cap.
- `memory_size`: L-BFGS history length.
- `store_trace`: retain scalar per-iteration diagnostics in the result.
- `show_every`: print every `n`th iteration, or remain quiet when zero.

See also [`OptimLBFGS`](@ref) for the default Optim.jl backend.
"""
struct ManoptLBFGS <: AbstractLocalizationSolver
    g_tol::Float64
    max_iter::Int
    memory_size::Int
    store_trace::Bool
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
function solve(::Problem, ::ManoptLBFGS; warmup::Bool = false)
    return error(
        "ManoptLBFGS is not available for this (Objective, Model, Layout). " *
            "The current extension covers Variance + ULayout (isolated " *
            "max_localize); other variants still route through OptimLBFGS. " *
            "If Manopt / Manifolds are not yet loaded, `using Manopt, " *
            "Manifolds` will activate the extension."
    )
end

"""
    solve(prob, solver; warmup=false)

Run `solver` against `prob` and return a [`LocalizationResult`](@ref). This
does not mutate `prob.model`. With `warmup=true`, perform one value-and-gradient
evaluation before starting the solver timer; this is useful when reporting
timings from a freshly started Julia process.
"""
function solve end

# -------------------------------------------------------------------------
# Optim fused fg! closures per (Objective, Model, Layout)
# -------------------------------------------------------------------------

"""
Build an `Optim.only_fg!`-compatible `fg!(F, G, x)` closure for `prob`.
Writes gradients into `G` (the layout-native buffer Optim hands us) and
returns Ω when `F !== nothing`.

No rescaling happens here: what the objective produces is already the gradient
of the value this closure returns, in the convention Optim.jl consumes. See the
gradient-convention block at the top of `src/spread.jl`.
"""
function _optimizer_callback end

# One bridge for every (objective, model, layout): the objective computes in
# canonical coordinates, the layout converts. `WLayout` keeps a bespoke method
# below because its gradient is a contraction over kpoints rather than a repack.

_canonical_gradient(ws::Workspace) = ws.GU
_canonical_gradient(ws::SpinWorkspace) = (_canonical_gradient(ws.up), _canonical_gradient(ws.dn))

function _optimizer_callback(prob::Problem)
    obj, model, layout, ws = prob.objective, prob.model, prob.layout, prob.workspace
    GU = _canonical_gradient(ws)
    return function (F, G, x)
        U = assemble_gauge!(layout, x, model, ws)
        Ω = fg!(F, G === nothing ? nothing : GU, obj, U, model, ws)
        G === nothing || pullback_gradient!(G, layout, model, ws)
        return Ω
    end
end

# -------------------------------------------------------------------------
# solve bindings
# -------------------------------------------------------------------------

function _run_optim(fg!, x0, man, solver::OptimLBFGS; P = nothing, callback = nothing)
    method = isnothing(P) ?
        Optim.LBFGS(; manifold = man, linesearch = solver.linesearch, m = solver.history_size) :
        Optim.LBFGS(; manifold = man, linesearch = solver.linesearch, m = solver.history_size, P, precondprep = (P, x) -> nothing)
    return Optim.optimize(
        Optim.only_fg!(fg!),
        x0,
        method,
        Optim.Options(;
            f_reltol = solver.f_tol,
            g_tol = solver.g_tol,
            iterations = solver.max_iter,
            allow_f_increases = true,
            store_trace = solver.store_trace,
            # `show_every` is printed by `_progress_callback`, which reads the
            # accepted iterate from the extended trace
            extended_trace = solver.show_every > 0,
            callback,
        ),
    )
end

"""
Warn when the converged gauge has diagonal overlaps `⟨u_n(k)|u_n(k+b)⟩` below
`DIAGONAL_OVERLAP_TOL`: the discretized spread is not differentiable there
(its phase term is undefined), the optimizer cannot reach a small gradient,
and the spread of those Wannier functions is at its finite-difference maximum
on those bonds. Trial points of the line search may pass through such
configurations harmlessly; a *converged* gauge sitting on them means the
k-mesh is too coarse for this manifold (e.g. a two-band Z₂ model on a small
mesh).
"""
function _warn_nodal_gauge(model::Model, U::AbstractArray{<:Complex, 3})
    kpb_k = model.kstencil.kpb_k
    M = model.overlaps
    nodes = 0
    smallest = Inf
    for ik in axes(U, 3), ib in axes(kpb_k, 1)
        N = view(U, :, :, ik)' * view(M, :, :, ib, ik) * view(U, :, :, kpb_k[ib, ik])
        for n in axes(N, 1)
            a = abs(N[n, n])
            smallest = min(smallest, a)
            a < DIAGONAL_OVERLAP_TOL && (nodes += 1)
        end
    end
    nodes > 0 && @warn "the converged gauge has $nodes diagonal overlaps below $DIAGONAL_OVERLAP_TOL (smallest \
        $(round(smallest; sigdigits = 2))): the discretized spread is not differentiable there and the gradient \
        cannot converge. The k-mesh is too coarse to resolve these Wannier functions; refine it or check the \
        manifold."
    return nothing
end
_warn_nodal_gauge(model, solution) = nothing   # SpinModel / tuple solutions: per-channel check not implemented

function _optim_termination_reason(opt)
    code = Optim.termination_code(opt)
    code == Optim.TerminationCode.Callback && return :spread_tolerance
    code == Optim.TerminationCode.GradientNorm && return :gradient_tolerance
    code in (Optim.TerminationCode.SmallObjectiveChange, Optim.TerminationCode.NoObjectiveChange) &&
        return :objective_tolerance
    code in (Optim.TerminationCode.SmallXChange, Optim.TerminationCode.NoXChange) &&
        return :parameter_tolerance
    code == Optim.TerminationCode.Iterations && return :iteration_limit
    code == Optim.TerminationCode.FailedLinesearch && return :line_search_failure
    Optim.g_converged(opt) && return :gradient_tolerance
    Optim.iteration_limit_reached(opt) && return :iteration_limit
    return :unknown
end

function _optim_trace(opt, store_trace)
    store_trace || return LocalizationTraceEntry{Float64}[]
    return [
        LocalizationTraceEntry(
            state.iteration, Float64(state.value), Float64(state.g_norm)
        ) for state in Optim.trace(opt)
    ]
end

function solve(prob::Problem, solver::OptimLBFGS; warmup::Bool = false)
    model, layout = prob.model, prob.layout
    callback = _optimizer_callback(prob)
    initial = initial_parameters(layout, model)
    if warmup
        callback(true, similar(initial), initial)
    end
    P = nothing
    if solver.precondition === :laplacian
        layout isa ULayout || throw(ArgumentError("precondition = :laplacian is implemented for ULayout gauges only"))
        alpha = isnan(solver.precondition_alpha) ? 10 * callback(true, similar(initial), initial) / n_wannier(model) : solver.precondition_alpha
        P = LaplacianPreconditioner(model, alpha)
    end
    start_time = time_ns()
    opt = _run_optim(callback, initial, manifold(layout, model), solver; P, callback = _optim_callback(prob, solver))
    elapsed_seconds = (time_ns() - start_time) / 1.0e9
    solution = finalize_result(layout, Optim.minimizer(opt), model)
    _warn_nodal_gauge(model, solution)
    reason = _optim_termination_reason(opt)
    result = LocalizationResult(
        solution,
        Float64(Optim.minimum(opt)),
        Float64(Optim.g_residual(opt)),
        Optim.iterations(opt),
        reason in (:spread_tolerance, :gradient_tolerance),
        reason,
        elapsed_seconds,
        _optim_trace(opt, solver.store_trace),
    )
    solver.show_every > 0 && _progress_summary(prob, result)
    return result
end

function solve(prob::Problem; warmup::Bool = false, kwargs...)
    return solve(prob, OptimLBFGS(; kwargs...); warmup)
end
