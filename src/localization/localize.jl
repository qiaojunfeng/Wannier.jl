export localize, ParallelTransport

"""
    ParallelTransport(; initial_frame=:identity, log_interp=false, tree=:comb, flux_weight=3.0)

Closed-form gauge construction by parallel transport along a MP-like
k-grid plus obstruction pullbacks (GLS2019). Produces a smooth gauge
from an initial one *without* minimizing a scalar functional; there is
no `Problem`, no `fg!`, no solver. `localize(model, ParallelTransport())`
routes to the underlying [`parallel_transport`](@ref) algorithm.

# Keyword arguments
- `initial_frame` selects the orthonormal frame at the starting k-point of
  the transport tree. Use `:identity` (default) for the Bloch basis or
  `:model` for the frame specified by `model.gauges` at that k-point.
- `tree`: `:comb` (straight lines, GLS2019), `:flux_adapted` (spanning tree
  of the `k3 = 0` face chosen from the plaquette-flux map, comb along `k3`)
  or `:flux_adapted_3d` (flux-adapted tree of the whole mesh, the three seams
  contracted by face 2-homotopies; see [`parallel_transport`](@ref)).
- `flux_weight`: link-cost weight of the plaquette flux for `:flux_adapted_3d`.
- `log_interp`: pointwise matrix logarithm instead of the column-interpolation
  homotopies for the edge and face obstruction pullbacks (see
  [`parallel_transport`](@ref); not a homotopy across eigenvalue −1 crossings).

!!! tip "Starting a maximal localization from a transport gauge"

    A transport gauge is smooth along the transport paths but not a minimum
    of the spread, and on an obstructed manifold (e.g. a ``\\mathbb{Z}_2``
    phase with time reversal) it can carry a nearly vanishing diagonal
    overlap ``⟨u_n(k)|u_n(k+b)⟩``, on which a localization started from it
    stops (`:vanishing_overlap`, see [`OptimLBFGS`](@ref)) before reaching a
    minimum. One [`coulomb_gauge`](@ref) step lifts such overlaps; localize
    from `coulomb_gauge(model, U)`. For the Kane-Mele ``\\mathbb{Z}_2``
    phase on a 6 × 6 mesh (see [`SymmetricModel(::KaneMele, ::Integer)`](@ref Wannier.SymmetricModel(::Wannier.AnalyticModels.KaneMele, ::Integer))) the
    smallest diagonal overlap rises from 0.07 to 0.27, and the localization
    converges instead of stopping after nine iterations.
"""
Base.@kwdef struct ParallelTransport
    initial_frame::Symbol = :identity
    log_interp::Bool = false
    tree::Symbol = :comb
    flux_weight::Float64 = 3.0

    function ParallelTransport(initial_frame::Symbol, log_interp::Bool, tree::Symbol, flux_weight::Real)
        initial_frame in (:identity, :model) || throw(ArgumentError("initial_frame must be :identity or :model, got $initial_frame"))
        return new(initial_frame, log_interp, tree, flux_weight)
    end
end

"""
    localize(model, obj=default_objective(model), layout=default_layout(model, obj);
             evaluation=default_evaluation(model, obj, layout), show_every=10, kwargs...)
    localize(sm::SpinModel; λ_spin=1.0, kwargs...)
    localize(model, pt::ParallelTransport)

Run localization against `model` (or `SpinModel` `sm`). Two independent
dispatch paths live here:

- `Objective` methods ([`MarzariVanderbilt`](@ref), and the wrappers
  [`ConstrainedCenters`](@ref) and [`CoupledSpins`](@ref)) minimize a
  scalar spread functional; the call routes through [`Problem`](@ref) +
  [`solve`](@ref) with [`OptimLBFGS`](@ref). `kwargs` forward to the
  solver. The explicit-layout form picks the packing [`Layout`](@ref)
  explicitly (e.g. `WLayout()` for opt-rotate-style single-W
  optimization).
- [`ParallelTransport`](@ref) is a closed-form geometric construction —
  no scalar functional, no solver. The call routes through
  [`parallel_transport`](@ref) directly.

The objective defaults to [`MarzariVanderbilt`](@ref), or to
`CoupledSpins(MarzariVanderbilt(), λ_spin)` on a `SpinModel`; the layout and
evaluation default to what [`default_layout`](@ref) and
[`default_evaluation`](@ref) pick for it. A [`SymmetricModel`](@ref) therefore
gets `MarzariVanderbilt` with the symmetry-constrained [`SchurLayout`](@ref) and returns
the covariant IBZ gauge `U_ibz` (expand it with [`reconstruct_gauges`](@ref));
its `evaluation` keyword independently selects
[`IBZEvaluation`](@ref) or [`FBZEvaluation`](@ref).

Since a run can take minutes, `localize` reports its progress by default: the
full spread of the initial gauge, the spread every `show_every = 10` iterations
and at the last one, and the full spread of the solution. Pass `show_every = 0`
to keep it quiet, e.g. when calling it from library code; [`OptimLBFGS`](@ref),
and hence [`solve`](@ref), is quiet by default. See [`OptimLBFGS`](@ref) for the
other solver keywords.
A run that stops without converging (e.g. at `max_iter`) is reported with
`@warn`, since `localize` returns only the gauge; use [`solve`](@ref) to get
the full [`LocalizationResult`](@ref).
"""
function localize(
        model,
        obj::Objective = default_objective(model),
        layout::Layout = default_layout(model, obj);
        evaluation = default_evaluation(model, obj, layout),
        show_every::Integer = 10,
        kwargs...,
    )
    problem = Problem(model, obj, layout; evaluation)
    return _checked_solution(solve(problem, OptimLBFGS(; show_every, kwargs...)))
end

localize(sm::SpinModel; λ_spin::Real = 1.0, kwargs...) =
    localize(sm, CoupledSpins(MarzariVanderbilt(), λ_spin); kwargs...)

"""
The solution of `result`, with a warning if the run did not converge: `localize`
drops the [`LocalizationResult`](@ref), so its caller cannot check `converged`.
`solve` has already warned about a vanishing overlap.
"""
function _checked_solution(result::LocalizationResult)
    if !result.converged && result.termination_reason !== :vanishing_overlap
        @warn "localize did not converge: stopped after $(result.iterations) iterations \
            ($(result.termination_reason)) at objective $(round(result.objective_value; sigdigits = 8)), \
            |g| = $(round(result.gradient_norm; sigdigits = 3)). Raise `max_iter`, or call `solve` \
            for the full `LocalizationResult`."
    end
    return result.solution
end

function localize(model::Model, pt::ParallelTransport; kwargs...)
    U, _ = _parallel_transport(model, pt)
    return U
end
