export localize, ParallelTransport

"""
    ParallelTransport(; use_U=false, log_interp=false, tree=:comb, flux_weight=3.0)

Closed-form gauge construction by parallel transport along a MP-like
k-grid plus obstruction pullbacks (GLS2019). Produces a smooth gauge
from an initial one *without* minimizing a scalar functional; there is
no `Problem`, no `fg!`, no solver. `localize(model, ParallelTransport())`
routes to the underlying [`parallel_transport`](@ref) algorithm.

# Keyword arguments
- `use_U`: seed from the current `model.gauges` instead of the identity.
- `tree`: `:comb` (straight lines, GLS2019), `:flux_adapted` (spanning tree
  of the `k3 = 0` face chosen from the plaquette-flux map, comb along `k3`)
  or `:flux_adapted_3d` (flux-adapted tree of the whole mesh, the three seams
  contracted by face 2-homotopies; see [`parallel_transport`](@ref)).
- `flux_weight`: bond-cost weight of the plaquette flux for `:flux_adapted_3d`.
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
    use_U::Bool = false
    log_interp::Bool = false
    tree::Symbol = :comb
    flux_weight::Float64 = 3.0
end

"""
    localize(model, obj=default_objective(model), layout=default_layout(model, obj);
             evaluation=default_evaluation(model, obj, layout), show_every=10, kwargs...)
    localize(sm::SpinModel; λ_spin=1.0, kwargs...)
    localize(model, pt::ParallelTransport)

Run localization against `model` (or `SpinModel` `sm`). Two independent
dispatch paths live here:

- `Objective` methods ([`Variance`](@ref), [`CenteredVariance`](@ref),
  [`SpinCoupledVariance`](@ref), [`CenteredSpinCoupledVariance`](@ref)) minimize a
  scalar spread functional; the call routes through [`Problem`](@ref) +
  [`solve`](@ref) with [`OptimLBFGS`](@ref). `kwargs` forward to the
  solver. The explicit-layout form picks the packing [`Layout`](@ref)
  explicitly (e.g. `WLayout()` for opt-rotate-style single-W
  optimization).
- [`ParallelTransport`](@ref) is a closed-form geometric construction —
  no scalar functional, no solver. The call routes through
  [`parallel_transport`](@ref) directly.

The objective defaults to [`Variance`](@ref), or to
[`SpinCoupledVariance`](@ref) with `λ_spin` on a `SpinModel`; the layout and
evaluation default to what [`default_layout`](@ref) and
[`default_evaluation`](@ref) pick for it. A [`SymmetricModel`](@ref) therefore
gets `Variance` with the symmetry-constrained [`SchurLayout`](@ref) and returns
the covariant IBZ gauge `U_ibz` (expand it with [`reconstruct_gauges`](@ref));
its `evaluation` keyword independently selects
[`IBZFactorizedEvaluation`](@ref) or [`FullMeshEvaluation`](@ref).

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
    localize(sm, SpinCoupledVariance(float(λ_spin)); kwargs...)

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
    U, _ = parallel_transport(model; use_U = pt.use_U, log_interp = pt.log_interp, tree = pt.tree, flux_weight = pt.flux_weight)
    return U
end
