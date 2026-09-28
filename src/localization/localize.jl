export localize

"""
    localize(model, obj=default_objective(model), layout=default_layout(model, obj);
             evaluation=default_evaluation(model, obj, layout), kwargs...)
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

The optimizer is quiet by default. Pass `show_every = n` to print the spread
every `n` iterations and at the last one, bracketed by the full spread of the
initial gauge and of the solution; see [`OptimLBFGS`](@ref) for this and the other solver keywords.
A run that stops without converging (e.g. at `max_iter`) is reported with
`@warn`, since `localize` returns only the gauge; use [`solve`](@ref) to get
the full [`LocalizationResult`](@ref).
"""
function localize(
        model,
        obj::Objective = default_objective(model),
        layout::Layout = default_layout(model, obj);
        evaluation = default_evaluation(model, obj, layout),
        warmup::Bool = false,
        kwargs...,
    )
    problem = Problem(model, obj, layout; evaluation)
    return _checked_solution(solve(problem, OptimLBFGS(; kwargs...); warmup))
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
