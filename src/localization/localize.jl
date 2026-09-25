export localize

"""
    localize(model; kwargs...)
    localize(sm::SpinModel; λ_spin=1.0, kwargs...)
    localize(sm::SymmetricModel; evaluation=IBZFactorizedEvaluation(), kwargs...)
    localize(obj::Objective, model; kwargs...)
    localize(obj::Objective, model, layout::Layout; kwargs...)
    localize(pt::ParallelTransport, model)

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

The no-method forms default to [`Variance`](@ref) on a `Model` and
[`SpinCoupledVariance`](@ref) on a `SpinModel`. A [`SymmetricModel`](@ref) routes
to `Variance` with the symmetry-constrained [`SchurLayout`](@ref) and returns
the `(U_fbz, U_ibz)` gauge pair. Its `evaluation` keyword independently
selects [`IBZFactorizedEvaluation`](@ref) or [`FullMeshEvaluation`](@ref).

The optimizer is quiet by default. Pass `show_every = n` to print the spread
every `n` iterations and at the last one, bracketed by the full spread of the
initial gauge and of the solution; see [`OptimLBFGS`](@ref) for this and the other solver keywords.
A run that stops without converging (e.g. at `max_iter`) is reported with
`@warn`, since `localize` returns only the gauge; use [`solve`](@ref) to get
the full [`LocalizationResult`](@ref).
"""
localize(model::Model; kwargs...) = localize(Variance(), model; kwargs...)
localize(sm::SpinModel; λ_spin::Real = 1.0, kwargs...) =
    localize(SpinCoupledVariance(float(λ_spin)), sm; kwargs...)

function localize(obj::Objective, model; warmup::Bool = false, kwargs...)
    return _checked_solution(solve(Problem(obj, model), OptimLBFGS(; kwargs...); warmup))
end

function localize(
        obj::Objective, model, layout::Layout; warmup::Bool = false, kwargs...
    )
    return _checked_solution(solve(Problem(obj, model, layout), OptimLBFGS(; kwargs...); warmup))
end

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

function localize(pt::ParallelTransport, model::Model; kwargs...)
    U, _ = parallel_transport(model; use_U = pt.use_U, log_interp = pt.log_interp, tree = pt.tree, flux_weight = pt.flux_weight)
    return U
end
