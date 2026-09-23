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

Pass `show_every = n` to print the spread every `n` iterations, bracketed by
the full spread of the starting point and of the solution; see
[`OptimLBFGS`](@ref) for this and the other solver keywords.
"""
localize(model::Model; kwargs...) = localize(Variance(), model; kwargs...)
localize(sm::SpinModel; λ_spin::Real = 1.0, kwargs...) =
    localize(SpinCoupledVariance(float(λ_spin)), sm; kwargs...)

function localize(obj::Objective, model; warmup::Bool = false, kwargs...)
    return solve(Problem(obj, model), OptimLBFGS(; kwargs...); warmup).solution
end

function localize(
        obj::Objective, model, layout::Layout; warmup::Bool = false, kwargs...
    )
    return solve(Problem(obj, model, layout), OptimLBFGS(; kwargs...); warmup).solution
end

function localize(pt::ParallelTransport, model::Model; kwargs...)
    U, _ = parallel_transport(model; use_U = pt.use_U, log_interp = pt.log_interp, tree = pt.tree, flux_weight = pt.flux_weight)
    return U
end
