export ParallelTransport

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
    phase on a 6 × 6 mesh (see [`kane_mele_symmetric_model`](@ref)) the
    smallest diagonal overlap rises from 0.07 to 0.27, and the localization
    converges instead of stopping after nine iterations.
"""
Base.@kwdef struct ParallelTransport
    use_U::Bool = false
    log_interp::Bool = false
    tree::Symbol = :comb
    flux_weight::Float64 = 3.0
end
