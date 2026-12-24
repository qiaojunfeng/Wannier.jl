# Parallel transport

Closed-form transport gauges: the parallel-transport construction along a
flux-adapted tree of the k-mesh, its contraction and seam homotopies, the
linearized Coulomb-gauge post-step and the constant rotation of a transport
gauge. They are reached through `localize(model, ParallelTransport(...))`; see
[Localization](localization.md) for the entry point.

```@index
Pages = ["parallel_transport.md"]
```

```@autodocs
Modules = [Wannier]
Pages   = [
    "localization/parallel_transport/parallel_transport.jl",
    "localization/parallel_transport/flux_tree.jl",
    "localization/parallel_transport/contraction.jl",
    "localization/parallel_transport/coulomb_gauge.jl",
    "localization/parallel_transport/constant_rotation.jl",
]
```
