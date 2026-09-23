# Symmetry-adapted localization

Symmetry-constrained localization on the irreducible Brillouin zone composes
with the framework through [`SymmetricModel`](@ref Wannier.SymmetricModel)
and the [`SymmetricXYLayout`](@ref Wannier.SymmetricXYLayout) /
[`SchurLayout`](@ref Wannier.SchurLayout) layouts. The independent
[`FullMeshEvaluation`](@ref Wannier.FullMeshEvaluation) and
[`IBZFactorizedEvaluation`](@ref Wannier.IBZFactorizedEvaluation) strategies
select how the objective is evaluated; see
[Architecture](@ref) for the design. A [`SpinModel`](@ref Wannier.SpinModel)
of two `SymmetricModel`s runs the spin co-optimization objectives on the
IBZ gauges of both channels.

```@index
Pages = ["symmetry.md"]
```

```@autodocs
Modules = [Wannier]
Pages   = ["symmetry/model.jl", "symmetry/localization.jl"]
```

```@docs
Wannier.clean_littlegroup_reps!
Wannier.orbital_reps
Wannier.orbital_reps_mismatch
Wannier.snap_centers
Wannier.wannier_orbits
Wannier.center_covariance_residual
```
