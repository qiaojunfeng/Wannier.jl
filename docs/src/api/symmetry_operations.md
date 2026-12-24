# Symmetry operations

Space-group operations on k-points and gauges: the map between the full and
irreducible Brillouin zones, the reconstruction of IBZ quantities on the full
mesh, the little-group representations of the Bloch states (`BlochSymmetry`),
and the orbital representations of the operations on the Wannier basis.
`WannierSymmetry` is documented with the [interpolation](interpolation.md)
API, where it symmetrizes the Wannier operators.

```@meta
CurrentModule = Wannier
```

```@index
Pages = ["symmetry_operations.md"]
```

```@autodocs
Modules = [Wannier]
Pages   = ["symmetry/symops.jl", "symmetry/wannier_symmetry.jl", "symmetry/bloch_symmetry.jl", "symmetry/orbital_reps.jl", "symmetry/gauge_rotation.jl"]
Filter  = t -> t !== Wannier.WannierSymmetry
```
