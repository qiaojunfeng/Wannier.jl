# Band representations

Topological quantum chemistry in the labels of the Bilbao Crystallographic
Server: the irreps of the DFT bands (`.isym`) and of trial orbitals at the
maximal kpoints, their decomposition into band representations, trial
orbitals that realize a decomposition (and the alternatives to rank), the
site irreps of a Wyckoff position with the lowest orbital that carries each,
the site irreps carried by an orbital shell at a site (crystal-field
splitting), and the labels along a k path with the compatibility relations
between them. The methods live in a package
extension, activated by `import Crystalline, Spglib`; the result types are
always available. The suggested orbitals print as a `.win` projection block
with `format_projections` of WannierIO.

```@autodocs
Modules = [Wannier]
Pages   = ["symmetry/setting.jl", "band_topology/band_representations.jl", "band_topology/kpath_irreps.jl"]
```

## Basis selection

The smallest basis of an energy window: [`select_basis`](@ref) localizes
candidate bases recombined from one superset of trial projections and
compares their interpolated bands with independent reference bands.

```@autodocs
Modules = [Wannier]
Pages   = ["basis_selection/types.jl", "basis_selection/select_basis.jl", "tightbinding/hopping_decay.jl"]
```
