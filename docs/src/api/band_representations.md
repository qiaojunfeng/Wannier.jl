# Band representations

Topological quantum chemistry in the labels of the Bilbao Crystallographic
Server: the irreps of the DFT bands (`.isym`) and of trial orbitals at the
maximal kpoints, their decomposition into band representations, and trial
orbitals that realize a decomposition. The methods live in a package
extension, activated by `import Crystalline, Spglib`; the result types and
`format_projections` are always available.

```@autodocs
Modules = [Wannier]
Pages   = ["symmetry/band_representations.jl", "symmetry/path_irreps.jl"]
```
