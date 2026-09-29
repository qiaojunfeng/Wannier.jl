# Band representations

Topological quantum chemistry in the labels of the Bilbao Crystallographic
Server: the irreps of the DFT bands (`.isym`) and of trial orbitals at the
maximal kpoints, their decomposition into band representations, trial
orbitals that realize a decomposition (and the alternatives to rank), and
the site irreps carried by an orbital shell at a site (crystal-field
splitting). The methods live in a package
extension, activated by `import Crystalline, Spglib`; the result types and
`format_projections` are always available.

```@autodocs
Modules = [Wannier]
Pages   = ["symmetry/band_representations.jl", "symmetry/kpath_irreps.jl"]
```
