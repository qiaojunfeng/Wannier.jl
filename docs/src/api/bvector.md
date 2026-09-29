# K-space stencil

```@meta
CurrentModule = Wannier
```

The b vectors connect each source k point to neighboring points used to evaluate
Wannier centers, spreads, and their gradients. [`KSpaceStencil`](@ref) stores
this finite-difference geometry, the b vectors and their weights, with no k-point
index; [`KpointNeighbors`](@ref) applies it to the k points of a grid, listing
the neighbor ``\mathbf{k+b}`` of every k point. Neither is an evaluation grid
for interpolation.

[`generate_kspace_stencil`](@ref) groups candidate b vectors into equal-distance
shells, removes redundant parallel shells, and solves the completeness condition,
giving the same b vectors as Wannier90. The `atol` keyword controls the
floating-point comparisons and corresponds to Wannier90's `kmesh_tol`.

A stencil has one global order of its b vectors, shared by every k point, so
the b index of an overlap array means the same b everywhere. It is Wannier90's
order at the first k point. Wannier90 orders the neighbors of each k point
separately, and its `mmn`, `chk` and `uHu` files follow that per-k-point order:
the readers convert it to the global order with [`bvector_order`](@ref), and
the writers convert back with [`w90_bvector_order`](@ref).

The spread kernels use the stencil's b vectors at every k point, whereas
Wannier90 rebuilds them from the k-point coordinates, stored with 8 decimals in
the `win` and `nnkp` files. That precision (``10^{-7}`` relative in b) limits
the agreement of the spreads with Wannier90's to about ``10^{-6}`` relative;
see the note on [`KSpaceStencil`](@ref).

```@autodocs
Modules = [Wannier]
Pages = [
    "kpoints/kstencil_shell.jl",
    "kpoints/kstencil.jl",
]
```
