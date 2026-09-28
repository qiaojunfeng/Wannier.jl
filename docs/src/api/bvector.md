# K-space stencil

```@meta
CurrentModule = Wannier
```

The b vectors connect each source k point to neighboring points used to evaluate
Wannier centers, spreads, and their gradients. [`KSpaceStencil`](@ref) stores
this finite-difference geometry over the complete source k-space grid; it is not
an evaluation grid for interpolation.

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

```@autodocs
Modules = [Wannier]
Pages = [
    "kpoints/kstencil_shell.jl",
    "kpoints/kstencil.jl",
]
```
