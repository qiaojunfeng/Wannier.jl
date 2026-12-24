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

[`kspace_stencil`](@ref) groups candidate b vectors into equal-distance
shells, removes redundant parallel shells, and solves the completeness condition,
giving the same b vectors as Wannier90. The `atol` keyword controls the
floating-point comparisons and corresponds to Wannier90's `kmesh_tol`, and
`max_shells` to its `search_shells`. Left at `nothing`, both start from
Wannier90's defaults; where those do not satisfy the completeness condition,
as in a cell whose symmetry holds only to about the tolerance, looser and then
tighter tolerances and then more shells are tried, and the choice is reported.
In a low-symmetry cell that solution can have negative weights;
`PositiveWeightKSpaceStencil()` instead searches the candidate shells for
positive weights ([`compute_positive_bweights`](@ref)), and gives Wannier90's
stencil wherever its weights are positive.

With `order = n` the stencil is extended by the multiples ``m\mathbf{b}``,
``m \leq n``, of the first-order b vectors (Wannier90's `higher_order_n`),
weighted by [`higher_order_coefficients`](@ref), which cancel the error of
the finite differences up to ``O(b^{2n})``. Their `coefficients` can instead
be fitted to the variance kernel on the circle,
[`fitted_higher_order_coefficients`](@ref), whose curvature margin
[`multiples_kernel_margin`](@ref) measures.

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
