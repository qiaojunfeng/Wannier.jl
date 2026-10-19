# Discretization of reciprocal space

## Vocabulary

A **link** ``(\mathbf k, \mathbf b)`` is a kpoint of the mesh together with one
``\mathbf b``-vector of the stencil, i.e. the directed step from ``\mathbf k``
to its **neighbor** ``\mathbf k + \mathbf b``, the kpoint the `kpb_k` table of
a `KpointNeighbors` points to; it is the object an overlap
``M^{(\mathbf k,\mathbf b)}`` indexes. On a `SymmetricModel` a *mesh link*
lives on the full mesh and an *IBZ link* ``(\mathbf k_i, \mathbf b_i)`` at an
irreducible kpoint, the representative of its star. A link
``(\mathbf k, \mathbf b)`` and its reverse
``(\mathbf k + \mathbf b, -\mathbf b)``, whose overlaps are adjoints of each
other, form a **Hermiticity pair**; the IBZ-factorized kernels compute one
member of each and derive the other. The same three terms are used in the
papers and the supplement.
