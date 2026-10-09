# Discretization of reciprocal space

## Vocabulary

A **pair** ``(\mathbf k, \mathbf b)`` is a kpoint of the mesh together with one
``\mathbf b``-vector of the stencil, the directed object an overlap
``M^{(\mathbf k,\mathbf b)}`` indexes; ``\mathbf k + \mathbf b`` is its
**neighbor**, the kpoint the `kpb_k` table of a `KpointNeighbors` points to. On
a `SymmetricModel` a *mesh pair* lives on the full mesh and an *IBZ pair*
``(\mathbf k_i, \mathbf b_i)`` at an irreducible kpoint, the representative of
its star. The two oppositely directed pairs ``(\mathbf k, \mathbf b)`` and
``(\mathbf k + \mathbf b, -\mathbf b)``, whose overlaps are adjoints of each
other, form a **Hermiticity pair**; the IBZ-factorized kernels compute one
member of each and derive the other. The same three words are used in the
paper and its supplement.
