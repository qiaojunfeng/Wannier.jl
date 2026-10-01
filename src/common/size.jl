export n_atoms, n_kpoints, n_kpoints_fbz, n_bvectors, n_bands, n_wannier, n_Rvectors

# This file list the function interfaces and docstrings for getting the
# size(s) of some data structures.

# `n_atoms` and `n_kpoints` are CrystalBase functions, and `n_bvectors`,
# `n_bands`, `n_wannier` and `n_Rvectors` are WannierIO functions (all
# imported in `Wannier.jl`); the methods for `Model`, `KpointNeighbors`, etc.
# extend them, so one binding is exported by all three packages and an
# unqualified call is never ambiguous. The docstrings below document the
# Wannier methods. On the IBZ objects (`SymmetryConstraint`, `SymmetricModel`)
# `n_kpoints` is the IBZ count; `n_kpoints_fbz` is the full mesh they unfold to.

"""
    n_kpoints_fbz(::Model)
    n_kpoints_fbz(::SymmetricModel)
    n_kpoints_fbz(::SymmetryConstraint)

Number of kpoints of the full mesh (full Brillouin zone). On the IBZ objects
it is the mesh they unfold to, while `n_kpoints` counts the IBZ kpoints; on a
full-mesh `Model` the two agree. Quantities that stay on the full mesh, such
as the ↑↓ overlaps of a `SpinModel`, are sized by it.
"""
function n_kpoints_fbz end

"""
    n_bvectors(::Model)
    n_bvectors(::SymmetricModel)
    n_bvectors(::SymmetryConstraint)
    n_bvectors(::KSpaceStencil)
    n_bvectors(::KpointNeighbors)
    n_bvectors(::KSpaceStencilShells)

Number of ``\\mathbf{b}``-vectors.
"""
function n_bvectors end

"""
    n_bands(::Model)
    n_bands(::SymmetricModel)
    n_bands(::SymmetryConstraint)

Number of bands.
"""
function n_bands end

"""
    n_wannier(::Model)
    n_wannier(::SymmetricModel)
    n_wannier(::SymmetryConstraint)
    n_wannier(::WannierSymmetry)
    n_wannier(::TightBindingModel)

Number of Wannier functions.
"""
function n_wannier end

"""
    n_Rvectors(::RealSpaceDomain)
    n_Rvectors(::RealSpaceOperator)
    n_Rvectors(::TightBindingModel)

Number of ``\\mathbf{R}``-vectors.
"""
function n_Rvectors end
