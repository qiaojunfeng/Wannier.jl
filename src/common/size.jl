export n_atoms, n_kpoints, n_kpoints_fbz, n_bvectors, n_bands, n_wannier, n_Rvectors

# This file list the function interfaces and docstrings for getting the
# size(s) of some data structures.

# `n_atoms` and `n_kpoints` are CrystalBase functions (imported in
# `Wannier.jl`); the methods for `Model`, `KpointNeighbors`, etc. extend them.
# On the IBZ objects (`SymmetryConstraint`, `SymmetricModel`) `n_kpoints` is
# the IBZ count; `n_kpoints_fbz` is the full mesh they unfold to.

"""
    n_kpoints_fbz(::SymmetryConstraint)
    n_kpoints_fbz(::SymmetricModel)

Number of kpoints of the full mesh (full Brillouin zone) that an IBZ object
unfolds to. On these objects `n_kpoints` counts the IBZ kpoints.
"""
function n_kpoints_fbz end

"""
    n_bvectors(::Model)
    n_bvectors(::KSpaceStencil)
    n_bvectors(::KpointNeighbors)
    n_bvectors(::KSpaceStencilShells)

Number of ``\\mathbf{b}``-vectors.
"""
function n_bvectors end

"""
    n_bands(::Model)

Number of bands.
"""
function n_bands end

"""
    n_wannier(::Model)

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
