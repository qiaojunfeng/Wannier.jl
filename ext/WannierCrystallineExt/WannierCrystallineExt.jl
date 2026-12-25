module WannierCrystallineExt

# Band representations of Bloch bands and trial orbitals in BCS labels; the
# documented entry points and result types live in
# src/band_topology/band_representations.jl, whose header fixes the setting
# convention (x_std = P x + p, k_user = Pᵀ k_std).
#
# Glossary (tier-2 names of this extension):
# - `sg`     the Crystalline space group (conventional setting, all
#            centering copies), `lg` a little group, `lgirs` its irreps
#            (time-reversal coreps when requested)
# - `brs`    `bandreps` of the space group (maximal Wyckoff positions)
# - `siteg`  the site group of a Wyckoff position, `siteirs` its site irreps
#            (realified: time-reversal coreps)
# - `seitz`  a `(W, w)` pair of `SMatrix`/`SVector`, composed exactly
#            (translations never reduced), `_to_std`/`_to_user` move it
#            between the input and the standard setting
# - `kv`     the BCS representative of a maximal kpoint (conventional
#            reciprocal basis)

using Wannier
using Wannier.DocStringExtensions: FIELDS
using Wannier: StandardSetting, IrrepMultiplet, MaximalKpointIrreps
using Wannier: BandRepresentationTerm, BandRepresentationCombination, RelativisticHydrogenOrbital
using WannierIO: WannierIO, SymOp, HydrogenOrbital, SpinorHydrogenOrbital
using Crystalline: Crystalline, SymOperation, LGIrrep, BandRep, SiteGroup,
    WyckoffPosition, bandreps, wyckoffs, orbit, operations, rotation,
    translation, multiplicity, group, klabel, realify, cosets, multiplicities,
    occupation
using Spglib: Spglib, get_dataset, get_dataset_with_hall_number, get_spacegroup_type
using LinearAlgebra
using Random: Random
using StaticArrays: SMatrix, SVector
using Printf: @sprintf

const M3 = SMatrix{3, 3, Float64, 9}
const V3 = SVector{3, Float64}

include("setting.jl")
include("bcs_site_irrep_labels.jl")
include("irreps.jl")
include("induction.jl")
include("decomposition.jl")
include("projections.jl")
include("kpath_irreps.jl")
include("basis_selection.jl")

end
