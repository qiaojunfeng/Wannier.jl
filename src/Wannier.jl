module Wannier

using Printf: @printf, @sprintf
using LinearAlgebra
using Random
using StaticArrays
using OrderedCollections
using DocStringExtensions
using Reexport: @reexport

@reexport using CrystalBase
import CrystalBase: n_atoms, n_kpoints, kpoints, real_lattice, reciprocal_lattice
@reexport using WannierIO
import WannierIO: n_bvectors, n_bands, n_wannier, n_Rvectors

include("utils/constants.jl")
include("utils/printing.jl")
include("utils/threading.jl")
include("utils/linalg.jl")
include("utils/neighbors.jl")

include("io/w90/defaults.jl")

# Wannierization
include("kpoints/kpoint.jl")
include("kpoints/kstencil_shell.jl")
include("kpoints/kstencil.jl")

# Models: the data layer
include("models/sizes.jl")
include("models/model.jl")
include("models/spin_model.jl")
include("models/gauge.jl")
include("models/disentanglement.jl")
include("models/extract_bands.jl")

# Localization: Objective → Layout → Workspace → Problem/Solver
include("localization/layouts.jl")
include("localization/workspaces.jl")
include("localization/spread.jl")
include("localization/spin_overlap.jl")
include("localization/objective.jl")
include("localization/solver.jl")
include("localization/quartic.jl")
include("localization/chord_functional.jl")
include("localization/stengel_spaldin.jl")
include("localization/frechet.jl")
include("localization/localize.jl")
include("localization/parallel_transport/parallel_transport.jl")
include("localization/split.jl")

include("io/w90/nnkp.jl")
include("io/w90/amn.jl")
include("io/w90/mmn.jl")
include("io/w90/chk.jl")
include("io/w90/model.jl")

include("Datasets.jl")

include("realspace/rgrid.jl")
include("realspace/wavefunction.jl")
include("realspace/moment.jl")
include("realspace/mud.jl")

include("io/volume/xsf.jl")
include("io/volume/cube.jl")

# Symmetry: group operations and IBZ data, no objective, layout or workspace.
# The operations and the Wannier-basis symmetry come first, since a
# TightBindingModel stores a WannierSymmetry.
include("symmetry/symops.jl")
include("symmetry/wannier_symmetry.jl")
include("symmetry/irreducible_kpoints.jl")

# Tight-binding models: Wannier operators on one common R-space domain
include("tightbinding/operator_laws.jl")
include("tightbinding/Rspace_domain.jl")
include("tightbinding/tightbinding_model.jl")
include("tightbinding/Rspace_scheme.jl")
include("tightbinding/operators/berry_connection.jl")
include("tightbinding/operators/uhu.jl")
include("tightbinding/operators/orbital_magnetization.jl")
include("tightbinding/hoppings.jl")
include("tightbinding/hopping_decay.jl")
include("tightbinding/to_model.jl")
include("io/w90/interpolation.jl")
include("io/w90/tb.jl")
include("io/w90/hr.jl")
include("io/w90/spn.jl")
include("io/operator_pack.jl")
# Interpolation: evaluate a TightBindingModel at arbitrary kpoints
include("interpolation/fourier_kernel.jl")
include("interpolation/diagonalization.jl")
include("interpolation/planning.jl")
include("interpolation/observables/band_energy.jl")
include("interpolation/observables/band_velocity.jl")
include("interpolation/observables/spin_expectation.jl")
include("interpolation/observables/berry_curvature.jl")
include("interpolation/observables/orbital_magnetization.jl")
include("interpolation/workflows/band_structure.jl")
include("interpolation/workflows/band_energy_residual.jl")
include("interpolation/workflows/frozen_residual.jl")
include("interpolation/workflows/covariance_residual.jl")
include("interpolation/reconstruction.jl")
include("interpolation/fermi_energy.jl")
include("interpolation/density_of_states.jl")

# Symmetry, continued: representations, constraints and feasibility
include("symmetry/setting.jl")
include("symmetry/orbital_reps.jl")
include("symmetry/gauge_rotation.jl")
include("symmetry/bloch_symmetry.jl")
include("symmetry/constraint.jl")
include("symmetry/subgroup.jl")
include("symmetry/schur_basis.jl")
include("symmetry/feasibility.jl")

include("models/symmetric_model.jl")
# before the IBZ construction, which reuses its IBZ-factorized workspace
include("localization/symmetric/evaluations.jl")
include("tightbinding/orbits.jl")
include("tightbinding/irreducible_rspace.jl")
include("tightbinding/ibz_construction.jl")
# after SymmetricModel, whose TightBindingModel(sm, U_ibz) it also defines
include("tightbinding/construction.jl")
include("tightbinding/operator_symmetrization.jl")
include("tightbinding/to_symmetric_model.jl")
include("localization/symmetric/layouts.jl")
include("localization/symmetric/objectives.jl")
include("localization/symmetric/subspace_weight.jl")
include("localization/symmetric/symmetry_cost.jl")
include("localization/symmetric/transfer.jl")
include("localization/symmetric/spin.jl")
include("localization/subspace_angles.jl")
include("io/w90/ibz.jl")

# Band topology: stubs filled by the Crystalline extension
include("band_topology/band_representations.jl")
include("band_topology/kpath_irreps.jl")

# the search for the smallest Wannier basis of an energy window
include("basis_selection/types.jl")
include("basis_selection/windows.jl")
include("basis_selection/candidates.jl")
include("basis_selection/select_basis.jl")

# Analytic models and tools, as submodules
include("analytic_models/AnalyticModels.jl")
include("tools/Tools.jl")

# Stubs of the package extensions and their error hints
include("extensions.jl")

end
