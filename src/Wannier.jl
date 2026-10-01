module Wannier

using Printf: @printf, @sprintf
using LinearAlgebra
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
include("utils/linalg.jl")
include("utils/neighbors.jl")

include("defaults.jl")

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

# Localization: Objective → Layout → Workspace → Problem/Solver
include("localization/layouts.jl")
include("localization/workspaces.jl")
include("localization/spread.jl")
include("localization/spin_overlap.jl")
include("localization/objective.jl")
include("localization/solver.jl")
include("localization/localize.jl")
include("localization/parallel_transport/parallel_transport.jl")
include("localization/split.jl")

include("io/w90/nnkp.jl")
include("io/w90/amn.jl")
include("io/w90/mmn.jl")
include("io/w90/chk.jl")
include("io/w90/model.jl")
include("io/truncate.jl")
include("io/interface/mud.jl")
include("io/interface/orbital_magnetization.jl")

include("Datasets.jl")

include("realspace/rgrid.jl")
include("realspace/wavefunction.jl")
include("realspace/moment.jl")

include("io/volume/xsf.jl")
include("io/volume/cube.jl")
include("io/volume/bxsf.jl")

# Tight-binding models: real-space operators on one common domain
include("tightbinding/operator_laws.jl")
include("tightbinding/real_space_domain.jl")
include("tightbinding/tightbinding_model.jl")
include("tightbinding/replica_selection.jl")
include("tightbinding/operators/berry_connection.jl")
include("tightbinding/operators/orbital_magnetization.jl")
include("tightbinding/construction.jl")
include("tightbinding/hoppings.jl")
include("tightbinding/to_model.jl")
include("io/w90/interpolation.jl")
include("io/w90/tb.jl")
include("io/w90/hr.jl")
include("io/w90/spn.jl")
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
include("interpolation/workflows/frozen_residual.jl")
include("interpolation/fermi_energy.jl")

# Symmetry: group operations and IBZ data, no objective, layout or workspace
include("symmetry/symops.jl")
include("symmetry/wannier_symmetry.jl")
include("symmetry/orbital_reps.jl")
include("symmetry/gauge_rotation.jl")
include("symmetry/constraint.jl")
include("symmetry/schur_basis.jl")
include("symmetry/feasibility.jl")

include("models/symmetric_model.jl")
include("tightbinding/symmetry_closure.jl")
include("tightbinding/isym.jl")
include("localization/symmetric/evaluations.jl")
include("localization/symmetric/layouts.jl")
include("localization/symmetric/objectives.jl")
include("localization/symmetric/constraint_release.jl")
include("localization/symmetric/spin.jl")
include("io/w90/symmetry.jl")

# Band topology: stubs filled by the Crystalline extension
include("band_topology/band_representations.jl")
include("band_topology/kpath_irreps.jl")

# Some convenience functions for users
include("tightbinding/kane_mele.jl")
include("tools/Tools.jl")

# Plotting functions, requires Makie
include("plot.jl")

function __init__()
    return Base.Experimental.register_error_hint(MethodError) do io, exc, argtypes, kwargs
        if exc.f in [bandplot, bandplot!, get_bandplot, projbandplot, projbandplot!, get_projbandplot]
            if isempty(methods(exc.f))
                print(io, "\n$(exc.f) has no methods, yet. Makie has to be loaded for the plotting extension to be activated. Run `using Makie`, `using CairoMakie`, `using GLMakie` or any other package that also loads Makie.")
            end
        end
        band_representation_functions = [
            standard_setting, maximal_kpoint_irreps, decompose_band_representation, classify_band_topology,
            decompose_site_orbitals, suggest_projections, projection_options, kpath_irreps,
        ]
        if exc.f in band_representation_functions
            if isempty(methods(exc.f))
                print(io, "\n$(exc.f) has no methods, yet. Run `using Crystalline, Spglib` to activate the band-representation extension.")
            end
        end
    end
end

end
