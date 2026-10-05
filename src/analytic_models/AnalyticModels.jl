"""
Ready-made analytic models: each builds its [`TightBindingModel`](@ref) and the
symmetry data of symmetry-constrained localization, with no DFT input. Load
them with `using Wannier.AnalyticModels`; `Wannier` does not export them.
"""
module AnalyticModels

using LinearAlgebra
using StaticArrays: SMatrix
using DocStringExtensions
using WannierIO: SymOp
using CrystalBase: Crystal, Vec3, Mat3
using ..Wannier
using ..Wannier: orbital_actions, WannierRepresentation
import ..Wannier: TightBindingModel, SymmetricModel, tight_binding_symmetry_data

include("kane_mele.jl")

end
