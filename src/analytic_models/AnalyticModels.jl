"""
Ready-made analytic models: each builds its [`TightBindingModel`](@ref) and the
symmetry data of symmetry-constrained localization, with no DFT input. Load
them with `using Wannier.AnalyticModels`; `Wannier` does not export them.
"""
module AnalyticModels

using LinearAlgebra
using StaticArrays: SMatrix
using DocStringExtensions
using WannierIO: SymOp, OrbitalRep, SpinorHydrogenOrbital
using CrystalBase: Crystal, Vec3, Mat3
using ..Wannier
import ..Wannier: TightBindingModel, SymmetricModel

include("kane_mele.jl")
include("qi_hughes_zhang.jl")

end
