export BasisSelection, BasisCandidate, DetachedGroup

# The search for the smallest Wannier basis of an energy window
# (`select_basis`). Vocabulary of this folder:
# - superset: the trial projections of the model the search starts from
#   (`projections`, the columns of `sm.gauges`), from which every candidate
#   basis is recombined;
# - target states: the Bloch states inside the target window, which a basis
#   must reproduce and on which it is scored;
# - frozen states: the target states, widened by the frozen margin;
# - training mesh: the uniform mesh of the model, as opposed to the
#   reference kpoints the band residual is measured on.

"""
A group of bands below the target window that touches no band above it and
is carried by a closed set of superset orbitals, found by
[`detached_groups`](@ref): it can be left out of the search together with
those orbitals.

# Fields
$(FIELDS)
"""
struct DetachedGroup
    """the bands of the group, rows of the eigenvalues of the model"""
    bands::UnitRange{Int}

    """smallest gap to the band above the group over the IBZ, in eV"""
    gap::Float64

    """the superset orbitals (columns of the projections) that carry it"""
    orbitals::Vector{Int}

    """smallest [`subspace_projectability`](@ref) of its states onto those
    orbitals, over the IBZ"""
    projectability::Float64

    """whether its irreps at the maximal kpoints are those the orbitals induce"""
    irreps_match::Bool

    """whether [`select_basis`](@ref) left it out of the search"""
    removed::Bool
end

"""
One candidate basis of [`select_basis`](@ref) with what the search measured
on it. A candidate that an earlier check rejects is not localized, and its
later fields keep their empty values (`nothing`, `NaN`).

`status` is one of
- `:passed`: localized, and the band residual is within the tolerances;
- `:infeasible`: its number of functions does not fit between the frozen and
  the included states, or its irrep multiplicities do not
  ([`wannier_feasibility`](@ref));
- `:outside_superset`: an orbital is no combination of the superset
  projections at its center;
- `:missing_target_state`: a reference kpoint holds more target states than
  the basis has functions;
- `:not_converged`: the localization did not converge, or its gauge has a
  covariance residual above 1e-6, too large for a tight-binding model;
- `:mesh_too_coarse`: localized and converged, but the residual exceeds a
  tolerance: the frozen states are exact on the mesh, so the error is that
  of the interpolation between its points;
- `:error`: testing it threw an exception, which the search reports in a
  warning before it goes on to the next candidate;
- `:not_run`: the search stopped before this candidate.

# Fields
$(FIELDS)
"""
struct BasisCandidate{T <: Real}
    """the orbitals of the basis"""
    orbitals::Vector{Orbital}

    """the band representation the basis realizes, empty for an explicit list"""
    combination::String

    """outcome of the checks, see above"""
    status::Symbol

    """the pointwise feasibility on the training mesh"""
    feasibility::Union{Nothing, WannierFeasibility{T}}

    """smallest [`subspace_projectability`](@ref) of the frozen states onto
    the basis, over the IBZ"""
    projectability::T

    """the localized gauge at the irreducible kpoints, kept when `status` is
    `:passed`"""
    gauges::Union{Nothing, Array{Complex{T}, 3}}

    """the spread of the localized gauge"""
    Ω::Union{Nothing, Spread{T}}

    """whether the localization converged"""
    converged::Bool

    """why the localization stopped, as in [`LocalizationResult`](@ref)"""
    termination_reason::Symbol

    """[`covariance_residual`](@ref) of the localized gauge"""
    covariance_residual::T

    """the band residual against the reference bands, on the target states
    at the reference kpoints outside the training mesh"""
    residual::Union{Nothing, BandEnergyResidual{T}}

    """the reference kpoint of the largest residual, in fractional coordinates"""
    residual_max_kpoint::Union{Nothing, Vec3{T}}

    """[`hopping_decay`](@ref) of the tight-binding model of the gauge"""
    hopping_decay::T
end

n_wannier(candidate::BasisCandidate) = length(candidate.orbitals)

function Base.show(io::IO, c::BasisCandidate)
    print(io, "BasisCandidate(", n_wannier(c), " WFs, ", c.status)
    isnothing(c.residual) || print(
        io, ", rms ", round(1000 * c.residual.rms; digits = 1), " meV, max ",
        round(1000 * c.residual.max; digits = 1), " meV",
    )
    return print(io, ")")
end

"""
Result of [`select_basis`](@ref).

`outcome` is one of
- `:selected`: `candidates[selected]` is the smallest basis that passes;
- `:insufficient_band_coverage`: the bands of the model do not reach the
  top of the outer window at IBZ kpoint `limiting_kpoint`;
- `:outer_window_too_narrow`: more states are frozen at one kpoint than the
  outer window holds at another, so that no number of functions fits;
- `:projector_outside_superset`: a frozen state lies outside the span of
  the superset, or every candidate needs an orbital outside it;
- `:mesh_too_coarse`: no candidate passes, and at least one fails because
  the mesh is too coarse for it;
- `:budget_exhausted`: no candidate passes and the search left dimensions
  or candidates untested;
- `:no_passing_basis`: every candidate was tested and none passes.

# Fields
$(FIELDS)
"""
struct BasisSelection{T <: Real}
    """what the search found, see above"""
    outcome::Symbol

    """index of the selected basis in `candidates`"""
    selected::Union{Nothing, Int}

    """every candidate the search considered, in the order it tested them"""
    candidates::Vector{BasisCandidate{T}}

    """the smallest number of functions among the feasible candidates"""
    smallest_feasible_dimension::Union{Nothing, Int}

    """the target states, `n_bands × nk_ibz`"""
    target_states::BitMatrix

    """the frozen states shared by every candidate"""
    frozen_states::BitMatrix

    """the included states shared by every candidate"""
    included_states::BitMatrix

    """the groups of bands found detached below the target"""
    detached_groups::Vector{DetachedGroup}

    """[`subspace_projectability`](@ref) of every state onto the superset,
    averaged over each degenerate multiplet, `n_bands × nk_ibz`"""
    superset_projectability::Matrix{T}

    """the IBZ kpoint where the bands end below the top of the outer window"""
    limiting_kpoint::Union{Nothing, Int}

    """numbers of functions the search did not reach"""
    unexplored_dimensions::Vector{Int}

    """one sentence on the outcome"""
    message::String
end

function Base.show(io::IO, ::MIME"text/plain", s::BasisSelection)
    println(io, "BasisSelection: ", s.outcome)
    println(io, "  ", s.message)
    for (i, c) in enumerate(s.candidates)
        println(io, i == s.selected ? "  * " : "    ", c)
    end
    return nothing
end
