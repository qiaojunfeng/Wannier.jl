export select_basis, basis_candidates, detached_groups

"""
    select_basis(sm, projections, candidates, kpoints, E_ref; target_window, outer_window,
                 atol_rms, atol_max, kwargs...) -> BasisSelection
    select_basis(sm, projections, setting, kpoints, E_ref; kwargs...) -> BasisSelection

The smallest Wannier basis that reproduces the bands of an energy window,
on the mesh of `sm` and within the tolerances: every candidate is localized
under the symmetry constraint with the same frozen and included states,
interpolated at the reference `kpoints`, and compared there with the
independent band energies `E_ref`.

`sm` is the [`SymmetricModel`](@ref) of a superset of trial orbitals
`projections` (its `.nnkp` projections or the `AtomicOrbital`s of its
`.orb`), read with `orthonormalize_projections = false`: every candidate is
recombined from the superset by `SymmetricModel(sm, projections, orbitals)`,
with no new projection run. `kpoints` are fractional, e.g. a band path, and
`E_ref` is `n_bands × n_kpoints` in eV on the energy scale of
`sm.eigenvalues`; the kpoints that lie on the mesh of `sm` are left out,
since the frozen states are reproduced there by construction.

The first form tests the explicit `candidates`, a vector of orbital lists.
The second enumerates them from the band representations of the space group
of `setting` ([`standard_setting`](@ref)), in ascending dimension, with
[`basis_candidates`](@ref); it requires `using Crystalline, Spglib`.

A candidate passes when both the root-mean-square and the largest residual
of the target states are within `atol_rms` and `atol_max`. The search
tests the candidates that hold the frozen states (projectability of at least
`min_superset_projectability`) by increasing number of functions, then the
others by decreasing projectability, and selects the first that passes
(`order = :projectability`), or tests them by
increasing number of functions and stops at the first dimension where one
passes (`order = :dimension`); among the passing candidates of that
dimension it selects the one of smallest spread, then of smallest largest
residual. The frozen states are reproduced
exactly on the mesh by any feasible basis, so a residual measures the
interpolation between the mesh points: a converged candidate that fails it
is `:mesh_too_coarse`, and a denser mesh, not a larger basis, is what it
needs. No quantity of the one mesh was found to predict this:
[`hopping_decay`](@ref) is recorded, but the hoppings of a coarse mesh are
aliased and look decayed (CsSnI₃, Sn 5s 5p basis on ``4^3``: a decay of
``10^{-3}`` with a residual of 0.4 eV).

# Keyword Arguments
- `projector_overlaps`: optional raw atomic overlaps from `read_sao("seed.isao").S`.
  With these, use atomic Löwdin projections for screening, weights, and the
  starting gauge. Otherwise measure projectability in the exported band space.
- `target_window`: `(lo, hi)` in eV, the states to reproduce; `lo = -Inf`
  for every included state below `hi`.
- `outer_window`: `(lo, hi)` in eV, the included states.
- `atol_rms`, `atol_max`: tolerances on the band residual, in eV.
- `frozen_margin`: the frozen window is the target window widened by this
  much at each finite edge, so that the scored states lie inside it. Without
  it the residual gathers in the top 0.5 eV of the target window, whose
  states are exact on the mesh only.
- `reference_bands`: the rows of `E_ref` that are the bands of `sm`, from
  its first one on, when `E_ref` holds bands the model excludes; they may
  stop before the last band of `sm`, above the target window.
- `min_superset_projectability`: a frozen state whose
  [`subspace_projectability`](@ref) onto the superset is lower ends the
  search with `:projector_outside_superset`.
- `stop_at_first_pass`: stop at the first candidate that passes.
- `order`: `:projectability` first tests the candidates whose smallest
  projectability of a frozen state is at least `min_superset_projectability`,
  the smallest basis first (the higher projectability first among equal
  sizes), then the others by decreasing projectability, and stops at the
  first candidate that passes; `:dimension` tests the smallest bases first,
  those of one dimension by decreasing projectability, and selects the
  smallest basis that passes.
- `max_failures`: with `order = :projectability`, the search stops once this
  many localized candidates have not passed, and ends as `:budget_exhausted`:
  on a mesh that is too coarse the candidates fail one after the other, and
  the first few say so (12 materials with a passing candidate, all
  candidates localized: it is among the first six).
- `n_restarts`: further localizations of each candidate from perturbed
  starting gauges; the converged one of lowest spread is kept.
- `objective`: the [`Objective`](@ref) every candidate is localized with,
  [`Frechet`](@ref) by default. Its minima are those of
  [`MarzariVanderbilt`](@ref) to a relative spread of about ``10^{-4}``,
  and it has no vanishing diagonal overlap to stop at, as the
  Marzari-Vanderbilt spread does for diffuse functions (CsH on ``16^3``:
  30 of 34 candidates).
- `dis_proj_min`, `dis_proj_max`: projectability disentanglement, off by
  default. With the projectability of the states onto the candidate (their
  [`subspace_projectability`](@ref), averaged over each multiplet), a state
  of the outer window is frozen as well from `dis_proj_max` on, and is
  included only when it is frozen or reaches `dis_proj_min`, as in
  [`disentanglement_states`](@ref). The states of the frozen window stay
  frozen. A candidate that these states do not hold at every kpoint (an
  irrep with more frozen copies than the basis has, or fewer included ones)
  is `:infeasible` and is not localized: its `feasibility` is then that of
  the refined states.
- `freeze_by_projectability`: take as `dis_proj_max` of each candidate the
  smallest projectability of the states its windows freeze, so that every
  state the candidate holds at least as well as those is frozen too. Not
  together with `dis_proj_max`.
- `projectability_weight`: soft freezing, `nothing` for none. The objective
  of each candidate gains this price (Å²) per state that its subspace leaves
  out, the states outside the frozen ones weighted by their projectability
  onto the candidate, so that the states the candidate holds are pulled into
  the subspace without a threshold. It acts with the `frozen_margin`, not in
  its place: at 3 meV rms and 10 meV maximum, a weight of 100 Å² without a
  margin leaves BiNa and BaTe at 17 and 18 meV, and passes both with 0.5 eV.
- `max_iter`, `g_tol`: of the solver ([`OptimLBFGS`](@ref)).
- `atol_degeneracy`: states this close in energy are one multiplet.
- `show_progress`: print one line per candidate.

The enumerating form localizes one candidate per band representation: of
the candidates that realize it with different orbitals of the superset, the
one of highest projectability. It also takes `max_candidates` (the band
representations localized per dimension: those of highest projectability
among the `max_screened` candidates enumerated, which take the band
representations in turn), `max_dimension`, `semicore` (superset columns of
the shells that may be removed), `detach` (`:none`, `:semicore`, `:all`) and
`detach_below` (eV, by default the lower edge of the target window, or its
upper edge without one), see [`detached_groups`](@ref): the largest group of
bands from the lowest band up that lies below `detach_below` leaves the
search with its orbitals, provided the frozen states above it stay inside
the span of the remaining ones (`min_superset_projectability`).

See [`BasisSelection`](@ref) for the outcomes and [`BasisCandidate`](@ref)
for what is recorded per candidate.
"""
function select_basis(
        sm::SymmetricModel{T}, projections::AbstractVector{<:Orbital},
        candidates::AbstractVector{<:AbstractVector{<:Orbital}},
        kpoints::AbstractVector, E_ref::AbstractMatrix{<:Real};
        target_window::Tuple{Real, Real}, outer_window::Tuple{Real, Real},
        atol_rms::Real, atol_max::Real,
        frozen_margin::Real = 0.5,
        reference_bands::AbstractUnitRange{<:Integer} = axes(E_ref, 1),
        projector_overlaps = nothing,
        min_superset_projectability::Real = 0.9,
        stop_at_first_pass::Bool = false,
        n_restarts::Integer = 0,
        objective::Objective = Frechet(),
        dis_proj_min::Union{Nothing, Real} = nothing,
        dis_proj_max::Union{Nothing, Real} = nothing,
        freeze_by_projectability::Bool = false,
        projectability_weight::Union{Nothing, Real} = 100,
        order::Symbol = :projectability,
        max_failures::Integer = 8,
        max_iter::Integer = 1000,
        g_tol::Real = 1.0e-5,
        atol_degeneracy::Real = 1.0e-4,
        show_progress::Bool = false,
        combinations::AbstractVector{<:AbstractString} = fill("", length(candidates)),
    ) where {T}
    length(combinations) == length(candidates) ||
        throw(DimensionMismatch("one combination label per candidate"))
    setup = _selection_setup(
        sm, projections, kpoints, E_ref; target_window, outer_window, frozen_margin,
        reference_bands, min_superset_projectability, atol_degeneracy, projector_overlaps,
    )
    setup isa BasisSelection && return setup
    pending = [
        _screen_candidate(sm, projections, collect(Orbital, orbitals), String(label), setup)
            for (orbitals, label) in zip(candidates, combinations)
    ]
    tested = BasisCandidate{T}[]
    _test_candidates!(
        tested, sm, projections, pending, setup;
        atol_rms, atol_max, stop_at_first_pass, order, n_restarts, objective, dis_proj_min, dis_proj_max, freeze_by_projectability, projectability_weight, max_failures, max_iter, g_tol,
        show_progress, min_projectability = min_superset_projectability,
    )
    return _selection(tested, setup)
end

# Test the screened candidates `pending`, appending them to `tested`. With
# `order = :dimension`, by dimension, then by decreasing projectability of
# the frozen states; stops localizing after the first dimension with a
# passing candidate (after the first passing candidate with
# `stop_at_first_pass`). With `order = :projectability`, the candidates of
# projectability `min_projectability` or more by dimension, then the others
# by decreasing projectability, up to the first passing candidate or to
# `max_failures` localized candidates that do not pass.
# Returns whether one passed.
function _test_candidates!(
        tested::Vector{BasisCandidate{T}}, sm, projections, pending, setup;
        atol_rms, atol_max, stop_at_first_pass, order, n_restarts, objective, dis_proj_min, dis_proj_max, freeze_by_projectability, projectability_weight, max_failures, max_iter, g_tol,
        show_progress, min_projectability,
    ) where {T}
    order in (:dimension, :projectability) ||
        throw(ArgumentError("order must be :dimension or :projectability, got $(repr(order))"))
    passed_dimension = nothing
    # Among the candidates that hold the frozen states the smallest goes first:
    # above the threshold a higher projectability does not make a pass more
    # likely, and the larger bases cost more. Below it, projectabilities that
    # agree to three digits are a tie, which the smaller basis wins.
    by = order === :dimension ? (c -> (0, n_wannier(c), -c.projectability, 0)) :
        (
            c -> c.projectability >= min_projectability ? (0, n_wannier(c), -c.projectability, 0) :
            (1, 0, -round(c.projectability; digits = 3), n_wannier(c))
        )
    n_failed = 0
    for i in sortperm(pending; by)
        candidate = pending[i]
        stop = order === :projectability ? (!isnothing(passed_dimension) || n_failed >= max_failures) :
            !isnothing(passed_dimension) && (stop_at_first_pass || n_wannier(candidate) > passed_dimension)
        if candidate.status === :not_run && !stop
            # an exception fails this candidate only: the search goes on
            candidate = try
                _evaluate_candidate(
                    sm, projections, candidate, setup; atol_rms, atol_max, n_restarts, objective, dis_proj_min, dis_proj_max, freeze_by_projectability, projectability_weight, max_iter, g_tol,
                )
            catch err
                err isa InterruptException && rethrow()
                @warn "the candidate of $(n_wannier(candidate)) functions ($(candidate.combination)) threw an exception" exception = (err, catch_backtrace())
                _with_status(candidate, :error)
            end
            # an infeasible candidate was not localized, so it is no failure
            candidate.status === :passed ? (passed_dimension = n_wannier(candidate)) :
                candidate.status === :infeasible || (n_failed += 1)
        end
        show_progress && println(candidate)
        push!(tested, candidate)
    end
    return !isnothing(passed_dimension)
end

function select_basis end

"""
    basis_candidates(sm, projections, setting; window, frozen_states = sm.frozen_states,
                     dimension, max_candidates = 20, max_solutions = 1000,
                     columns = eachindex(projections))
        -> (; candidates, combinations, truncated, missing_klabels)

The candidate bases of `dimension` Wannier functions that
[`select_basis`](@ref) tests: every combination of the band representations
the superset `projections` induces that contains the multiplets of
`frozen_states` and fits in the bands of `sm` inside the energy `window`.

The band representations are those of the superset, not those of the space
group: one per orbit of atoms and site irrep that a shell of the species
carries ([`decompose_site_orbitals`](@ref); for spinor bands the site coreps
of its spinor shells, carried by spinor projections or, in a superset of
`|l j m_j⟩` shells, by relativistic orbitals), with its irreps at the maximal
kpoints from [`induced_irreps`](@ref) of the orbitals. A basis takes as many
copies of one as the superset has shells (and copies of the irrep in a
shell) for it. So an atom on a Wyckoff position that is not maximal has its
own band representations, labelled by that position, a position without an
atom has none, and every combination is a set of superset orbitals. A
Wyckoff letter that several orbits of atoms share is labelled with the
species, `4c(Na)`. The combinations of one `dimension` are at most
`max_solutions`, each realized once per choice of the shells of its terms.
`columns` restricts the superset to some of its orbitals.

Returns the orbital lists `candidates`, the label of the band
representation of each in `combinations`, whether more candidates exist
than were returned in `truncated`, and the maximal kpoints the mesh misses
in `missing_klabels`.

Requires `using Crystalline, Spglib` (package extension).
"""
function basis_candidates end

"""
    detached_groups(sm, projections, setting; below, semicore = Int[],
                    min_projectability = 0.9, atol_gap = 0.1,
                    E_ref = nothing) -> Vector{DetachedGroup}

The groups of bands of `sm` below the energy `below` (eV) that can be left
out of a basis search together with the superset orbitals that carry them.
A group qualifies when
1. a gap of at least `atol_gap` separates all its bands from all the bands
   above, so that an energy window leaves it out. The gap is measured on the
   mesh of `sm` and, with `E_ref` (reference bands, one row per band of
   `sm`), on the reference kpoints too,
2. it has as many bands as the shells it holds have orbitals, and the
   [`subspace_projectability`](@ref) of its states onto them is at least
   `min_projectability`, and
3. its irreps at the maximal kpoints are those the shells induce
   ([`irreps_mismatch`](@ref) of [`bloch_irreps`](@ref) and
   [`induced_irreps`](@ref)).

A shell is the orbitals of one radial function and angular momentum on one
orbit of symmetry-equivalent atoms, and a group holds the shells with the
largest part of their weight in its bands, as many as its bands need. The
shells are read off the projections, so that shells of several species that
mix into one dispersive group are found as one group. The third condition makes the group a band
representation of those orbitals alone, so that the bands above lose
nothing. `semicore` lists the superset columns of the shells that may be
removed; a group is marked by `removed` when all its orbitals are among
them.

Requires `using Crystalline, Spglib` (package extension).
"""
function detached_groups end

# What every candidate of one search shares.
function _selection_setup(
        sm::SymmetricModel{T}, projections, kpoints, E_ref;
        target_window, outer_window, frozen_margin, reference_bands,
        min_superset_projectability, atol_degeneracy, columns = 1:n_wannier(sm), projector_overlaps = nothing,
    ) where {T}
    length(projections) == n_wannier(sm) || throw(
        DimensionMismatch("$(length(projections)) projections for a model with $(n_wannier(sm)) Wannier functions"),
    )
    size(E_ref, 2) == length(kpoints) ||
        throw(DimensionMismatch("E_ref has $(size(E_ref, 2)) kpoints, kpoints $(length(kpoints))"))
    length(reference_bands) <= n_bands(sm) || throw(
        DimensionMismatch("reference_bands selects $(length(reference_bands)) bands, the model has $(n_bands(sm))"),
    )
    E = sm.eigenvalues
    (; target, frozen, included) = _selection_states(E, target_window, outer_window, frozen_margin; atol_degeneracy)
    if !isnothing(projector_overlaps)
        size(projector_overlaps) == (n_wannier(sm), n_wannier(sm), n_kpoints(sm)) ||
            throw(DimensionMismatch("atomic overlaps do not match the superset"))
    end
    weights = _column_weights(sm.gauges, projector_overlaps, columns)
    projectability = _multiplet_average(weights, E; atol_degeneracy)
    empty_selection(outcome, message; limiting_kpoint = nothing) = BasisSelection{T}(
        outcome, nothing, BasisCandidate{T}[], nothing, target, frozen, included, DetachedGroup[],
        projectability, limiting_kpoint, Int[], message,
    )

    limiting_kpoint = _band_coverage(E, outer_window[2])
    isnothing(limiting_kpoint) || return empty_selection(
        :insufficient_band_coverage,
        "the highest band at IBZ kpoint $limiting_kpoint is below the top of the outer window, " *
            "$(outer_window[2]) eV: the calculation needs more bands"; limiting_kpoint,
    )
    any(target) || throw(ArgumentError("no state of the model is inside the target window"))
    _check_included_multiplets(included, sm.constraint)
    weakest, at = findmin(i -> frozen[i] ? projectability[i] : T(Inf), CartesianIndices(frozen))
    weakest >= min_superset_projectability || return empty_selection(
        :projector_outside_superset,
        "band $(at[1]) at IBZ kpoint $(at[2]) ($(round(E[at]; digits = 3)) eV) has projectability " *
            "$(round(weakest; digits = 3)) onto the superset, below $min_superset_projectability",
    )

    n_frozen, n_included = vec(count(frozen; dims = 1)), vec(count(included; dims = 1))
    most_frozen, at_frozen = findmax(n_frozen)
    fewest_included, at_included = findmin(n_included)
    most_frozen <= fewest_included || return empty_selection(
        :outer_window_too_narrow,
        "no number of Wannier functions fits: $most_frozen states are frozen at IBZ kpoint $at_frozen, " *
            "but the outer window holds only $fewest_included at IBZ kpoint $at_included; raise its upper edge",
    )

    off_mesh = findall(_off_mesh(kpoints, kgrid(sm)))
    isempty(off_mesh) && throw(ArgumentError("every reference kpoint lies on the mesh of the model"))
    reference = Matrix{T}(E_ref[reference_bands, off_mesh])
    # a reference with fewer bands than the model must still hold every target state
    all(>(target_window[2]), view(reference, size(reference, 1), :)) || length(reference_bands) == n_bands(sm) ||
        throw(ArgumentError("the reference bands end inside the target window: the reference needs more bands"))
    # The interpolated bands start at the lowest included band. The pairing by
    # index needs to know which reference band that is: an open target and
    # the same number of bands below the outer window at every kpoint, in
    # which case those bands leave the reference.
    n_below = vec(count(<(outer_window[1]), E; dims = 1))
    by_index = !isfinite(target_window[1]) && allequal(n_below)
    by_index && (reference = reference[(first(n_below) + 1):end, :])
    score_window = (by_index ? -Inf : max(target_window[1], outer_window[1]), target_window[2])
    return (;
        target, frozen, included, projectability, projector_overlaps,
        kpoints = [Vec3{T}(k) for k in kpoints[off_mesh]], reference,
        target_window = score_window, by_index,
        dimensions = most_frozen:fewest_included,
    )
end

_with_detached(s::BasisSelection{T}, detached) where {T} = isempty(detached) ? s : BasisSelection{T}(
        s.outcome, s.selected, s.candidates, s.smallest_feasible_dimension, s.target_states,
        s.frozen_states, s.included_states, collect(detached), s.superset_projectability,
        s.limiting_kpoint, s.unexplored_dimensions, s.message,
    )

_candidate(orbitals, combination, status, ::Type{T}; feasibility = nothing, projectability = T(NaN)) where {T} =
    BasisCandidate{T}(
    orbitals, combination, status, feasibility, projectability, nothing, nothing, false, :not_run,
    T(NaN), nothing, nothing, T(NaN),
)

# The checks that need no localization: the dimension bounds, the span of
# the superset, the feasibility on the mesh and the projectability.
#
# `check_feasibility = false` leaves the feasibility, by far the costliest of
# them, to `_evaluate_candidate`, which then computes it for the candidates
# that are localized only.
function _screen_candidate(
        sm::SymmetricModel{T}, projections, orbitals, combination, setup; check_feasibility::Bool = true,
    ) where {T}
    length(orbitals) in setup.dimensions || return _candidate(orbitals, combination, :infeasible, T)
    C = try
        _projection_combination(projections, orbitals)
    catch err
        err isa ArgumentError || rethrow()
        return _candidate(orbitals, combination, :outside_superset, T)
    end
    feasibility = check_feasibility ?
        wannier_feasibility(sm, orbitals; frozen_ibz = setup.frozen, included_ibz = setup.included) : nothing
    weights = _projection_weights(sm, setup.projector_overlaps, C)
    projectability = minimum(weights[setup.frozen]; init = one(T))
    status = isnothing(feasibility) || isfeasible(feasibility) ? :not_run : :infeasible
    return _candidate(orbitals, combination, status, T; feasibility, projectability)
end

# The projectability of the states onto one candidate, averaged over each multiplet.
function _candidate_projectability(sm::SymmetricModel, projections, orbitals, S = nothing)
    return _projection_weights(sm, S, _projection_combination(projections, orbitals))
end

function _projection_weights(sm, S, C)
    A = _candidate_projections(sm.gauges, S, C)
    weights = isnothing(S) ? subspace_projectability(A) : total_projectability(A)
    return _multiplet_average(weights, sm.eigenvalues)
end

# The projections `A` (`n_bands × n_orbitals × n_kpoints`) and atomic overlaps
# `S` of a superset with the `bands` of a detached group taken out: the
# projections onto them set to zero and, with overlaps, those of the orbitals
# orthogonalized to the bands,
# ⟨φ_i|(1 - P)|φ_j⟩ = S_ij - Σ_n conj(A_ni) A_nj over the bands n. The
# span of the remaining orbitals is then measured in the remaining bands. In
# the full band space a state above the group would seem to lie outside it:
# an orbital that overlaps the group carries a part of it, which nothing
# cancels once the orbitals of the group are gone.
function _without_bands(A::AbstractArray{<:Number, 3}, S, bands::AbstractUnitRange{<:Integer})
    rest = copy(A)
    rest[bands, :, :] .= 0
    isnothing(S) && return rest, nothing
    S = copy(S)
    for k in axes(S, 3)
        a = view(A, bands, :, k)
        S[:, :, k] .-= a' * a
    end
    return rest, S
end

function _column_weights(A, S, columns)
    a = A[:, columns, :]
    isnothing(S) && return subspace_projectability(a)
    return total_projectability(orthonormalize_projectors(a, S[columns, columns, :]))
end

# The frozen and included states of one candidate: those of the windows,
# refined by the projectability of the states onto the candidate as
# `disentanglement_states` does. A state of the outer window is also frozen
# from `dis_proj_max` on, and stays included only when it is frozen or
# reaches `dis_proj_min`. Whether the refined sets still hold the
# candidate is for the caller to check (`wannier_feasibility`). With
# `freeze_by_projectability` the threshold of the frozen states is the
# smallest projectability of the states the windows freeze.
function _candidate_states(
        sm::SymmetricModel, projections, orbitals, setup, dis_proj_min, dis_proj_max,
        freeze_by_projectability = false,
    )
    freeze_by_projectability && !isnothing(dis_proj_max) &&
        throw(ArgumentError("freeze_by_projectability sets the threshold that dis_proj_max gives: pass one of them"))
    isnothing(dis_proj_min) && isnothing(dis_proj_max) && !freeze_by_projectability &&
        return setup.frozen, setup.included
    weights = _candidate_projectability(sm, projections, orbitals, get(setup, :projector_overlaps, nothing))
    freeze_by_projectability && (dis_proj_max = minimum(weights[setup.frozen]; init = one(eltype(weights))))
    _check_projectability(weights, sm.eigenvalues, dis_proj_min, dis_proj_max)
    frozen = isnothing(dis_proj_max) ? copy(setup.frozen) :
        setup.frozen .| (setup.included .& (weights .>= dis_proj_max))
    included = isnothing(dis_proj_min) ? copy(setup.included) :
        setup.included .& (frozen .| (weights .>= dis_proj_min))
    return frozen, included .| frozen
end

_with_status(c::BasisCandidate{T}, status::Symbol) where {T} = BasisCandidate{T}(
    c.orbitals, c.combination, status, c.feasibility, c.projectability, c.gauges, c.Ω,
    c.converged, c.termination_reason, c.covariance_residual, c.residual, c.residual_max_kpoint, c.hopping_decay,
)

# Localize one screened candidate, interpolate it at the reference kpoints
# and compare with the reference bands.
function _evaluate_candidate(
        sm::SymmetricModel{T}, projections, candidate::BasisCandidate{T}, setup;
        atol_rms, atol_max, n_restarts, objective, dis_proj_min, dis_proj_max, freeze_by_projectability, projectability_weight, max_iter, g_tol,
    ) where {T}
    (; orbitals, combination, projectability) = candidate
    # not screened yet
    feasibility = isnothing(candidate.feasibility) ?
        wannier_feasibility(sm, orbitals; frozen_ibz = setup.frozen, included_ibz = setup.included) :
        candidate.feasibility
    finish(status; U = nothing, Ω = nothing, result = nothing, covariance = T(NaN), residual = nothing, decay = T(NaN)) =
        BasisCandidate{T}(
        orbitals, combination, status, feasibility, projectability,
        status === :passed ? U : nothing, Ω,
        !isnothing(result) && result.converged, isnothing(result) ? :not_run : result.termination_reason,
        covariance, residual,
        isnothing(residual) || residual.max_kpoint == 0 ? nothing : setup.kpoints[residual.max_kpoint],
        decay,
    )
    isfeasible(feasibility) || return finish(:infeasible)
    # a reference kpoint with more target states than functions cannot be matched
    selected = setup.target_window[1] .<= setup.reference .<= setup.target_window[2]
    maximum(count(selected; dims = 1)) <= length(orbitals) || return finish(:missing_target_state)

    frozen, included = _candidate_states(
        sm, projections, orbitals, setup, dis_proj_min, dis_proj_max, freeze_by_projectability,
    )
    # the states the thresholds leave must hold the candidate too: no return to those of the windows
    if frozen != setup.frozen || included != setup.included
        feasibility = wannier_feasibility(sm, orbitals; frozen_ibz = frozen, included_ibz = included)
        isfeasible(feasibility) || return finish(:infeasible)
    end
    model = SymmetricModel(
        sm, projections, orbitals; setup.projector_overlaps, frozen_states = frozen, included_states = included,
    )
    # soft freezing: the free states weigh by their projectability onto the candidate
    isnothing(projectability_weight) || (
        objective = SubspaceWeight(
            objective, _candidate_projectability(sm, projections, orbitals, setup.projector_overlaps) .* (included .& .!frozen),
            T(projectability_weight),
        )
    )
    problem = Problem(model, objective, default_layout(model, objective))
    results = map(0:n_restarts) do seed
        perturbation = seed == 0 ? 0.0 : 1.0e-2
        solve(problem, OptimLBFGS(; show_every = 0, max_iter, g_tol, perturbation, seed = max(seed, 1)))
    end
    converged = filter(r -> r.converged, results)
    result = argmin(r -> r.objective_value, isempty(converged) ? results : converged)
    U = result.solution
    Ω = spread(model, U)
    covariance = T(covariance_residual(U, model))
    # a gauge this far from covariant builds no tight-binding model: the candidate fails, the search goes on
    atol = T(1.0e-6)
    result.converged && covariance <= atol || return finish(:not_converged; U, Ω, result, covariance)

    tb = TightBindingModel(model, U; centers = :target, atol)
    E = interpolate(tb, BandEnergy(), setup.kpoints).band_energy
    residual = band_energy_residual(
        E, setup.reference; window = setup.target_window, block_search = !setup.by_index,
    )
    decay = T(hopping_decay(tb))
    status = residual.rms <= atol_rms && residual.max <= atol_max ? :passed : :mesh_too_coarse
    return finish(status; U, Ω, result, covariance, residual, decay)
end

# The selected candidate: fewest functions, then smallest spread, then
# smallest largest residual, then the order of the list.
function _rank(candidates::AbstractVector{<:BasisCandidate})
    passed = findall(c -> c.status === :passed, candidates)
    isempty(passed) && return nothing
    return argmin(i -> (n_wannier(candidates[i]), candidates[i].Ω.Ω, candidates[i].residual.max, i), passed)
end

# "12 band representations (a; b; c; ...)": a count and the first few labels
function _listing(labels::AbstractVector{<:AbstractString}; shown::Integer = 3)
    unique_labels = unique(labels)
    n = length(unique_labels)
    listed = join(first(unique_labels, shown), "; ") * (n > shown ? "; ..." : "")
    return "$n band representation$(n == 1 ? "" : "s") ($listed)"
end

function _outcome(candidates::AbstractVector{<:BasisCandidate}, unexplored_dimensions)
    has(status) = any(c -> c.status === status, candidates)
    has(:passed) && return :selected
    # an incomplete search cannot say that only a denser mesh helps
    isempty(unexplored_dimensions) && !has(:not_run) || return :budget_exhausted
    has(:mesh_too_coarse) && return :mesh_too_coarse
    !isempty(candidates) && all(c -> c.status === :outside_superset, candidates) &&
        return :projector_outside_superset
    return :no_passing_basis
end

function _selection(
        candidates::Vector{BasisCandidate{T}}, setup; unexplored_dimensions = Int[],
        detached = DetachedGroup[], note::AbstractString = "",
    ) where {T}
    selected = _rank(candidates)
    feasible = [n_wannier(c) for c in candidates if !isnothing(c.feasibility) && isfeasible(c.feasibility)]
    smallest = isempty(feasible) ? nothing : minimum(feasible)
    outcome = _outcome(candidates, unexplored_dimensions)
    # no band representation of the superset fits either: its orbitals do not carry the window
    outcome === :no_passing_basis && isempty(candidates) && (outcome = :projector_outside_superset)
    coarse = [n_wannier(c) for c in candidates if c.status === :mesh_too_coarse]
    message = if outcome === :selected
        n = n_wannier(candidates[selected])
        smaller = sort!(unique(filter(<(n), coarse)))
        "selected a basis of $n Wannier functions" * (
            isempty(smaller) ? "" :
                "; bases of $(join(smaller, ", ")) functions are feasible but the mesh is too coarse for them"
        )
    elseif outcome === :mesh_too_coarse
        "no candidate passes; bases of $(join(sort!(unique(coarse)), ", ")) functions need a denser mesh"
    elseif outcome === :budget_exhausted
        "no candidate passes among those tested; the search did not reach every candidate" *
            (isempty(coarse) ? "" : ", and the mesh is too coarse for the bases of $(join(sort!(unique(coarse)), ", ")) functions")
    elseif outcome === :projector_outside_superset
        isempty(candidates) ?
            "no band representation that the superset orbitals induce holds the frozen states inside the window" :
            "the candidates need orbitals outside the superset"
    else
        "no candidate passes"
    end
    return BasisSelection{T}(
        outcome, selected, candidates, smallest, setup.target, setup.frozen, setup.included,
        collect(DetachedGroup, detached), setup.projectability, nothing,
        collect(Int, unexplored_dimensions), message * note,
    )
end
