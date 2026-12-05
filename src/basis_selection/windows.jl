# The states of a selection: `target` (scored), `frozen` (the target widened
# by `frozen_margin` at its finite edges) and `included` (the outer window),
# each `n_bands × n_kpoints`. A state degenerate with a target or frozen one
# within `atol_degeneracy` joins it, so that no mask cuts a multiplet.
function _selection_states(
        eigenvalues::AbstractMatrix{<:Real},
        target_window::Tuple{Real, Real}, outer_window::Tuple{Real, Real},
        frozen_margin::Real; atol_degeneracy::Real,
    )
    target_window[1] <= target_window[2] ||
        throw(ArgumentError("target_window must be (lo, hi) with lo ≤ hi"))
    frozen_margin >= 0 || throw(ArgumentError("frozen_margin must not be negative"))
    # an open lower edge means every included state below the upper edge
    open_below = !isfinite(target_window[1])
    lo = open_below ? outer_window[1] : target_window[1]
    target_window = (lo, target_window[2])
    frozen_window = (open_below ? lo : lo - frozen_margin, target_window[2] + frozen_margin)
    outer_window[1] <= frozen_window[1] && frozen_window[2] <= outer_window[2] || throw(
        ArgumentError(
            "the outer window $outer_window must contain the target window widened by the " *
                "frozen margin, $frozen_window",
        ),
    )
    states(window) = first(
        disentanglement_states(
            eigenvalues; dis_win_min = outer_window[1], dis_win_max = outer_window[2],
            dis_froz_min = window[1], dis_froz_max = window[2], atol_degeneracy,
        )
    )
    included = BitMatrix(_energy_window(eigenvalues, outer_window[1], outer_window[2]))
    target, frozen = BitMatrix(states(target_window)), BitMatrix(states(frozen_window))
    all(included[frozen]) || throw(
        ArgumentError("the outer window cuts a multiplet of the frozen states: move its edge off the degeneracy"),
    )
    return (; target, frozen, included)
end

# The first kpoint whose highest band lies below `outer_max`, where the outer
# window would hold more bands than the model has; `nothing` when the bands
# cover the window everywhere (or the window is open above).
function _band_coverage(eigenvalues::AbstractMatrix{<:Real}, outer_max::Real)
    isfinite(outer_max) || return nothing
    return findfirst(<=(outer_max), view(eigenvalues, size(eigenvalues, 1), :))
end

# Which of the fractional `kpoints` lie outside the uniform mesh `kgrid`
# (Γ-centered, as every mesh of the package). `atol` is in units of the mesh
# spacing, loose enough for the 6 decimals of a wannier90 `_band.kpt`.
function _off_mesh(kpoints::AbstractVector, kgrid; atol::Real = 1.0e-4)
    return map(kpoints) do k
        x = collect(k) .* collect(kgrid)
        !all(abs.(x .- round.(x)) .< atol)
    end
end
