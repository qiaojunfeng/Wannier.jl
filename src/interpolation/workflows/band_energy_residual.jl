export band_energy_residual, BandEnergyResidual

# Comparison of interpolated band energies `E` (`n_wann × n_kpoints`) with
# reference band energies `E_ref` (`n_bands × n_kpoints`, typically DFT) on the
# same kpoints. The reference selects the states to compare; each selected
# state is paired with one band of `E`, by index (row `i` of `E` with the
# `i`-th row of `bands`) or, for a selection in the middle of the spectrum,
# by the contiguous block of `E` of least squared difference. With `kBT > 0` the
# weights are those of the band distance η of Vitale et al., npj Comput.
# Mater. 6, 66 (2020): `f̃ = √(f_ref f)` with `f` the Fermi--Dirac occupation
# at the upper window edge.

"""
Result of [`band_energy_residual`](@ref): weighted statistics of the
differences `ΔE = E - E_ref` over the compared states, in the unit of the
energies (eV).

# Fields
$(FIELDS)
"""
struct BandEnergyResidual{T <: Real}
    """weighted root-mean-square of `ΔE`; with `kBT > 0`, the band distance
    ``η`` of Vitale et al. (2020)"""
    rms::T

    """largest weighted `|ΔE|`; with `kBT > 0`, the ``η^\\mathrm{max}`` of
    Vitale et al. (2020)"""
    max::T

    """weighted mean of the signed `ΔE`: a rigid shift of the bands shows as
    `rms ≈ abs(mean)`"""
    mean::T

    """total weight of the compared states: their number for a hard window"""
    weight::T

    """the kpoint (column of `E`) of the largest weighted `|ΔE|`, 0 when
    every compared state is reproduced exactly"""
    max_kpoint::Int

    """per kpoint, the row of `E` paired with the first compared reference
    state, 0 where no state is compared; constant for a pairing by index,
    and along a path it should not jump for a block search"""
    first_band::Vector{Int}
end

"""
    band_energy_residual(E, E_ref; bands = axes(E_ref, 1), window = (-Inf, Inf),
                         kBT = 0, block_search = false) -> BandEnergyResidual

How well the interpolated band energies `E` (`n_wann × n_kpoints`, for
example the `band_energy` of [`interpolate`](@ref)) reproduce the reference
band energies `E_ref` (`n_bands × n_kpoints`, for example DFT bands) on the
same kpoints. Both must be sorted at every kpoint, up to round-off. The
reference selects the states: its rows `bands` with energies inside
`window = (lo, hi)`, inclusive. Each one is paired with one band of `E`:

- by index (default): row `i` of `E` with row `bands[i]` of `E_ref`. Use it
  whenever the lowest band of `E` belongs to the lowest of `bands`: an
  isolated manifold (`bands` the rows of its DFT bands), or a frozen window
  that starts at the lowest band of the Wannierization (`bands` the rows
  above the excluded bands, `window = (-Inf, dis_froz_max)`). A selected
  state beyond the last band of `E` is an error.
- by block (`block_search = true`): the selected states of each kpoint, which
  are contiguous in energy, with the contiguous block of bands of `E` whose
  summed `ΔE²` is least: the order-preserving least-squares matching,
  restricted to contiguous blocks. Only for a window in the middle of the spectrum,
  where it is not known which band of `E` is the lowest one inside; a missed
  or spurious band inside the window is charged, but a shift comparable to
  the band spacing can be partly absorbed by pairing with the next block, so
  check that `first_band` does not jump.

With `kBT > 0` the upper edge of the window is smeared: a state is weighted
by `√(f(E_ref) f(E))`, with `f` the Fermi--Dirac occupation at `hi` and
temperature `kBT`, and `rms` and `max` are the band distances ``η_{hi}`` and
``η^\\mathrm{max}_{hi}`` of Vitale et al., npj Comput. Mater. 6, 66 (2020).
The weights then also charge bands of `E` that drop below `hi` without a
reference state there. It needs the pairing by index. The ``μ`` and ``σ``
of the paper are `hi` and `kBT`: `window = (-Inf, εF + 2), kBT = 0.1` is
their ``η_{2}`` for a Fermi energy `εF`, with `bands` starting above the
excluded bands.

The residual is 0 exactly when every compared state is reproduced.
"""
function band_energy_residual(
        E::AbstractMatrix{<:Real},
        E_ref::AbstractMatrix{<:Real};
        bands::AbstractUnitRange{<:Integer} = axes(E_ref, 1),
        window::Tuple{Real, Real} = (-Inf, Inf),
        kBT::Real = 0,
        block_search::Bool = false,
    )
    kBT >= 0 || throw(ArgumentError("kBT must not be negative"))
    block_search && kBT > 0 &&
        throw(ArgumentError("smeared weights need the pairing by index, not block_search"))
    lo, hi = window
    lo <= hi || throw(ArgumentError("window must be (lo, hi) with lo ≤ hi"))
    reference = view(E_ref, bands, :)
    selected = lo .<= reference .<= hi
    weight = if kBT > 0
        f(ε) = occupation((ε - hi) / kBT, FermiDiracSmearing())
        (ε, ε_ref, _) -> (ε_ref >= lo) * sqrt(f(ε_ref) * f(ε))
    else
        (_, _, inside) -> inside
    end
    residual = _band_energy_residual(E, reference, selected, weight, block_search ? :block : :index)
    iszero(residual.weight) && throw(ArgumentError("no reference state is inside the window"))
    return residual
end

# `selected` marks the reference states inside the hard window
# (`size(reference)`), `weight(ε, ε_ref, inside)` weighs a pair whose
# reference state is `inside` it, and `pairing` is `:index`, `:block`, or
# `:auto`: by index where the selection of a kpoint starts at the lowest
# reference band, by block elsewhere.
function _band_energy_residual(
        E::AbstractMatrix{<:Real}, reference::AbstractMatrix{<:Real},
        selected::AbstractMatrix{Bool}, weight, pairing::Symbol,
    )
    size(E, 2) == size(reference, 2) ||
        throw(DimensionMismatch("E and E_ref must have the same number of kpoints"))
    size(selected) == size(reference) ||
        throw(DimensionMismatch("the selection must have the size of the reference"))
    # degenerate DFT eigenvalues can come out inverted by round-off
    sorted(A) = all(>=(-1.0e-8), diff(A; dims = 1))
    sorted(E) && sorted(reference) ||
        throw(ArgumentError("band energies must be sorted at every kpoint"))
    T = float(promote_type(eltype(E), eltype(reference)))
    total, Σ, Σ2, largest = zero(T), zero(T), zero(T), zero(T)
    first_band = zeros(Int, size(E, 2))
    max_kpoint = 0
    n_wann = size(E, 1)
    for ik in axes(E, 2)
        rows = findall(view(selected, :, ik))
        isempty(rows) && pairing != :index && continue
        by_block = pairing == :block || (pairing == :auto && first(rows) != 1)
        if by_block
            m = length(rows)
            last(rows) - first(rows) + 1 == m ||
                throw(ArgumentError("the selected reference states at kpoint $ik are not contiguous"))
            m <= n_wann ||
                throw(ArgumentError("$m reference states at kpoint $ik, but only $n_wann bands to pair them with"))
            r = view(reference, rows, ik)
            j = argmin(j -> sum(abs2, view(E, j:(j + m - 1), ik) .- r), 1:(n_wann - m + 1))
            pairs = zip(j:(j + m - 1), rows)
        else
            n = min(n_wann, size(reference, 1))
            any(view(selected, (n + 1):size(reference, 1), ik)) &&
                throw(ArgumentError("a selected reference state at kpoint $ik has no band to pair with: E has $n_wann bands"))
            pairs = zip(1:n, 1:n)
        end
        for (i, ir) in pairs
            w = T(weight(E[i, ik], reference[ir, ik], selected[ir, ik]))
            iszero(w) && continue
            first_band[ik] == 0 && (first_band[ik] = i)
            ΔE = E[i, ik] - reference[ir, ik]
            total += w
            Σ += w * ΔE
            Σ2 += w * ΔE^2
            if w * abs(ΔE) > largest
                largest = w * abs(ΔE)
                max_kpoint = ik
            end
        end
    end
    return BandEnergyResidual{T}(sqrt(Σ2 / total), largest, Σ / total, total, max_kpoint, first_band)
end
