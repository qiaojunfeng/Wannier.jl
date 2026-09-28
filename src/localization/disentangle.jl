using LinearAlgebra
using Optim: Optim

"""
    disentanglement_states(eigenvalues, projectability = nothing;
        dis_win_min = -Inf, dis_win_max = Inf, dis_froz_min = -Inf, dis_froz_max = nothing,
        dis_proj_min = nothing, dis_proj_max = nothing, atol_degeneracy = nothing,
        frozen_states = nothing) -> (frozen_states, included_states)

Select the frozen and included states of disentanglement, as `wannier90.x`
does; the keywords are the Wannier90 parameters of the same name.

The included states lie inside the outer window `dis_win_min`/`dis_win_max`,
the frozen states inside the inner window `dis_froz_min`/`dis_froz_max` (none
without `dis_froz_max`). Projectability refines both, each threshold on its
own: with `dis_proj_max`, a state of the outer window is frozen when its
projectability is at least `dis_proj_max` or it lies in the inner window; with
`dis_proj_min`, a state of the outer window is included only when it is frozen
or its projectability is at least `dis_proj_min`, so states can be excluded in
the middle of a band manifold.

`projectability` is the `n_bands × n_kpoints` total projectability
``\\sum_n |A_{mn\\mathbf{k}}|^2``, e.g. [`total_projectability`](@ref) of the raw
projections; it is only read with a `dis_proj_*` threshold. A given
`frozen_states` mask replaces the frozen selection. With `atol_degeneracy`, a
frozen state freezes every state degenerate with it within `atol_degeneracy`,
so the frozen set never splits a degenerate group.

`eigenvalues` must be sorted at each kpoint.
"""
function disentanglement_states(
        eigenvalues::AbstractMatrix, projectability = nothing;
        dis_win_min::Real = -Inf, dis_win_max::Real = Inf,
        dis_froz_min::Real = -Inf, dis_froz_max::Union{Nothing, Real} = nothing,
        dis_proj_min::Union{Nothing, Real} = nothing,
        dis_proj_max::Union{Nothing, Real} = nothing,
        atol_degeneracy::Union{Nothing, Real} = nothing,
        frozen_states::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    )
    window = _energy_window(eigenvalues, dis_win_min, dis_win_max)
    frozen_energy = if isnothing(dis_froz_max)
        falses(size(eigenvalues))
    else
        _energy_window(eigenvalues, dis_froz_min, dis_froz_max)
    end
    if !isnothing(dis_proj_min) || !isnothing(dis_proj_max)
        _check_projectability(projectability, eigenvalues, dis_proj_min, dis_proj_max)
    end

    frozen = if !isnothing(frozen_states)
        size(frozen_states) == size(eigenvalues) ||
            throw(DimensionMismatch("frozen_states and eigenvalues have different sizes"))
        BitMatrix(frozen_states)
    elseif isnothing(dis_proj_max)
        frozen_energy
    else
        window .& ((projectability .>= dis_proj_max) .| frozen_energy)
    end
    isnothing(atol_degeneracy) || _freeze_degenerate!(frozen, eigenvalues, atol_degeneracy)

    included = if isnothing(dis_proj_min)
        window
    else
        window .& (frozen .| (projectability .>= dis_proj_min))
    end
    return BitMatrix(frozen), BitMatrix(included)
end

_energy_window(eigenvalues, emin, emax) = BitMatrix((eigenvalues .>= emin) .& (eigenvalues .<= emax))

function _check_projectability(projectability, eigenvalues, dis_proj_min, dis_proj_max)
    for p in (dis_proj_min, dis_proj_max)
        isnothing(p) || 0 <= p <= 1 ||
            throw(ArgumentError("projectability thresholds must lie in [0, 1], got $p"))
    end
    isnothing(dis_proj_min) || isnothing(dis_proj_max) || dis_proj_min <= dis_proj_max ||
        throw(ArgumentError("need dis_proj_min ≤ dis_proj_max, got $dis_proj_min, $dis_proj_max"))
    isnothing(projectability) &&
        throw(ArgumentError("a dis_proj_* threshold needs the projectability of the states"))
    size(projectability) == size(eigenvalues) ||
        throw(DimensionMismatch("projectability and eigenvalues have different sizes"))
    # as Wannier90, which needs normalized projections, e.g. pseudo-atomic ones
    all(p -> -1.0e-6 <= p <= 1 + 1.0e-6, projectability) || throw(
        ArgumentError(
            "projectability outside [0, 1] (range $(extrema(projectability))): " *
                "projectability selection needs normalized projections",
        ),
    )
    return
end

# Extend `frozen` to whole degenerate groups: at each kpoint the sorted
# eigenvalues split into groups whose consecutive gaps are below `atol`, and a
# group with one frozen state is frozen entirely.
function _freeze_degenerate!(frozen::AbstractMatrix{Bool}, eigenvalues::AbstractMatrix, atol::Real)
    atol > 0 || throw(ArgumentError("atol_degeneracy must be positive, got $atol"))
    nbands = size(eigenvalues, 1)
    for ik in axes(eigenvalues, 2)
        first_band = 1
        for ib in 1:nbands
            ib < nbands && eigenvalues[ib + 1, ik] - eigenvalues[ib, ik] < atol && continue
            group = first_band:ib
            any(view(frozen, group, ik)) && (frozen[group, ik] .= true)
            first_band = ib + 1
        end
    end
    return frozen
end

"""
    check_frozen_states(frozen_states, n_wann)

Sanity check that the number of frozen bands at each kpoint <= `n_wann`.

# Arguments
- `frozen_states`: the `BitMatrix` of frozen bands, `n_bands × n_kpoints`
- `n_wann`: the number of wannier functions
"""
function check_frozen_states(frozen_states::AbstractMatrix{Bool}, n_wann::Int)
    nbands, n_kpts = size(frozen_states)
    n_wann > nbands && error("n_wann > nbands")

    for ik in 1:n_kpts
        if count(view(frozen_states, :, ik)) > n_wann
            error("Too many frozen bands")
        end
    end
    return
end

"""
    check_included_states(included_states, frozen_states, n_wann)

Sanity check that the included states contain every frozen state, and that at
least `n_wann` states are included at each kpoint.

# Arguments
- `included_states`: the `BitMatrix` of included states, `n_bands × n_kpoints`
- `frozen_states`: the `BitMatrix` of frozen states, `n_bands × n_kpoints`
- `n_wann`: the number of wannier functions
"""
function check_included_states(
        included_states::AbstractMatrix{Bool}, frozen_states::AbstractMatrix{Bool},
        n_wann::Integer,
    )
    size(included_states) == size(frozen_states) || throw(
        DimensionMismatch(
            "included_states has size $(size(included_states)), " *
                "frozen_states $(size(frozen_states))",
        ),
    )
    for ik in axes(included_states, 2)
        included = view(included_states, :, ik)
        frozen = view(frozen_states, :, ik)
        all(included .| .!frozen) || throw(
            ArgumentError("kpoint $ik has frozen states that are not included")
        )
        count(included) >= n_wann || throw(
            ArgumentError(
                "kpoint $ik includes $(count(included)) states, fewer than the " *
                    "$n_wann Wannier functions",
            ),
        )
    end
    return
end

"""
    set_disentanglement_states!(model; kwargs...)

Select the frozen and included states of `model` with
[`disentanglement_states`](@ref), measuring the projectability on
`model.gauges`, check them, and store both masks. Both masks are set from the
given parameters; to change one only, pass the other through, e.g.
`set_disentanglement_states!(model; dis_win_max = 8.0, frozen_states = model.frozen_states)`.
Nothing is stored when a check fails. On an isolated manifold every state
stays frozen, as in the [`Model`](@ref) constructor.
"""
function set_disentanglement_states!(model::Model; kwargs...)
    frozen, included = disentanglement_states(
        model.eigenvalues, total_projectability(model.gauges); kwargs...
    )
    nw = n_wannier(model)
    check_frozen_states(frozen, nw)
    check_included_states(included, frozen, nw)
    # as the Model constructor: every state of an isolated manifold is frozen
    isisolated(model) && fill!(frozen, true)
    model.frozen_states .= frozen
    model.included_states .= included
    return model
end

"""
    orthonormalize_frozen(U, frozen)

Normalize and freeze a block of a matrix.

Conditions:
- Block form:  `U = vcat(Uf, Ur)`
- Semiunitary
  - `U' * U = I`
  - `Uf' * Uf + Ur' * Ur = I`
- Frozen:      `Uf * Uf' = I`
- Also:        `Uf * Ur' = 0`

Strategy:
1. orthogonalize `Uf`
2. project `Uf` out of `Ur`
3. orthogonalize the range of `Ur`

# Arguments
- `U`: the matrix to be orthonormalized and frozen
- `frozen`: the `BitVector` specifying which bands are frozen
"""
function orthonormalize_frozen(U::AbstractMatrix{T}, frozen::AbstractVector{Bool}) where {T <: Complex}
    nbands, nwann = size(U)
    non_frozen = .!frozen

    # Make sure Uf can fully represent frozen bands.
    # Uf = <ψ|g>, where |ψ> is Bloch wfcs, |g> is the guiding functions.
    # We do a Lowdin orthonormalization on Uf so that Uf * Uf' = I,
    # i.e. <ψ|g'><g'|ψ> = I -> |g'>s span the frozen |ψ>s.
    Uf = U[frozen, :]
    Uf = lowdin_orthonormalize(Uf)
    # every state frozen (an isolated manifold): Uf is already the whole gauge
    any(non_frozen) || return Uf

    # Remove Uf out of Ur, i.e. do not destroy frozen space
    # The projector of the frozen states represented on the |g> basis is
    #     |ψf><ψf| = |g><g|ψf><ψf|g><g| = |g> Uf' * Uf <g|
    # The projector of the non-frozen states on GF basis is
    #     |ψr><ψr| = |g><g|ψr><ψr|g><g| = |g> Ur' * Ur <g|
    # The space |ψr><ψr| should not destroy the frozen space |ψf><ψf|.
    # To achieve this, we remove |ψf><ψf| components out of |ψr><ψr|
    #     |ψr> -= |ψf><ψf|ψr>
    # =>  |g><g|ψr> -= |g><g|ψf><ψf|g><g|ψr>
    # =>  Ur' -= Uf' * Uf * Ur'
    Ur = U[non_frozen, :]
    Ur -= Ur * Uf' * Uf

    # alternative method, maybe more stable but slower
    # M = Ur' * Ur
    # S, U = eig(Hermitian(M))
    # S = real(S)
    # @assert !any(x -> 1e-11 <= x <= 1e-9, S)
    # @assert count(x -> x > 1e-10, S) == size(A,2) - nfrozen
    # Sm12 = map(x-> x < 1e-10 ? 0. : 1/sqrt(x), S)
    # Ur = Ur*(U*diagm(Sm12)*U')

    # Renormalize the range of Ur
    # The remaining Wannier function (WF) |wr> = |ψ> Ur,
    # after removal of Uf, we need to renormalize so the |wr> are orthonormal.
    # I = <wr|wr> = Ur' <ψ|ψ> Ur  =>  Ur' * Ur = I
    # Use Lowdin normalization but needs to limit the number of independent vectors.
    A, S, B = svd(Ur)
    atol = 1.0e-10
    @assert count(x -> x > atol, S) == nwann - count(frozen) "S = $S"
    S[S .> atol] .= 1
    S[S .< atol] .= 0
    Ur = A * Diagonal(S) * B'

    V = similar(U)
    V[frozen, :] .= Uf
    V[non_frozen, :] .= Ur

    # Semiunitary
    @assert isapprox(V' * V, I; atol)
    # Frozen
    @assert isapprox(V[frozen, :] * V[frozen, :]', I; atol)
    # Independent
    @assert norm(Uf * Ur') < atol

    return V
end
