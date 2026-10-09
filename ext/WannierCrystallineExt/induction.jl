# Band representations induced by numerical induction, without tabulated
# irreps: the spinful (double-group) path, and a cross-check of the spinless
# one.
#
# Everything is built from the exact matrices of full real-harmonic shells on
# a Wyckoff orbit, in the convention of `orbital_reps` (SM Eq. (Dorb)):
# ĝ acts on the orbital (l, m, σ) at site j by the block Δ^l(R_g) ⊗ S_g onto
# the image site j', and on Bloch sums with the phase e^{-ik·R_{j'}} of the
# lattice vector ĝ τ_j = τ_{j'} + R_{j'} (SM Eq. (Dtdef)). S_g is the SU(2)
# matrix of the operation, u(R) or −u(R): its sign choice must be that of the
# little-group matrices d of the bands, since characters of spinful
# representations change sign with it. That choice is the `u` field of the
# `.isym` operations (pw2wannier90 writes find_u(R) and rotates the wave
# functions with it; the Kane-Mele builder uses its `u` for d as well),
# shared by `Isym.orbital_reps` and by the analytic `orbital_reps`. Where two
# sign choices differ by a pattern that is a one-dimensional character, the
# wrong one silently relabels every irrep (irrep ⊗ sign), so no consistency
# check can replace using the right one.
#
# Tier-2 names: `op` an `_Operation`; `shell` a (site, l) block of 2l+1 (×2
# with spin) orbitals; `corep` a site representation closed under time
# reversal; `ebr` an induced band representation with its orbit basis `V`.

"""
An operation of the constraint group in the input setting with its SU(2) matrix.

# Fields
$(FIELDS)
"""
struct _Operation
    """rotation matrix acting on fractional real-space coordinates (ITA `W`)"""
    W::SMatrix{3, 3, Int, 9}

    """fractional translation, `ĝ r = W r + v`"""
    v::V3

    """k-space rotation matrix `Wk = transpose(inv(W))`, `k' = Wk k`"""
    Wk::SMatrix{3, 3, Int, 9}

    """Cartesian rotation"""
    R::M3

    """SU(2) matrix, sign choice of `u` (identity if spinless)"""
    S::SMatrix{2, 2, ComplexF64, 4}
end

"""Operations of `symops` (unitary part) with the SU(2) matrix of their `u` field."""
function _operations(symops::AbstractVector{SymOp}, lattice)
    return [
        _Operation(op.W, V3(op.v), op.Wk, Wannier._cartesian_rotation(op.W, lattice), SMatrix{2, 2, ComplexF64, 4}(op.u))
            for op in symops if !op.time_reversal
    ]
end

"""
The operations of the setting's space group as `SymOp`s whose `u` is
find_u(R), the sign choice pw2wannier90 writes to `.isym` files and uses for d.
"""
function _setting_symops(setting::StandardSetting)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    return map(_symops(_spacegroup(setting.spacegroup_number), P, p)) do op
        R = Wannier._cartesian_rotation(op.W, setting.lattice)
        SymOp(op.comment, op.W, op.v, op.Wk, false, SMatrix{2, 2, ComplexF64, 4}(Wannier._spin_rotation(R)), op.ig, op.ig_inv)
    end
end

# ---------------------------------------------------------------- orbits

"""
Sites of the orbit of `τ0` under `ops` (fractional, in [0, 1)), the index of
an operation carrying `τ0` to each site, and the indices of the site group
of `τ0`.
"""
function _orbit(ops, τ0)
    sites, cosets, stabilizer = V3[], Int[], Int[]
    for (i, op) in enumerate(ops)
        x = op.W * τ0 + op.v
        _isint(x - τ0; atol = 1.0e-5) && push!(stabilizer, i)
        any(s -> _isint(x - s; atol = 1.0e-5), sites) && continue
        push!(sites, V3(mod.(x .+ 1.0e-9, 1) .- 1.0e-9))
        push!(cosets, i)
    end
    return sites, cosets, stabilizer
end

_shell_block(op::_Operation, l, spinful) =
    spinful ? kron(Wannier._block_rotation(l, op.R), op.S) : Matrix{ComplexF64}(Wannier._block_rotation(l, op.R))

"""
Matrix of `op` on the Bloch sums at `k` of the full `l` shell on `sites`
(block `(j', j)` = e^{-2πi k·R} Δ^l ⊗ S for `op` τ_j = τ_{j'} + R).
"""
function _shell_matrix(op::_Operation, sites, l, spinful, k)
    B = _shell_block(op, l, spinful)
    nb = size(B, 1)
    M = zeros(ComplexF64, nb * length(sites), nb * length(sites))
    for (j, τ) in enumerate(sites)
        x = op.W * τ + op.v
        j′ = findfirst(s -> _isint(x - s; atol = 1.0e-5), sites)
        isnothing(j′) && error("operation does not map the orbit onto itself")
        R = round.(x - sites[j′])
        M[((j′ - 1) * nb + 1):(j′ * nb), ((j - 1) * nb + 1):(j * nb)] .= cispi(-2 * dot(k, R)) .* B
    end
    return M
end

# ---------------------------------------------------------------- site coreps

"""
Site representations of the `l` shell at `τ0` that are irreducible under the
site group and closed under time reversal (when `time_reversal`), as
orthonormal column blocks of the shell; one per distinct character.
"""
function _site_coreps(ops, stabilizer, l, spinful, time_reversal, rng)
    Bs = [_shell_block(ops[i], l, spinful) for i in stabilizer]
    J = spinful ? kron(Matrix{ComplexF64}(I, 2l + 1, 2l + 1), Matrix(Wannier._TIME_REVERSAL_SPIN)) :
        Matrix{ComplexF64}(I, 2l + 1, 2l + 1)
    coreps = Tuple{Matrix{ComplexF64}, Vector{ComplexF64}}[]
    for (Q, ρQ) in Wannier._irrep_copies(Bs, rng)
        V0 = Q
        if time_reversal
            # Herring test with (θĥ)² = θ² ĥ² (θ commutes with the spatial
            # operations; θ² = −1 on spinors): +1, the irrep is itself a corep;
            # −1 or 0, it pairs with its time-reversal image (an equivalent or
            # the conjugate irrep) into one corep. Deciding by whether TQ lies
            # in span(Q) would not do: a copy chosen inside a repeated isotypic
            # component need not be invariant even when a corep of type +1 is.
            herring = (spinful ? -1 : 1) * real(sum(tr(ρ * ρ) for ρ in ρQ)) / length(ρQ)
            if herring < 0.5
                TQ = J * conj(Q)
                TQ⊥ = TQ - Q * (Q' * TQ)
                norm(TQ⊥) > 1.0e-6 || error("time reversal maps a site irrep of Herring type $(round(herring)) into itself")
                V0 = Matrix(qr(hcat(Q, TQ⊥)).Q)[:, 1:(2 * size(Q, 2))]
            end
        end
        χ = [tr(V0' * B * V0) for B in Bs]
        any(c -> isapprox(c[2], χ; atol = 1.0e-6), coreps) || push!(coreps, (V0, χ))
    end
    return coreps
end

"""
An induced band representation: the site corep `V0` of the `l` shell at the
site `τ0` of Wyckoff position `wyckoff`, spread over the orbit as the
orthonormal columns `V` of the full-shell Bloch-sum space.

# Fields
$(FIELDS)
"""
struct _InducedRep
    """label of the Wyckoff position"""
    wyckoff::String

    """the site the corep `V0` lives on (fractional)"""
    τ0::V3

    """the orbit of `τ0`, one site per coset (fractional, reduced to
    `[0, 1)`)"""
    sites::Vector{V3}

    """the angular momentum of the shell"""
    l::Int

    """orthonormal columns spanning the band representation in the
    full-shell Bloch-sum space of `sites`"""
    V::Matrix{ComplexF64}

    """characters of the site corep `V0` on the stabilizer of `τ0`, whose
    first entry is its dimension"""
    site_character::Vector{ComplexF64}
end

Base.size(e::_InducedRep) = size(e.V, 2)

function _induce(ops, wyckoff, τ0, l, V0, spinful)
    sites, cosets, stabilizer = _orbit(ops, τ0)
    nb = (2l + 1) * (spinful ? 2 : 1)
    V = zeros(ComplexF64, nb * length(sites), size(V0, 2) * length(sites))
    for (j, c) in enumerate(cosets)
        # ĝ_c maps the site-τ0 block onto the block of site j
        V[((j - 1) * nb + 1):(j * nb), ((j - 1) * size(V0, 2) + 1):(j * size(V0, 2))] .= _shell_block(ops[c], l, spinful) * V0
    end
    χ = [tr(V0' * _shell_block(ops[i], l, spinful) * V0) for i in stabilizer]
    return _InducedRep(wyckoff, τ0, sites, l, V, χ)
end

"""Characters at `k` of the induced representation on the operations `ops[hs]`."""
_induced_characters(e::_InducedRep, ops, hs, spinful, k) =
    [tr(e.V' * _shell_matrix(ops[h], e.sites, e.l, spinful, k) * e.V) for h in hs]

_induced_matrices(e::_InducedRep, ops, hs, spinful, k) =
    [e.V' * _shell_matrix(ops[h], e.sites, e.l, spinful, k) * e.V for h in hs]

# a generic point of a Wyckoff position (free parameters away from special values)
const _GENERIC_PARAMETERS = V3(0.1234, 0.2345, 0.3456)

"""Representative point (input setting) of each maximal Wyckoff position of the setting's group."""
function _maximal_positions(setting::StandardSetting)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    brs = calc_bandreps(setting.spacegroup_number, Val(3); timereversal = true)
    positions = Tuple{String, V3, Int}[]
    for b in brs
        wp = Crystalline.position(group(b.siteir))
        label = _wyckoff_label(wp)
        any(x -> x[1] == label, positions) && continue
        x = V3(parent(wp).cnst) + M3(parent(wp).free) * _GENERIC_PARAMETERS
        push!(positions, (label, P \ (x - p), round(Int, multiplicity(wp) * abs(det(P)))))
    end
    return positions
end

"""
Elementary band representations of the constraint group: every distinct site
corep of the s, p, d and f shells (spinor shells when `spinful`) at every
maximal Wyckoff position, lowest `l` first.
"""
function _elementary_representations(setting, ops, spinful, time_reversal; max_l = 3)
    ebrs = _InducedRep[]
    for (wyckoff, τ0, n_sites) in _maximal_positions(setting)
        reps = _site_representations(ops, wyckoff, τ0, spinful, time_reversal; max_l)
        length(first(reps).sites) == n_sites ||
            error("the orbit of $wyckoff has $(length(first(reps).sites)) sites under the constraint group, expected $n_sites")
        append!(ebrs, reps)
    end
    return ebrs
end

"""
The distinct site coreps of the s to f shells (spinor shells when `spinful`)
at the site `τ0` (fractional, input setting) of Wyckoff position `wyckoff`,
each induced to a band representation, lowest `l` first. The random draws
that split a shell are seeded per site, so the list and the letters of
`_corep_labels` do not depend on which other sites are computed.
"""
function _site_representations(ops, wyckoff, τ0, spinful, time_reversal; max_l = 3)
    rng = Random.MersenneTwister(20260923)
    _, _, stabilizer = _orbit(ops, τ0)
    reps, characters = _InducedRep[], Vector{ComplexF64}[]
    for l in 0:max_l, (V0, χ) in _site_coreps(ops, stabilizer, l, spinful, time_reversal, rng)
        any(c -> isapprox(c, χ; atol = 1.0e-6), characters) && continue
        push!(characters, χ)
        push!(reps, _induce(ops, wyckoff, τ0, l, V0, spinful))
    end
    return reps
end

# ---------------------------------------------------------------- irreducible basis at k

"""
The irreducible characters, on `ops[hs]` at `k`, of the little-group irreps
contained in the representations `ebrs`, in order of first appearance, and
their labels `"$(klabel)[d<letter>]"` (provisional, not BCS).
"""
function _irreducible_basis(ebrs, ops, hs, spinful, k, klabel; time_reversal = true)
    rng = Random.MersenneTwister(20260924)
    basis = Tuple{Vector{ComplexF64}, Int, Int, Int}[]    # (χ, dim, first ebr, Wigner η)
    for (e, ebr) in enumerate(ebrs)
        for (Q, ρQ) in Wannier._irrep_copies(_induced_matrices(ebr, ops, hs, spinful, k), rng)
            χ = [tr(ρ) for ρ in ρQ]
            any(b -> isapprox(b[1], χ; atol = 1.0e-6), basis) || push!(basis, (χ, size(Q, 2), e, _wigner_type(ρQ, spinful)))
        end
    end
    counts = Dict{Int, Int}()
    labels = map(basis) do (_, dim, _, _)
        counts[dim] = get(counts, dim, 0) + 1
        "$(klabel)[$(dim)$('a' + counts[dim] - 1)]"
    end
    characters = [b[1] for b in basis]
    # at a time-reversal-invariant kpoint (k ≡ −k) the coreps follow Wigner's
    # test η: a type-(c) pair of complex-conjugate irreps is one corep (label
    # `X[1a]X[1b]`, like the BCS `¹E²E`), and a type-(b) irrep is doubled
    # (`X[1a]X[1a]`, the Kramers pair of a real irrep when Θ² = −1); bands
    # and band representations always contain the whole corep
    if time_reversal && _isint(2 .* k)
        merged, merged_labels, used = Vector{ComplexF64}[], String[], falses(length(characters))
        for a in eachindex(characters)
            used[a] && continue
            partner = findfirst(b -> b != a && !used[b] && isapprox(characters[b], conj.(characters[a]); atol = 1.0e-6), eachindex(characters))
            if !isnothing(partner)
                used[partner] = true
                push!(merged, characters[a] .+ characters[partner]); push!(merged_labels, labels[a] * labels[partner])
            elseif basis[a][4] == -1
                push!(merged, 2 .* characters[a]); push!(merged_labels, labels[a] * labels[a])
            else
                push!(merged, characters[a]); push!(merged_labels, labels[a])
            end
            used[a] = true
        end
        characters, labels = merged, merged_labels
    end
    return characters, labels
end

"""
Wigner's test of the irrep `ρ` of the unitary little group of a
time-reversal-invariant kpoint under Θ with Θ² = ∓1 (spinful / spinless):
`η = Θ² ⋅ (1/|G|) Σ_h tr(ρ(h)²)`, which is `1` for a corep of type (a)
(the irrep alone), `-1` for type (b) (the irrep doubled), `0` for type (c)
(paired with its complex conjugate). Θ commutes with every `ρ(h)` (real
orbital rotations ⊗ SU(2) matrices, real phases at k ≡ −k), so
`(Θh)² = Θ² h²`.
"""
function _wigner_type(ρ, spinful)
    η = (spinful ? -1 : 1) * real(sum(tr(m * m) for m in ρ)) / length(ρ)
    abs(η - round(η)) < 1.0e-3 && -1 <= round(Int, η) <= 1 ||
        error("Wigner's test gave η = $η, not 0 or ±1; check the little-group matrices")
    return round(Int, η)
end

"""
Multiplicities of the irreducible characters `basis` in the character `χ`;
throws when `χ` is not a non-negative integer combination of them.
"""
function _basis_multiplicities(basis, labels, χ, context)
    out = Pair{String, Int}[]
    residual = copy(χ)
    for (b, label) in zip(basis, labels)
        m = dot(b, χ) / sum(abs2, b)
        (abs(m - round(real(m))) < 1.0e-3 && real(m) > -1.0e-3) || throw(
            ArgumentError("$context: the multiplicity of $label is $(round(m; digits = 4)), not a non-negative integer"),
        )
        n = round(Int, real(m))
        residual .-= n .* b
        n > 0 && push!(out, label => n)
    end
    norm(residual) < 1.0e-4 * max(1, norm(χ)) || throw(
        ArgumentError(
            "$context: the representation contains irreps that no elementary band representation " *
                "contains; for spinful data this signals an SU(2) sign choice different from that of the " *
                "little-group matrices (the `u` field of the operations)",
        ),
    )
    return out
end

"""Indices of `ops` in the little group of `k` (unitary part)."""
_littlegroup(ops, k) = [i for (i, op) in enumerate(ops) if _isint(op.Wk * k - k)]

# physical character of an explicit list of (spinor) orbitals:
# Σ_{j: h τ_j = τ_j + R_j} e^{-2πi k·R_j} ⟨w_j | ĥ w_j⟩
function _orbital_list_character(orbitals, op::_Operation, k)
    χ = zero(ComplexF64)
    for o in orbitals
        τ = V3(o.center)
        R = op.W * τ + op.v - τ
        _isint(R; atol = 1.0e-4) || continue   # `.nnkp` centers carry 5 decimals
        # ⟨w|ĝ w⟩: Σ_l aᵀ Δ^l a for a scalar orbital, Σ_l tr(c† Δ^l c Sᵀ) for
        # the coefficient matrices c[mr, σ] of a spinor one (`_spinor_coefficients`)
        value = if o isa HydrogenOrbital
            a = Wannier._orbital_coefficients(o.l, o.m, Wannier._local_axes(o.zaxis, o.xaxis))
            sum(dot(c, Wannier._block_rotation(l, op.R), c) for (l, c) in a)
        else
            sum(dot(c, Wannier._block_rotation(l, op.R), c * transpose(op.S)) for (l, c) in Wannier._spinor_coefficients(o))
        end
        χ += cispi(-2 * dot(k, round.(R))) * value
    end
    return χ
end

"""
Carry characters from the star member `k` of the canonical kpoint `k0` back
to `k0`. With ĝ ∈ `ops` taking `k0` to `k` (or to `−k`, through time
reversal, when no unitary operation does), each ĥ₀ of the little group
`ops[hs0]` of `k0` maps to ĝ ĥ₀ ĝ⁻¹ = σ t_R ĝ_c with ĝ_c ∈ `ops`, σ = ±1 the
sign relating the SU(2) product to the stored matrix of ĝ_c, and R a lattice
vector, so that χ_{k0}(ĥ₀) = σ e^{-2πi k·R} χ_k(ĝ_c) (complex conjugated
through time reversal). Returns `χk -> χ0`, where `χk(c)` is the character
of `ops[c]` at `k`.
"""
function _star_transport(ops, k0, k, hs0, time_reversal)
    gi = findfirst(o -> _isint(o.Wk * k0 - k), ops)
    via_tr = isnothing(gi)
    if via_tr
        time_reversal || error("the IBZ kpoint $k is not in the star of $k0")
        gi = findfirst(o -> _isint(-(o.Wk * k0) - k), ops)
        isnothing(gi) && error("the IBZ kpoint $k is not in the star of $k0 even with time reversal")
    end
    g = ops[gi]
    Winv = SMatrix{3, 3, Int, 9}(round.(Int, inv(g.W)))
    conjugates = map(hs0) do h
        oh = ops[h]
        W = g.W * oh.W * Winv
        v = g.W * oh.v + g.v - W * g.v
        c = findfirst(o -> o.W == W && _isint(o.v - v), ops)
        isnothing(c) && error("the conjugate of an operation is not in the group")
        σ = real(tr(g.S * oh.S * g.S' * ops[c].S')) / 2
        isapprox(abs(σ), 1; atol = 1.0e-6) || error("SU(2) product is not ± the stored matrix")
        (c, round(Int, σ), round.(v - ops[c].v))
    end
    return function (χk)
        χ0 = [σ * cispi(-2 * dot(k, R)) * χk(c) for (c, σ, R) in conjugates]
        return via_tr ? conj.(χ0) : χ0
    end
end
