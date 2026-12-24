export KaneMele

# Analytic Kane–Mele model on the tight-binding builders: a DFT-free,
# symmetry-reduced example of the SAWF pipeline (constructive
# band-representation tests of the SAWF paper) and a regression fixture.
#
# Eq. (1) of Kane and Mele, Phys. Rev. Lett. 95, 226801 (2005), without the
# Rashba term λ_R:
# H = t Σ_<ij> c†_i c_j + i λ_SO Σ_<<ij>> ν_ij c†_i s_z c_j + λ_v Σ_i ξ_i c†_i c_i,
# ξ = +1 on A, −1 on B. Lattice a₁ = a(1,0,0), a₂ = a(−1/2, √3/2, 0), a₃ = (0,0,c)
# (vacuum axis); A at (1/3, 2/3, 0), B at (2/3, 1/3, 0); basis A↑, A↓, B↑, B↓.
# Point operations about the hexagon center (0,0,0). Topological (Z₂) for
# |λ_v| < 3√3 λ_SO. Since ξ_A = +1 the trivial phase has B-like occupied bands.
#
# Bridge: the fields of `KaneMele` are `hopping` = t, `spin_orbit` = λ_SO,
# `sublattice_potential` = λ_v, `lattice_constant` = a and `vacuum` = c; the
# kernels below bind these short names.

"""
    KaneMele(; hopping = 1.0, spin_orbit = 0.06, sublattice_potential = 0.5,
             lattice_constant = 1.0, vacuum = 30.0)

Parameters of the Kane–Mele honeycomb model with a staggered sublattice
potential, `H = t Σ c†c + i λ_SO Σ ν c† s_z c + λ_v Σ ξ c†c` (`ξ = +1` on A,
`−1` on B), with `t = hopping`, `λ_SO = spin_orbit` and
`λ_v = sublattice_potential` as in Eq. (1) of Kane and Mele, Phys. Rev.
Lett. 95, 226801 (2005) without the Rashba term, embedded in a 3D cell
with a vacuum axis of length `vacuum`. Topological (Z₂) for `|λ_v| < 3√3 λ_SO`.
`TightBindingModel(km)` builds its R-space Hamiltonian,
[`SymmetricModel(::KaneMele, ::Integer)`](@ref) the symmetry-reduced
localization input.

# Fields
$(FIELDS)
"""
struct KaneMele{T <: Real}
    """nearest-neighbor hopping `t`"""
    hopping::T

    """intrinsic spin-orbit coupling `λ_SO` of the next-nearest-neighbor
    hopping `i λ_SO ν c† s_z c`"""
    spin_orbit::T

    """staggered sublattice potential `λ_v`, `+λ_v` on A and `−λ_v` on B"""
    sublattice_potential::T

    """in-plane lattice constant `a`: `a₁ = a(1, 0, 0)`, `a₂ = a(−1/2, √3/2, 0)`"""
    lattice_constant::T

    """length `c` of the vacuum axis `a₃ = (0, 0, c)`"""
    vacuum::T
end
KaneMele(; hopping = 1.0, spin_orbit = 0.06, sublattice_potential = 0.5, lattice_constant = 1.0, vacuum = 30.0) =
    KaneMele(promote(float.((hopping, spin_orbit, sublattice_potential, lattice_constant, vacuum))...)...)

const KM_SITES = (Vec3(1 / 3, 2 / 3, 0.0), Vec3(2 / 3, 1 / 3, 0.0))
const KM_XI = (1, -1)

function km_lattice(km::KaneMele)
    a, c = km.lattice_constant, km.vacuum
    return Mat3([a -a / 2 0; 0 a * sqrt(3) / 2 0; 0 0 c])
end
km_centers() = [KM_SITES[1], KM_SITES[1], KM_SITES[2], KM_SITES[2]]

"""Hopping table `H(R)[α-block, β-block] = ⟨0α|H|Rβ⟩` (2×2 spin blocks)."""
function km_hoppings(km::KaneMele)
    t, λ_SO, λ_v, a = km.hopping, km.spin_orbit, km.sublattice_potential, km.lattice_constant
    lat = km_lattice(km)
    cart(α, R) = lat * (KM_SITES[α] + R)
    dnn = a / sqrt(3)
    id2 = SMatrix{2, 2, ComplexF64}(I)
    sz = SMatrix{2, 2, ComplexF64}(1, 0, 0, -1)
    Rs = [Vec3{Int}(i, j, 0) for i in -2:2 for j in -2:2]
    table = Dict{Vec3{Int}, Matrix{ComplexF64}}()
    add!(α, β, R, T) = begin
        H = get!(table, R, zeros(ComplexF64, 4, 4))
        H[(2α - 1):(2α), (2β - 1):(2β)] .+= T
    end
    for α in 1:2, β in 1:2, R in Rs
        (α == β && iszero(R)) && continue
        d = cart(β, R) - cart(α, Vec3{Int}(0, 0, 0))
        if α != β && isapprox(norm(d), dnn; atol = 1.0e-8)
            add!(α, β, R, t * id2)
        elseif α == β && isapprox(norm(d), a; atol = 1.0e-8)
            γ = 3 - α
            ri = cart(α, Vec3{Int}(0, 0, 0))
            rj = cart(β, R)
            ν = 0
            for Rk in Rs
                rk = cart(γ, Rk)
                if isapprox(norm(rk - ri), dnn; atol = 1.0e-8) && isapprox(norm(rk - rj), dnn; atol = 1.0e-8)
                    d1 = rk - rj
                    d2 = ri - rk
                    ν = sign(d1[1] * d2[2] - d1[2] * d2[1]) > 0 ? 1 : -1
                    break
                end
            end
            ν == 0 && error("no common neighbor for next-nearest pair")
            add!(α, β, R, im * λ_SO * ν * sz)
        end
    end
    for α in 1:2
        add!(α, α, Vec3{Int}(0, 0, 0), λ_v * KM_XI[α] * id2)
    end
    return table
end

# the sublattices are equivalent (one species) without the staggered potential
km_labels(km::KaneMele) = iszero(km.sublattice_potential) ? ["X", "X"] : ["X1", "X2"]

TightBindingModel(km::KaneMele) = TightBindingModel(
    Crystal(km_lattice(km), collect(KM_SITES), km_labels(km)), km_centers(), km_hoppings(km)
)

# ---------------------------------------------------------------------------
# Symmetry operations: (W, u) pairs, u the SU(2) lift (exp(−iθσ_z/2) for
# rotations, −i n·σ for a mirror with in-plane normal n); closure by products.
# This sign choice differs from QE's find_u (which takes cos(θ/2) ≥ 0, θ in
# [0°, 360°)) for C3⁻¹ = C6⁴ and C6⁻¹ = C6⁵, here −find_u; `orbital_reps` follows
# `u`, so D and the little-group matrices share its factor system.
# ---------------------------------------------------------------------------
function km_pointgroup(group::Symbol)
    W6 = Mat3{Int}([1 -1 0; 1 0 0; 0 0 1])
    u6 = SMatrix{2, 2, ComplexF64}(exp(-im * π / 6), 0, 0, exp(im * π / 6))
    Wm = Mat3{Int}([-1 1 0; 0 1 0; 0 0 1])
    um = SMatrix{2, 2, ComplexF64}(0, -im, -im, 0)   # −i σ_x
    gens = if group == :p6mm
        [(W6, u6), (Wm, um)]
    elseif group == :p3m1
        [(W6 * W6, u6 * u6), (Wm, um)]
    elseif group == :pm
        [(Wm, um)]
    elseif group == :p1
        Tuple{Mat3{Int}, SMatrix{2, 2, ComplexF64}}[]
    else
        throw(ArgumentError("group must be :p6mm, :p3m1, :pm, or :p1, got $group"))
    end
    ops = [(Mat3{Int}(I), SMatrix{2, 2, ComplexF64}(I))]
    changed = true
    while changed
        changed = false
        for (W, u) in copy(ops), (Wg, ug) in gens
            Wn, un = W * Wg, u * ug
            # Match on W alone: the point group has one op per W, so keep the
            # first SU(2) lift reached for it. Matching on (W, u) would close
            # the double group instead, twice the ops with u and -u for each W.
            # The u that wins is fixed by the traversal order (see above).
            if !any(o -> o[1] == Wn, ops)
                push!(ops, (Wn, un))
                changed = true
            end
        end
    end
    return ops
end

"""`SymOp` list of `group × {E, Θ}` (or `group` alone), in the `read_isym` convention."""
function km_symops(group::Symbol; time_reversal::Bool = true)
    pg = km_pointgroup(group)
    n = length(pg)
    ops = SymOp[]
    v0 = Vec3(0.0, 0.0, 0.0)
    for trev in (time_reversal ? (false, true) : (false,)), (i, (W, u)) in enumerate(pg)
        Wk = Mat3{Int}(round.(Int, transpose(inv(Matrix{Float64}(W)))))
        Winv = Mat3{Int}(round.(Int, inv(Matrix{Float64}(W))))
        iinv = findfirst(o -> o[1] == Winv, pg)
        ig = i + (trev ? n : 0)
        ig_inv = iinv + (trev ? n : 0)
        push!(ops, SymOp((trev ? "T*" : "") * "W=" * string(vec(W[1:2, 1:2])), W, v0, Wk, trev, u, ig, ig_inv))
    end
    return ops
end

"""Spinor orbital `l`, `m` (Wannier90 numbering) at `center`, spin `±1` along z."""
km_orbital(center, spin; l = 1, m = 1) = SpinorHydrogenOrbital(;
    center, n = 1, l, m, α = 1.0, zaxis = Vec3(0.0, 0.0, 1.0), xaxis = Vec3(1.0, 0.0, 0.0),
    spin, spin_qaxis = Vec3(0.0, 0.0, 1.0),
)

"""[`WannierSymmetry`](@ref) of the spinor `orbitals` under `symops`, D from [`orbital_reps`](@ref)."""
function km_symmetry(km::KaneMele, symops, orbitals)
    reps = orbital_reps(orbitals, symops, km_lattice(km))
    return WannierSymmetry(symops, reps, [o.center for o in orbitals]; spinors = true)
end

"""Symmetry of the basis A↑, A↓, B↑, B↓, spinor ``p_z`` orbitals on the two sites."""
km_basis_symmetry(km::KaneMele, symops) =
    km_symmetry(km, symops, [km_orbital(site, spin) for site in KM_SITES for spin in (1, -1)])

# ---------------------------------------------------------------------------
# Targets: Kramers pair on A (basis orbitals 1:2), on B (3:4), or at the
# hexagon center (symmetric combination of the six surrounding orbitals).
# ---------------------------------------------------------------------------
const KM_CENTER_CORNERS = [
    (1, Vec3{Int}(0, 0, 0)), (1, Vec3{Int}(0, -1, 0)), (1, Vec3{Int}(-1, -1, 0)),
    (2, Vec3{Int}(0, 0, 0)), (2, Vec3{Int}(-1, 0, 0)), (2, Vec3{Int}(-1, -1, 0)),
]

"""
Trial coefficients (4 × 2) of the hexagon-center pair at `k` (fractional),
`T[n, s] = ⟨ψ_n(k)|g_s⟩`. The trial `|g_s⟩ = Σ |R α s⟩ / √6` sums the six
``p_z`` orbitals of spin `s` on the corners `(α, R)` of the hexagon around the
origin (`KM_CENTER_CORNERS`, at distance `a/√3`, alternating A and B). The
operations of `p6mm` keep z and permute the corners, so `g_s` is their
totally symmetric (A₁) combination, an s-like orbital at `1a`. It is a vector
of the tight-binding space, which holds no other states, and shares with an
s orbital at the center only its representation (the `l = 0` orbital of
`km_target`): the overlap integral of a real s orbital with these ``p_z``
vanishes by z → −z parity, and `1/√6` normalizes `g_s`. In the
Wannier90 Bloch convention, `|ψ_{αs'}(k)⟩ = Σ_R e^{2πi k·R} |R α s'⟩` with
the phase on R alone, so
`⟨ψ_{αs'}(k)|g_s⟩ = δ_{s's} Σ_R e^{−2πi k·R} / √6` over the corners of
sublattice α: each corner adds its phase to row `n = 2(α − 1) + s` of the
basis A↑, A↓, B↑, B↓, and the three corners of one sublattice share that row.
"""
function km_center_trial(k)
    T = zeros(ComplexF64, 4, 2)
    for (α, R) in KM_CENTER_CORNERS, s in 1:2
        T[2α - 2 + s, s] += exp(-2π * im * dot(k, R))
    end
    return T ./ sqrt(length(KM_CENTER_CORNERS))
end

function km_target(km::KaneMele, basis, target::Symbol)
    target == :A && return (target = WannierSymmetry(basis, 1:2), projections = 1:2)
    target == :B && return (target = WannierSymmetry(basis, 3:4), projections = 3:4)
    center = Vec3(0.0, 0.0, 0.0)
    target == :center && return (
        target = km_symmetry(km, symmetry_operations(basis), [km_orbital(center, spin; l = 0) for spin in (1, -1)]),
        projections = km_center_trial,
    )
    throw(ArgumentError("target must be :A, :B or :center, got $target"))
end

"""
    SymmetricModel(km::KaneMele, N; target = :A, group = :auto, time_reversal = true)

Symmetry-reduced in-memory dataset of the [`KaneMele`](@ref) model on an
`N × N × 1` mesh, generated analytically from the Bloch coefficients: the
[`SymmetricModel`](@ref) of its [`TightBindingModel`](@ref) for the two
lowest bands. `Model(sm)` reconstructs the full-mesh model and
`sm.constraint` is its [`SymmetryConstraint`](@ref).

- `target`: `:A` or `:B`, a Kramers pair of ``p_z`` orbitals on that
  sublattice, or `:center`, a Kramers pair at the hexagon center. In the
  model's cell, with the origin at the hexagon center, A, B and the center
  are Wyckoff `1b`, `1c` and `1a` of `p3m1`, and `2b`, `2b` and `1a` of
  `p6mm`; [`standard_setting`](@ref) moves the origin of `p3m1` to A, where
  they are `1a`, `1b` and `1c`.
- `group`: the constraint group, `:p3m1`, `:p6mm`, `:pm`, `:p1`, or `:auto`
  (`:p6mm` for `sublattice_potential = 0`, else `:p3m1`);
  `time_reversal = false` drops Θ.

# Spread landscape of the ``\\mathbb{Z}_2`` phase

For `sublattice_potential = 0.1`, `target = :A`, `group = :p1` (time reversal the only
constraint), spreads in Å², minimized to a gradient norm below ``10^{-9}``:

| N  | ``Ω_I`` | Θ-symmetric stationary point | Θ-broken minimum             |
|:---|:--------|:-----------------------------|:-----------------------------|
| 6  | 0.283   | 0.830 (saddle)               | 0.516, 0.565, 0.755, 0.896, … |
| 12 | 0.340   | 1.050 (local minimum)        | 0.626                        |
| 18 | 0.359   | 1.171 (local minimum)        | 0.658                        |

- ``Ω_I``, the gauge-invariant part, bounds the spread from below, but the
  bound is not reached: without a Rashba term ``S_z`` is conserved, each spin
  sector is a band of Chern number ``\\pm 1``, which cannot be localized on
  its own, and the Wannier functions must mix the two sectors (``Ω̃ > 0``).
  No closed form of the minimum is known.
- The Θ-symmetric spread grows with `N`, like ``c_1 \\ln N + c_0`` with
  ``c_1 ≈ 0.30`` over N = 6 to 36, the signature of the obstruction
  (Soluyanov and Vanderbilt). The projection start is
  Θ-symmetric and converges to it, the value of the Θ-covariant SAWF. On the
  6 × 6 mesh it is a saddle (a start perturbed by ``10^{-2}`` descends to the
  nearly symmetric 0.755); from ``12 × 12`` on it is a local minimum, which
  perturbed starts return to, so a perturbation of the start
  (`perturbation` of [`OptimLBFGS`](@ref)) does not reach the Θ-broken
  minimum.
- The Θ-broken minimum converges with `N`. From ``12 × 12`` on, a
  parallel-transport start reaches it, unchanged under rounding-level or
  seeded perturbations. On the 6 × 6 mesh the spread has several Θ-broken
  minima, and a minimization from the transport gauge stops on a vanishing
  diagonal overlap (see [`OptimLBFGS`](@ref) and [`ParallelTransport`](@ref)).
  Random unitary starts mostly stop on a vanishing diagonal overlap as well.
- The quartic gradient energy ([`Quartic`](@ref), [`quartic_energy`](@ref))
  separates the two more sharply: its constrained minimum, warm-started from
  the Θ-symmetric one, exceeds the unconstrained minimum by 0.53, 2.99,
  7.32, 13.24, 29.41 for N = 6, 12, 18, 24, 36, a gap growing like ``N^2``.
  In three dimensions, where the spread of a point defect converges, it is
  the test that still diverges ([`SymmetricModel(::QiHughesZhang, ::Integer)`](@ref)).
"""
function SymmetricModel(
        km::KaneMele, N::Integer;
        target::Symbol = :A, group::Symbol = :auto, time_reversal::Bool = true,
    )
    group == :auto && (group = iszero(km.sublattice_potential) ? :p6mm : :p3m1)
    target in (:A, :B) && group == :p6mm &&
        throw(ArgumentError("target $target is a single site only without C6; use group = :p3m1, :pm, :p1, or target = :center"))
    basis = km_basis_symmetry(km, km_symops(group; time_reversal))
    return SymmetricModel(
        TightBindingModel(km), basis, [N, N, 1]; bands = 1:2, km_target(km, basis, target)...,
    )
end
