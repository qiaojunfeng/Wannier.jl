export KaneMeleModel, kane_mele_symmetric_model

# Analytic Kane–Mele model on the tight-binding builders: a DFT-free,
# symmetry-reduced example of the SAWF pipeline (constructive
# band-representation tests of the SAWF paper) and a regression fixture.
#
# H = t Σ_<ij> c†_i c_j + i λ_SO Σ_<<ij>> ν_ij c†_i s_z c_j + λ_v Σ_i ξ_i c†_i c_i,
# ξ = +1 on A, −1 on B. Lattice a₁ = a(1,0,0), a₂ = a(−1/2, √3/2, 0), a₃ = (0,0,c)
# (vacuum axis); A at (1/3, 2/3, 0), B at (2/3, 1/3, 0); basis A↑, A↓, B↑, B↓.
# Point operations about the hexagon center (0,0,0). Topological (Z₂) for
# |λ_v| < 3√3 λ_SO. Since ξ_A = +1 the trivial phase has B-like occupied bands.

"""
    KaneMeleModel(; t = 1.0, λ_SO = 0.06, λ_v = 0.5, a = 1.0, c = 30.0)

Parameters of the Kane–Mele honeycomb model with a staggered sublattice
potential, `H = t Σ c†c + i λ_SO Σ ν c† s_z c + λ_v Σ ξ c†c` (`ξ = +1` on A,
`−1` on B), embedded in a 3D cell with vacuum axis `c`. Topological (Z₂) for
`|λ_v| < 3√3 λ_SO`. `TightBindingModel(km)` builds its real-space Hamiltonian;
[`kane_mele_symmetric_model`](@ref) the symmetry-reduced localization input.

# Fields
$(FIELDS)
"""
struct KaneMeleModel{T <: Real}
    """nearest-neighbor hopping `t`"""
    t::T

    """intrinsic spin-orbit coupling `λ_SO` of the next-nearest-neighbor
    hopping `i λ_SO ν c† s_z c`"""
    λ_SO::T

    """staggered sublattice potential `λ_v`, `+λ_v` on A and `−λ_v` on B"""
    λ_v::T

    """in-plane lattice constant: `a₁ = a(1, 0, 0)`, `a₂ = a(−1/2, √3/2, 0)`"""
    a::T

    """length of the vacuum axis `a₃ = (0, 0, c)`"""
    c::T
end
KaneMeleModel(; t = 1.0, λ_SO = 0.06, λ_v = 0.5, a = 1.0, c = 30.0) =
    KaneMeleModel(promote(float(t), float(λ_SO), float(λ_v), float(a), float(c))...)

const KM_SITES = (Vec3(1 / 3, 2 / 3, 0.0), Vec3(2 / 3, 1 / 3, 0.0))
const KM_XI = (1, -1)
const KM_TREV = SMatrix{2, 2, ComplexF64}(0, -1, 1, 0)   # Θ = Trev K, Trev = [0 1; -1 0]

km_lattice(km::KaneMeleModel) = Mat3([km.a -km.a / 2 0; 0 km.a * sqrt(3) / 2 0; 0 0 km.c])
km_centers() = [KM_SITES[1], KM_SITES[1], KM_SITES[2], KM_SITES[2]]

"""Hopping table `H(R)[α-block, β-block] = ⟨0α|H|Rβ⟩` (2×2 spin blocks)."""
function km_hoppings(km::KaneMeleModel)
    lat = km_lattice(km)
    cart(α, R) = lat * (KM_SITES[α] + R)
    dnn = km.a / sqrt(3)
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
            add!(α, β, R, km.t * id2)
        elseif α == β && isapprox(norm(d), km.a; atol = 1.0e-8)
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
            add!(α, β, R, im * km.λ_SO * ν * sz)
        end
    end
    for α in 1:2
        add!(α, α, Vec3{Int}(0, 0, 0), km.λ_v * KM_XI[α] * id2)
    end
    return table
end

TightBindingModel(km::KaneMeleModel) = TightBindingModel(
    Crystal(km_lattice(km), collect(KM_SITES), ["X1", "X2"]), km_centers(), km_hoppings(km)
)

# ---------------------------------------------------------------------------
# Symmetry operations: (W, u) pairs, u the SU(2) lift (exp(−iθσ_z/2) for
# rotations, −i n·σ for a mirror with in-plane normal n); closure by products.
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
        isym = i + (trev ? n : 0)
        isym_inv = iinv + (trev ? n : 0)
        push!(ops, SymOp((trev ? "T*" : "") * "W=" * string(vec(W[1:2, 1:2])), W, v0, Wk, trev, u, isym, isym_inv))
    end
    return ops
end

"""Faithful 2×2 spin matrix part of the operation (`Trev·conj(u)` for antiunitary ones)."""
km_spin_matrix(op::SymOp) = op.time_reversal ? KM_TREV * conj.(op.u) : SMatrix{2, 2, ComplexF64}(op.u)

km_orbital_actions(symops) = orbital_actions(symops, km_centers(), (op, site) -> km_spin_matrix(op))

# ---------------------------------------------------------------------------
# Targets: Kramers pair on A (basis orbitals 1:2), on B (3:4), or at the
# hexagon center (symmetric combination of the six surrounding orbitals).
# ---------------------------------------------------------------------------
const KM_CENTER_CORNERS = [
    (1, Vec3{Int}(0, 0, 0)), (1, Vec3{Int}(0, -1, 0)), (1, Vec3{Int}(-1, -1, 0)),
    (2, Vec3{Int}(0, 0, 0)), (2, Vec3{Int}(-1, 0, 0)), (2, Vec3{Int}(-1, -1, 0)),
]

"""Trial coefficients (4 × 2) of the hexagon-center pair at `k`, Wannier90 Bloch convention."""
function km_center_trial(k)
    T = zeros(ComplexF64, 4, 2)
    for (α, R) in KM_CENTER_CORNERS, s in 1:2
        T[2α - 2 + s, s] += exp(-2π * im * dot(k, R))
    end
    return T ./ sqrt(length(KM_CENTER_CORNERS))
end

function km_target(target::Symbol)
    target == :A && return (target = 1:2, projections = 1:2)
    target == :B && return (target = 3:4, projections = 3:4)
    target == :center && return (
        target = TargetRepresentation([Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0)], km_spin_matrix),
        projections = km_center_trial,
    )
    throw(ArgumentError("target must be :A, :B or :center, got $target"))
end

"""
    kane_mele_symmetric_model(N; t, λ_SO, λ_v, a, c, target, group, time_reversal)

Symmetry-reduced in-memory dataset of the [`KaneMeleModel`](@ref) on an
`N × N × 1` mesh, everything (stencil, IBZ overlaps, projections, little-group
and orbital representations) generated analytically from the Bloch
coefficients. Returns `(model, sm, sc, isym)`: the reconstructed full-mesh
[`Model`](@ref), the [`SymmetricModel`](@ref), its [`SymmetryConstraint`](@ref)
and the `isym`-style symmetry data.

- `target`: `:A` or `:B`, a Kramers pair of ``p_z`` orbitals on that
  sublattice (Wyckoff `1a`/`1b` of `p3m1`), or `:center`, a Kramers pair at
  the hexagon center (`1a` of `p6mm`).
- `group`: the constraint group, `:p3m1`, `:p6mm`, `:pm`, `:p1`, or `:auto`
  (`:p6mm` for `λ_v = 0`, else `:p3m1`); `time_reversal = false` drops Θ.

# Spread landscape of the ``\\mathbb{Z}_2`` phase

For `λ_v = 0.1`, `target = :A`, `group = :p1` (time reversal the only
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
- The Θ-symmetric spread grows without bound with `N`, the signature of the
  obstruction (Soluyanov and Vanderbilt). The projection start is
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
"""
function kane_mele_symmetric_model(
        N::Integer; t = 1.0, λ_SO = 0.06, λ_v = 0.5, a = 1.0, c = 30.0,
        target::Symbol = :A, group::Symbol = :auto, time_reversal::Bool = true,
    )
    km = KaneMeleModel(; t, λ_SO, λ_v, a, c)
    group == :auto && (group = iszero(km.λ_v) ? :p6mm : :p3m1)
    target in (:A, :B) && group == :p6mm &&
        throw(ArgumentError("target $target is a single site only without C6; use group = :p3m1, :pm, :p1, or target = :center"))
    tb = TightBindingModel(km)
    symops = km_symops(group; time_reversal)
    data = kane_mele_symmetry_data(km, N, symops, target)
    sm = SymmetricModel(tb, data)
    return Model(sm), sm, sm.constraint, data.isym
end

function kane_mele_symmetry_data(km::KaneMeleModel, N::Integer, symops, target::Symbol)
    tb = TightBindingModel(km)
    tgt = km_target(target)
    return tight_binding_symmetry_data(
        tb, symops, km_orbital_actions(symops), [N, N, 1];
        bands = 1:2, target = tgt.target, projections = tgt.projections,
        header = "Kane-Mele, $(length(symops)) operations, N = $N",
    )
end
