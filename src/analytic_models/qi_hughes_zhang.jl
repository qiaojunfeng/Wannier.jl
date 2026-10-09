export QiHughesZhang

# Analytic lattice Dirac model of a 3D strong Z₂ topological insulator (the
# 3D analogue of the BHZ model, Sec. VI of Qi, Hughes and Zhang, Phys. Rev. B
# 78, 195424 (2008)) on the tight-binding builders: a DFT-free fixture of a
# Wannier obstruction that the pointwise feasibility test cannot see and that
# the spread does not announce either. Unlike the Kane–Mele Z₂ phase, whose
# time-reversal-symmetric spread grows without bound with the mesh, the
# Kramers-paired spread of this 3D model converges: a frame singular at one
# point of a 3D zone has finite H¹ norm, so a finite quadratic spread does
# not imply a continuous (let alone analytic) frame.
#
# Two orbitals τ = 1, 2 of opposite inversion parity, each a spinor, on the
# site of a simple cubic lattice; basis (1↑, 1↓, 2↑, 2↓), τ outer and spin
# inner. With k in [−π, π)³ and the lattice constant one,
#   H(k) = τ_x ⊗ s(k)·σ + M(k) τ_z ⊗ I₂,
#   s(k) = (sin k_x, sin k_y, sin k_z),  M(k) = m₀ + cos k_x + cos k_y + cos k_z,
# with eigenvalues ±E, E = √(M² + |s|²), each a Kramers pair. The gap closes
# only at |m₀| = 1, 3. At a TRIM, H = M τ_z, so the occupied pair has
# inversion parity −sgn M; the Fu–Kane parity product gives the strong Z₂
# phase (ν₀ = 1) for 1 < |m₀| < 3, the trivial one for |m₀| > 3, and the weak
# (0;111) phase for |m₀| < 1. Default m₀ = −2: M = 1 at Γ, −1 at X, −3 at M
# and −5 at R, so the occupied pair is odd at Γ and even elsewhere, (1;000),
# and E ≥ 1 on the whole zone.
#
# Symmetry: Θ = (I₂ ⊗ iσ_y) K and the whole O_h × Θ of the cubic site,
# D(W) = (det W < 0 ? τ_z : I₂) ⊗ u(W⁺) for the proper part W⁺ of W, times
# the time-reversal spin matrix for antiunitary operations
# (`_TIME_REVERSAL_SPIN · conj(u)`, as `orbital_reps`).
#
# Bridge: the fields of `QiHughesZhang` are `mass` = m₀ and
# `lattice_constant` = a; the kernels below bind these short names.

"""
    QiHughesZhang(; mass = -2.0, lattice_constant = 1.0)

Parameters of the lattice Dirac model of a 3D topological insulator (the 3D
BHZ model) of Qi, Hughes and Zhang, Phys. Rev. B 78, 195424 (2008), Sec. VI:
two spinor orbitals of opposite parity on a simple cubic site, with
`H(k) = τ_x ⊗ (sin k_x σ_x + sin k_y σ_y + sin k_z σ_z) + M(k) τ_z ⊗ I₂` and
`M(k) = m₀ + cos k_x + cos k_y + cos k_z`, `m₀ = mass`, in the units of the
spin-orbit hopping. The two occupied bands form a Kramers pair, in the
strong ``\\mathbb{Z}_2`` phase for `1 < |m₀| < 3` (with ``(1;000)`` and a gap of
at least 2 at the default `m₀ = −2`), trivial for `|m₀| > 3`, in the weak
``(0;111)`` phase for `|m₀| < 1`. `TightBindingModel(qhz)` builds its R-space
Hamiltonian, [`SymmetricModel(::QiHughesZhang, ::Integer)`](@ref) the
symmetry-reduced localization input.

# Fields
$(FIELDS)
"""
struct QiHughesZhang{T <: Real}
    """mass `m₀` of `M(k) = m₀ + cos k_x + cos k_y + cos k_z`; the parity of
    the occupied pair at a TRIM is `−sign(M)`"""
    mass::T

    """lattice constant `a` of the simple cubic cell"""
    lattice_constant::T
end
QiHughesZhang(; mass = -2.0, lattice_constant = 1.0) =
    QiHughesZhang(promote(float.((mass, lattice_constant))...)...)

const QHZ_SIGMA = (
    SMatrix{2, 2, ComplexF64}(0, 1, 1, 0), SMatrix{2, 2, ComplexF64}(0, im, -im, 0),
    SMatrix{2, 2, ComplexF64}(1, 0, 0, -1),
)
const QHZ_TAU_X = SMatrix{2, 2, ComplexF64}(0, 1, 1, 0)
const QHZ_TAU_Z = SMatrix{2, 2, ComplexF64}(1, 0, 0, -1)
const QHZ_ID2 = SMatrix{2, 2, ComplexF64}(I)
const QHZ_ORIGIN = Vec3(0.0, 0.0, 0.0)

qhz_lattice(qhz::QiHughesZhang) = Mat3(qhz.lattice_constant * I)
qhz_centers() = fill(QHZ_ORIGIN, 4)

"""
Hopping table `H(R) = ⟨0α|H|Rβ⟩` of `H(k) = Σ_R e^{2πi k·R} H(R)` (Wannier90
Bloch convention, `k` fractional): `cos k_j` gives `τ_z ⊗ I₂ / 2` on `±e_j`,
`sin k_j` gives `∓(i/2) τ_x ⊗ σ_j` on `±e_j`, and `m₀ τ_z ⊗ I₂` is on site.
"""
function qhz_hoppings(qhz::QiHughesZhang)
    m₀ = qhz.mass
    table = Dict{Vec3{Int}, Matrix{ComplexF64}}()
    table[Vec3{Int}(0, 0, 0)] = Matrix(m₀ * kron(QHZ_TAU_Z, QHZ_ID2))
    for j in 1:3
        e = Vec3{Int}(ntuple(i -> i == j ? 1 : 0, 3))
        table[e] = Matrix(kron(QHZ_TAU_Z, QHZ_ID2) / 2 - im / 2 * kron(QHZ_TAU_X, QHZ_SIGMA[j]))
        table[-e] = Matrix(kron(QHZ_TAU_Z, QHZ_ID2) / 2 + im / 2 * kron(QHZ_TAU_X, QHZ_SIGMA[j]))
    end
    return table
end

TightBindingModel(qhz::QiHughesZhang) = TightBindingModel(
    Crystal(qhz_lattice(qhz), [QHZ_ORIGIN], ["X"]), qhz_centers(), qhz_hoppings(qhz)
)

# ---------------------------------------------------------------------------
# Symmetry operations: (W, u) pairs with u the SU(2) lift of the proper part
# of W (`_spin_rotation`; inversion lifts to the identity); closure by
# products as `km_pointgroup`, matching on W alone so that one lift per W
# survives, fixed by the traversal order. `orbital_reps` are hand-built from
# the same u (see the header), so D and the little-group matrices share its
# factor system.
# ---------------------------------------------------------------------------
function qhz_pointgroup(group::Symbol)
    W4 = Mat3{Int}([0 -1 0; 1 0 0; 0 0 1])      # C4z
    W3 = Mat3{Int}([0 0 1; 1 0 0; 0 1 0])       # C3 about [111]
    Wi = -Mat3{Int}(I)                            # inversion
    gens = if group == Symbol("Pm-3m")
        [W4, W3, Wi]
    elseif group == Symbol("P-1")
        [Wi]
    elseif group == :P1
        Mat3{Int}[]
    else
        throw(ArgumentError("group must be :P1, Symbol(\"P-1\") or Symbol(\"Pm-3m\"), got $group"))
    end
    lift(W) = Wannier._spin_rotation(Matrix{Float64}(W))
    ops = [(Mat3{Int}(I), SMatrix{2, 2, ComplexF64}(I))]
    changed = true
    while changed
        changed = false
        for (W, u) in copy(ops), Wg in gens
            Wn, un = W * Wg, u * lift(Wg)
            if !any(o -> o[1] == Wn, ops)
                push!(ops, (Wn, un))
                changed = true
            end
        end
    end
    return ops
end

"""`SymOp` list of `group × {E, Θ}` (or `group` alone), in the `read_isym` convention."""
function qhz_symops(group::Symbol; time_reversal::Bool = true)
    pg = qhz_pointgroup(group)
    n = length(pg)
    ops = SymOp[]
    for trev in (time_reversal ? (false, true) : (false,)), (i, (W, u)) in enumerate(pg)
        Wk = Mat3{Int}(round.(Int, transpose(inv(Matrix{Float64}(W)))))
        Winv = Mat3{Int}(round.(Int, inv(Matrix{Float64}(W))))
        iinv = findfirst(o -> o[1] == Winv, pg)
        ig = i + (trev ? n : 0)
        ig_inv = iinv + (trev ? n : 0)
        push!(ops, SymOp((trev ? "T*" : "") * "W=" * string(vec(W)), W, QHZ_ORIGIN, Wk, trev, u, ig, ig_inv))
    end
    return ops
end

"""
[`WannierSymmetry`](@ref) of the basis (1↑, 1↓, 2↑, 2↓) under `symops`:
`D = (det W < 0 ? τ_z : I₂) ⊗ u`, with `u` the `u` of the operation, after
the time-reversal spin matrix for antiunitary ones (see the header). Built by
hand since `orbital_reps` cannot tell two `s`-like spinors on one site apart.
"""
function qhz_basis_symmetry(symops)
    reps = map(symops) do op
        u = op.time_reversal ? Wannier._TIME_REVERSAL_SPIN * conj.(op.u) : op.u
        parity = det(op.W) < 0 ? QHZ_TAU_Z : QHZ_ID2
        OrbitalRep(Matrix(kron(parity, u)))
    end
    return WannierSymmetry(symops, reps, qhz_centers(); spinors = true)
end

# ---------------------------------------------------------------------------
# Targets: the Kramers pair of orbital 1 (even, basis orbitals 1:2) or of
# orbital 2 (odd, 3:4), both at the site. Their onsite projection onto the
# occupied bands vanishes at the TRIMs where the occupied parity −sgn M is
# the opposite one (the even pair only at Γ for the default mass), where the
# Löwdin start would be arbitrary: there the trial is the other pair rotated
# by Q = (I₂ + i σ_x + i σ_y + i σ_z)/2 ∈ SU(2), which is Kramers-paired
# (iσ_y conj(Q) = Q iσ_y) and whose overlaps with the ±k̂·σ frame of the
# neighboring kpoints have nonvanishing diagonal in all six directions, so
# the discretized spread of the start is regular.
# ---------------------------------------------------------------------------
const QHZ_COMPLETION = (QHZ_ID2 + im * (QHZ_SIGMA[1] + QHZ_SIGMA[2] + QHZ_SIGMA[3])) / 2

qhz_mass_term(qhz::QiHughesZhang, k) = qhz.mass + sum(cos(2π * kj) for kj in k)
qhz_is_trim(k) = all(isapprox(2kj, round(2kj); atol = 1.0e-8) for kj in k)

"""
Trial coefficients (4 × 2) of the Kramers pair of `orbital` (1 or 2) at `k`
(fractional): its two basis orbitals, or at a TRIM where the occupied parity
is the opposite one the other pair rotated by `QHZ_COMPLETION`.
"""
function qhz_trial(qhz::QiHughesZhang, orbital::Integer, k)
    parity = orbital == 1 ? 1 : -1
    T = zeros(ComplexF64, 4, 2)
    if qhz_is_trim(k) && -sign(qhz_mass_term(qhz, k)) != parity
        other = 3 - orbital
        T[(2other - 1):(2other), :] .= QHZ_COMPLETION
    else
        T[(2orbital - 1):(2orbital), :] .= QHZ_ID2
    end
    return T
end

function qhz_target(qhz::QiHughesZhang, basis, target::Symbol)
    orbital = target == :even ? 1 : target == :odd ? 2 :
        throw(ArgumentError("target must be :even or :odd, got $target"))
    return (
        target = WannierSymmetry(basis, (2orbital - 1):(2orbital)),
        projections = k -> qhz_trial(qhz, orbital, k),
    )
end

"""
    SymmetricModel(qhz::QiHughesZhang, N; target = :even, group = :P1, time_reversal = true)

Symmetry-reduced in-memory dataset of the [`QiHughesZhang`](@ref) model on an
`N × N × N` mesh, generated analytically from the Bloch coefficients: the
[`SymmetricModel`](@ref) of its [`TightBindingModel`](@ref) for the two
occupied bands. `Model(sm)` reconstructs the full-mesh model and
`sm.constraint` is its [`SymmetryConstraint`](@ref).

- `target`: `:even` or `:odd`, the Kramers pair of the even (`τ_z = +1`) or
  odd orbital at the site (Wyckoff `1a`).
- `group`: the constraint group, `:P1` (translations), `Symbol("P-1")`
  (inversion) or `Symbol("Pm-3m")` (the full ``O_h`` of the cubic site);
  `time_reversal = true` adds Θ. The default is Θ alone, the constraint
  that leaves the obstruction invisible to the feasibility test.

# Spread landscape of the strong ``\\mathbb{Z}_2`` phase

With `mass = -2` the occupied pair is odd at Γ and even at the seven other
TRIMs. Under inversion, either onsite pair is infeasible at the TRIMs of the
other parity, the parity-type obstruction of Fu and Kane. Under Θ alone every
Kramers pair passes the pointwise test, and unlike the Kane–Mele layer
([`KaneMele`](@ref)) the Θ-symmetric spread then stays finite: the
Kramers-paired frame is singular at Γ only, which costs a finite ``H^1``
norm in three dimensions. Spreads of the `:even` target in units of ``a^2``,
minimized to a gradient norm below ``10^{-8}`` on even meshes
(the time-reversal-broken minimum from a parallel-transport start):

| N  | ``Ω_I`` | Θ-symmetric start | Θ-symmetric minimum | Θ-broken minimum |
|:---|:--------|:------------------|:--------------------|:-----------------|
| 8  | 0.287   | 0.522             | 0.482               | 0.432            |
| 12 | 0.299   | 0.534             | 0.506               | 0.466            |
| 16 | 0.303   | 0.541             | 0.519               | 0.477            |
| 20 | 0.305   | 0.544             | 0.527               | 0.482            |
| 24 | 0.306   | 0.546             | 0.531               | 0.485            |

- The start is the Löwdin-orthonormalized projection of the even pair,
  completed at Γ (`qhz_trial`): an exactly Kramers-paired frame whose
  continuum second moment is finite, about 0.553.
- Every column converges with `N`, the Θ-symmetric minimum from below
  the start, the Θ-broken one below both. A converging spread is therefore no
  evidence that the Wannier functions are exponentially localized, nor
  that the Kramers-paired frame is continuous: it is not, since no
  exponentially localized Kramers-paired basis of a strong
  ``\\mathbb{Z}_2`` phase exists.
"""
function SymmetricModel(
        qhz::QiHughesZhang, N::Integer;
        target::Symbol = :even, group::Symbol = :P1, time_reversal::Bool = true,
    )
    basis = qhz_basis_symmetry(qhz_symops(group; time_reversal))
    return SymmetricModel(
        TightBindingModel(qhz), basis, [N, N, N]; bands = 1:2, qhz_target(qhz, basis, target)...,
    )
end
