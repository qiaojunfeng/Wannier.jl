using LinearAlgebra
using WannierIO: SymOp, OrbitalRep, LittleGroupRep, Isym

export KaneMeleModel, kane_mele_symmetric_model

# -----------------------------------------------------------------------------
# Analytic Kane–Mele tight-binding model as an in-memory "synthetic dataset"
# for the symmetry-constrained (SAWF/IBZ) localization machinery: builds the
# full-mesh `KSpaceStencil`, an `Isym` in exactly the conventions of
# `WannierIO.read_isym`, and the IBZ eigenvalues / overlaps / projections.
#
# Conventions (all documented on `KaneMeleModel`):
# - Bloch sums include the orbital positions, |ψ_nk⟩ = Σ_R e^{ik·(R+τ_α)} c_α(n,k) |Rα⟩,
#   so that C(k+G) = diag(e^{-iG·τ}) C(k) and M^{(k,b)} = C(k)† diag(e^{-iG·τ}) C(k′)
#   with k+b = k′ + G, k′ on the mesh.
# - A spatial operation ĝ = {W|v} acts on the coefficients as ĝψ_k = Bloch state
#   at gk with coefficients e^{-i(gk)·t} (P_g ⊗ u_g) c; an antiunitary one as
#   Θĝ with matrix part P_g ⊗ (Trev·conj(u_g)) followed by complex conjugation,
#   Θ = Trev K, Trev = [0 1; -1 0] (the `compose_symops` convention).
# - Little-group matrices d(ĥ,k) = ⟨ψ_mk|ĥψ_nk⟩ are the faithful matrices of the
#   stored operation. Orbital matrices follow `_expansion_matrix`, which reads
#   `orbital_reps[isym_inv].D` as the representation of the *exact* inverse of
#   ĝ_isym; hence `orbital_reps[j].D` stores the matrix part of the exact inverse
#   of `symops[isym_inv(j)]`. For unitary operations this is D(ĝ_j); for
#   antiunitary ones it differs from the faithful D(ĝ_j) by the double-group
#   sign (Θ² = −1), which is what the unfolding formula requires.
# -----------------------------------------------------------------------------

"""
Kane–Mele honeycomb model with a staggered sublattice potential,
```math
H = t Σ_{⟨ij⟩} c†_i c_j + i λ_{SO} Σ_{⟨⟨ij⟩⟩} ν_{ij} c†_i s_z c_j + λ_v Σ_i ξ_i c†_i c_i ,
```
`ξ = +1` on sublattice A and `−1` on B, `ν_ij = ±1` the Haldane sign of the
two-bond path `j → k → i` (sign of `(d₁ × d₂)_z`).

Lattice: `a₁ = a(1,0,0)`, `a₂ = a(−1/2, √3/2, 0)`, `a₃ = (0,0,c)` (vacuum
axis); sites A at fractional `(1/3, 2/3, 0)` and B at `(2/3, 1/3, 0)`, one
`p_z`-like spinor orbital per site (basis order `A↑, A↓, B↑, B↓`), so four
spinor bands, two occupied. The hexagon center `(0,0,0)` is the origin of all
point operations. Topological (Z₂) for `|λ_v| < 3√3 λ_SO`, trivial beyond.
"""
struct KaneMeleModel{T <: Real}
    t::T
    λ_SO::T
    λ_v::T
    a::T
    c::T
end

function KaneMeleModel(; t = 1.0, λ_SO = 0.06, λ_v = 0.5, a = 1.0, c = 30.0)
    return KaneMeleModel(promote(float(t), float(λ_SO), float(λ_v), float(a), float(c))...)
end

const _KM_SITES = (Vec3(1 / 3, 2 / 3, 0.0), Vec3(2 / 3, 1 / 3, 0.0))
# ±1 sublattice potential sign ξ
const _KM_XI = (1, -1)
# Trev of `compose_symops`: Θ = Trev K
const _KM_TREV = SMatrix{2, 2, ComplexF64}(0, -1, 1, 0)   # [0 1; -1 0]
const _KM_TREV_INV = SMatrix{2, 2, ComplexF64}(0, 1, -1, 0)

function CrystalBase.real_lattice(km::KaneMeleModel)
    a, c = km.a, km.c
    return Mat3([a -a / 2 0; 0 a * sqrt(3) / 2 0; 0 0 c])
end

"""Fractional positions of the four spinor orbitals `A↑, A↓, B↑, B↓`."""
_km_orbital_positions() = [_KM_SITES[1], _KM_SITES[1], _KM_SITES[2], _KM_SITES[2]]

"""
Hopping list `(α, β, R, T)` with `⟨0α|H|Rβ⟩ = T` (2×2 in spin), both
directions of every bond included; on-site terms appear once.
"""
function _km_hoppings(km::KaneMeleModel)
    lat = real_lattice(km)
    cart(α, R) = lat * (_KM_SITES[α] + R)
    dnn = km.a / sqrt(3)
    hops = Tuple{Int, Int, Vec3{Int}, SMatrix{2, 2, ComplexF64}}[]
    id2 = SMatrix{2, 2, ComplexF64}(I)
    sz = SMatrix{2, 2, ComplexF64}(1, 0, 0, -1)
    Rs = [Vec3{Int}(i, j, 0) for i in -2:2 for j in -2:2]
    for α in 1:2, β in 1:2, R in Rs
        (α == β && iszero(R)) && continue
        d = cart(β, R) - cart(α, Vec3{Int}(0, 0, 0))
        if α != β && isapprox(norm(d), dnn; atol = 1.0e-8)
            push!(hops, (α, β, R, km.t * id2))
        elseif α == β && isapprox(norm(d), km.a; atol = 1.0e-8)
            # common nearest neighbor k of i = (α, 0) and j = (β, R)
            γ = 3 - α
            ri = cart(α, Vec3{Int}(0, 0, 0))
            rj = cart(β, R)
            ν = 0
            for Rk in Rs
                rk = cart(γ, Rk)
                if isapprox(norm(rk - ri), dnn; atol = 1.0e-8) &&
                        isapprox(norm(rk - rj), dnn; atol = 1.0e-8)
                    d1 = rk - rj
                    d2 = ri - rk
                    ν = sign(d1[1] * d2[2] - d1[2] * d2[1]) > 0 ? 1 : -1
                    break
                end
            end
            ν == 0 && error("no common neighbor for next-nearest pair")
            push!(hops, (α, β, R, im * km.λ_SO * ν * sz))
        end
    end
    for α in 1:2
        push!(hops, (α, α, Vec3{Int}(0, 0, 0), km.λ_v * _KM_XI[α] * id2))
    end
    return hops
end

"""
    $(SIGNATURES)

Bloch Hamiltonian (4×4) at fractional `k` in the position-including
convention, `H_{αβ}(k) = Σ_R e^{2πi k·(R + τ_β − τ_α)} ⟨0α|H|Rβ⟩`.
"""
function _km_hamiltonian(hops, k::AbstractVector)
    H = zeros(ComplexF64, 4, 4)
    for (α, β, R, T) in hops
        phase = exp(2π * im * dot(k, R + _KM_SITES[β] - _KM_SITES[α]))
        rows = (2α - 1):(2α)
        cols = (2β - 1):(2β)
        H[rows, cols] .+= phase .* T
    end
    return Hermitian((H + H') / 2)
end

# -----------------------------------------------------------------------------
# Symmetry operations
# -----------------------------------------------------------------------------

"""
Unitary point operations `(W, u)` of the layer group `p6mm` or `p3m1`, all
about the hexagon center, generated by closure from `C6` (or `C3`) and the
mirror `x → −x` (which passes through both sites). `u` is the SU(2) matrix
`exp(−iθ σ_z/2)` for rotations and `−i n·σ` for a mirror with in-plane normal
`n`; products are formed by matrix multiplication, so the set is a consistent
choice of one SU(2) lift per spatial operation.
"""
function _km_point_group(group::Symbol)
    W6 = Mat3{Int}([1 -1 0; 1 0 0; 0 0 1])
    u6 = SMatrix{2, 2, ComplexF64}(exp(-im * π / 6), 0, 0, exp(im * π / 6))
    Wm = Mat3{Int}([-1 1 0; 0 1 0; 0 0 1])
    um = SMatrix{2, 2, ComplexF64}(0, -im, -im, 0)   # −i σ_x
    if group == :p6mm
        gens = [(W6, u6), (Wm, um)]
    elseif group == :p3m1
        gens = [(W6 * W6, u6 * u6), (Wm, um)]
    elseif group == :pm          # mirror only (subgroup, no rotation eigenvalues)
        gens = [(Wm, um)]
    elseif group == :p1          # translations only
        gens = Tuple{Mat3{Int}, SMatrix{2, 2, ComplexF64}}[]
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

_km_op_comment(W::Mat3{Int}, trev::Bool) = (trev ? "T*" : "") * "W=" * string(vec(W[1:2, 1:2]))

"""
    $(SIGNATURES)

The `SymOp` list of the magnetic layer group `group × {E, Θ}`: unitary
operations first (in closure order), then the same spatial operations
combined with time reversal, in the `WannierIO.read_isym` convention
(`g r = W r + v`, `k′ = ±Wk k`, `u` the SU(2) lift of the spatial part).
"""
function _km_symops(group::Symbol; time_reversal::Bool = true)
    pg = _km_point_group(group)
    n = length(pg)
    ops = SymOp[]
    v0 = Vec3(0.0, 0.0, 0.0)
    for trev in (time_reversal ? (false, true) : (false,)), (i, (W, u)) in enumerate(pg)
        Wk = Mat3{Int}(round.(Int, transpose(inv(Matrix{Float64}(W)))))
        Winv = Mat3{Int}(round.(Int, inv(Matrix{Float64}(W))))
        iinv = findfirst(o -> o[1] == Winv, pg)
        isym = i + (trev ? n : 0)
        isym_inv = iinv + (trev ? n : 0)
        push!(ops, SymOp(_km_op_comment(W, trev), W, v0, Wk, trev, u, isym, isym_inv))
    end
    return ops
end

"""Matrix part (2×2 spin) of the faithful action of the stored operation."""
_km_spin_matrix(op::SymOp) = op.time_reversal ? _KM_TREV * conj.(op.u) : op.u

"""Matrix part (2×2 spin) of the *exact* inverse of the stored operation."""
_km_inverse_spin_matrix(op::SymOp) = op.time_reversal ? op.u' * _KM_TREV_INV : op.u'

"""Site permutation `α → α′` with `ĝ τ_α = τ_{α′} + R` (`R` integer)."""
function _km_site_map(op::SymOp)
    perm = zeros(Int, 2)
    for α in 1:2
        gτ = op.W * _KM_SITES[α] + op.v
        for α′ in 1:2
            d = gτ - _KM_SITES[α′]
            if isapprox(d, round.(d); atol = 1.0e-8)
                perm[α] = α′
            end
        end
        perm[α] == 0 && error("operation $(op.comment) does not preserve the honeycomb")
    end
    return perm
end

"""
    $(SIGNATURES)

Orbital-basis matrix `S` such that the coefficients of `ĝψ_k`, re-expressed
in the position-including Bloch basis at the mesh point `kf ≡ gk` (mod G), are
`S · K_g[c(k)]`, with `K_g` complex conjugation for antiunitary `ĝ`.
"""
function _km_symmetry_operator(op::SymOp, k::AbstractVector, kf::AbstractVector)
    gk = rotate_kpoint(k, op)
    G = kf - gk
    isapprox(G, round.(G); atol = 1.0e-8) || error("kf is not equivalent to gk")
    perm = _km_site_map(op)
    ũ = _km_spin_matrix(op)
    S = zeros(ComplexF64, 4, 4)
    for α in 1:2
        α′ = perm[α]
        S[(2α′ - 1):(2α′), (2α - 1):(2α)] .= ũ
    end
    τ = _km_orbital_positions()
    fold = [exp(-2π * im * dot(G, τ[i])) for i in 1:4]
    S = Diagonal(fold) * S * exp(-2π * im * dot(gk, op.v))
    return S
end

# -----------------------------------------------------------------------------
# Targets
# -----------------------------------------------------------------------------

"""
Target Kramers pair: a list of `(site, R)` corners whose equal-weight sum is
the `A1`-like orbital, and its center (fractional).
- `:A` / `:B`: the `p_z` orbital of one sublattice (Wyckoff 1a / 1b of p3m1)
- `:center`: the symmetric combination of the six orbitals around the hexagon
  center (Wyckoff 1a of p6mm)
"""
function _km_target(target::Symbol)
    if target == :A
        return [(1, Vec3{Int}(0, 0, 0))], _KM_SITES[1]
    elseif target == :B
        return [(2, Vec3{Int}(0, 0, 0))], _KM_SITES[2]
    elseif target == :center
        corners = [
            (1, Vec3{Int}(0, 0, 0)), (1, Vec3{Int}(0, -1, 0)), (1, Vec3{Int}(-1, -1, 0)),
            (2, Vec3{Int}(0, 0, 0)), (2, Vec3{Int}(-1, 0, 0)), (2, Vec3{Int}(-1, -1, 0)),
        ]
        return corners, Vec3(0.0, 0.0, 0.0)
    end
    throw(ArgumentError("target must be :A, :B or :center, got $target"))
end

"""Coefficient vector (4) of the target orbital Bloch sum at `k` for spin `s`."""
function _km_target_coefficients(corners, k::AbstractVector, s::Int)
    c = zeros(ComplexF64, 4)
    for (α, R) in corners
        c[2α - 2 + s] += exp(-2π * im * dot(k, R + _KM_SITES[α]))
    end
    return c ./ sqrt(length(corners))
end

# -----------------------------------------------------------------------------
# Assembly
# -----------------------------------------------------------------------------

"""
    $(SIGNATURES)

Build the in-memory symmetry-reduced dataset of the [`KaneMeleModel`](@ref)
on an `N × N × 1` mesh and return the named tuple `(; model, sm, sc, isym)`:
the full-mesh [`Model`](@ref) (2 occupied bands, global b ordering, overlaps
reconstructed from the IBZ), the [`SymmetricModel`](@ref), the
[`SymmetryConstraint`](@ref) and the `WannierIO.Isym`.

# Keyword arguments
- `t, λ_SO, λ_v, a, c`: model parameters, see [`KaneMeleModel`](@ref).
- `target`: `:A`, `:B` (Kramers pair of `p_z` on one sublattice; requires
  `group = :p3m1`) or `:center` (Kramers pair at the hexagon center).
- `group`: `:p3m1`, `:p6mm`, `:pm` (mirror only), `:p1` (translations only), or `:auto`
  (`:p6mm` when `λ_v == 0`, else `:p3m1`).
- `time_reversal`: include the antiunitary operations (default `true`).
"""
function kane_mele_symmetric_model(
        N::Integer;
        t = 1.0, λ_SO = 0.06, λ_v = 0.5, a = 1.0, c = 30.0,
        target::Symbol = :A, group::Symbol = :auto, time_reversal::Bool = true,
    )
    km = KaneMeleModel(; t, λ_SO, λ_v, a, c)
    if group == :auto
        group = iszero(km.λ_v) ? :p6mm : :p3m1
    end
    if target in (:A, :B) && group == :p6mm
        throw(ArgumentError("target $target is a single site only without C6; use group = :p3m1, :pm, :p1, or target = :center"))
    end
    data = kane_mele_ibz_data(km, N, group, target; time_reversal)
    return _km_assemble(km, data)
end

"""
    $(SIGNATURES)

Compute everything on the mesh: the stencil, the symmetry operations, the IBZ
kpoints, the occupied eigenvectors at all mesh points, and the IBZ
eigenvalues, overlaps, projections and little-group representations. Returned
as a named tuple; [`kane_mele_symmetric_model`](@ref) assembles it.
"""
function kane_mele_ibz_data(
        km::KaneMeleModel, N::Integer, group::Symbol, target::Symbol; time_reversal::Bool = true
    )
    lattice = real_lattice(km)
    recip = reciprocal_lattice(lattice)
    kgrid = [N, N, 1]
    kpts = get_kpoints(kgrid)
    kstencil = generate_kspace_stencil(recip, kgrid, kpts)
    nk = length(kpts)
    nocc = 2

    hops = _km_hoppings(km)
    C = Vector{Matrix{ComplexF64}}(undef, nk)
    E = zeros(Float64, nocc, nk)
    gap = Inf
    for (ik, k) in enumerate(kpts)
        F = eigen(_km_hamiltonian(hops, k))
        C[ik] = F.vectors[:, 1:nocc]
        E[:, ik] .= F.values[1:nocc]
        gap = min(gap, F.values[nocc + 1] - F.values[nocc])
    end
    gap > 1.0e-6 || error("Kane–Mele model is gapless on this mesh (gap = $gap)")

    symops = _km_symops(group; time_reversal)
    nsym = length(symops)

    # IBZ by stars of the full magnetic group
    visited = falses(nk)
    kpts_ibz = Vec3{Float64}[]
    for (ik, k) in enumerate(kpts)
        visited[ik] && continue
        push!(kpts_ibz, k)
        for op in symops
            ikf = findfirst(isequivalent(rotate_kpoint(k, op)), kpts)
            isnothing(ikf) && error("mesh is not closed under $(op.comment)")
            visited[ikf] = true
        end
    end
    nk_ibz = length(kpts_ibz)
    ibz2fbz = [findfirst(isequivalent(k), kpts) for k in kpts_ibz]
    eig_ibz = E[:, ibz2fbz]

    # Symmetry-unfolded eigenvectors on the full mesh, ψ_kf := ĝ₀(kf) ψ_ki with
    # the same star representatives as `map_fbz_to_ibz`. The IBZ overlaps must
    # use these states at k + b (as pw2wannier90's `compute_mmn_ibz` does):
    # `reconstruct_overlaps` assumes exactly this gauge at the non-IBZ points.
    fbz2ibz = map_fbz_to_ibz(kpts, kpts_ibz, symops)
    Csym = map(enumerate(kpts)) do (ikf, kf)
        iki, is = fbz2ibz[ikf]
        op = symops[is]
        S = _km_symmetry_operator(op, kpts_ibz[iki], kf)
        S * _kconj(C[ibz2fbz[iki]], op.time_reversal)
    end

    τ = _km_orbital_positions()
    # little-group representations d(ĥ, k) = ⟨ψ_mk|ĥψ_nk⟩
    lg = LittleGroupRep{nocc}[]
    for (iki, k) in enumerate(kpts_ibz), (isym, op) in enumerate(symops)
        isequivalent(rotate_kpoint(k, op), k) || continue
        Ck = C[ibz2fbz[iki]]
        S = _km_symmetry_operator(op, k, k)
        d = Ck' * S * _kconj(Ck, op.time_reversal)
        isapprox(d' * d, I; atol = 1.0e-8) ||
            error("little-group matrix not unitary at IBZ kpoint $iki, $(op.comment)")
        push!(lg, LittleGroupRep{nocc}(iki, isym, SMatrix{nocc, nocc, ComplexF64}(d)))
    end

    # orbital representations, see the header comment for the convention
    orbital_reps = map(1:nsym) do isym
        D = _km_inverse_spin_matrix(symops[symops[isym].isym_inv])
        OrbitalRep{2}(isym, SMatrix{2, 2, ComplexF64}(D))
    end

    isym = Isym(
        "Kane-Mele $(group)" * (time_reversal ? " x TR" : "") * ", N = $N", nsym, true, symops,
        nk_ibz, kpts_ibz, nocc, lg, 2, orbital_reps,
    )

    # IBZ overlaps in the global b ordering
    bvecs = get_bvectors(kstencil; fractional = true)
    nb = length(bvecs)
    M_ibz = zeros(ComplexF64, nocc, nocc, nb, nk_ibz)
    for (iki, k) in enumerate(kpts_ibz), (ib, b) in enumerate(bvecs)
        M_ibz[:, :, ib, iki] .= _km_overlap(Csym, kpts, τ, ibz2fbz[iki], k + b)
    end

    # IBZ projections onto the target Kramers pair
    corners, center = _km_target(target)
    A_ibz = zeros(ComplexF64, nocc, 2, nk_ibz)
    for (iki, k) in enumerate(kpts_ibz), s in 1:2
        A_ibz[:, s, iki] .= C[ibz2fbz[iki]]' * _km_target_coefficients(corners, k, s)
    end

    return (;
        km, group, target, lattice, kstencil, kpts, C, Csym, E, symops, isym,
        kpts_ibz, ibz2fbz, fbz2ibz, eig_ibz, M_ibz, A_ibz, corners, center, gap,
    )
end

"""Overlap `⟨u_{m,k}|u_{n,k+b}⟩ = C(k)† diag(e^{-iG·τ}) C(k′)`, `k + b = k′ + G`."""
function _km_overlap(C, kpts, τ, ik::Integer, kpb::AbstractVector)
    ikpb = findfirst(isequivalent(kpb), kpts)
    isnothing(ikpb) && error("k + b is not on the mesh")
    G = kpb - kpts[ikpb]
    fold = [exp(-2π * im * dot(G, τ[i])) for i in 1:4]
    return C[ik]' * Diagonal(fold) * C[ikpb]
end

"""
    $(SIGNATURES)

Full-mesh overlaps and target projections computed *directly* from the
eigenvectors `C` of `data` (eigensolver gauge, unrelated to the
symmetry-unfolded gauge `Csym` that `reconstruct_overlaps` reproduces; pass
`C = data.Csym` for an elementwise comparison). Gauge-invariant
quantities and the spread of the projection gauge must agree with the
reconstructed ones; used by the tests.
"""
function kane_mele_direct_overlaps(data, kstencil::KSpaceStencil; C = data.C)
    τ = _km_orbital_positions()
    nk = length(data.kpts)
    nb = n_bvectors(kstencil)
    nocc = size(data.C[1], 2)
    M = zeros(ComplexF64, nocc, nocc, nb, nk)
    A = zeros(ComplexF64, nocc, 2, nk)
    bvecs = get_bvectors(kstencil; fractional = true)
    for (ik, k) in enumerate(data.kpts)
        for (ib, b) in enumerate(bvecs)
            M[:, :, ib, ik] .= _km_overlap(C, data.kpts, τ, ik, k + b)
        end
        for s in 1:2
            A[:, s, ik] .= C[ik]' * _km_target_coefficients(data.corners, k, s)
        end
    end
    return M, A
end

function _km_assemble(km::KaneMeleModel, data)
    isym = data.isym
    centers = [data.center, data.center]
    sc = SymmetryConstraint(data.kstencil, isym, centers; eig_ibz = data.eig_ibz)
    ks_fbz = globalize_bvector_ordering(data.kstencil)
    M_fbz = reconstruct_overlaps(data.M_ibz, sc)
    E_fbz = unfold_eigvals(data.eig_ibz, [collect(t) for t in sc.fbz2ibz])
    A_fbz = lowdin_orthonormalize(reconstruct_gauges(project_covariant(data.A_ibz, sc), sc))
    frozen = falses(size(E_fbz))
    model = Model(
        data.lattice, collect(_KM_SITES), ["A", "B"], ks_fbz, M_fbz, A_fbz, E_fbz, frozen
    )
    sm = SymmetricModel(model, sc, data.M_ibz)
    return (; model, sm, sc, isym)
end
