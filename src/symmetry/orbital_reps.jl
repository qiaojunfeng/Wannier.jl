using WannierIO: Orbital, HydrogenOrbital, SpinorHydrogenOrbital, AtomicOrbital

export RelativisticHydrogenOrbital, orbital_reps, orbital_reps_mismatch, snap_centers

# Analytic orbital representation matrices D(ĝ) of the trial orbitals.
#
# This file reproduces `get_rotation_matrix` of pw2wannier90.f90 (the
# `rotmat` written to the `Rotation matrix of Wannier functions` section of
# `.isym`) with exact block rotations instead of its 32-point angular
# quadrature. The quadrature itself is exact for the products of harmonics it
# integrates (polynomials up to degree 9, so l <= 4, for any rotation); the
# file's matrices differ from the exact ones by the finite printed digits of
# the pw.x geometry they are built from (up to 1e-6 for threefold axes with a
# 6-digit CELL_PARAMETERS). The exact construction is only as exact as the
# lattice it is given (see R below). Conventions, all in the
# standard Seitz form of `WannierIO.Isym(raw)` (see the header of
# `symops.jl`):
# - ĝ r = W r + v in fractional coordinates; its Cartesian rotation is
#   R = A W A⁻¹ (A: lattice vectors as columns), projected onto O(3). The
#   projection removes the strain of a lattice with few digits (the 7 of a
#   `wannier90 -pp` `.nnkp`) from a rotation about a principal axis of the
#   strain, but not the tilt of other axes (the in-plane twofold axes of a
#   hexagonal cell, by ~1e-8), so `read_w90_ibz` restores the `.win` precision first
#   (`snap_nnkp`).
# - a scalar trial orbital j on site τ_j is w_j(r) = f(|r−τ_j|) Y_j(r−τ_j),
#   with Y_j the real spherical harmonic (or w90 hybrid) in the orbital's local
#   axes `vaxis` (rows x̂, ŷ, ẑ built from `xaxis`, `zaxis` as in
#   pw2wannier90's `set_u_matrix`).
# - (ĝ w_j)(r) = w_j(ĝ⁻¹ r) = Σ_i D_{ij}(ĝ) w_i(r − R_i) with the entry
#   `D_{ij} = ∫ Y_i(x) Y_j(R⁻¹ x) dΩ` (column = original orbital), nonzero only
#   when ĝ τ_j = τ_i + R_i with R_i a lattice vector.
# - for spinor orbitals w_j = Y_j χ_j the entry is multiplied by the spin
#   factor `χ_i† U(R) χ_j` for unitary ĝ and `χ_i† (−iσ_y) conj(U(R)) conj(χ_j)`
#   for antiunitary ĝ (which acts as `D K`); in general a spinor orbital is a
#   coefficient matrix `c[mr, s]` per l block (real harmonic × spin), a
#   product `a χᵀ` for `SpinorHydrogenOrbital`, a spherical spinor Ω_{jlm_j}
#   for `RelativisticHydrogenOrbital`, and ĝ acts as `c ↦ Δ^l 𝒦_g[c] Uᵀ`
#   (`U ↦ (−iσ_y) conj(U)` when antiunitary), the entry being
#   `Σ_l tr(c_i† Δ^l 𝒦_g[c_j] Uᵀ)`. `U` is QE's `find_u` (the
#   SU(2) matrix with positive cos(θ/2), improper R replaced by −R). This is
#   the SU(2) sign choice of the little-group matrices (u(R) or −u(R) for
#   each operation): pw2wannier90's `rotate_evc` rotates the wave functions
#   with `U(R)` (`t_rev_spin · conjg(u_spin)` after conjugation for
#   antiunitary ĝ), it writes the same `U(R)` as the `u` field of the `.isym`
#   operations, and `WannierIO.Isym(raw)` inverts its raw orbital matrix of
#   ĝ⁻¹ into D(ĝ) without changing the sign choice. Another sign choice
#   (e.g. `U(R⁻¹)†`, which differs from `U(R)` by a sign for the twofold
#   rotations and mirrors) relabels double-valued irreps.
# The orbital integral is evaluated exactly: every Y_j is expanded in the
# real harmonics of the Cartesian axes per l block (the local-axes rotation and
# the operation rotation are both least-squares fits of exactly representable
# functions on a fixed point set), so `D_{ij} = Σ_l a_iᵀ Δ^l(R) a_j` with
# `Δ^l(R)` the (2l+1)×(2l+1) block rotation `Y_lm(R⁻¹x) = Σ_m' Δ^l_{m'm} Y_lm'(x)`.

"""
Real spherical harmonic `(l, mr)` of w90's projection table (Table 3.1 of the
Wannier90 user guide, the `ylm_wannier` routine of pw2wannier90) evaluated at
the unit vector `d = (x, y, z)`.
"""
function _real_harmonic(l::Integer, mr::Integer, d)
    x, y, z = d
    if l == 0
        return 1 / sqrt(4π)
    elseif l == 1
        mr == 1 && return sqrt(3 / (4π)) * z
        mr == 2 && return sqrt(3 / (4π)) * x
        mr == 3 && return sqrt(3 / (4π)) * y
    elseif l == 2
        mr == 1 && return sqrt(5 / (16π)) * (3z^2 - 1)
        mr == 2 && return sqrt(15 / (4π)) * x * z
        mr == 3 && return sqrt(15 / (4π)) * y * z
        mr == 4 && return sqrt(15 / (16π)) * (x^2 - y^2)
        mr == 5 && return sqrt(15 / (4π)) * x * y
    elseif l == 3
        mr == 1 && return sqrt(7 / (16π)) * (5z^2 - 3) * z
        mr == 2 && return sqrt(21 / (32π)) * (5z^2 - 1) * x
        mr == 3 && return sqrt(21 / (32π)) * (5z^2 - 1) * y
        mr == 4 && return sqrt(105 / (16π)) * (x^2 - y^2) * z
        mr == 5 && return sqrt(105 / (4π)) * x * y * z
        mr == 6 && return sqrt(35 / (32π)) * (x^2 - 3y^2) * x
        mr == 7 && return sqrt(35 / (32π)) * (3x^2 - y^2) * y
    end
    throw(ArgumentError("unsupported real spherical harmonic (l, mr) = ($l, $mr)"))
end

"""
Expansion of the w90 projection `(l, mr)` in real spherical harmonics, as a
vector of `(l, mr, coefficient)` triples. `l ≥ 0` is a single harmonic;
`l = -1..-5` are the sp, sp2, sp3, sp3d, sp3d2 hybrids of the Wannier90 user
guide (same coefficients as `ylm_wannier`).
"""
function _hybrid_components(l::Integer, mr::Integer)
    s2, s3, s6, s12 = 1 / sqrt(2), 1 / sqrt(3), 1 / sqrt(6), 1 / sqrt(12)
    s, pz, px, py, dz2, dx2y2 = (0, 1), (1, 1), (1, 2), (1, 3), (2, 1), (2, 4)
    term(orb, c) = (orb[1], orb[2], c)
    if l >= 0
        0 <= l <= 3 || throw(ArgumentError("projections with l = $l are not supported (l ≤ 3)"))
        1 <= mr <= 2l + 1 || throw(ArgumentError("mr = $mr out of range for l = $l"))
        return [(l, mr, 1.0)]
    end
    n_hybrids = (2, 3, 4, 5, 6)
    -5 <= l <= -1 || throw(ArgumentError("projections with l = $l are not supported"))
    1 <= mr <= n_hybrids[-l] || throw(ArgumentError("mr = $mr out of range for l = $l"))
    if l == -1
        return [term(s, s2), term(px, mr == 1 ? s2 : -s2)]
    elseif l == -2 || l == -4
        mr == 1 && return [term(s, s3), term(px, -s6), term(py, s2)]
        mr == 2 && return [term(s, s3), term(px, -s6), term(py, -s2)]
        mr == 3 && return [term(s, s3), term(px, 2s6)]
        mr == 4 && return [term(pz, s2), term(dz2, s2)]
        return [term(pz, -s2), term(dz2, s2)]
    elseif l == -3
        signs = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))[mr]
        return [
            term(s, 0.5), term(px, 0.5 * signs[1]), term(py, 0.5 * signs[2]),
            term(pz, 0.5 * signs[3]),
        ]
    else # sp3d2
        mr == 1 && return [term(s, s6), term(px, -s2), term(dz2, -s12), term(dx2y2, 0.5)]
        mr == 2 && return [term(s, s6), term(px, s2), term(dz2, -s12), term(dx2y2, 0.5)]
        mr == 3 && return [term(s, s6), term(py, -s2), term(dz2, -s12), term(dx2y2, -0.5)]
        mr == 4 && return [term(s, s6), term(py, s2), term(dz2, -s12), term(dx2y2, -0.5)]
        mr == 5 && return [term(s, s6), term(pz, -s2), term(dz2, s3)]
        return [term(s, s6), term(pz, s2), term(dz2, s3)]
    end
end

"""
Fixed, well-spread unit vectors (Fibonacci sphere) at which the harmonics are
sampled. Any function in the span of the l ≤ 3 harmonics is recovered exactly
(to roundoff) by a least-squares fit on these points.
"""
function _sphere_points(n::Integer = 32)
    golden = π * (3 - sqrt(5))
    return [
        begin
            z = 1 - 2(i - 0.5) / n
            ρ = sqrt(1 - z^2)
            Vec3{Float64}(ρ * cos(golden * i), ρ * sin(golden * i), z)
        end for i in 1:n
    ]
end

const _SPHERE_POINTS = _sphere_points()

"""Design matrix of the `l` block at the sample points: `B[k, m] = Y_lm(x_k)`."""
_harmonic_design(l::Integer) =
    [_real_harmonic(l, m, x) for x in _SPHERE_POINTS, m in 1:(2l + 1)]

"""
Block rotation `Δ^l(R)` of the real harmonics: `Y_lm(R⁻¹ x) = Σ_m' Δ_{m'm} Y_lm'(x)`.
"""
function _block_rotation(l::Integer, R::AbstractMatrix)
    Rinv = transpose(R)
    rotated = [_real_harmonic(l, m, Rinv * x) for x in _SPHERE_POINTS, m in 1:(2l + 1)]
    return _harmonic_design(l) \ rotated
end

"""
Orthonormal local axes of an orbital as the rows (x̂, ŷ, ẑ) of a 3×3 matrix, following
pw2wannier90's `set_u_matrix` but re-orthonormalizing `xaxis` against `zaxis`
so that the few digits of the `.nnkp` axes do not leak into `D`.
"""
function _local_axes(zaxis, xaxis)
    ẑ = normalize(Vec3{Float64}(zaxis))
    x̂ = Vec3{Float64}(xaxis)
    x̂ = normalize(x̂ - dot(x̂, ẑ) * ẑ)
    ŷ = cross(ẑ, x̂)
    return Mat3{Float64}(vcat(x̂', ŷ', ẑ'))
end

"""
Coefficients of the projection `(l, mr)` with local axes `V` in the real
harmonics of the Cartesian axes, one vector per l block (`Dict(l => coefficients)`).
"""
function _orbital_coefficients(l::Integer, mr::Integer, V::AbstractMatrix)
    coefficients = Dict{Int, Vector{Float64}}()
    for (lb, mb, c) in _hybrid_components(l, mr)
        values = [c * _real_harmonic(lb, mb, V * x) for x in _SPHERE_POINTS]
        block = get!(coefficients, lb) do
            zeros(2lb + 1)
        end
        block .+= _harmonic_design(lb) \ values
    end
    return coefficients
end

"""
Spin-1/2 state polarized along `qaxis`, up (`spin > 0`) or down, with the
phase convention of pw2wannier90's `spinor` function.
"""
function _spinor(qaxis, spin::Integer)
    q = Vec3{Float64}(qaxis)
    θ = acos(q[3] / norm(q))
    φ = atan(q[2], q[1])
    if spin > 0
        return SVector{2, ComplexF64}(cos(θ / 2), cis(φ) * sin(θ / 2))
    else
        return SVector{2, ComplexF64}(-cis(-φ) * sin(θ / 2), cos(θ / 2))
    end
end

"""
    RelativisticHydrogenOrbital(; center, n, l, j, mj, α = 1.0,
                                zaxis = [0, 0, 1], xaxis = [1, 0, 0])

A spin-orbit eigenstate trial orbital: the hydrogen-like radial function of
the Wannier90 projections times the spherical spinor ``Ω_{j l m_j}(θ, φ)``
``= Σ_s ⟨l, m_j − s; ½, s | j, m_j⟩ Y_l^{m_j − s} χ_s`` (complex harmonics
and Clebsch–Gordan coefficients in the Condon–Shortley convention), with
``j = l ± ½``, quantized along the local `zaxis` (azimuth from `xaxis`), the
relativistic ``s_{1/2}, p_{1/2}, p_{3/2}, …`` orbitals. Beside
`WannierIO.HydrogenOrbital` (``Y_{lm}``, no spin) and
`WannierIO.SpinorHydrogenOrbital` (``Y_{lm} χ``, a product with a fixed
spinor), it is the third member of the family, with the same radial labels
`n`, `α`. [`orbital_reps`](@ref) accepts it in place of, or mixed with,
`SpinorHydrogenOrbital`s. Under rotations a ``j = ½`` doublet transforms
with the SU(2) matrix of the operation itself, whatever `l`, and under
inversion with ``(−1)^l``; under time reversal with
``(−1)^l (−iσ_y) K`` relative to a spin-½ pair. Real spherical harmonics
`l ≤ 3` only, no hybrids.

# Fields
$(FIELDS)
"""
Base.@kwdef struct RelativisticHydrogenOrbital <: Orbital
    """projection center, in fractional coordinates"""
    center::Vec3{Float64}

    """principal quantum number ``n > 0`` of the radial function"""
    n::Int

    """orbital angular momentum ``0 ≤ l ≤ 3``"""
    l::Int

    """total angular momentum ``j = l ± 1/2``, as a `Rational` (`1//2`, `3//2`, …)"""
    j::Rational{Int}

    """its projection ``m_j = −j, …, j`` on the local `zaxis`"""
    mj::Rational{Int}

    """positive real number controlling the spread of the radial function"""
    α::Float64 = 1.0

    """quantization axis of ``j``, the polar axis of the harmonics"""
    zaxis::Vec3{Float64} = Vec3(0.0, 0.0, 1.0)

    """axis the azimuthal angle is measured from, orthogonal to `zaxis`"""
    xaxis::Vec3{Float64} = Vec3(1.0, 0.0, 0.0)

    function RelativisticHydrogenOrbital(center, n, l, j, mj, α, zaxis, xaxis)
        0 <= l <= 3 || throw(ArgumentError("l = $l: only 0 ≤ l ≤ 3 is supported, no hybrids"))
        (j == l + 1 // 2 || j == l - 1 // 2) && j > 0 ||
            throw(ArgumentError("j = $j must be l ± 1/2 with l = $l"))
        abs(mj) <= j && denominator(mj) == 2 ||
            throw(ArgumentError("mj = $mj must be a half-odd integer with |mj| ≤ j = $j"))
        return new(center, n, l, j, mj, α, zaxis, xaxis)
    end
end

Base.NamedTuple(o::RelativisticHydrogenOrbital) = (; o.center, o.n, o.l, o.j, o.mj, o.α, o.zaxis, o.xaxis)

"""
Complex spherical harmonics in the real ones of w90's table, per l block:
`Y_l^m = Σ_mr C[mr, m + l + 1] Y_{l,mr}`, Condon–Shortley phase; the real
harmonics `mr = 2m` and `2m + 1` are the cos and sin partners of `|m|`.
"""
function _complex_harmonics(l::Integer)
    C = zeros(ComplexF64, 2l + 1, 2l + 1)
    C[1, l + 1] = 1
    for m in 1:l
        C[2m, l + 1 + m] = (-1)^m / sqrt(2)
        C[2m + 1, l + 1 + m] = (-1)^m * im / sqrt(2)
        C[2m, l + 1 - m] = 1 / sqrt(2)
        C[2m + 1, l + 1 - m] = -im / sqrt(2)
    end
    return C
end

"""Clebsch–Gordan coefficient ``⟨l, m_l; ½, s | j, m_j⟩`` for ``j = l ± ½``."""
function _clebsch_gordan_half(l::Integer, j::Rational, mj::Rational, s::Rational)
    ml = mj - s
    abs(ml) <= l || return 0.0
    plus = sqrt(Float64((l + 2s * mj + 1 // 2) / (2l + 1)))
    minus = sqrt(Float64((l - 2s * mj + 1 // 2) / (2l + 1)))
    return j == l + 1 // 2 ? plus : (s > 0 ? -minus : minus)
end

"""
Coefficient matrices `c[mr, s]` of a spinor orbital per l block, in the real
harmonics of the Cartesian axes and the spin basis of the Cartesian z axis
(`Dict(l => c)`), see the header.
"""
function _spinor_coefficients(p::SpinorHydrogenOrbital)
    χ = _spinor(p.spin_qaxis, p.spin)
    return Dict(
        l => Matrix{ComplexF64}(a * transpose(χ))
            for (l, a) in _orbital_coefficients(p.l, p.m, _local_axes(p.zaxis, p.xaxis))
    )
end

function _spinor_coefficients(p::RelativisticHydrogenOrbital)
    V = _local_axes(p.zaxis, p.xaxis)
    # the orbital is defined in its local axes: the harmonics of the local
    # frame are Y(V x), and the local spin basis is the Cartesian one rotated
    # by the same rotation R = Vᵀ (either sign of the lift, a common phase)
    u = _spin_rotation(transpose(V))
    harmonics = _complex_harmonics(p.l)
    local_real = [_orbital_coefficients(p.l, mr, V)[p.l] for mr in 1:(2p.l + 1)]
    c = zeros(ComplexF64, 2p.l + 1, 2)
    for (is, s) in enumerate((1 // 2, -1 // 2))
        cg = _clebsch_gordan_half(p.l, p.j, p.mj, s)
        iszero(cg) && continue
        ml = Int(p.mj - s)
        orbital = sum(harmonics[mr, ml + p.l + 1] * local_real[mr] for mr in 1:(2p.l + 1))
        c .+= cg * orbital * transpose(u[:, is])
    end
    return Dict(p.l => c)
end

# `WannierIO.AtomicOrbital` (the atom_proj projectors of a `prefix.orb` file)
# stores its coefficients c[mr, s] in the real harmonics of the Cartesian axes
# already; its radial function is identified by species and radial key.
_spinor_coefficients(p::AtomicOrbital) = Dict(p.l => Matrix{ComplexF64}(p.coefficients))

"""Whether a trial orbital has two spin components."""
_is_spinor(::HydrogenOrbital) = false
_is_spinor(::Union{SpinorHydrogenOrbital, RelativisticHydrogenOrbital}) = true
_is_spinor(p::AtomicOrbital) = size(p.coefficients, 2) == 2

"""Coefficients of a spinless trial orbital per l block, as `_orbital_coefficients`."""
_scalar_coefficients(p::HydrogenOrbital) = _orbital_coefficients(p.l, p.m, _local_axes(p.zaxis, p.xaxis))
_scalar_coefficients(p::AtomicOrbital) = Dict(p.l => vec(p.coefficients))

"""
Whether two trial orbitals have the same radial function: `n` and `α` for the
hydrogen-like orbitals, species and radial key for `AtomicOrbital`s.
"""
_same_radial(a::Orbital, b::Orbital; atol::Real) = a.n == b.n && isapprox(a.α, b.α; atol)
_same_radial(a::AtomicOrbital, b::AtomicOrbital; atol::Real) = a.species == b.species && a.radial == b.radial
_same_radial(::AtomicOrbital, ::Orbital; atol::Real) = false
_same_radial(::Orbital, ::AtomicOrbital; atol::Real) = false

"""
Rotation axis (QE `versor` orientation: tip in z > 0, else x > 0, else
y > 0) and angle in degrees (QE `angle_rot`) of a proper rotation `s`.
"""
function _rotation_axis_angle(s::AbstractMatrix)
    eps = 1.0e-7
    if abs(tr(s) + 1) < 1.0e-6
        # 180° rotation: the antisymmetric part vanishes
        axis = [abs(s[i, i] - 1) < eps ? 1.0 : 0.0 for i in 1:3]
        if norm(axis) <= eps
            axis = [sqrt(abs(s[i, i] + 1) / 2) for i in 1:3]
            for i in 1:3, j in (i + 1):3
                if abs(axis[i] * axis[j]) > eps
                    axis[i] = 0.5 * s[i, j] / axis[j]
                end
            end
        end
        angle = 180.0
    else
        axis = [s[3, 2] - s[2, 3], s[1, 3] - s[3, 1], s[2, 1] - s[1, 2]]
        sinθ = clamp(0.5 * norm(axis), -1.0, 1.0)
        oriented = copy(axis)
        if oriented[3] < -eps ||
                (abs(oriented[3]) < eps && oriented[2] < -eps) ||
                (abs(oriented[3]) < eps && abs(oriented[2]) < eps && oriented[1] < -eps)
            oriented = -oriented
        end
        for i in 1:3
            if abs(axis[i]) > eps
                sinθ = copysign(sinθ, axis[i] / oriented[i])
                break
            end
        end
        unit = axis / (2sinθ)
        i = findfirst(k -> abs(unit[k]^2 - 1) > eps, 1:3)
        cosθ = (s[i, i] - unit[i]^2) / (1 - unit[i]^2)
        angle = asind(sinθ)
        if angle < 0
            angle = cosθ < 0 ? 180 - angle : 360 + angle
        elseif cosθ < 0
            angle = 180 - angle
        end
    end
    if axis[3] < -eps ||
            (abs(axis[3]) < eps && axis[1] < -eps) ||
            (abs(axis[3]) < eps && abs(axis[1]) < eps && axis[2] < -eps)
        axis = -axis
    end
    return axis / norm(axis), angle
end

"""
SU(2) matrix representing the Cartesian rotation `R` in spin space, exactly
as QE's `find_u` (`divide_class_so.f90`): improper operations use the proper
rotation `−R`, and of the two SU(2) matrices the one with `cos(θ/2) ≥ 0` is
returned.
"""
function _spin_rotation(R::AbstractMatrix)
    proper = det(R) < 0 ? -R : R
    isapprox(proper, I; atol = 1.0e-8) && return SMatrix{2, 2, ComplexF64}(I)
    axis, angle = _rotation_axis_angle(proper)
    half = deg2rad(angle) / 2
    c, s = cos(half), sin(half)
    u11 = complex(c, -axis[3] * s)
    u12 = complex(-axis[2] * s, -axis[1] * s)
    u = SMatrix{2, 2, ComplexF64}(u11, -conj(u12), u12, conj(u11))
    return c < -1.0e-8 ? -u : u
end

"""Cartesian rotation `A W A⁻¹` of a fractional operation, projected onto O(3)."""
function _cartesian_rotation(W::AbstractMatrix, lattice::AbstractMatrix)
    A = Matrix{Float64}(lattice)
    F = svd(A * W * inv(A))
    return Mat3{Float64}(F.U * F.Vt)
end

"""
    _projection_combination(projections, candidates; atol = 1e-5) -> Matrix

The coefficients `C` that write every orbital of `candidates` as a linear
combination of the orbitals of `projections`, `candidates[i] = Σ_j C[j, i]
projections[j]`, so that a projection matrix ``A = ⟨ψ|g⟩`` computed with
`projections` gives ``A C`` for the candidates. An orbital combines only
orbitals of the same center and radial function (`n` and `α`, or the
species and radial key of `WannierIO.AtomicOrbital`s), through its
coefficients in the real harmonics of each ``l`` block (hybrids span several
blocks); for spinor orbitals (`SpinorHydrogenOrbital`,
[`RelativisticHydrogenOrbital`](@ref), in either list) through the
coefficient matrices of `_spinor_coefficients`, so that the relativistic
``p_{1/2}`` and ``p_{3/2}`` orbitals of a site are complex combinations of
its ``p ⊗ ½`` spinor projections (`C` is then complex). A candidate outside
the span throws. Centers match to `atol`, by default the five decimals of
an `.nnkp` file, so that candidates generated at exact Wyckoff coordinates
find their projections; see [`snap_centers`](@ref) for the exact repair.
"""
function _projection_combination(
        projections::AbstractVector{<:Orbital}, candidates::AbstractVector{<:Orbital};
        atol::Real = 1.0e-5,
    )
    spinors = all(_is_spinor, projections)
    spinors || !any(_is_spinor, projections) ||
        throw(ArgumentError("the projections must all be spinor orbitals or all spinless"))
    all(c -> _is_spinor(c) == spinors, candidates) ||
        throw(ArgumentError("the candidates must be spinor orbitals exactly when the projections are"))
    coefficients(p) = spinors ? Dict(l => vec(transpose(c)) for (l, c) in _spinor_coefficients(p)) :
        _scalar_coefficients(p)
    basis = coefficients.(projections)
    real_harmonics = !spinors && all(o -> o isa HydrogenOrbital, projections) && all(o -> o isa HydrogenOrbital, candidates)
    C = zeros(real_harmonics ? Float64 : ComplexF64, length(projections), length(candidates))
    for (i, c) in enumerate(candidates)
        same_site = findall(
            p -> isapprox(p.center, c.center; atol) && _same_radial(p, c; atol), projections
        )
        isempty(same_site) && throw(
            ArgumentError("candidate $i has no projection at its center $(c.center) with the same radial function"),
        )
        target = coefficients(c)
        ls = sort!(unique(vcat(collect(keys(target)), [l for j in same_site for l in keys(basis[j])])))
        stack_blocks(coeffs) = reduce(vcat, [get(coeffs, l, zeros(eltype(C), (2l + 1) * (spinors ? 2 : 1))) for l in ls])
        b = stack_blocks(target)
        G = reduce(hcat, [stack_blocks(basis[j]) for j in same_site])
        x = G \ b
        norm(G * x - b) <= 1.0e-8 * max(1, norm(b)) || throw(
            ArgumentError(
                "candidate $i ($(_orbital_label(c)) at $(c.center)) is not a combination of the " *
                    "projections at its center",
            ),
        )
        C[same_site, i] = x
    end
    return C
end

_orbital_label(o::Union{HydrogenOrbital, SpinorHydrogenOrbital}) = "l = $(o.l), m = $(o.m)"
_orbital_label(o::RelativisticHydrogenOrbital) = "l = $(o.l), j = $(o.j), mj = $(o.mj)"
_orbital_label(o::AtomicOrbital) = "$(o.species), radial key $(o.radial), l = $(o.l), $(o.label)"

"""
    orbital_reps(projections, symops, lattice; atol = 1e-4, atol_zero = 1e-10)
    orbital_reps(nnkp, symops; kwargs...)

Exact orbital representation matrices ``D(ĝ)`` of the trial orbitals for every
symmetry operation, a drop-in replacement for the numerically integrated
`orbital_reps` of a `.isym` file (`WannierIO.Isym`).

`projections` are the `HydrogenOrbital`s (or `SpinorHydrogenOrbital`s) of the
`.nnkp` file, spinor orbitals mixing `SpinorHydrogenOrbital`s and
[`RelativisticHydrogenOrbital`](@ref)s, or the `WannierIO.AtomicOrbital`s of a
`prefix.orb` file (the `atom_proj` projectors of pw2wannier90, whose
coefficients are given in the real harmonics of the Cartesian axes and whose
radial function is identified by species and radial key), `symops` the operations of
`read_isym` (standard Seitz convention), and `lattice` has the lattice
vectors as columns. The
second form takes the parsed `.nnkp` dictionary (`read_nnkp`) and uses its
`spinor_projections` block when present, `projections` otherwise, with its
lattice. The 7 digits of a `wannier90 -pp` lattice tilt the in-plane
twofold axes of a hexagonal cell by ~1e-8: pass `snap_nnkp(nnkp, win)`
([`snap_nnkp`](@ref)) for exact matrices, as `read_w90_ibz` does.

The returned `Vector{WannierIO.OrbitalRep}` follows the convention of
`Isym.orbital_reps`: entry `ig` is ``D(ĝ_{ig})``, in the order of `symops`, with
``ĝ w_n = Σ_{n'} D_{n'n} w_{n'}(r − R_{n'})`` (column = original orbital; an
antiunitary ĝ acts as `D K`), the inverse of the matrix pw2wannier90's
`get_rotation_matrix` writes for the inverse operation, as
`WannierIO.Isym(raw)` returns it. The entry `(i, j)` is
``∫ Y_i(x) Y_j(R⁻¹x) dΩ`` over the unit sphere, with `R` the Cartesian
rotation of ĝ and `Y` the real spherical harmonics (l = 0..3) or w90 hybrids
(sp, sp2, sp3, sp3d, sp3d2) in each orbital's `zaxis`/`xaxis` local axes; for
spinors it is multiplied by ``χ_i^† U(R) χ_j`` for unitary ĝ and
``χ_i^† (−iσ_y) \\overline{U(R)}\\, \\overline{χ_j}`` for antiunitary
(time-reversal) ĝ, with `U(R)` the SU(2) matrix of the rotation, of the sign
of the `u` field of the operation, and ``χ`` the spinor of
`spin_qaxis`/`spin` (for a `RelativisticHydrogenOrbital` the spherical
spinor takes the place of ``Y χ``, see its docstring). For `.isym`
operations `u` is QE's choice (`find_u`) and
the SU(2) sign choice of the little-group matrices, so `d` and `D` share one
double-group factor system; operations built by hand carry their own sign
choice in `u`, which `D` follows. Unlike the file, the
angular integrals are computed exactly: the harmonics are expanded per l
block and rotated with exact (2l+1)×(2l+1) block rotation matrices, so the
result is unitary and satisfies the group multiplication law to roundoff for
every crystal system. The file's matrices carry the finite printed digits of
the geometry they are built from, ``10^{-7}``–``10^{-6}`` for threefold axes;
its 32-point angular quadrature is exact for ``l ≤ 4``.

An entry is nonzero only when ĝ maps the center of orbital `j` onto the
center of orbital `i` modulo a lattice vector (matched with `atol`, as
[`WannierSymmetry`](@ref) does) and both orbitals have the same radial
function (`n` and `α`, or species and radial key), so that two shells of one site, e.g. an `s` and a
second `s` with `n = 2`, are distinct orthogonal orbitals; entries below `atol_zero` in modulus are set
to exact zeros so the sparsity pattern is clean. Throws an `ArgumentError`
when some center has no image among the centers (the projections are not a
symmetric set), when the orbitals on a site are not closed under an
operation (a non-unitary `D`), or for unsupported `l`.
"""
function orbital_reps(
        projections::AbstractVector{<:Orbital},
        symops::AbstractVector{SymOp},
        lattice::AbstractMatrix;
        atol::Real = 1.0e-4,
        atol_zero::Real = 1.0e-10,
    )
    n = length(projections)
    n > 0 || throw(ArgumentError("need at least one projection"))
    spinors = all(_is_spinor, projections)
    spinors || !any(_is_spinor, projections) ||
        throw(ArgumentError("the projections must all be spinor orbitals or all spinless"))
    centers = [Vec3{Float64}(p.center) for p in projections]
    coefficients = if spinors
        [_spinor_coefficients(p) for p in projections]
    else
        [_scalar_coefficients(p) for p in projections]
    end
    ls = sort!(unique(l for c in coefficients for l in keys(c)))

    return map(symops) do op
        R = _cartesian_rotation(op.W, lattice)
        Δ = Dict(l => _block_rotation(l, R) for l in ls)
        # spin action: the exact SU(2) matrix of R with the sign choice of the
        # operation's `u` (find_u(R) for `.isym` operations, whose printed `u`
        # is only accurate to the file precision), T·conj(u) after conjugation
        # for antiunitary ones (pw2wannier90's `rotate_evc`)
        spin_rotation = if !spinors
            nothing
        else
            u = _spin_rotation(R)
            real(tr(u' * op.u)) < 0 && (u = -u)
            op.time_reversal ? _TIME_REVERSAL_SPIN * conj.(u) : u
        end
        D = zeros(ComplexF64, n, n)
        for j in 1:n
            image = op.W * centers[j] + op.v
            partners = findall(c -> isapprox(image - c, round.(image - c); atol), centers)
            isempty(partners) && throw(
                ArgumentError(
                    "symmetry operation $(op.ig) maps the center $(centers[j]) of " *
                        "projection $j to $image, which is not a projection center " *
                        "(modulo lattice vectors, atol = $atol)",
                ),
            )
            # the operation acting on the coefficients of orbital j (spin part)
            cj = if spinors
                Dict(l => _kconj(c, op.time_reversal) * transpose(spin_rotation) for (l, c) in coefficients[j])
            else
                # real for the hydrogen-like orbitals, complex for an AtomicOrbital in general
                Dict(l => _kconj(c, op.time_reversal) for (l, c) in coefficients[j])
            end
            for i in partners
                # orbitals of different radial functions (`n`, `α`) on one site
                # are distinct, orthogonal trial functions, as in
                # `_projection_combination`: without this, two s-like spinors on
                # a site would be indistinguishable and D non-unitary
                _same_radial(projections[i], projections[j]; atol) || continue
                value = zero(ComplexF64)
                for (l, aj) in cj
                    ai = get(coefficients[i], l, nothing)
                    isnothing(ai) && continue
                    value += dot(ai, Δ[l], aj)   # tr(aᵢ† Δ aⱼ) for coefficient matrices
                end
                D[i, j] = abs(value) < atol_zero ? zero(value) : value
            end
        end
        deficit = opnorm(D' * D - I)
        deficit < 1.0e-6 || throw(
            ArgumentError(
                "symmetry operation $(op.ig) does not map the projections onto " *
                    "themselves (‖D†D − I‖ = $deficit): the orbitals on each site must " *
                    "span a representation of the site symmetry",
            ),
        )
        OrbitalRep(D)
    end
end

function orbital_reps(nnkp::WannierIO.Nnkp, symops::AbstractVector{SymOp}; kwargs...)
    projections = something(nnkp.spinor_projections, nnkp.projections, Some(nothing))
    isnothing(projections) &&
        throw(ArgumentError("the nnkp has neither `projections` nor `spinor_projections`"))
    return orbital_reps(projections, symops, nnkp.lattice; kwargs...)
end

"""
    orbital_reps_mismatch(reps_a, reps_b) -> Float64

Largest entrywise deviation `max |D_a(ĝ) − D_b(ĝ)|` between two sets of
orbital representation matrices in the same operation order (e.g. the analytic
[`orbital_reps`](@ref) and the `orbital_reps` read from a `.isym` file).
Deviations at the 1e-7–1e-6 level come from the finite printed digits of the
geometry of the files;
O(1) deviations signal a convention mismatch (different `mr` ordering, local
axes, or spinor phase).
"""
function orbital_reps_mismatch(
        reps_a::AbstractVector{<:OrbitalRep}, reps_b::AbstractVector{<:OrbitalRep}
    )
    length(reps_a) == length(reps_b) || throw(
        DimensionMismatch("$(length(reps_a)) vs $(length(reps_b)) representation matrices")
    )
    return maximum(zip(reps_a, reps_b); init = 0.0) do (a, b)
        size(a.D) == size(b.D) || throw(
            DimensionMismatch("representation sizes $(size(a.D)) vs $(size(b.D)) differ")
        )
        maximum(abs, a.D - b.D)
    end
end

"""
    snap_centers(centers, atoms_frac; atol = 1e-4, atol_rational = 1e-5,
                 denominators = (1, 2, 3, 4, 6, 8))

Restore the full precision of Wannier-function centers printed with five
decimals in a `.nnkp` file. Each fractional center is replaced by the atom
position in `atoms_frac` (positions, or `label => position` pairs as in
`read_win`) that coincides with it modulo a lattice vector within `atol`,
keeping the center's own cell image. Otherwise every coordinate within
`atol_rational` of a fraction `p/q` with `q` in `denominators` (Wyckoff
coordinates such as 1/3, 1/8, or the `f=` bond centers of w90) is snapped to
that fraction, the smallest denominator first. Coordinates matching neither
are kept. `read_w90_ibz` applies this to the `.nnkp` centers by default.
"""
function snap_centers(
        centers::AbstractVector,
        atoms_frac::AbstractVector;
        atol::Real = 1.0e-4,
        atol_rational::Real = 1.0e-5,
        denominators = (1, 2, 3, 4, 6, 8),
    )
    positions = [Vec3{Float64}(a isa Pair ? last(a) : a) for a in atoms_frac]
    return map(centers) do center
        c = Vec3{Float64}(center)
        for p in positions
            shift = round.(c - p)
            isapprox(c - p, shift; atol) && return p + shift
        end
        return map(x -> _snap_rational(x, denominators, atol_rational), c)
    end
end

function _snap_rational(x::Real, denominators, atol::Real)
    for q in denominators
        p = round(x * q)
        abs(x - p / q) <= atol && return p / q
    end
    return Float64(x)
end
