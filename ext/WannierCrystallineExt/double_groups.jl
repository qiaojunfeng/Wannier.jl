# Names of the double-valued irreps: Crystalline's tables carried to the
# operations of a setting.
#
# The spinful band representations are induced numerically (`induction.jl`),
# with the SU(2) matrices `S` of the operations; only their names come from
# Crystalline: the irreps of the double little groups (`Γ₆ˢ`) and of the
# double site groups (`E₁gˢ`, Mulliken), where a trailing `ˢ` stands for the
# bar of the Bilbao Crystallographic Server (BCS).
#
# A double-group operation of Crystalline is a spatial operation of the
# standard setting with one of its two SU(2) matrices. Ours is matched to it
# by both: the rotation in the standard setting, and `S` carried to the
# Cartesian frame of Crystalline's SU(2) matrices. That frame is fixed by
# the conventional cell (𝐚 along x, 𝐛 in the xy plane), and for trigonal and
# hexagonal groups turned by the twofold rotation about (1, 1, 0) (the
# frame of Altmann and Herzig that the BCS uses; docstring of
# `Crystalline.SU2`).
#
# As for the spinless irreps (`irreps.jl`), the physical characters are the
# complex conjugates of the tabulated ones.

_double_bandreps(setting::StandardSetting, time_reversal) =
    bandreps(setting.spacegroup_number, Val(3); spinful = Val(true), timereversal = time_reversal)

"""
The double little-group irreps of Crystalline at the maximal kpoints of the
setting's group, by kpoint label (coreps when `time_reversal`).
"""
_double_irreps(setting::StandardSetting, time_reversal) = Dict(
    klabel(first(lgirs)) => lgirs for lgirs in Crystalline.irreps(first(_double_bandreps(setting, time_reversal)).n)
)

"""
The SU(2) matrix `U` that carries a spin matrix of the setting's Cartesian
frame to the frame of Crystalline's double groups, `S ↦ U S U'`.
"""
function _crystalline_frame(setting::StandardSetting)
    # Q turns the standard conventional cell A P⁻¹ into its orientation with
    # 𝐚 along x and 𝐛 in the xy plane; spin follows its proper part
    F = qr(Matrix(setting.lattice) * inv(Matrix(setting.transformation)))
    Q = transpose(Matrix(F.Q) * Diagonal(sign.(diag(F.R))))
    U = Matrix{ComplexF64}(Wannier._spin_rotation(M3(Q)))
    143 <= setting.spacegroup_number <= 194 || return U
    return Wannier._spin_rotation(M3(0, 1, 0, 1, 0, 0, 0, 0, -1)) * U
end

"""
Index in `dops` of the double-group operation with rotation `W` (standard
setting) and SU(2) matrix `S` (Crystalline's frame).
"""
function _double_operation(dops, W, S)
    io = findfirst(dops) do d
        isapprox(M3(rotation(d.op)), W; atol = 1.0e-8) && isapprox(tr(S' * d.su2), 2; atol = 1.0e-6)
    end
    isnothing(io) && error("no double-group operation of Crystalline has rotation $W and SU(2) matrix $S")
    return io
end

"""
The physical characters, on `ops[hs]` at the canonical kpoint `k = Pᵀ kv`,
of the double little-group irreps `lgirs` of Crystalline, and their labels.
"""
function _irreducible_basis(setting::StandardSetting, ops, hs, lgirs)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    lg = group(first(lgirs))
    kv = V3(Crystalline.position(lg)())
    dops = operations(lg)
    2 * length(hs) == length(dops) || error(
        "the little group of $(klabel(lg)) has $(length(hs)) operations in the input setting, its double group $(length(dops))"
    )
    U = _crystalline_frame(setting)
    mats = [lgir() for lgir in lgirs]
    characters = [zeros(ComplexF64, length(hs)) for _ in lgirs]
    for (c, h) in enumerate(hs)
        W, w = _to_std(P, p, (M3(ops[h].W), ops[h].v))
        io = _double_operation(dops, W, U * ops[h].S * U')
        t = w - V3(translation(dops[io].op))
        _isint(P \ t) || error("little-group operations at $(klabel(lg)) differ by a non-lattice translation $t")
        for a in eachindex(lgirs)
            characters[a][c] = conj(tr(mats[a][io]) * cispi(2 * dot(kv, t)))
        end
    end
    return characters, collect(String, Crystalline.label.(lgirs))
end

"""The dimension of every double-valued irrep at the maximal kpoints of the setting's group."""
_double_irrep_dimensions(setting::StandardSetting, time_reversal) = _irrep_dimensions(_double_bandreps(setting, time_reversal))

"""
Mulliken labels of the site coreps `reps` (irreps without `time_reversal`),
all at one site: those of the double site group of Crystalline at the
representative of the Wyckoff position, onto which a space-group operation
carries the site.
"""
function _site_corep_labels(setting::StandardSetting, ops, reps, time_reversal)
    isempty(reps) && return String[]
    τ0 = first(reps).τ0
    all(e -> e.τ0 == τ0, reps) || error("the site coreps are not at one site")
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    sgnum = setting.spacegroup_number
    sg = _spacegroup(sgnum)
    wps = wyckoffs(sgnum, Val(3))
    x = P * τ0 + p
    wp = _wyckoff_position(sg, wps, [orbit(sg, w) for w in wps], V3(mod.(x, 1)); atol = _position_atol(setting.symprec))
    found = _onto_representative(sg, wp, x)
    isnothing(found) && error("the site $τ0 is not on the orbit of Wyckoff position $(_wyckoff_label(wp))")
    g = found[2]                                  # ĝ x is the representative
    Wg, Sg = M3(rotation(g)), Matrix{ComplexF64}(Crystalline.SU2(g, sgnum))
    siteg = Crystalline.sitegroup(Crystalline.spacegroup(sgnum, Val(3); spinful = Val(true)), wp)
    siteirs = Crystalline.siteirreps(siteg; mulliken = true)
    time_reversal && (siteirs = realify(siteirs))
    dops = operations(siteg)
    _, _, stabilizer = _orbit(ops, τ0)
    2 * length(stabilizer) == length(dops) || error(
        "the site group of $(_wyckoff_label(wp)) has $(length(stabilizer)) operations in the input setting, its double group $(length(dops))"
    )
    U = _crystalline_frame(setting)
    # ĥ of the site group of x is ĝ⁻¹ ĥ_r ĝ, with ĥ_r of the representative
    at = map(stabilizer) do h
        W, _ = _to_std(P, p, (M3(ops[h].W), ops[h].v))
        _double_operation(dops, Wg * W * inv(Wg), Sg * U * ops[h].S * U' * Sg')
    end
    characters = [[conj(tr(ir.matrices[io])) for io in at] for ir in siteirs]
    return map(reps) do e
        a = findfirst(χ -> isapprox(χ, e.site_character; atol = 1.0e-6), characters)
        isnothing(a) && error("a site corep of $(_wyckoff_label(wp)) matches no double-valued site irrep of Crystalline")
        Crystalline.label(siteirs[a])
    end
end
