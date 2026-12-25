using Wannier
using Wannier.Datasets
using Wannier.AnalyticModels
using LinearAlgebra
using Printf
using WannierIO: read_win, read_nnkp, SpinorHydrogenOrbital
import Crystalline, Spglib

# one line per orbital kind: the quantum numbers that identify it, half-integers as 1/2
fraction(x::Rational) = isone(denominator(x)) ? string(numerator(x)) : "$(numerator(x))/$(denominator(x))"
describe(o::SpinorHydrogenOrbital) = @sprintf("%s ⊗ ½, spin %+d along %s", "spdf"[o.l + 1] * string(o.m), o.spin, string(round.(o.spin_qaxis; digits = 2)))
describe(o::RelativisticHydrogenOrbital) = @sprintf("%s_{%s}, m_j = %s along %s", "spdf"[o.l + 1], fraction(o.j), fraction(o.mj), string(round.(o.zaxis; digits = 2)))
summarize(orbitals) = join(unique(describe.(orbitals)), "\n")

root = dataset"Si2_wyckoff"
win = read_win(joinpath(root, "k8", "16c", "Si2.win"))
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
site_irreps(setting, "8a"; spinful = true)

function suggestions(setting, wyckoff)
    s = site_irreps(setting, wyckoff; spinful = true)
    for (label, irreps) in zip(s.labels, induced_irreps(s, setting))
        combination = first(decompose_band_representation(irreps))
        orbitals = suggest_projections(combination, setting)
        println(combination, ":\n", summarize(orbitals), "\n")
    end
    return
end
suggestions(setting, "8a")

suggestions(setting, "16c")

qhz = QiHughesZhang(; mass = 4.0)
sm = SymmetricModel(qhz, 4; target = :odd, group = Symbol("Pm-3m"))
report = wannier_feasibility(sm)
isfeasible(report)

setting_qhz = standard_setting(sm.crystal; symops = symmetry_operations(sm))
bands = bloch_irreps(sm, setting_qhz)

decompose_band_representation(bands; basis = :projections)

elementary = decompose_band_representation(bands)

orbitals = suggest_projections(first(elementary), setting_qhz)
println(summarize(orbitals))

s_pair = [RelativisticHydrogenOrbital(; center = [0.0, 0.0, 0.0], n = 1, l = 0, j = 1 // 2, mj) for mj in (1 // 2, -1 // 2)]
(isfeasible(wannier_feasibility(sm, orbitals)), isfeasible(wannier_feasibility(sm, s_pair)))

U_ibz = localize(sm, MarzariVanderbilt(), SchurLayout(sm); max_iter = 200, g_tol = 1.0e-8, show_every = 0)
@printf("spread %.4f a², covariance residual %.1e\n", spread(sm, U_ibz).Ω, covariance_residual(U_ibz, sm))

prefix = joinpath(dataset"Bi2Se3_soc", "k4", "Bi2Se3")
superset = read_w90_ibz(prefix; orthonormalize_projections = false)
projections = read_nnkp(prefix * ".nnkp").spinor_projections
centers = unique(o.center for o in projections)
setting_bi2se3 = standard_setting(superset.crystal)
relativistic(center, j) = [RelativisticHydrogenOrbital(; center, n = 1, l = 1, j, mj) for mj in j:-1:(-j)]
p12 = reduce(vcat, relativistic(c, 1 // 2) for c in centers)
p32 = reduce(vcat, relativistic(c, 3 // 2) for c in centers)
length(p12), length(p32)

for (name, candidates) in (("p1/2 ⊕ p3/2", vcat(p12, p32)), ("p1/2", p12), ("p3/2", p32))
    model = SymmetricModel(superset, projections, candidates)
    r = wannier_feasibility(model)
    @printf(
        "%-12s %2d functions, covariance residual %.1e, %s\n", name, n_wannier(model),
        covariance_residual(model.gauges, model),
        isfeasible(r) ? "feasible everywhere" : "infeasible at " * join(string.(kpoint_locus.(Ref(setting_bi2se3), r.kpoints_ibz[infeasible_kpoints(r)])), ", ")
    )
end

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
