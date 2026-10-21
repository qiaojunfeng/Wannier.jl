# # Band representations: relativistic orbitals

#=
```@meta
CurrentModule = Wannier
```
=#

#=
Wannier90 spinor projections are products ``Y_{lm}\,χ_σ`` of a real
harmonic and a fixed spinor: a ``p`` shell with spin gives six functions,
``p_x, p_y, p_z`` each up and down. With spin-orbit coupling the states of a
shell are not organized that way but by the total angular momentum ``j =
l ± ½``: the ``p`` shell splits into the ``p_{1/2}`` doublet and the
``p_{3/2}`` quartet. A group of bands that carries only one of them is a
perfectly good atomic insulator, yet no set of spinor projections represents
it, because every spinor projection of the shell has weight in both.

[`RelativisticHydrogenOrbital`](@ref) is the trial orbital for this case:
the hydrogen-like radial function of the other projections times the
spherical spinor ``Ω_{j l m_j}``, the ``s_{1/2}, p_{1/2}, p_{3/2}, …``
orbitals of the Dirac atom. This tutorial shows

1. which site coreps of a crystal need them, read off from the symmetry
   alone ([`site_irreps`](@ref), [`suggest_projections`](@ref));
2. a four-band model whose occupied bands are a ``p_{1/2}`` doublet, where the
   decomposition into spinor projections fails and the relativistic one
   succeeds;
3. how to build their initial gauge from one `.iamn` of ordinary spinor
   projections, since `pw2wannier90.x` cannot compute them directly.
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using Wannier.AnalyticModels
using LinearAlgebra
using Printf
using WannierIO: read_win, read_nnkp, SpinorHydrogenOrbital
import Crystalline, Spglib

## one line per orbital kind: the quantum numbers that identify it, half-integers as 1/2
fraction(x::Rational) = isone(denominator(x)) ? string(numerator(x)) : "$(numerator(x))/$(denominator(x))"
describe(o::SpinorHydrogenOrbital) = @sprintf("%s ⊗ ½, spin %+d along %s", "spdf"[o.l + 1] * string(o.m), o.spin, string(round.(o.spin_qaxis; digits = 2)))
describe(o::RelativisticHydrogenOrbital) = @sprintf("%s_{%s}, m_j = %s along %s", "spdf"[o.l + 1], fraction(o.j), fraction(o.mj), string(round.(o.zaxis; digits = 2)))
summarize(orbitals) = join(unique(describe.(orbitals)), "\n")

#=
## 1. Site coreps that spinor projections cannot carry

Diamond Si (space group ``Fd\bar 3m``) has atoms on 8a with site symmetry
``\bar 43m`` and bond centers on 16c with ``\bar 3m``. With spin, the
site representations of a shell are *double-valued coreps*, labelled
numerically here (`2b(p½)`: the second two-dimensional corep of the site,
first found in the ``p ⊗ ½`` shell), since Crystalline carries no
double-group tables.
=#
root = dataset"Si2_wyckoff"
win = read_win(joinpath(root, "k8", "16c", "Si2.win"))
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
site_irreps(setting, "8a"; spinful = true)

#=
At ``\bar 43m`` the ``p ⊗ ½`` shell splits into `2b(p½)` and `4a(p½)`
(``\bar Γ_7 ⊕ \bar Γ_8`` in the BCS notation), two and four dimensional: the
``p_{1/2}`` doublet and the ``p_{3/2}`` quartet. For each
corep, [`suggest_projections`](@ref) looks for a copy among the spinor
projections of the shell first, then among the relativistic orbitals, in
symmetry-adapted local axes, and checks the suggestion by induction at every
maximal kpoint:
=#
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

#=
Only the ``s`` pair `2a(s½)` is a spinor projection; `2b(p½)` is the
``p_{1/2}`` doublet and `4a(p½)` the ``p_{3/2}`` quartet (the decomposition
names the quartet's position 8b, the equivalent diamond site of the other
sublattice). At the bond centers the picture is richer: the axis of the
site is a threefold axis, and a corep can be a pure ``m_j`` subset of a
multiplet quantized along it. `2b(p½)` (``\bar Γ_4^-``) has a
spinor-projection copy, ``p_z ⊗ ½`` along the bond, which is preferred over
the equivalent ``p_{1/2}``; `2c(p½)`, the Kramers pair ``\bar Γ_5^- \bar
Γ_6^-``, is ``m_j = ±3/2`` of ``p_{3/2}`` on that axis and has no
spinor-projection form, and neither has its even counterpart `2d(d½)`,
``m_j = ±3/2`` of ``d_{3/2}``, first found in the ``d ⊗ ½`` shell.
=#
suggestions(setting, "16c")

#=
## 2. A ``p_{1/2}`` atomic insulator

The lattice Dirac model of Qi, Hughes and Zhang ([`QiHughesZhang`](@ref AnalyticModels.QiHughesZhang)) has
an ``s_{1/2}`` and a ``p_{1/2}`` doublet on a simple cubic site. For
`mass = 4` the gap never closes and the occupied pair is the ``p_{1/2}``
doublet everywhere: a trivial insulator whose two Wannier functions are
relativistic orbitals. The symmetry-reduced model on a ``4^3`` mesh under
``O_h × Θ``, with the odd doublet as target, is feasible at every kpoint:
=#
qhz = QiHughesZhang(; mass = 4.0)
sm = SymmetricModel(qhz, 4; target = :odd, group = Symbol("Pm-3m"))
report = wannier_feasibility(sm)
isfeasible(report)

# The band irreps at the maximal kpoints, in the setting fixed by the
# constraint group:
setting_qhz = standard_setting(sm.crystal; symops = symmetry_operations(sm))
bands = bloch_irreps(sm, setting_qhz)

#=
Decomposed over the band representations that spinor projections can
induce (`basis = :projections`, site irrep ⊗ ½), nothing fits: the ``s ⊗ ½``
pair has the wrong parity and ``p ⊗ ½`` has six bands. Over the elementary
band representations, the occupied pair is the ``p_{1/2}`` corep of the
site, and the suggested orbitals are relativistic:
=#
decompose_band_representation(bands; basis = :projections)
#
elementary = decompose_band_representation(bands)
#
orbitals = suggest_projections(first(elementary), setting_qhz)
println(summarize(orbitals))

# They pass the pointwise test on the model's bands, where the ``s_{1/2}``
# pair fails at every time-reversal-invariant momentum:
s_pair = [RelativisticHydrogenOrbital(; center = [0.0, 0.0, 0.0], n = 1, l = 0, j = 1 // 2, mj) for mj in (1 // 2, -1 // 2)]
(isfeasible(wannier_feasibility(sm, orbitals)), isfeasible(wannier_feasibility(sm, s_pair)))

# Localizing the feasible target gives the two ``p_{1/2}`` Wannier functions
# of the site, with a spread far below the lattice constant squared:
U_ibz = localize(sm, MarzariVanderbilt(), SchurLayout(sm); max_iter = 200, g_tol = 1.0e-8, show_every = 0)
@printf("spread %.4f a², covariance residual %.1e\n", spread(sm, U_ibz).Ω, covariance_residual(U_ibz, sm))

#=
## 3. Relativistic targets from a spinor `.iamn`

`pw2wannier90.x` writes projections onto ``Y_{lm} χ_σ`` only. Since every
relativistic orbital of a shell is a fixed (Clebsch–Gordan) combination of
the shell's spinor projections, one `.iamn` of the full shells serves every
relativistic target: [`SymmetricModel(sm, projections, candidates)`](@ref)
recombines the raw projection columns, projects them onto the covariant
subspace of the new target and Löwdin-orthonormalizes them, as it does for
hybrids and local-axes rotations of scalar orbitals.

The Bi₂Se₃ dataset has the 18 occupied ``p`` bands with 18 Se ``p ⊗ ½``
projections; it is read without orthonormalizing them, so that the raw
columns can be combined:
=#
prefix = joinpath(dataset"Bi2Se3_soc", "k4", "Bi2Se3")
superset = read_w90_ibz(prefix; orthonormalize_projections = false)
projections = read_nnkp(prefix * ".nnkp").spinor_projections
centers = unique(o.center for o in projections)
setting_bi2se3 = standard_setting(superset.crystal)
relativistic(center, j) = [RelativisticHydrogenOrbital(; center, n = 1, l = 1, j, mj) for mj in j:-1:(-j)]
p12 = reduce(vcat, relativistic(c, 1 // 2) for c in centers)
p32 = reduce(vcat, relativistic(c, 3 // 2) for c in centers)
length(p12), length(p32)

#=
The ``p_{1/2} ⊕ p_{3/2}`` set spans the same space as the spinor projections,
so its model inherits their verdict, the ``\mathbb Z_2`` band inversion at Γ
(see the Bi₂Se₃ tutorial), and with it a starting gauge that cannot be
covariant at Γ: the covariant projection of the trial functions is rank
deficient there and its Löwdin completion is arbitrary. The ``p_{1/2}``-only
and ``p_{3/2}``-only sets are six- and twelve-function targets of the same
bands, built without a second `pw2wannier90.x` run; both pass the pointwise
test on the 18 bands (as partial targets of a disentanglement would) and
their starting gauges are exactly covariant.
=#
for (name, candidates) in (("p1/2 ⊕ p3/2", vcat(p12, p32)), ("p1/2", p12), ("p3/2", p32))
    model = SymmetricModel(superset, projections, candidates)
    r = wannier_feasibility(model)
    @printf(
        "%-12s %2d functions, covariance residual %.1e, %s\n", name, n_wannier(model),
        covariance_residual(model.gauges, model),
        isfeasible(r) ? "feasible everywhere" : "infeasible at " * join(string.(kpoint_locus.(Ref(setting_bi2se3), r.kpoints_ibz[infeasible_kpoints(r)])), ", ")
    )
end

#=
## Summary

- A double-valued site corep need not be (site irrep) ⊗ ½; the ``j = l ± ½``
  multiplets and their ``m_j`` subsets along a rotation axis fill the gap.
- [`suggest_projections`](@ref) now returns `RelativisticHydrogenOrbital`s
  exactly when spinor projections cannot carry a corep, so the type of the
  result says whether ``j`` matters for the bands at hand.
- Their `.amn` is a recombination of the spinor projections of the shell:
  compute the full shells once, then build any relativistic target from
  them.
=#
