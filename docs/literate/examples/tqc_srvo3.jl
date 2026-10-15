# # Band representations: SrVO₃ crystal field and band labels

#=
```@meta
CurrentModule = Wannier
```
=#

#=
SrVO₃ is the textbook correlated metal: a cubic perovskite (``Pm\bar 3m``)
whose three bands at the Fermi level are the V ``t_{2g}`` states, separated
from the O 2p bands below and, at every kpoint, from the ``e_g`` bands above.
This tutorial walks through the band-representation tools of Wannier.jl on
this simple case, from the local question (which site irreps does the V d
shell carry?) to the global one (which band representation do the three bands
form, and which trial orbitals realize it?), and ends with irrep labels along
the DFT band path. Every number printed below is compared with the value
shipped in the `reference/` folder of the dataset.

We will

1. find the standard setting, in which Wyckoff letters and irrep labels are
   defined
2. split the V d and O p shells in the crystal field of their sites
3. label the ``t_{2g}`` bands at Γ, X, M, R, decompose them into a band
   representation, and turn it into projections
4. test the projections for feasibility, before and after the `.amn`
5. load the symmetry-adapted Wannier functions (SAWF) and their spreads
6. label the Wannier-interpolated bands along the DFT path
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles

root = dataset"SrVO3"
reference_dir = joinpath(root, "reference")
readdir(root)

#=
Two targets, each with its own band window, on the Γ-centred ``4^3`` and
``6^3`` meshes (both contain Γ, X, M, R): `t2g` (the three isolated
``t_{2g}`` bands, 3 WFs) and `dp` (V d + O p, 14 WFs disentangled from 29
bands with a frozen window). Every file of `kN/<target>/` depends on the
band window, so each mesh and target is read on its own.
=#
prefix(mesh, target) = joinpath(root, "k$mesh", target, "SrVO3")
build(mesh, target) = read_w90_ibz(prefix(mesh, target))

#=
## The standard setting

Loading `Crystalline` and `Spglib` activates the band-representation
extension (`import`, not `using`, to avoid name clashes).
[`standard_setting`](@ref) finds the space group and the change of setting
to the conventional one of the Bilbao Crystallographic Server (BCS).
=#
import Crystalline, Spglib
win = read_win(prefix(4, "t2g") * ".win")
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))

#=
The input files put V at the origin; the standard setting shifts the origin
by ``(\tfrac12, \tfrac12, \tfrac12)`` and puts Sr on `1a`, V on `1b` and O on
`3c`. Both origins are equally standard: they are related by an element of
the Euclidean normalizer of ``Pm\bar 3m``, which swaps `1a` ↔ `1b` and `3c`
↔ `3d` and relabels the irreps at X, M and R. Wyckoff letters and irrep
labels are therefore meaningful only together with a setting, and
[`standard_setting`](@ref) fixes one by putting the atoms on the lowest
letters. We come back to the other choice below.

## Crystal-field splitting

[`decompose_site_orbitals`](@ref) splits the ``2l+1`` real harmonics of a
shell into the irreps of the site-symmetry group, and gives the real
harmonics that carry each irrep in adapted local axes. At the octahedral V
site (``m\bar 3m``) the d shell splits into ``E_g + T_{2g}``: ``d_{z^2},
d_{x^2-y^2}`` point at the O neighbors, ``d_{xz}, d_{yz}, d_{xy}`` between
them.
=#
V = findfirst(==("V"), setting.atom_labels)
O = findfirst(==("O"), setting.atom_labels)
decompose_site_orbitals(setting, V, 2)

# The O site (`3c`, ``4/mmm``) has a lower symmetry, with its fourfold axis
# along the V–O–V bond: the p shell splits into the σ orbital along the bond
# (``A_{2u}``) and the π pair perpendicular to it (``E_u``),
decompose_site_orbitals(setting, O, 1)

# and a d shell would split into four irreps instead of two:
decompose_site_orbitals(setting, O, 2)

# Not every irrep of a shell is carried by a subset of its real harmonics in
# some local axes. The V f shell splits into ``A_{2u} + T_{1u} + T_{2u}``;
# only ``A_{2u}`` (``f_{xyz}``) is a single harmonic, and the two triplets,
# which no candidate local axes isolate as sets of real harmonics, are
# reported by their label and multiplicity only:
decompose_site_orbitals(setting, V, 3)

#=
## Irreps of the ``t_{2g}`` bands

The `.isym` file holds the little-group representation matrices of the
bands in the window. [`bloch_irreps`](@ref) names them in the BCS
labels, multiplet by multiplet, at the maximal kpoints of the space group:
=#
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
irreps_reference = read_table(joinpath(reference_dir, "irreps.csv"))
function reference_irreps(mesh, source, klabel)
    t = irreps_reference
    i = findfirst(i -> t.mesh[i] == mesh && t.source[i] == source && t.klabel[i] == klabel, eachindex(t.mesh))
    return t.irreps[i]
end
t2g_bands(mesh) = bloch_irreps(build(mesh, "t2g"), setting)
bands = t2g_bands(6)

# identical on both meshes and to the reference:
for mesh in (4, 6)
    r = t2g_bands(mesh)
    for (klabel, irreps) in zip(r.klabels, r.irreps)
        @printf("%d³ %-2s %-10s reference %s\n", mesh, klabel, irrep_string(irreps), reference_irreps(mesh, "bands_t2g", klabel))
    end
end

#=
## The band representation and its projections

[`decompose_band_representation`](@ref) finds all combinations of band
representations induced from the maximal Wyckoff positions with these irreps.
There is exactly one, ``T_{2g}`` induced from the V site:
=#
decomposition_reference = read_table(joinpath(reference_dir, "decomposition.csv"))
combinations = decompose_band_representation(bands)

# The reference, on both meshes:
rows = decomposition_reference.group .== "bands_t2g"
[decomposition_reference.mesh[rows] decomposition_reference.combination[rows]]

# [`suggest_projections`](@ref) turns the combination into trial orbitals,
# the ``t_{2g}`` harmonics on V (`l = 2`, `mr = 2, 3, 5`),
projections = suggest_projections(only(combinations), setting)
print(format_projections(projections))

# which are the projections of the dataset's `.win` file:
nnkp_projections = read_nnkp(prefix(6, "t2g") * ".nnkp").projections
[(p.center, p.l, p.m) for p in projections] == [(p.center, p.l, p.m) for p in nnkp_projections]

#=
The same tools read the ``d\text{-}p`` window. Its lowest 9 bands are the O
2p group, ``A_{2u} + E_u`` induced from `3c` (the σ and π orbitals above),
and the lowest 12 add the ``t_{2g}`` group. The lowest 14 cut a threefold
multiplet at R, which [`bloch_irreps`](@ref) refuses: there is no
isolated V d + O p group, and the `dp` target has to be disentangled.
=#
dp_isym, dp_eig = read_isym(prefix(6, "dp") * ".isym"), read_eig(prefix(6, "dp") * ".ieig")
for n in (9, 12)
    r = bloch_irreps(BlochSymmetry(dp_isym), dp_eig, setting; bands = 1:n)
    println(n, " bands: ", join(string.(decompose_band_representation(r)), " | "))
end
rows = decomposition_reference.mesh .== 6
[decomposition_reference.group[rows] decomposition_reference.combination[rows]]

#
try
    bloch_irreps(BlochSymmetry(dp_isym), dp_eig, setting; bands = 1:14)
catch e
    println(sprint(showerror, e))
end

#=
### The other origin

The labels above belong to the setting with Sr on `1a`. To see the effect of
the Euclidean normalizer, build the setting with the origin on V by hand:
the same bands then read ``(1a|T_{2g})``, and the labels at X, M and R
change, while Γ, which is invariant under the origin shift, keeps
``\Gamma_5^+``.
=#
v_origin = StandardSetting(
    setting.spacegroup_number, setting.international_symbol, setting.transformation,
    zero(setting.origin_shift), setting.lattice, setting.atom_positions, setting.atom_labels,
    ["1a", "1b", "3d", "3d", "3d"], setting.symprec,
)
bands_v_origin = bloch_irreps(build(6, "t2g"), v_origin)
println(bands_v_origin)
decompose_band_representation(bands_v_origin)

#=
Both descriptions are correct; only the pair (setting, label) is
meaningful. Everything else on this page uses the `standard_setting` choice.

## Feasibility, before and after the `.amn`

The constrained localization needs the pointwise condition
``m_f \le m_w \le m_b`` for every irrep at every irreducible kpoint: frozen
multiplicity ≤ target multiplicity ≤ band multiplicity.
[`wannier_feasibility`](@ref) of a model and a list of candidate orbitals
checks it on the bands of the model before any `.amn` is computed for the
candidates, from their analytic orbital representation:
=#
sm = build(6, "t2g")
candidate_report = wannier_feasibility(sm, projections)
isfeasible(candidate_report)

# The same test on the shipped IBZ files of both targets and meshes, with
# the frozen window of `dp`:
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
@printf("%-5s %-6s %-9s %s\n", "mesh", "target", "feasible", "reference")
for i in eachindex(feasibility.mesh)
    mesh, target = Int(feasibility.mesh[i]), String(feasibility.target[i])
    @printf("%-5d %-6s %-9s %s\n", mesh, target, isfeasible(wannier_feasibility(build(mesh, target))), feasibility.feasible[i])
end

# The `t2g` report at every irreducible kpoint of the ``6^3`` mesh: one copy
# of every irrep in the target and in the bands.
wannier_feasibility(sm)

#=
## Symmetry-adapted Wannier functions

The shipped gauges are the converged SAWF of the constrained localization
(Schur layout, L-BFGS, gradient tolerance ``10^{-8}``) on the irreducible
kpoints; set `WANNIER_TUTORIAL_OPTIMIZE=1` to re-optimize (under a minute).
On ``4^3`` the symmetry-adapted starting gauge of `t2g` is already
stationary; the three ``t_{2g}`` functions have equal spreads, and every
center sits on its site.
=#
spreads = read_table(joinpath(reference_dir, "spreads.csv"))
optimize = get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
function sawf_gauge(mesh, target, sm)
    U_ibz = optimize ? localize(sm; max_iter = 2000, g_tol = 1.0e-8, show_every = 0) :
        read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_u_ibz.mat")).U
    return reconstruct_gauges(U_ibz, sm.constraint), U_ibz
end
results = Dict{Tuple{Int, String}, Any}()
@printf("%-5s %-6s %12s %12s %10s %10s\n", "mesh", "target", "Ω (Å²)", "reference", "min ω_n", "max ω_n")
for i in eachindex(spreads.mesh)
    mesh, target = Int(spreads.mesh[i]), String(spreads.target[i])
    local s = build(mesh, target)
    U_fbz, U_ibz = sawf_gauge(mesh, target, s)
    full = Wannier.Model(s)
    sp = spread(full, U_fbz)
    results[(mesh, target)] = (; sm = s, U_ibz, sp)
    @printf("%-5d %-6s %12.6f %12.6f %10.4f %10.4f\n", mesh, target, sp.Ω, spreads.omega_sawf_A2[i], minimum(sp.ω), maximum(sp.ω))
end

# The `dp` centers on ``6^3``, fractional: five d functions on V, then the
# three p functions of each O.
sp_dp = results[(6, "dp")].sp
[round.(inv(real_lattice(sm)) * r; digits = 6) .+ 0.0 for r in sp_dp.r]   # `.+ 0.0`: no -0.0

#=
## Irrep labels along the DFT band path

The SAWF tight-binding model carries its orbital representation, so
[`kpath_irreps`](@ref) labels its bands at every kpoint of a path, with the
little-group irreps of maximal kpoints, lines and planes. We take the path of
the DFT band structure in `outputs/qe_bands.xml`, Γ–X–M–Γ–R–X|M–R, and
compare the interpolated ``t_{2g}`` bands with the DFT bands 21–23.
=#
using QuantumEspressoIO
qe = QuantumEspressoIO.read_pw_xml(joinpath(root, "outputs", "qe_bands.xml"))
kpath = KPath(
    reciprocal_lattice(real_lattice(sm)), map(Vector{Float64}, qe.kpoints),
    [1, 41, 81, 137, 206, 262, 263, 303], ["Γ", "X", "M", "Γ", "R", "X", "M", "R"],
)

#
r6 = results[(6, "t2g")]
tb = TightBindingModel(r6.sm, r6.U_ibz; centers = :target)
kpath_labels = kpath_irreps(tb, setting, kpath)

#=
At the maximal kpoints the labels agree with those of the DFT bands on the
mesh, and along the lines they obey the compatibility relations, e.g.
``\Gamma_5^+ \to \Delta_3 + \Delta_5`` and ``R_4^- \to \Lambda_1 +
\Lambda_3``. The Hamiltonian covariance residual is at rounding level: the
SAWF model is closed under the space group.
=#
multiplet_labels(multiplets) = [irrep_string(m.irreps) for m in multiplets]
for (klabel, dft_multiplets) in zip(bands.klabels, bands.multiplets)
    ik = findfirst(==(klabel), kpath_labels.klabels)
    println(rpad(klabel, 3), multiplet_labels(kpath_labels.multiplets[ik]), "  DFT: ", multiplet_labels(dft_multiplets))
end

# The interpolated bands of the ``6^3`` mesh reproduce the DFT ones along the
# path with an RMS deviation of 3.09 meV, 10.91 meV at most:
E_tb = band_structure(tb, kpath).band_energy
E_dft = qe.eigenvalues
residual = band_energy_residual(E_tb, E_dft; bands = 21:23)   # the t2g bands of DFT
@printf("RMS %.2f meV, max %.2f meV\n", 1000 * residual.rms, 1000 * residual.max)

#=
The figure shows the continuous part of the path, Γ–X–M–Γ–R–X: the DFT
bands from the top of the O 2p group to the ``e_g`` bands, the interpolated
``t_{2g}`` bands on top, and the irrep labels at the special kpoints.
=#
using CairoMakie

continuous = 1:262
kpath_plot = KPath(
    reciprocal_lattice(real_lattice(sm)), map(Vector{Float64}, qe.kpoints[continuous]),
    [1, 41, 81, 137, 206, 262], ["Γ", "X", "M", "Γ", "R", "X"],
)
fig, ax, plt = Wannier.get_bandplot(
    kpath_plot, E_dft[12:28, continuous], E_tb[:, continuous];
    kwargs1 = (label = "QE DFT", linecolor = :grey),
    kwargs2 = (
        label = "SAWF t₂g, 6³", linecolor = :firebrick, linestyle = :dash,
        irreps = kpath_irreps(tb, setting, kpath_plot),
    ),
    fermi_energy = qe.fermi_energy,
)
ylims!(ax, 9.5, 16.5)
fig

#=
## What to take away

- The crystal field of the V site splits the d shell into ``E_g + T_{2g}``;
  the three bands at the Fermi level carry the irreps of ``(1b|T_{2g})``,
  uniquely, and `suggest_projections` returns the ``d_{xz}, d_{yz}, d_{xy}``
  orbitals on V that the dataset uses.
- Wyckoff letters and irrep labels are defined only together with a setting:
  with the origin on V the same bands are ``(1a|T_{2g})``.
- The candidate orbitals can be tested for feasibility from the `.isym`
  alone; the SAWF gauge then gives three equal spreads, centers on V, and a
  tight-binding model whose bands carry exact irrep labels along any path.
=#
