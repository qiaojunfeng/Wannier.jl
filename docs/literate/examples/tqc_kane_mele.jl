# # Band representations: constructive test, the Kane–Mele model

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial reproduces the Kane–Mele rows of the constructive
band-representation table of the paper on symmetry-adapted Wannier functions
(SAWF) optimized on the irreducible Brillouin zone. Every number printed below
is compared with the value shipped in the `reference/` folder of the dataset.
No DFT data is involved: [`SymmetricModel(::KaneMele, ::Integer)`](@ref Wannier.SymmetricModel(::Wannier.AnalyticModels.KaneMele, ::Integer)) generates the
overlaps, projections and little-group representations analytically from the
Bloch coefficients, so this page also serves as a DFT-free regression test of
the whole constrained pipeline.

The Kane–Mele Hamiltonian with a staggered sublattice potential,
``H = t\sum_{\langle ij\rangle} c_i^\dagger c_j + i\lambda_{SO}\sum_{\langle\langle ij\rangle\rangle}\nu_{ij} c_i^\dagger s_z c_j + \lambda_v \sum_i \xi_i c_i^\dagger c_i``
(``t = 1``, ``\lambda_{SO} = 0.06``), is a ``\mathbb Z_2`` topological
insulator for ``|\lambda_v| < 3\sqrt3\,\lambda_{SO} \simeq 0.31`` and a
trivial atomic insulator beyond. Its two occupied bands are Wannierized
against a Kramers pair of ``p_z`` orbitals on sublattice A or B, or at the
hexagon center, under a constraint group that can be chosen as any subgroup
of ``C_{6v} \times \Theta``. The model exposes both failure modes of a
constructive test: an eigenvalue-detectable rejection at K, and an
eigenvalue-invisible one when only time reversal is imposed.
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using Wannier.AnalyticModels
using LinearAlgebra
using Printf
using Random
using DelimitedFiles

## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
reference = read_table(joinpath(dataset"KaneMele_model", "reference", "tqc_table.csv"))
keys(reference)

#=
## An in-memory symmetric dataset

[`tight_binding_symmetry_data`](@ref) builds the symmetry data of an
``N \times N`` mesh, with its `isym`-style representations; the
[`SymmetricModel`](@ref) of the tight-binding model and those data carries the
[`SymmetryConstraint`](@ref), and `Model(sm)` reconstructs the full-mesh
[`Model`](@ref). Spreads are in units of the lattice constant squared.
=#
kane_mele = KaneMele(; sublattice_potential = 0.5)
data = tight_binding_symmetry_data(kane_mele, 6; target = :B)
sm = SymmetricModel(TightBindingModel(kane_mele), data)
model = Wannier.Model(sm)
sc = sm.constraint
isym = data.isym
(n_kpoints(model), n_kpoints(sm), length(isym.symops), isym.header)

#=
The reconstruction identities hold to floating-point precision; see the
package tests for the full set. Here, the full-mesh eigenvalues rebuilt from
the irreducible ones agree with a direct diagonalization.
=#
direct = Wannier.Model(TightBindingModel(KaneMele(; sublattice_potential = 0.5)), [6, 6, 1]; bands = 1:2, projections = 3:4)
eigenvalue_mismatch(model, direct)

#=
## The table

For every row of the paper's table: the pointwise feasibility verdict with
the offending k-points, the converged SAWF spread where feasible, and the
unconstrained MLWF spread started from a parallel-transport gauge (the
symmetric projection is a stationary point on the symmetric manifold, so an
optimizer started there would never break time reversal).

The shipped table is used unless `WANNIER_TUTORIAL_OPTIMIZE=1` is set, in
which case every entry is recomputed (about ten minutes).
=#
function klabel(k)
    k2 = mod.(k[1:2], 1)
    near(a, b) = all(isapprox.(a, b; atol = 1.0e-6))
    near(k2, [0, 0]) && return "Γ"
    (near(k2, [1 / 3, 1 / 3]) || near(k2, [2 / 3, 2 / 3])) && return "K"
    (near(k2, [0.5, 0]) || near(k2, [0, 0.5]) || near(k2, [0.5, 0.5])) && return "M"
    return string(round.(k2; digits = 4))
end

function mlwf_spread(model)
    Random.seed!(20260916)
    U0 = localize(model, ParallelTransport())
    U = localize(Wannier.Model(model, model.kneighbors, model.overlaps, U0); max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, perturbation = 1.0e-8, seed = 1, show_every = 0)
    return spread(model, U).Ω
end

optimize = get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
function row(λ_v, target, group, N)
    t = reference
    i = findfirst(j -> t.lambda_v[j] == λ_v && t.target[j] == string(target) && t.group[j] == string(group) && t.N[j] == N, eachindex(t.N))
    kane_mele = KaneMele(; sublattice_potential = λ_v)
    data = tight_binding_symmetry_data(kane_mele, N; target, group)
    sm = SymmetricModel(TightBindingModel(kane_mele), data)
    model = Wannier.Model(sm)
    sc = sm.constraint
    isym = data.isym
    report = feasibility_report(sm)
    bad = join(unique(klabel.(report.kpoints_ibz[infeasible_kpoints(report)])), ",")
    Ω_sawf = if !isfeasible(report)
        NaN
    elseif optimize
        spread(sm, localize(sm; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, perturbation = 1.0e-8, seed = 1, show_every = 0)).Ω
    else
        t.omega_sawf[i]
    end
    Ω_mlwf = optimize ? mlwf_spread(model) : t.omega_mlwf[i]
    return (; feasible = isfeasible(report), bad, Ω_sawf, Ω_mlwf, ref_feasible = t.feasible[i], ref_bad = t.infeasible_kpoints[i], ref_sawf = t.omega_sawf[i], ref_mlwf = t.omega_mlwf[i])
end

@printf("%-4s %-6s %-5s %3s  %-14s %10s %10s   %s\n", "λ_v", "target", "group", "N", "feasible", "Ω SAWF", "Ω MLWF", "reference")
for (λ_v, target, group, meshes) in (
            (0.5, :B, :p3m1, (6, 12, 18, 24, 36)),
            (0.5, :A, :p3m1, (6, 12)),
            (0.1, :A, :p3m1, (6, 12)),
            (0.1, :B, :p3m1, (6, 12)),
            (0.0, :center, :p6mm, (6, 12)),
        ), N in meshes
    r = row(λ_v, target, group, N)
    @printf(
        "%-4.1f %-6s %-5s %3d  %-14s %10.4f %10.4f   %s %s / %.4f\n", λ_v, target, group, N,
        r.feasible ? "yes" : "no @ " * r.bad, r.Ω_sawf, r.Ω_mlwf, r.ref_feasible, r.ref_bad, r.ref_sawf
    )
end

#=
Read the rows:

- ``\lambda_v = 0.5`` (trivial), target on B: feasible everywhere, the SAWF
  spread converges to the MLWF value (0.2816, 0.3447, 0.3660, 0.3752, 0.3824
  for N = 6 to 36). Target on A: rejected exactly at K, where the
  one-dimensional ``C_3`` irreps of the occupied pair belong to B.
- ``\lambda_v = 0.1`` (``\mathbb Z_2``): both sublattice targets are rejected
  at K, because the transition exchanged the double-group irreps of the
  occupied pair. Eigenvalue-detectable.
- ``\lambda_v = 0`` with the full ``C_{6v} \times \Theta``: the hexagon-center
  pair is rejected at Γ by the parity count and accepted at M.

## The false pass on K-free meshes

Meshes with ``3 \nmid N`` do not sample K. The A target at
``\lambda_v = 0.1`` then passes the pointwise test everywhere, and only the
growth of the constrained spread with N reveals the obstruction, the analogue
of the odd-mesh silicon test.
=#
for N in (4, 8, 16)
    r = row(0.1, :A, :p3m1, N)
    @printf("N = %2d: feasible = %-5s  Ω SAWF = %.4f  (reference %.4f)\n", N, r.feasible, r.Ω_sawf, r.ref_sawf)
end

#=
## Time reversal alone: the eigenvalue-invisible obstruction

With only ``\Theta`` imposed (`group = :p1`), the only little-group structure
is Kramers degeneracy, and every target passes the pointwise test at every
k-point. The constrained spread nevertheless grows without bound with the
mesh, 0.8301, 1.0495, 1.1710, 1.2546, 1.3696 for N = 6 to 36, while the
time-reversal-breaking MLWF started from a parallel-transport gauge converges
to about 0.68. This is the obstruction of Soluyanov and Vanderbilt: invisible
to the eigenvalues, exposed only by mesh refinement. The same target in the
trivial phase converges to the MLWF value with ``\Theta`` alone, so the
divergence is attributable to time reversal.

The MLWF column is converged from ``12 \times 12`` on, and reached reliably
from the transport gauge. Its ``6 \times 6`` entries are not minima: the
minimization from the transport gauge stops there on a vanishing diagonal
overlap (see [`OptimLBFGS`](@ref)), and the coarse mesh has several
time-reversal-breaking minima; see the notes on the spread landscape in
[`SymmetricModel(::KaneMele, ::Integer)`](@ref Wannier.SymmetricModel(::Wannier.AnalyticModels.KaneMele, ::Integer)).
=#
@printf("%-4s %-6s %-5s %3s %10s %10s   %s\n", "λ_v", "target", "group", "N", "Ω SAWF", "Ω MLWF", "reference SAWF / MLWF")
for (λ_v, target, group, meshes) in (
            (0.1, :A, :p1, (6, 12, 18, 24, 36)),
            (0.1, :A, :pm, (6, 12, 18, 24)),
            (0.5, :B, :p1, (6, 12, 18, 24, 36)),
        ), N in meshes
    r = row(λ_v, target, group, N)
    @printf("%-4.1f %-6s %-5s %3d %10.4f %10.4f   %.4f / %.4f\n", λ_v, target, group, N, r.Ω_sawf, r.Ω_mlwf, r.ref_sawf, r.ref_mlwf)
end

#=
## Irreps and band representations

Loading `Crystalline` and `Spglib` activates the band-representation
extension. The standard setting is that of the constraint group (`symops`),
which can be smaller than the crystal's; the two sublattices are equivalent
only without the staggered potential. Spinful irreps are identified
numerically, with provisional labels (Crystalline has no double-group
tables), and this 2D model has no kz = π kpoints on its N × N × 1 mesh, so
the decomposition is asked for with `allow_missing_kpoints = true`.

The rejections of the table are reproduced: in the ``\mathbb Z_2`` phase no
sublattice pair induces the band irreps. But in both ``\mathbb Z_2`` rows the
irreps at the maximal kpoints are those of an elementary band representation
at the empty hexagon center, an s-like Kramers pair for ``C_{3v} \times
\Theta`` and a d-like one (the ``j = 5/2``-type corep) for ``C_{6v} \times
\Theta``: without inversion these groups have no symmetry indicator, so the
``\mathbb Z_2`` phase itself is eigenvalue-invisible, and only particular
targets are eigenvalue-detectable.
=#
import Crystalline, Spglib
function band_representations(λ_v, target, group)
    kane_mele = KaneMele(; sublattice_potential = λ_v)
    data = tight_binding_symmetry_data(kane_mele, 6; target, group)
    sm = SymmetricModel(TightBindingModel(kane_mele), data)
    model = Wannier.Model(sm)
    sc = sm.constraint
    isym = data.isym
    c = model.crystal
    labels = iszero(λ_v) ? fill("X", 2) : c.atom_labels
    setting = standard_setting(c.lattice, c.atom_positions, labels; symops = isym.symops)
    eigenvalues_ibz = reduce(hcat, [model.eigenvalues[:, sc.kpoint_stars.ibz2fbz[i]] for i in 1:Wannier.n_kpoints(sc)])
    irreps = maximal_kpoint_irreps(isym, eigenvalues_ibz, setting)
    return setting, irreps, decompose_band_representation(irreps; allow_missing_kpoints = true)
end
for (λ_v, target, group) in ((0.5, :B, :p3m1), (0.1, :B, :p3m1), (0.0, :center, :p6mm), (0.1, :A, :p1))
    setting, irreps, combinations = band_representations(λ_v, target, group)
    @printf(
        "λ_v = %.1f  %-5s (sg %3d, atoms on %s): %s\n      decompositions: %s\n", λ_v, group, setting.spacegroup_number,
        join(setting.atom_wyckoff, ","), irreps, join(string.(combinations), " | ")
    )
end

#=
## Figure

Constrained spread against mesh size for the three ``\Theta``-only rows and
the trivial ``C_{3v} \times \Theta`` row, with the MLWF value of the
topological phase as a reference line.
=#
using CairoMakie

fig = Figure(; size = (700, 420))
ax = Axis(fig[1, 1]; xlabel = "mesh N (N × N k-points)", ylabel = "Ω (a²)")
for (λ_v, target, group, label, color) in (
        (0.1, "A", "p1", "λ_v = 0.1, A, Θ only", :firebrick),
        (0.1, "B", "p1", "λ_v = 0.1, B, Θ only", :darkorange),
        (0.1, "A", "pm", "λ_v = 0.1, A, mirror × Θ", :purple),
        (0.5, "B", "p1", "λ_v = 0.5, B, Θ only", :seagreen),
        (0.5, "B", "p3m1", "λ_v = 0.5, B, C₃ᵥ × Θ", :steelblue),
    )
    rows = [i for i in eachindex(reference.N) if reference.lambda_v[i] == λ_v && reference.target[i] == target && reference.group[i] == group]
    scatterlines!(ax, Int.(reference.N[rows]), Float64.(reference.omega_sawf[rows]); label, color, markersize = 10)
end
mlwf_rows = [i for i in eachindex(reference.N) if reference.lambda_v[i] == 0.1 && reference.target[i] == "A" && reference.group[i] == "p1"]
hlines!(ax, [Float64(reference.omega_mlwf[last(mlwf_rows)])]; color = :black, linestyle = :dash, label = "TR-broken MLWF, λ_v = 0.1")
axislegend(ax; position = :lt)
fig

#=
## What to take away

- A target whose induced representation differs from the bands at K is
  rejected there; a mesh that misses K passes it and the spread then grows.
- With time reversal as the only constraint, no k-point can reject the
  target, and only the mesh-refinement test exposes the ``\mathbb Z_2``
  obstruction, while the trivial phase converges.
=#
