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
eigenvalue-invisible one when only time reversal is imposed. The second
shows up only under mesh refinement, as a constrained spread that grows like
``\ln N`` and a quartic gradient energy whose gap to the unconstrained
minimum grows like ``N^2``. In three dimensions the spread no longer
diverges and the quartic gradient energy takes over; see the
[lattice Dirac model](@ref "Quartic gradient energy: lattice Dirac model").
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
reference_dir = joinpath(dataset"KaneMele_model", "reference")
reference = read_table(joinpath(reference_dir, "tqc_table.csv"))
keys(reference)

#=
## An in-memory symmetric dataset

The [`SymmetricModel`](@ref) of an ``N \times N`` mesh is built in memory,
with the little-group and orbital representations a DFT calculation would
write to its `.isym` file; it carries the [`SymmetryConstraint`](@ref), and
`Model(sm)` reconstructs the full-mesh [`Model`](@ref). Spreads are in units
of the lattice constant squared.
=#
kane_mele = KaneMele(; sublattice_potential = 0.5)
sm = SymmetricModel(kane_mele, 6; target = :B)
model = Wannier.Model(sm)
sc = sm.constraint
(n_kpoints(model), n_kpoints(sm), n_symmetry_operations(sm))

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

The spreads are read from the stored table unless
`WANNIER_EXAMPLES_RECOMPUTE=1` is set, in which case every entry is
recomputed (about a minute and a half more).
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
    U = localize(Wannier.Model(model; gauges = U0); max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, perturbation = 1.0e-8, seed = 1, show_every = 0)
    return spread(model, U).Ω
end

## a long run returns its stored result, unless the environment sets
## WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
function row(λ_v, target, group, N)
    t = reference
    i = findfirst(j -> t.lambda_v[j] == λ_v && t.target[j] == string(target) && t.group[j] == string(group) && t.N[j] == N, eachindex(t.N))
    kane_mele = KaneMele(; sublattice_potential = λ_v)
    sm = SymmetricModel(kane_mele, N; target, group)
    model = Wannier.Model(sm)
    report = wannier_feasibility(sm)
    bad = join(unique(klabel.(report.kpoints_ibz[infeasible_kpoints(report)])), ",")
    Ω_sawf = stored(t.omega_sawf[i]) do
        isfeasible(report) || return NaN
        spread(sm, localize(sm; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, perturbation = 1.0e-8, seed = 1, show_every = 0)).Ω
    end
    Ω_mlwf = stored(() -> mlwf_spread(model), t.omega_mlwf[i])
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
k-point. The constrained spread nevertheless grows with the mesh in the
``\mathbb Z_2`` phase, for the pair on A or on B, under ``\Theta`` alone or
with a mirror, while the time-reversal-breaking MLWF started from a
parallel-transport gauge converges to about 0.68. This is the obstruction of
Soluyanov and Vanderbilt: invisible to the eigenvalues, exposed only by mesh
refinement. The same target in the trivial phase converges to the MLWF value
with ``\Theta`` alone, so the growth is attributable to time reversal.

The MLWF column is converged from ``12 \times 12`` on, and reached reliably
from the transport gauge. Its ``6 \times 6`` entries are not minima: the
minimization from the transport gauge stops there on a vanishing diagonal
overlap (see [`OptimLBFGS`](@ref)), and the coarse mesh has several
time-reversal-breaking minima; see the notes on the spread landscape in
[`SymmetricModel(::KaneMele, ::Integer)`](@ref Wannier.SymmetricModel(::Wannier.AnalyticModels.KaneMele, ::Integer)).
Started instead from the converged ``12 \times 12`` MLWF carried to the
coarse mesh with [`transfer_gauges`](@ref) (the
[gauge-transfer tutorial](@ref "Symmetry-adapted Wannier functions: transferring a gauge between meshes")
shows how), it converges, to the value in `mlwf_transfer.csv`:
=#
@printf("%-4s %-6s %-5s %3s %10s %10s   %s\n", "λ_v", "target", "group", "N", "Ω SAWF", "Ω MLWF", "reference SAWF / MLWF")
for (λ_v, target, group, meshes) in (
            (0.1, :A, :p1, (6, 12, 18, 24, 36)),
            (0.1, :B, :p1, (6, 12, 18, 24, 36)),
            (0.1, :A, :pm, (6, 12, 18, 24, 36)),
            (0.5, :B, :p1, (6, 12, 18, 24, 36)),
        ), N in meshes
    r = row(λ_v, target, group, N)
    @printf("%-4.1f %-6s %-5s %3d %10.4f %10.4f   %.4f / %.4f\n", λ_v, target, group, N, r.Ω_sawf, r.Ω_mlwf, r.ref_sawf, r.ref_mlwf)
end
transfer = read_table(joinpath(reference_dir, "mlwf_transfer.csv"))
@printf("6×6 MLWF from the transferred 12×12 MLWF: Ω = %.4f (%s)\n", only(transfer.omega_mlwf), only(transfer.termination))

#=
### Logarithmic growth

The increment of the constrained spread per doubling of the mesh stays
nearly constant in the ``\mathbb Z_2`` phase and shrinks toward zero in the
trivial one. A least-squares fit ``\Omega \simeq c_1 \ln N + c_0`` over
``N = 6`` to ``36`` therefore describes the ``\mathbb Z_2`` series well, with
``c_1 = 0.30`` for the pair on A under ``\Theta`` alone and residuals below
0.01. A fit over a finite range of meshes is consistent with divergence; it
does not prove it.
=#
function sawf_series(λ_v, target, group)
    t = reference
    rows = sort([i for i in eachindex(t.N) if t.lambda_v[i] == λ_v && t.target[i] == target && t.group[i] == group && t.feasible[i] == true]; by = i -> t.N[i])
    return Float64.(t.N[rows]), Float64.(t.omega_sawf[rows])
end
## Ω ≃ c₁ ln N + c₀ by least squares, with its largest residual
function log_fit(n, Ω)
    c₁, c₀ = [log.(n) ones(length(n))] \ Ω
    return (; c₁, c₀, max_residual = maximum(abs.(Ω .- (c₁ .* log.(n) .+ c₀))))
end
doubling(n, Ω, lo, hi) = Ω[findfirst(==(hi), n)] - Ω[findfirst(==(lo), n)]

log_fits = read_table(joinpath(reference_dir, "log_fit.csv"))
series = (
    (name = "theta_A", λ_v = 0.1, target = "A", group = "p1"),
    (name = "theta_B", λ_v = 0.1, target = "B", group = "p1"),
    (name = "mirror_A", λ_v = 0.1, target = "A", group = "pm"),
    (name = "trivial_B", λ_v = 0.5, target = "B", group = "p1"),
)
@printf("%-10s %7s %7s %9s   %-23s   %s\n", "series", "c₁", "c₀", "max res.", "doubling 6→12, 12→24, 18→36", "reference c₁")
for s in series
    n, Ω = sawf_series(s.λ_v, s.target, s.group)
    fit = log_fit(n, Ω)
    i = findfirst(==(s.name), log_fits.series)
    @printf(
        "%-10s %7.4f %7.4f %9.4f   %.3f, %.3f, %.3f             %.4f\n", s.name, fit.c₁, fit.c₀, fit.max_residual,
        doubling(n, Ω, 6, 12), doubling(n, Ω, 12, 24), doubling(n, Ω, 18, 36), log_fits.slope[i]
    )
end

#=
The pair on B lies 8–12 % below the pair on A at every mesh, with the same
logarithmic law and a smaller prefactor. Under ``\Theta`` alone the two
targets prescribe the same local Kramers matrix and ``\Theta`` carries no
cell shift, so the two series are not two symmetry manifolds but two starts
on one constrained landscape, which has several nearby local minima: both
are converged stationary points, and their values depend on the start at the
ten-percent level. Their growth with ``N`` does not, so the fitted slope is
a property of the basin, and not shown to be that of the global constrained
minimum.

### Kramers partners

The MLWF stays bounded because it breaks time reversal. The
convention-free measure of that is the Kramers overlap
``|\langle w_1|\Theta\, w_2\rangle|`` of the two Wannier functions the target
pairs ([`kramers_overlap`](@ref)): it is 1 exactly when ``\Theta w_2`` is
``w_1`` up to a phase. The covariance residual of the MLWF, the
`mlwf_covariance_residual` column of the table, is close to its maximum
``\sqrt2`` in both phases and says nothing here: it is measured against the
fixed phase convention of the target, and a common phase ``i`` on a
covariant Kramers pair already gives ``\sqrt2``.

### The quartic gradient energy

The quartic gradient energy ([`Quartic`](@ref), [`quartic_energy`](@ref)),
``Q_4 = \langle \rho_{\mathbf k}^2 \rangle = \Omega^2 + \mathrm{Var}(\rho)``
with ``\rho_{\mathbf k}`` the spread density whose mesh average is
``\Omega``, weights a singular frame much more strongly than the spread. For
each mesh we minimize it twice from the spread minimizers, as the warm-start
tip of [`Quartic`](@ref) recommends: under ``\Theta`` alone from the
constrained spread minimizer, and without constraint from the MLWF. Their
difference ``\Delta Q_4`` is the cost of the constraint. On the ``6 \times
6`` mesh the unconstrained run starts from the shipped MLWF of the
transferred start (`gauges/km_z2_theta_mlwf_N6_u.mat`), since the transport
start stops there. Each mesh takes a few seconds; the ``36 \times 36`` row
is quoted from the reference.
=#
kramers_reference = read_table(joinpath(reference_dir, "kramers_overlap.csv"))
quartic_reference = read_table(joinpath(reference_dir, "quartic.csv"))
lbfgs(max_iter) = OptimLBFGS(; max_iter, g_tol = 1.0e-8, f_tol = 0.0, perturbation = 1.0e-8, seed = 1)
function theta_only(λ_v, target, N)
    sm = SymmetricModel(KaneMele(; sublattice_potential = λ_v), N; target, group = :p1)
    model = Wannier.Model(sm)
    ## the Kramers-paired spread minimum, and the constrained Q4 minimum from it
    r_sawf = solve(Problem(sm, MarzariVanderbilt()), lbfgs(3000))
    r_Q4 = solve(Problem(SymmetricModel(sm; gauges = r_sawf.solution), Quartic()), lbfgs(10000))
    ## the unconstrained MLWF from parallel transport, and the free Q4 minimum from it
    Random.seed!(20260916)
    U0 = localize(model, ParallelTransport())
    r_mlwf = solve(Problem(Wannier.Model(model; gauges = U0), MarzariVanderbilt()), lbfgs(3000))
    U_start = r_mlwf.solution
    transferred = joinpath(dataset"KaneMele_model", "gauges", "km_z2_theta_mlwf_N6_u.mat")
    λ_v == 0.1 && N == 6 && (U_start = read_u_mat(transferred).U)
    r_free = solve(Problem(Wannier.Model(model; gauges = U_start), Quartic()), lbfgs(10000))
    Q4_theta, Q4_free = quartic_energy(sm, r_Q4.solution).Q4, quartic_energy(model, r_free.solution).Q4
    return (;
        Ω_sawf = spread(sm, r_sawf.solution).Ω, Ω_mlwf = spread(model, r_mlwf.solution).Ω, mlwf_stop = r_mlwf.termination_reason,
        κ_sawf = first(kramers_overlap(reconstruct_gauges(r_sawf.solution, sm.constraint), sm)),
        κ_mlwf = first(kramers_overlap(r_mlwf.solution, sm)), Q4_theta, Q4_free, ΔQ4 = Q4_theta - Q4_free,
    )
end
function reference_row(t, λ_v, target, N; method = nothing)
    return findfirst(eachindex(t.N)) do i
        t.lambda_v[i] == λ_v && t.target[i] == target && t.group[i] == "p1" && t.N[i] == N && (isnothing(method) || t.method[i] == method)
    end
end

@printf(
    "%-4s %-6s %3s %8s %8s %-18s %7s %7s %8s %8s %8s   %s\n", "λ_v", "target", "N", "Ω SAWF", "Ω MLWF", "MLWF stop",
    "κ SAWF", "κ MLWF", "Q4 Θ", "Q4 free", "ΔQ4", "reference κ MLWF / ΔQ4"
)
for (λ_v, target) in ((0.1, :A), (0.5, :B)), N in (6, 12, 18, 24)
    r = theta_only(λ_v, target, N)
    κ_ref = kramers_reference.kramers_overlap[reference_row(kramers_reference, λ_v, string(target), N; method = "mlwf")]
    ΔQ4_ref = quartic_reference.delta_quartic[reference_row(quartic_reference, λ_v, string(target), N)]
    @printf(
        "%-4.1f %-6s %3d %8.4f %8.4f %-18s %7.4f %7.4f %8.4f %8.4f %8.4f   %.4f / %.4f\n", λ_v, target, N, r.Ω_sawf, r.Ω_mlwf,
        r.mlwf_stop, r.κ_sawf, r.κ_mlwf, r.Q4_theta, r.Q4_free, r.ΔQ4, κ_ref, ΔQ4_ref
    )
end
let i = reference_row(quartic_reference, 0.1, "A", 36), j = reference_row(kramers_reference, 0.1, "A", 36; method = "mlwf")
    @printf("reference N = 36, λ_v = 0.1, A: κ MLWF = %.4f, ΔQ4 = %.4f\n", kramers_reference.kramers_overlap[j], quartic_reference.delta_quartic[i])
end

#=
Read the columns:

- The Kramers overlap is 1 for every SAWF and for the trivial-phase MLWF, but
  about 0.505 for the ``\mathbb Z_2`` MLWF from ``N = 12`` on: the
  unconstrained Wannier functions are not time-reversal images of each
  other, and the breaking does not decrease under mesh refinement, as a
  gauge of bounded spread requires. On the ``6 \times 6`` mesh the
  transport-started MLWF is the stalled gauge, not a minimum.
- ``\Delta Q_4`` grows about fourfold with each doubling of ``N``, from 0.53
  at ``N = 6`` to 29.41 at ``N = 36``: ``\Delta Q_4 \propto N^2``, the rate
  ``h^{d-p}`` of a point defect for ``p = 4`` in ``d = 2``, against the
  logarithm ``h^0`` of the spread. In the trivial phase the constrained
  minimizer is the free one and the gap vanishes. In three dimensions the
  spread of a point defect converges and only the quartic gradient energy
  still diverges, linearly in ``N``: see the
  [lattice Dirac model](@ref "Quartic gradient energy: lattice Dirac model").
- The free minimization at ``N = 6`` is started from the transferred MLWF,
  as in the reference. The coarse-mesh landscape has several minima, so a
  start from the stalled transport gauge reaches a slightly different one.
=#

#=
## Irreps and band representations

Loading `Crystalline` and `Spglib` activates the band-representation
extension. The standard setting is that of the constraint group (`symops`),
which can be smaller than the crystal's; the two sublattices are equivalent
only without the staggered potential. Spinful irreps are identified
numerically, with provisional labels (Crystalline has no double-group
tables), and this 2D model has no kz = π kpoints on its N × N × 1 mesh, so
the decomposition is asked for with `allow_missing_kpoints = true`. Each such
call warns that the maximal kpoints off the plane (H, A and L, or Z, U, R and
T for `p1`) are missing; the warning is expected here and silenced.

The rejections of the table are reproduced: in the ``\mathbb Z_2`` phase no
sublattice pair induces the band irreps. But in both ``\mathbb Z_2`` rows the
irreps at the maximal kpoints are those of an elementary band representation
at the empty hexagon center, an s-like Kramers pair for ``C_{3v} \times
\Theta`` and a d-like one (the ``j = 5/2``-type corep) for ``C_{6v} \times
\Theta``. [`classify_band_topology`](@ref) says why: its indicator group,
the invariant factors of the Smith normal form of the band-representation
matrix (Po, Vishwanath, Watanabe 2017), is trivial for these groups, since
without inversion every set of irreps that satisfies the compatibility
relations is an integer combination of elementary band representations. The
``\mathbb Z_2`` phase itself is therefore eigenvalue-invisible, and only
particular targets are eigenvalue-detectable.
=#
import Crystalline, Spglib
import Logging
## run f with warnings off: the missing kz = π kpoints are expected for this layer
without_warnings(f) = Logging.with_logger(f, Logging.ConsoleLogger(stderr, Logging.Error))
function constraint_setting(λ_v, target, group)
    sm = SymmetricModel(KaneMele(; sublattice_potential = λ_v), 6; target, group)
    return sm, standard_setting(sm.crystal; symops = symmetry_operations(sm))
end
function band_representations(λ_v, target, group)
    sm, setting = constraint_setting(λ_v, target, group)
    irreps = bloch_irreps(sm, setting)
    combinations = without_warnings(() -> decompose_band_representation(irreps; allow_missing_kpoints = true))
    topology = without_warnings(() -> classify_band_topology(irreps; allow_missing_kpoints = true))
    return setting, irreps, combinations, topology
end
for (λ_v, target, group) in ((0.5, :B, :p3m1), (0.1, :B, :p3m1), (0.0, :center, :p6mm), (0.1, :A, :p1))
    setting, irreps, combinations, topology = band_representations(λ_v, target, group)
    @printf(
        "λ_v = %.1f  %-5s (sg %3d, atoms on %s): %s\n      decompositions: %s\n      %s\n", λ_v, group,
        setting.spacegroup_number, join(setting.atom_wyckoff, ","), irreps, join(string.(combinations), " | "), topology
    )
end

#=
The `p6mm` decomposition names its band representation `(1a|2c(d½))`, the
third Kramers pair at the hexagon center. Crystalline tabulates no
double-valued site irreps, so [`site_irreps`](@ref) with `spinful = true`
finds them numerically, labelled by dimension, a letter in order of first
appearance and the spinor shell they first appear in. The bands carry the
pair that first appears in ``d \otimes \tfrac12``, the ``m_j = \pm 5/2`` pair
of the sixfold axis, not the s-like `2a(s½)` the target induces: the
rejection at Γ excludes the chosen target, not every atomic limit.
=#
site_irreps(constraint_setting(0.0, :center, :p6mm)[2], "1a"; spinful = true)

# The mesh sees only the kz = 0 kpoints Γ, K and M, so the indicator group
# above is that of the rows present. The irreps a target induces need no mesh
# and carry every maximal kpoint of the 3D space groups P3m1 (156) and P6mm
# (183), whose indicator groups are trivial too, as tabulated by Po et al.:
for (λ_v, target, group) in ((0.1, :B, :p3m1), (0.0, :center, :p6mm))
    sm_target, setting = constraint_setting(λ_v, target, group)
    topology = classify_band_topology(induced_irreps(sm_target, setting))
    println(group, " (sg ", setting.spacegroup_number, "): ", topology)
end

#=
### Wyckoff positions of the targets

The constraint groups are plane groups: no operation of `p3m1` or `p6mm`
moves z. Embedded in 3D with a free z they are the space groups P3m1
(No. 156) and P6mm (No. 183), whose Wyckoff positions are those of the plane
groups with z appended, letters included; this is the group that
`standard_setting` finds from `symops`. [`wyckoff_position`](@ref) then
labels any point given in the model's fractional coordinates.

The letters depend on the origin. The model's cell has it at the hexagon
center, as the ITA setting of `p6mm` does, so `p6mm` needs no shift. In
`p3m1` the three 3-fold axes, through the center, A and B, are equivalent
under the Euclidean normalizer, and `standard_setting` picks the one that
puts the atoms on the lowest letters: it shifts the origin to A, where A, B
and the center are `1a`, `1b` and `1c`, against `1b`, `1c` and `1a` in the
model's cell.

Without `symops`, Spglib also finds the mirror z → −z of the planar
honeycomb and returns P-6m2 (No. 187) or P6/mmm (No. 191). Their letters are
not those of the layer: the translation along the vacuum axis makes the
plane z = ½ a second mirror plane, whose special positions take letters in
between those at z = 0 (A on `1c` and B on `1e` of No. 187, say). A
constraint group with that mirror would need the tables of the layer groups.
=#
sites = ("A" => [1 / 3, 2 / 3, 0], "B" => [2 / 3, 1 / 3, 0], "hexagon center" => [0, 0, 0], "bond center" => [1 / 2, 0, 0])
for (λ_v, target, group) in ((0.5, :B, :p3m1), (0.0, :center, :p6mm))
    _, setting = constraint_setting(λ_v, target, group)
    @printf(
        "%-5s → sg %d (%s), origin shift p = %s\n", group, setting.spacegroup_number,
        setting.international_symbol, round.(setting.origin_shift; digits = 4)
    )
    for (name, x) in sites
        @printf("    %-15s %s\n", name, wyckoff_position(setting, x))
    end
end

#=
## Figure

Against the mesh size ``N`` on a logarithmic axis: (a) the constrained
spread of the three ``\mathbb Z_2`` series with their fits ``\Omega =
c_1\ln N + c_0`` (dashed), the trivial ``\Theta``-only series and the
unconstrained ``\mathbb Z_2`` MLWF (crosses, the ``N = 6`` point from the
transferred start; dotted guides), and (b) the gap ``\Delta Q_4`` between the
constrained and the free quartic minimum for the same four series, from the
shipped `quartic.csv`.
=#
using CairoMakie

styles = (
    theta_A = (label = "ℤ₂, Θ, pair on A", color = :firebrick, marker = :circle),
    theta_B = (label = "ℤ₂, Θ, pair on B", color = :mediumvioletred, marker = :rect),
    mirror_A = (label = "ℤ₂, mirror × Θ, pair on A", color = :darkorange, marker = :utriangle),
    trivial_B = (label = "trivial, Θ, pair on B", color = :steelblue, marker = :diamond),
)
ticks = ([6, 12, 18, 24, 36], ["6", "12", "18", "24", "36"])
fig = Figure(; size = (900, 480))
ax = Axis(fig[1, 1]; xscale = log10, xticks = ticks, xlabel = "mesh size N (N × N, log axis)", ylabel = "Ω (a²)", title = "(a) spread")
bx = Axis(fig[1, 2]; xscale = log10, xticks = ticks, xlabel = "mesh size N (N × N, log axis)", ylabel = "ΔQ₄ = Q₄(Θ) − Q₄(free) (a⁴)", title = "(b) quartic gradient energy")
for s in series
    style = styles[Symbol(s.name)]
    n, Ω = sawf_series(s.λ_v, s.target, s.group)
    scatter!(ax, n, Ω; style.marker, color = :white, strokecolor = style.color, strokewidth = 1.5, markersize = 10, style.label)
    if s.name == "trivial_B"
        lines!(ax, n, Ω; style.color, linestyle = :dot)
    else
        fit = log_fit(n, Ω)
        grid = exp.(range(log(first(n)), log(last(n)); length = 50))
        lines!(ax, grid, fit.c₁ .* log.(grid) .+ fit.c₀; style.color, linestyle = :dash)
    end
    rows = sort([i for i in eachindex(quartic_reference.N) if quartic_reference.lambda_v[i] == s.λ_v && quartic_reference.target[i] == s.target && quartic_reference.group[i] == s.group]; by = i -> quartic_reference.N[i])
    scatterlines!(
        bx, Float64.(quartic_reference.N[rows]), Float64.(quartic_reference.delta_quartic[rows]); style.marker, style.color,
        markercolor = :white, strokecolor = style.color, strokewidth = 1.5, markersize = 10, linestyle = :dot, style.label
    )
end
## the unconstrained MLWF of the Z2 phase: the transferred start at N = 6, the transport start from N = 12 on
n_mlwf, _ = sawf_series(0.1, "A", "p1")
Ω_mlwf = [Float64(reference.omega_mlwf[reference_row(reference, 0.1, "A", Int(N))]) for N in n_mlwf]
Ω_mlwf[1] = only(transfer.omega_mlwf)
scatterlines!(ax, n_mlwf, Ω_mlwf; color = :gray35, marker = :xcross, markersize = 10, linestyle = :dot, label = "ℤ₂, unconstrained MLWF")
Legend(fig[2, 1], ax; orientation = :horizontal, nbanks = 3, framevisible = false, labelsize = 11, tellwidth = false)
axislegend(bx; position = :lt, framevisible = false, labelsize = 11)
fig

#=
## What to take away

- A target whose induced representation differs from the bands at K is
  rejected there; a mesh that misses K passes it and the spread then grows.
- With time reversal as the only constraint, no k-point can reject the
  target, and only the mesh-refinement test exposes the ``\mathbb Z_2``
  obstruction: the constrained spread grows like ``\ln N`` in two
  dimensions, while the trivial phase and the time-reversal-breaking MLWF
  converge. A finite fit is evidence of the divergence, not a proof.
- The MLWF that stays bounded breaks time reversal, which the Kramers
  overlap measures without reference to a phase convention.
- The quartic gradient energy separates the constrained from the free
  minimum more sharply, ``\Delta Q_4 \propto N^2``; in three dimensions it is
  the only one of the two that diverges
  ([lattice Dirac model](@ref "Quartic gradient energy: lattice Dirac model"),
  [Bi₂Se₃](@ref "Band representations: constructive test, Bi₂Se₃")).
=#
