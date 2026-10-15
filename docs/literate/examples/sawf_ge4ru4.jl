# # Symmetry-adapted Wannier functions: Ge₄Ru₄

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial reproduces the Ge₄Ru₄ benchmark of the paper on
symmetry-adapted Wannier functions (SAWF) optimized on the irreducible
Brillouin zone (IBZ): the Ge₄Ru₄ table of the main text and the convergence
and center tables of the Supplementary Material. Every number printed below
is compared with the value shipped in the `reference/` folder of the dataset.

Ge₄Ru₄ is cubic with 24 point operations, 80 bands and 40 target Wannier
functions on a 4 × 4 × 4 mesh, of which only 11 points are irreducible. The
example compares four ways of reaching a localized gauge from the same
irreducible data and asks a simple question of each result: are Wannier
functions that the crystal symmetry maps onto each other really identical,
in spread and in position?

We will

1. read the IBZ files and look at the symmetry sectors of the
   Wannier functions
2. check that the IBZ-factorized evaluation equals the full-mesh one
3. load the shipped gauges of the four localization methods (or re-optimize)
4. compare spreads, real variable counts and symmetry residuals
5. test the spread and center uniformity within each sector
6. measure the spread cost of the symmetry constraint at convergence
7. draw the convergence traces
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles

prefix = dataset"Ge4Ru4/Ge4Ru4"
reference_dir = dataset"Ge4Ru4/reference"
gauges_dir = dataset"Ge4Ru4/gauges"
readdir(dataset"Ge4Ru4")

#=
## The IBZ files and their symmetry sectors

The dataset ships only the IBZ files (`.iamn`, `.immn`, `.ieig`, `.isym`), no
full-mesh ones: everything is reconstructed from the 11 irreducible k-points.
=#
sm = read_w90_ibz(prefix)

# The full mesh reconstructed from the IBZ files, on which every
# method is compared.
model = Wannier.Model(sm)

#=
[`symmetry_sectors`](@ref) groups the 40 Wannier functions into the sets that
no symmetry operation couples to each other: Ge s (4), Ge p (12), Ru s (4),
Ru d(eg) (8), Ru d(t2g) (12). The Ru d shell, projected along the cubic axes,
splits into the cubic ``e_g`` and ``t_{2g}`` harmonics, which the point group
`23` does not mix. These are not the site irreps of Ru: the site group `3`
gives ``d = A_1 + 2\,{}^1E{}^2E``, with ``t_{2g} → A_1 ⊕ {}^1E{}^2E``, so the
partition depends on the projection basis (see the docstring). Here every
operation permutes the functions of each sector, except on Ru d(eg), where it
mixes the two functions on one site irreducibly. Either way, a
symmetry-adapted gauge must give the members of one sector identical spreads,
and the permuted ones symmetry-related centers.
=#
sectors = symmetry_sectors(sm.constraint.wannier_symmetry)
sector_labels = ["Ge s", "Ge p", "Ru s", "Ru d(eg)", "Ru d(t2g)"]
[label => sector for (label, sector) in zip(sector_labels, sectors)]

# The constraint is feasible everywhere: every irrep of the frozen space fits
# into the Wannier representation, which fits into the band space.
isfeasible(wannier_feasibility(sm))

#=
## Four localization methods

| key | method |
|---|---|
| `mlwf_reconstructed` | ordinary MLWF on the full mesh reconstructed from the IBZ |
| `sawf_full_mesh` | SAWF, projector layout, full-mesh evaluation |
| `sawf_factorized` | SAWF, projector layout, IBZ-factorized evaluation |
| `sawf_schur` | SAWF, Schur layout (the default), IBZ-factorized evaluation |

The keys are those of the paper's reproduction archive. All four are stopped
after exactly 100 L-BFGS iterations, every other stopping rule disabled,
which is the benchmark of the paper. The [`Problem`](@ref) objects below are
exactly those; their [`n_real_variables`](@ref) are the variable counts of
the paper's table.
=#
problems = (;
    mlwf_reconstructed = Problem(model, Variance()),
    sawf_full_mesh = Problem(
        sm, Variance(), SymmetricXYLayout(); evaluation = FBZEvaluation()
    ),
    sawf_factorized = Problem(
        sm, Variance(), SymmetricXYLayout(); evaluation = IBZEvaluation()
    ),
    sawf_schur = Problem(sm, Variance(), SchurLayout(sm)),
)
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
## the row of `method` (a key of `gauges`) in a reference table
method_row(t, method) = findfirst(==(String(method)), t.method)
benchmark = read_table(joinpath(reference_dir, "table_benchmark.csv"))
reference_variables = Dict(String.(benchmark.method) .=> Int.(benchmark.real_variables))
for key in keys(problems)
    @printf(
        "%-18s %8d real variables   reference %8d\n", key,
        n_real_variables(getproperty(problems, key)), reference_variables[String(key)]
    )
end

#=
## Two evaluations of one objective

`sawf_full_mesh` and `sawf_factorized` minimize the same function of the same
variables: the first reconstructs the gauge and the overlaps on all 64
k-points and evaluates the spread there, the second never leaves the 11
irreducible points. They are two groupings of the same chain rule, so at any
common point their spreads and gradients must agree to roundoff. Here the
point is the starting gauge of the projector layout, and one call of
[`objective_and_gradient!`](@ref) each suffices.
=#
x = initial_variables(problems.sawf_factorized)
G_full, G_factorized = zero(x), zero(x)
Ω_full = objective_and_gradient!(G_full, problems.sawf_full_mesh, x)
Ω_factorized = objective_and_gradient!(G_factorized, problems.sawf_factorized, x)
equivalence = read_table(joinpath(reference_dir, "evaluation_equivalence.csv"))
equivalence_reference(name) = equivalence.value[findfirst(==(name), equivalence.quantity)]
@printf(
    "|ΔΩ| = %.1e Å²   (reference %.1e)\n", abs(Ω_full - Ω_factorized),
    equivalence_reference("spread_difference_A2")
)
@printf(
    "‖ΔG‖/‖G‖ = %.1e   (reference %.1e)\n", norm(G_full - G_factorized) / norm(G_full),
    equivalence_reference("relative_gradient_residual")
)

#=
The optimized gauges are shipped as Wannier90 `_u.mat` files: the MLWF ones
on the full mesh, the SAWF ones on the 11 irreducible representatives, from
which [`reconstruct_gauges`](@ref) recovers the full mesh exactly. They are
the gauges of the paper's reproduction archive. Set
`WANNIER_TUTORIAL_OPTIMIZE=1` to rerun the four 100-iteration optimizations
instead (about a minute on eight cores), and the two converged runs (several
minutes), which stop on the gradient alone.
=#
read_gauge(name) = read_u_mat(joinpath(gauges_dir, name)).U
expand(U_ibz) = reconstruct_gauges(U_ibz, sm.constraint)

gauges = if get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
    ## exactly 100 iterations: every stopping rule disabled
    solver = OptimLBFGS(; max_iter = 100, f_tol = 0, g_tol = 0, spread_tol = 0)
    run(problem) = solve(problem, solver).solution
    converged_solver(max_iter) = OptimLBFGS(; max_iter, f_tol = 0, g_tol = 1.0e-7, spread_tol = 0)
    (;
        mlwf_reconstructed = run(problems.mlwf_reconstructed),
        sawf_full_mesh = expand(run(problems.sawf_full_mesh)),
        sawf_factorized = expand(run(problems.sawf_factorized)),
        sawf_schur = expand(run(problems.sawf_schur)),
        mlwf_reconstructed_converged = solve(problems.mlwf_reconstructed, converged_solver(1200)).solution,
        sawf_schur_converged = expand(solve(problems.sawf_schur, converged_solver(4000)).solution),
    )
else
    (;
        mlwf_reconstructed = read_gauge("mlwf_reconstructed_u.mat"),
        sawf_full_mesh = expand(read_gauge("sawf_full_mesh_u_ibz.mat")),
        sawf_factorized = expand(read_gauge("sawf_factorized_u_ibz.mat")),
        sawf_schur = expand(read_gauge("sawf_schur_u_ibz.mat")),
        mlwf_reconstructed_converged = read_gauge("mlwf_reconstructed_converged_u.mat"),
        sawf_schur_converged = expand(read_gauge("sawf_schur_converged_u_ibz.mat")),
    )
end
map(size, gauges)

#=
## Spreads after 100 iterations

The three SAWF methods reach nearly the same spread, slightly above the MLWF
one; the Schur parameterization has one quarter of the variables of the
projector layouts and one twenty-fourth of the full-mesh MLWF.
=#
spreads = map(U -> spread(model, U), gauges)
methods = (:mlwf_reconstructed, :sawf_full_mesh, :sawf_factorized, :sawf_schur)
for key in methods
    @printf("%-18s Ω = %.10f Å²   reference %.10f\n", key, getproperty(spreads, key).Ω, benchmark.omega_A2[method_row(benchmark, key)])
end
Ω_sawf = [getproperty(spreads, key).Ω for key in methods[2:end]]
@printf(
    "SAWF − MLWF: %.1e Å²; the three SAWF methods agree to %.1e Å²\n",
    minimum(Ω_sawf) - spreads.mlwf_reconstructed.Ω, maximum(Ω_sawf) - minimum(Ω_sawf)
)

#=
The two projector-layout methods start from the same gauge and evaluate the
same function, so they follow the same iterates and end at the same spread;
the Schur layout repairs the frozen subspace within its symmetry blocks and
starts elsewhere. What separates the methods is the cost of an iteration,
which this page does not time: the wall times depend on the machine and are
recorded in the paper's reproduction archive. There, the Schur method runs
its 100 iterations 6.9 times faster than the full-mesh MLWF (Supplementary
Material, Ge₄Ru₄ benchmark table).
=#

#=
## Symmetry residuals

Unlike graphene, where the unconstrained optimum happened to be nearly
symmetric, the ordinary MLWF gauge of Ge₄Ru₄ is far from covariant: 40
functions in five sectors leave the optimizer many symmetry-breaking
directions, and after 100 iterations it has used them. Both residuals of
[`symmetry_residual`](@ref) are O(0.1). The SAWF gauges are covariant to
the noise of the representation matrices, and their full mesh is exactly the
reconstruction of their irreducible part.
=#
symmetry_residual(gauges.mlwf_reconstructed, sm)

#
map(
    U -> covariance_residual(extract_ibz_gauges(U, sm.constraint), sm),
    (; gauges.sawf_full_mesh, gauges.sawf_factorized, gauges.sawf_schur)
)

#=
## Uniformity within each sector

If the gauge is symmetry-adapted, all members of a sector have the same
spread. The range of spreads ``Δω`` within a sector is therefore a direct
measure of symmetry breaking; the sector mean ``\bar ω`` shows that the
spreads compared are finite and differ between sectors.
=#
uniformity = read_table(joinpath(reference_dir, "table_uniformity.csv"))
spread_range(s, sector) = maximum(s.ω[sector]) - minimum(s.ω[sector])
@printf("%-9s %-4s %10s %12s %14s %14s\n", "sector", "size", "ω̄ SAWF", "Δω MLWF", "Δω SAWF Schur", "reference")
for (i, (label, sector)) in enumerate(zip(sector_labels, sectors))
    @printf(
        "%-9s %-4d %10.6f %12.1e %14.1e %14.1e\n", label, length(sector),
        sum(spreads.sawf_schur.ω[sector]) / length(sector),
        spread_range(spreads.mlwf_reconstructed, sector), spread_range(spreads.sawf_schur, sector),
        uniformity.sawf_schur_delta_A2[i]
    )
end
Δω_sawf = [spread_range(spreads.sawf_schur, sector) for sector in sectors]
@printf(
    "MLWF Δω up to %.1e Å²; SAWF Δω from %.1e to %.1e Å²\n",
    maximum(spread_range(spreads.mlwf_reconstructed, sector) for sector in sectors), extrema(Δω_sawf)...
)

#=
The SAWF ranges sit at the noise floor of the representation data, largest
in the Ru d(eg) sector, whose two functions on one site the operations mix.
=#

#=
The same holds for the positions. [`center_covariance_residual`](@ref)
applies every symmetry operation to every Wannier center and measures the
distance to the center of the partner function the operation maps it to,
modulo lattice translations. This is the geometric test of the paper's
center tables; it is defined for the 32 functions on which every operation
acts as a permutation (the Ru d(eg) sector mixes its members and is marked
`NaN`).
=#
geometry = read_table(joinpath(reference_dir, "table_center_geometry.csv"))
lattice = real_lattice(model)
center_residuals = map(s -> center_covariance_residual(s.r, sm.constraint.wannier_symmetry, lattice), spreads)
@printf("%-9s %14s %14s %14s\n", "sector", "Δr MLWF (Å)", "Δr SAWF (Å)", "reference SAWF")
for (label, sector) in zip(sector_labels, sectors)
    any(isnan, center_residuals.sawf_schur[sector]) && continue
    row = findfirst(i -> geometry.method[i] == "sawf_schur" && geometry.sector[i] == label, eachindex(geometry.method))
    @printf(
        "%-9s %14.1e %14.1e %14.1e\n", label,
        maximum(center_residuals.mlwf_reconstructed[sector]), maximum(center_residuals.sawf_schur[sector]),
        geometry.max_center_mismatch_A[row]
    )
end
@printf(
    "largest center mismatch: MLWF %.1e Å, SAWF %.1e Å\n",
    maximum(filter(!isnan, center_residuals.mlwf_reconstructed)), maximum(filter(!isnan, center_residuals.sawf_schur))
)

#=
The Ru d(eg) sector needs a test that does not depend on how its two
functions on one site are mixed. [`centroid_covariance_residual`](@ref)
compares the block centers instead, the centers of all functions of a sector
on one site taken together, which a unitary mixing within the block leaves
unchanged: this is the residual ``ε_r`` of the paper's center table, defined
for every sector.
=#
centroids = read_table(joinpath(reference_dir, "table_center_uniformity.csv"))
centroid_reference(method, label) = centroids.centroid_symmetry_residual_A[
    findfirst(i -> centroids.method[i] == method && centroids.sector[i] == label, eachindex(centroids.method)),
]
wannier_symmetry = sm.constraint.wannier_symmetry
ε_mlwf = centroid_covariance_residual(gauges.mlwf_reconstructed, model, wannier_symmetry)
ε_sawf = centroid_covariance_residual(gauges.sawf_schur, model, wannier_symmetry)
@printf("%-9s %14s %14s %14s\n", "sector", "ε_r MLWF (Å)", "ε_r SAWF (Å)", "reference SAWF")
for (i, label) in enumerate(sector_labels)
    @printf("%-9s %14.1e %14.1e %14.1e\n", label, ε_mlwf[i], ε_sawf[i], centroid_reference("sawf_schur", label))
end

#=
## Converged runs

Run to a gradient tolerance of ``10^{-7}``, the SAWF spread ends
``7.5 \times 10^{-4}`` Å² above the MLWF one (rounded to ``8 \times 10^{-4}``
in the paper's main text): the symmetry constraint costs almost nothing in
localization, while the largest sector spread mismatch stays at
``3.3 \times 10^{-7}`` Å² against ``7.1 \times 10^{-3}`` Å² for the MLWF.
=#
converged = read_table(joinpath(reference_dir, "table_converged.csv"))
for key in (:sawf_schur_converged, :mlwf_reconstructed_converged)
    s, row = getproperty(spreads, key), method_row(converged, key)
    @printf(
        "%-28s Ω = %.9f Å² (reference %.9f)   max sector Δω = %.1e (reference %.1e)\n",
        key, s.Ω, converged.omega_A2[row], maximum(spread_range(s, o) for o in sectors), converged.max_sector_difference_A2[row]
    )
end
constraint_cost = spreads.sawf_schur_converged.Ω - spreads.mlwf_reconstructed_converged.Ω
@printf("constraint cost Ω_SAWF − Ω_MLWF = %.1e Å²\n", constraint_cost)

#=
How hard does the constraint hold the converged SAWF gauge?
[`symmetry_cost`](@ref) splits the free spread gradient at that gauge into
the part the constraint allows, which vanishes at a constrained minimum (the
stationarity residual), and the part it forbids, whose norm is the
symmetry-breaking force ``f_{\rm sb}``. A line search along the forbidden
direction then gives the one-step gain ``ΔΩ_1``, a lower bound on how far
the spread lies above the unconstrained minimum. The force is sizable, but
the gain recovers only a few percent of the constraint cost: the remaining
cost needs the full unconstrained optimization.
=#
cost = symmetry_cost(sm, extract_ibz_gauges(gauges.sawf_schur_converged, sm.constraint))

#
symmetry_costs = read_table(joinpath(reference_dir, "symmetry_cost.csv"))
cost_row = method_row(symmetry_costs, :sawf_schur_converged)
@printf("f_sb = %.3f Å²   (reference %.3f)\n", cost.force, symmetry_costs.force_A2[cost_row])
@printf("ΔΩ₁ = %.1e Å²   (reference %.1e), %.0f%% of the constraint cost\n", cost.gain, symmetry_costs.gain_A2[cost_row], 100 * cost.gain / constraint_cost)

#=
## Convergence traces

The optimizer traces of the four 100-iteration runs, from
`reference/traces/`. Plotted against the converged MLWF spread on a
logarithmic scale, the three SAWF methods follow one curve and the full-mesh
MLWF another, slightly lower one: the constrained problem has fewer
directions to relax along.
=#
using CairoMakie

Ω_converged = converged.omega_A2[method_row(converged, :mlwf_reconstructed_converged)]
fig = Figure(; size = (700, 420))
ax = Axis(fig[1, 1]; xlabel = "L-BFGS iteration", ylabel = "Ω − Ω_MLWF,conv (Å²)", yscale = log10)
for (file, label, color) in (
        ("trace_mlwf_reconstructed.dat", "full-mesh MLWF", :black),
        ("trace_sawf_full_mesh.dat", "SAWF, X–Y, full-mesh evaluation", :steelblue),
        ("trace_sawf_factorized.dat", "SAWF, X–Y, IBZ-factorized", :seagreen),
        ("trace_sawf_schur.dat", "SAWF, Schur", :red),
    )
    trace = readdlm(joinpath(reference_dir, "traces", file); skipstart = 1)
    lines!(ax, trace[:, 1], trace[:, 2] .- Ω_converged; label, color)
end
axislegend(ax)
fig

#=
## What to take away

- The IBZ-factorized evaluation reproduces the full-mesh spread to
  ``10^{-11}`` Å² and its gradient to ``10^{-14}`` relative.
- In 100 iterations the three SAWF methods agree among themselves to
  ``3.5 \times 10^{-4}`` Å² and lie ``3.0 \times 10^{-2}`` Å² above the
  MLWF, with 49 188, 49 188 and 11 905 real variables against 285 582.
- Only the SAWF gauges make symmetry-related Wannier functions identical:
  sector spread ranges of ``5.9 \times 10^{-10}`` to ``3.1 \times 10^{-7}``
  Å², center mismatches of ``9.1 \times 10^{-10}`` Å and block-center
  residuals below ``9.1 \times 10^{-10}`` Å, against up to
  ``3.3 \times 10^{-3}`` Å², ``5.0 \times 10^{-2}`` Å and
  ``3.5 \times 10^{-3}`` to ``5.0 \times 10^{-2}`` Å for the MLWF.
- Converged, the constraint costs ``7.5 \times 10^{-4}`` Å² of spread; a
  step along the symmetry-breaking force recovers 3% of it.
=#
