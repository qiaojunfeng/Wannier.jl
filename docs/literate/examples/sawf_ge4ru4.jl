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

1. read the irreducible interface and look at the symmetry orbits of the
   Wannier functions
2. load the published gauges of the four localization paths (or re-optimize)
3. compare spreads, real parameter counts and symmetry residuals
4. test the spread and center uniformity within each orbit
5. draw the convergence traces
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using WannierIO: WannierIO   # only for `WannierIO.read_u_mat`; Wannier re-exports the rest
using LinearAlgebra
using Printf
using DelimitedFiles
using TOML

println(
    "Wannier.jl ", pkgversion(Wannier), ", WannierIO.jl ", pkgversion(WannierIO),
    ", Julia ", VERSION
)

prefix = dataset"Ge4Ru4/Ge4Ru4"
reference_dir = dataset"Ge4Ru4/reference"
gauges_dir = dataset"Ge4Ru4/gauges"
readdir(dataset"Ge4Ru4")

#=
## The irreducible interface and its symmetry orbits

There is no full-mesh interface in this dataset: everything is reconstructed
from the 11 irreducible k-points. The paper's benchmark starts from the
covariantly projected trial matrix *without* an extra Löwdin step, so we
turn the reader's default off to reproduce its starting point.
=#
sm = read_w90_ibz(prefix; orthonormalize_projections = false)

# The full-mesh `Model` inside is what every method is evaluated on.
model = sm.model

#=
[`wannier_orbits`](@ref) groups the 40 Wannier functions into the orbits of
the symmetry group: Ge s (4), Ge p (12), Ru s (4), Ru d(E) (8), Ru d(T) (12).
Members of one orbit are related by symmetry, so in a symmetry-adapted gauge
they must have identical spreads and symmetry-related centers.
=#
orbits = wannier_orbits(sm.constraint.wannier_symmetry)
orbit_labels = ["Ge s", "Ge p", "Ru s", "Ru d(E)", "Ru d(T)"]
[label => orbit for (label, orbit) in zip(orbit_labels, orbits)]

# The constraint is feasible everywhere: every irrep of the frozen space fits
# into the target representation, which fits into the band space.
isfeasible(feasibility_report(sm))

#=
## Four localization paths

| key | path |
|---|---|
| `mlwf` | ordinary MLWF on the reconstructed full mesh |
| `sawf_reference` | SAWF, projector layout, full-mesh evaluation |
| `sawf_factorized` | SAWF, projector layout, IBZ-factorized evaluation |
| `sawf_schur` | SAWF, Schur layout (the default), IBZ-factorized evaluation |

All four are stopped after 100 L-BFGS iterations, which is the benchmark of
the paper. The [`Problem`](@ref) objects below are exactly those; their
[`n_real_parameters`](@ref) are the parameter counts of the paper's table.
=#
problems = (;
    mlwf = Problem(model, Variance()),
    sawf_reference = Problem(
        sm, Variance(), SymmetricXYLayout(); evaluation = FullMeshEvaluation()
    ),
    sawf_factorized = Problem(
        sm, Variance(), SymmetricXYLayout(); evaluation = IBZFactorizedEvaluation()
    ),
    sawf_schur = Problem(sm, Variance(), SchurLayout(sm)),
)
benchmark = readdlm(joinpath(reference_dir, "table_benchmark.csv"), ','; skipstart = 1)
reference_parameters = Dict(
    "mlwf" => Int(benchmark[1, 6]), "sawf_reference" => Int(benchmark[2, 6]),
    "sawf_factorized" => Int(benchmark[3, 6]), "sawf_schur" => Int(benchmark[4, 6]),
)
for key in keys(problems)
    @printf(
        "%-16s %8d real parameters   reference %8d\n", key,
        n_real_parameters(getproperty(problems, key)), reference_parameters[String(key)]
    )
end

#=
The published gauges are shipped as Wannier90 `_u.mat` files: the MLWF ones
on the full mesh, the SAWF ones on the 11 irreducible representatives, from
which [`reconstruct_gauges`](@ref) recovers the full mesh exactly. Set
`WANNIER_TUTORIAL_OPTIMIZE=1` to rerun the four 100-iteration optimizations
instead (about a minute on eight cores).
=#
read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U
expand(U_ibz) = reconstruct_gauges(U_ibz, sm.constraint)

gauges = if get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
    solver = OptimLBFGS(; max_iter = 100, f_tol = 1.0e-7, g_tol = 1.0e-5)
    run(problem) = solve(problem, solver; warmup = true).solution
    (;
        mlwf = run(problems.mlwf),
        sawf_reference = run(problems.sawf_reference)[1],
        sawf_factorized = run(problems.sawf_factorized)[1],
        sawf_schur = run(problems.sawf_schur)[1],
        mlwf_converged = solve(problems.mlwf, OptimLBFGS(; max_iter = 1200, f_tol = 1.0e-11, g_tol = 1.0e-7)).solution,
        sawf_schur_converged = solve(problems.sawf_schur, OptimLBFGS(; max_iter = 4000, f_tol = 1.0e-11, g_tol = 1.0e-7)).solution[1],
    )
else
    (;
        mlwf = read_gauge("mlwf_u.mat"),
        sawf_reference = expand(read_gauge("sawf_reference_u_ibz.mat")),
        sawf_factorized = expand(read_gauge("sawf_factorized_u_ibz.mat")),
        sawf_schur = expand(read_gauge("sawf_schur_u_ibz.mat")),
        mlwf_converged = read_gauge("mlwf_converged_u.mat"),
        sawf_schur_converged = expand(read_gauge("sawf_schur_converged_u_ibz.mat")),
    )
end
map(size, gauges)

#=
## Spreads after 100 iterations

The three SAWF paths reach the same spread; the Schur parameterization has
one quarter of the parameters of the projector layouts and one twenty-fourth
of the full-mesh MLWF. The wall times of the paper's table depend on the
machine and are not part of this record.
=#
spreads = map(U -> spread(model, U), gauges)
for (i, key) in enumerate((:mlwf, :sawf_reference, :sawf_factorized, :sawf_schur))
    @printf("%-16s Ω = %.10f Å²   reference %.10f\n", key, getproperty(spreads, key).Ω, benchmark[i, 5])
end

#=
## Symmetry residuals

Unlike graphene, where the unconstrained optimum happened to be nearly
symmetric, the ordinary MLWF gauge of Ge₄Ru₄ is far from covariant: 40
functions in five orbits leave the optimizer many symmetry-breaking
directions, and after 100 iterations it has used them. Both residuals of
[`constraint_residual`](@ref) are O(0.1). The SAWF gauges are covariant to
the noise of the representation matrices, and their full mesh is exactly the
reconstruction of their irreducible part.
=#
constraint_residual(gauges.mlwf, sm)

#
map(
    U -> covariance_residual(extract_ibz_gauges(U, sm.constraint), sm),
    (; gauges.sawf_reference, gauges.sawf_factorized, gauges.sawf_schur)
)

#=
## Uniformity within each orbit

If the gauge is symmetry-adapted, all members of an orbit have the same
spread. The range of spreads within an orbit is therefore a direct measure of
symmetry breaking. The MLWF spreads differ by up to ``4 \times 10^{-3}``
Å² within an orbit; the SAWF spreads by ``10^{-9}`` to ``10^{-7}`` Å², the
noise floor of the representation data.
=#
uniformity = readdlm(joinpath(reference_dir, "table_uniformity.csv"), ','; skipstart = 1)
spread_range(s, orbit) = maximum(s.ω[orbit]) - minimum(s.ω[orbit])
@printf("%-8s %-4s %14s %14s %14s\n", "sector", "size", "Δω MLWF", "Δω SAWF Schur", "reference")
for (i, (label, orbit)) in enumerate(zip(orbit_labels, orbits))
    @printf(
        "%-8s %-4d %14.3e %14.3e %14.3e\n", label, length(orbit),
        spread_range(spreads.mlwf, orbit), spread_range(spreads.sawf_schur, orbit), uniformity[i, 6]
    )
end

#=
The same holds for the positions. [`center_covariance_residual`](@ref)
applies every symmetry operation to every Wannier center and measures the
distance to the center of the partner function the operation maps it to,
modulo lattice translations. This is the geometric test of the paper's
center tables; it is defined for the 32 functions on which every operation
acts as a permutation (the Ru d(E) sector mixes its members and is marked
`NaN`).
=#
geometry = readdlm(joinpath(reference_dir, "table_center_geometry.csv"), ','; skipstart = 1)
lattice = real_lattice(model)
center_residuals = map(s -> center_covariance_residual(s.r, sm.constraint.wannier_symmetry, lattice), spreads)
@printf("%-8s %14s %14s %14s\n", "sector", "Δr MLWF (Å)", "Δr SAWF (Å)", "reference SAWF")
for (label, orbit) in zip(orbit_labels, orbits)
    any(isnan, center_residuals.sawf_schur[orbit]) && continue
    row = findfirst(i -> geometry[i, 1] == "sawf" && geometry[i, 2] == label, axes(geometry, 1))
    @printf(
        "%-8s %14.3e %14.3e %14.3e\n", label,
        maximum(center_residuals.mlwf[orbit]), maximum(center_residuals.sawf_schur[orbit]), geometry[row, 5]
    )
end

#=
## Converged runs

Run to a gradient tolerance of ``10^{-7}``, the SAWF spread ends
``7 \times 10^{-4}`` Å² above the MLWF one: the symmetry constraint costs
almost nothing in localization, while the orbit spread mismatch stays at
``3 \times 10^{-7}`` Å² against ``7 \times 10^{-3}`` Å² for the MLWF.
=#
converged = readdlm(joinpath(reference_dir, "table_converged.csv"), ','; skipstart = 1)
for (key, row) in ((:sawf_schur_converged, 1), (:mlwf_converged, 2))
    s = getproperty(spreads, key)
    @printf(
        "%-22s Ω = %.9f Å² (reference %.9f)   max orbit Δω = %.3e (reference %.3e)\n",
        key, s.Ω, converged[row, 2], maximum(spread_range(s, o) for o in orbits), converged[row, 6]
    )
end

#=
## Convergence traces

The optimizer traces of the four 100-iteration runs, from
`reference/traces/`. Plotted against the converged MLWF spread on a
logarithmic scale, the three SAWF paths follow one curve and the full-mesh
MLWF another, slightly lower one: the constrained problem has fewer
directions to relax along.
=#
using CairoMakie

Ω_converged = converged[2, 2]
fig = Figure(; size = (700, 420))
ax = Axis(fig[1, 1]; xlabel = "L-BFGS iteration", ylabel = "Ω − Ω_MLWF,conv (Å²)", yscale = log10)
for (file, label, color) in (
        ("trace_full.dat", "full-mesh MLWF", :black),
        ("trace_l1.dat", "SAWF, reconstructed X–Y", :steelblue),
        ("trace_l2.dat", "SAWF, IBZ X–Y", :seagreen),
        ("trace_schur.dat", "SAWF, IBZ Schur", :red),
    )
    trace = readdlm(joinpath(reference_dir, "traces", file); skipstart = 1)
    lines!(ax, trace[:, 1], trace[:, 2] .- Ω_converged; label, color)
end
axislegend(ax)
fig

#=
## What to take away

- The four paths reach the same spread to ``6 \times 10^{-3}`` Å² in 100
  iterations, with 285 582, 49 188, 49 188 and 11 905 real parameters.
- Only the SAWF gauges make symmetry-related Wannier functions identical:
  spread ranges of ``10^{-9}`` Å² and center mismatches of ``10^{-7}`` Å
  within each orbit, against ``10^{-3}`` Å² and ``10^{-2}`` Å for the MLWF.
- Converged, the constraint costs ``7 \times 10^{-4}`` Å² of spread.
=#
