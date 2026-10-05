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
2. load the shipped gauges of the four localization paths (or re-optimize)
3. compare spreads, real variable counts and symmetry residuals
4. test the spread and center uniformity within each sector
5. draw the convergence traces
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
## Four localization paths

| key | path |
|---|---|
| `mlwf` | ordinary MLWF on the reconstructed full mesh |
| `sawf_reference` | SAWF, projector layout, full-mesh evaluation |
| `sawf_factorized` | SAWF, projector layout, IBZ-factorized evaluation |
| `sawf_schur` | SAWF, Schur layout (the default), IBZ-factorized evaluation |

All four are stopped after exactly 100 L-BFGS iterations, every other
stopping rule disabled, which is the benchmark of the paper. The [`Problem`](@ref) objects below are exactly those; their
[`n_real_variables`](@ref) are the variable counts of the paper's table.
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
        "%-16s %8d real variables   reference %8d\n", key,
        n_real_variables(getproperty(problems, key)), reference_variables[String(key)]
    )
end

#=
The optimized gauges are shipped as Wannier90 `_u.mat` files: the MLWF ones
on the full mesh, the SAWF ones on the 11 irreducible representatives, from
which [`reconstruct_gauges`](@ref) recovers the full mesh exactly. Set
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
        mlwf = run(problems.mlwf),
        sawf_reference = expand(run(problems.sawf_reference)),
        sawf_factorized = expand(run(problems.sawf_factorized)),
        sawf_schur = expand(run(problems.sawf_schur)),
        mlwf_converged = solve(problems.mlwf, converged_solver(1200)).solution,
        sawf_schur_converged = expand(solve(problems.sawf_schur, converged_solver(4000)).solution),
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
one quarter of the variables of the projector layouts and one twenty-fourth
of the full-mesh MLWF. The wall times of the paper's table depend on the
machine and are not part of this record.
=#
spreads = map(U -> spread(model, U), gauges)
for key in (:mlwf, :sawf_reference, :sawf_factorized, :sawf_schur)
    @printf("%-16s Ω = %.10f Å²   reference %.10f\n", key, getproperty(spreads, key).Ω, benchmark.omega_A2[method_row(benchmark, key)])
end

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
symmetry_residual(gauges.mlwf, sm)

#
map(
    U -> covariance_residual(extract_ibz_gauges(U, sm.constraint), sm),
    (; gauges.sawf_reference, gauges.sawf_factorized, gauges.sawf_schur)
)

#=
## Uniformity within each sector

If the gauge is symmetry-adapted, all members of a sector have the same
spread. The range of spreads within a sector is therefore a direct measure of
symmetry breaking. The MLWF spreads differ by up to ``4 \times 10^{-3}``
Å² within a sector; the SAWF spreads by ``10^{-9}`` to ``10^{-7}`` Å², the
noise floor of the representation data.
=#
uniformity = read_table(joinpath(reference_dir, "table_uniformity.csv"))
spread_range(s, sector) = maximum(s.ω[sector]) - minimum(s.ω[sector])
@printf("%-8s %-4s %14s %14s %14s\n", "sector", "size", "Δω MLWF", "Δω SAWF Schur", "reference")
for (i, (label, sector)) in enumerate(zip(sector_labels, sectors))
    @printf(
        "%-8s %-4d %14.3e %14.3e %14.3e\n", label, length(sector),
        spread_range(spreads.mlwf, sector), spread_range(spreads.sawf_schur, sector), uniformity.sawf_schur_delta_A2[i]
    )
end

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
@printf("%-8s %14s %14s %14s\n", "sector", "Δr MLWF (Å)", "Δr SAWF (Å)", "reference SAWF")
for (label, sector) in zip(sector_labels, sectors)
    any(isnan, center_residuals.sawf_schur[sector]) && continue
    row = findfirst(i -> geometry.method[i] == "sawf_schur" && geometry.sector[i] == label, eachindex(geometry.method))
    @printf(
        "%-8s %14.3e %14.3e %14.3e\n", label,
        maximum(center_residuals.mlwf[sector]), maximum(center_residuals.sawf_schur[sector]), geometry.max_center_mismatch_A[row]
    )
end

#=
## Converged runs

Run to a gradient tolerance of ``10^{-7}``, the SAWF spread ends
``7 \times 10^{-4}`` Å² above the MLWF one: the symmetry constraint costs
almost nothing in localization, while the sector spread mismatch stays at
``3 \times 10^{-7}`` Å² against ``7 \times 10^{-3}`` Å² for the MLWF.
=#
converged = read_table(joinpath(reference_dir, "table_converged.csv"))
for key in (:sawf_schur_converged, :mlwf_converged)
    s, row = getproperty(spreads, key), method_row(converged, key)
    @printf(
        "%-22s Ω = %.9f Å² (reference %.9f)   max sector Δω = %.3e (reference %.3e)\n",
        key, s.Ω, converged.omega_A2[row], maximum(spread_range(s, o) for o in sectors), converged.max_sector_difference_A2[row]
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

Ω_converged = converged.omega_A2[method_row(converged, :mlwf_converged)]
fig = Figure(; size = (700, 420))
ax = Axis(fig[1, 1]; xlabel = "L-BFGS iteration", ylabel = "Ω − Ω_MLWF,conv (Å²)", yscale = log10)
for (file, label, color) in (
        ("trace_mlwf.dat", "full-mesh MLWF", :black),
        ("trace_sawf_reference.dat", "SAWF, X–Y, full-mesh evaluation", :steelblue),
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

- The four paths reach the same spread to ``6 \times 10^{-3}`` Å² in 100
  iterations, with 285 582, 49 188, 49 188 and 11 905 real variables.
- Only the SAWF gauges make symmetry-related Wannier functions identical:
  spread ranges of ``10^{-9}`` Å² and center mismatches of ``10^{-7}`` Å
  within each sector, against ``10^{-3}`` Å² and ``10^{-2}`` Å for the MLWF.
- Converged, the constraint costs ``7 \times 10^{-4}`` Å² of spread.
=#
