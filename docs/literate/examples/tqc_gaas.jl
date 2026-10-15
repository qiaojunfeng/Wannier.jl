# # Band representations: GaAs versus Si

#=
```@meta
CurrentModule = Wannier
```
=#

#=
Silicon and zincblende GaAs have the same four valence bands in the same fcc
lattice, yet their band representations tell different stories. The Si
valence bands are an obstructed atomic insulator: they are one band
representation, ``A_{1g}`` induced from the bond midpoints (Wyckoff `16c` of
``Fd\bar 3m``), and the ``sp^3`` set on the atoms (`8a`) is rejected at Γ
(see the silicon tutorial). GaAs (``F\bar 43m``) has no inversion. Its bond
centers are no longer a Wyckoff position of their own but lie on the line
`16e` ``(x,x,x)`` that joins the four maximal positions `4a` (Ga), `4c`
(As), and the empty tetrahedral sites `4b`, `4d`. The band representation
induced from the bonds is then that of an ``sp^3`` set on any of the four
sites, all four carry the irreps of the valence bands, and all four are
feasible: the irreps cannot choose between them. The constrained spread
does.

Every number printed below is compared with the value shipped in the
`reference/` folder of the `GaAs_wyckoff` dataset. We will

1. contrast the decompositions of the Si and GaAs valence bands
2. compare the irreps induced by six four-orbital targets with those of the
   bands, and test their feasibility on the ``4^3`` and ``6^3`` meshes
3. rank the four equivalent ``sp^3`` targets by their constrained spread,
   and look at the two ways a target fails: a vanishing diagonal overlap,
   and a false pass on a mesh that misses W
4. compare with the unconstrained bond orbitals of maximal localization
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
import Crystalline, Spglib   # the band-representation extension

root = dataset"GaAs_wyckoff"
reference_dir = joinpath(root, "reference")
readdir(root)

#=
## Silicon: one band representation

The Si valence bands on the ``8^3`` mesh of the `Si2_wyckoff` dataset, which
contains every maximal kpoint, have exactly one decomposition:
=#
si_root = dataset"Si2_wyckoff"
si_win = read_win(joinpath(si_root, "k8", "16c", "Si2.win"))
si_setting = standard_setting(Crystal(si_win["unit_cell_cart"], si_win["atoms_frac"]))
si_bands = bloch_irreps(
    BlochSymmetry(read_isym(joinpath(si_root, "k8", "16c", "Si2.isym"))), read_eig(joinpath(si_root, "k8", "Si2.ieig")), si_setting
)
println(si_bands)
decompose_band_representation(si_bands)

#=
The labels carry parities (``\Gamma_5^+``, ``L_2^-``) because the group
contains inversion; ``L_1^+ + L_2^- + L_3^-`` at L is what the atoms cannot
provide.

## GaAs: four equivalent answers

The GaAs valence bands, QE bands 6–9 above the Ga 3d semicore bands, are the
same for all targets (`kN/GaAs.{ieig,immn}`); only the projections and the
representation data depend on the target (`kN/<target>/`).
=#
build(mesh, target) = read_w90_ibz(
    joinpath(root, "k$mesh", target, "GaAs")
)
win = read_win(joinpath(root, "k4", "4c", "GaAs.win"))
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))

# The valence irreps on the ``4^3`` mesh, the only one of the two that
# contains W:
valence(mesh) = bloch_irreps(build(mesh, "4c"), setting)
bands = valence(4)

#=
Without inversion there are no parities, and the decomposition has four
solutions, the ``sp^3`` set ``A_1 + T_2`` on each maximal position:
=#
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
decomposition = read_table(joinpath(reference_dir, "decomposition.csv"))
combinations = decompose_band_representation(bands)

# reference:
decomposition.combination[decomposition.mesh .== 4]

#=
The ``6^3`` mesh misses W. The decomposition is then under-determined, and
[`decompose_band_representation`](@ref) refuses it unless asked; with
`allow_missing_kpoints = true` four mixed solutions join the ``sp^3`` sets:
the irreps at Γ, X and L cannot tell them apart.
=#
bands6 = valence(6)
try
    decompose_band_representation(bands6)
catch e
    println(sprint(showerror, e))
end

#
candidates6 = decompose_band_representation(bands6; allow_missing_kpoints = true)

#=
[`induced_irreps`](@ref) of each candidate gives its irreps at W as well, and
the ``4^3`` bands, which contain W, keep exactly the four ``sp^3`` sets:
=#
for c in candidates6
    r = induced_irreps(c, setting)
    W = irrep_string(r.irreps[findfirst(==("W"), r.klabels)])
    println(rpad(string(c), 32), " W: ", rpad(W, 22), isempty(irreps_mismatch(r, bands)) ? "kept" : "rejected")
end

#=
At every one of the four sites (site symmetry ``\bar 43m``) the s orbital
carries ``A_1`` and the p shell ``T_2``; [`suggest_projections`](@ref) turns
each solution into the s + p orbitals on its site:
=#
decompose_site_orbitals(setting, "4d", 1)

#
for c in combinations
    println(c, " → centers ", unique([p.center for p in suggest_projections(c, setting)]))
end

#=
## Six targets

The dataset ships the four ``sp^3`` targets and two mixed ones: Ga s + As p
(`4a_s_4c_p`) and an s orbital on the empty `4d` site with As p
(`4d_s_4c_p`). [`induced_irreps`](@ref) of the trial orbitals needs
no mesh, and gives the irreps at every maximal kpoint, W included. The four
``sp^3`` targets carry the valence irreps everywhere; `4a_s_4c_p` differs
already at X, `4d_s_4c_p` only at W.
=#
targets = ("4c", "4a", "4b", "4d", "4a_s_4c_p", "4d_s_4c_p")
irreps_reference = read_table(joinpath(reference_dir, "irreps.csv"))
@printf("%-10s %-4s %-22s %-22s %s\n", "target", "k", "target irreps", "valence bands", "reference")
for target in targets
    projections = read_nnkp(joinpath(root, "k4", target, "GaAs.nnkp")).projections
    r = induced_irreps(projections, setting)
    for (klabel, irreps) in zip(r.klabels, r.irreps)
        row = findfirst(
            i -> irreps_reference.mesh[i] == 4 && irreps_reference.source[i] == target && irreps_reference.klabel[i] == klabel,
            eachindex(irreps_reference.mesh)
        )
        valence_irreps = bands.irreps[findfirst(==(klabel), bands.klabels)]
        @printf(
            "%-10s %-4s %-22s %-22s %s\n", target, klabel, irrep_string(irreps),
            irreps == valence_irreps ? "same" : irrep_string(valence_irreps), irreps_reference.irreps[row]
        )
    end
end

#=
## Feasibility on the two meshes

The pointwise test at every irreducible kpoint sees only the kpoints of the
mesh. `4a_s_4c_p` is rejected at X on both meshes (and at W, or at the
point `V(0.3333)` of the V line of the ``6^3`` mesh), named with
[`kpoint_locus`](@ref). `4d_s_4c_p` is rejected
at W on ``4^3`` and passes on ``6^3``, which does not contain W: a false
pass, as for the `16d` target of silicon on odd meshes.
=#
## BCS label of the kpoint locus, with its free parameters off the special points: Σ(0.75)
klabel(k) = string(kpoint_locus(setting, k))
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
@printf("%-5s %-10s %-9s %-34s %s\n", "mesh", "target", "feasible", "violations (d: m_f, m_w, m_b)", "reference")
for i in eachindex(feasibility.mesh)
    mesh, target = Int(feasibility.mesh[i]), String(feasibility.target[i])
    local s = build(mesh, target)
    report = wannier_feasibility(s)
    violations = join(["$(klabel(report.kpoints_ibz[iki])) d=$(c.dim)($(c.mf),$(c.mw),$(c.mb))" for iki in infeasible_kpoints(report) for c in report[iki] if !c.feasible], "; ")
    @printf("%-5d %-10s %-9s %-34s %s\n", mesh, target, isfeasible(report), violations, feasibility.feasible[i])
end

#=
The violations are all of the same kind: the target has more copies of a
one-dimensional irrep than the bands (``m_w > m_b``).

## Ranking the equivalent targets by spread

The shipped gauges are the result of the constrained localization (Schur
layout, L-BFGS, gradient tolerance ``10^{-8}``) of every feasible target;
set `WANNIER_TUTORIAL_OPTIMIZE=1` to re-optimize them (a minute in total).
The smallest diagonal overlap ``|\langle u_n(\mathbf k)|u_n(\mathbf
k+\mathbf b)\rangle|`` of each gauge tells how smooth it is: of order one for
a converged gauge, below ``10^{-3}`` for the stopped `4d` run discussed next.
=#
function smallest_diagonal_overlap(model, U)
    kpb_k = model.kneighbors.kpb_k
    smallest = Inf
    for ik in axes(U, 3), ib in axes(kpb_k, 1)
        N = view(U, :, :, ik)' * view(model.overlaps, :, :, ib, ik) * view(U, :, :, kpb_k[ib, ik])
        smallest = min(smallest, minimum(abs, diag(N)))
    end
    return smallest
end
spreads = read_table(joinpath(reference_dir, "spreads.csv"))
optimize = get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
function sawf_gauge(mesh, target, sm)
    U_ibz = optimize ? localize(sm; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1, show_every = 0) :
        read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_u_ibz.mat")).U
    return reconstruct_gauges(U_ibz, sm.constraint), U_ibz
end
results = Dict{Tuple{Int, String}, Any}()
@printf("%-5s %-10s %11s %11s %9s %9s %10s %10s\n", "mesh", "target", "Ω (Å²)", "reference", "min ω_n", "max ω_n", "min |M_nn|", "reference")
for i in eachindex(spreads.mesh)
    mesh, target = Int(spreads.mesh[i]), String(spreads.target[i])
    local s = build(mesh, target)
    U_fbz, U_ibz = sawf_gauge(mesh, target, s)
    full = Wannier.Model(s)
    sp = spread(full, U_fbz)
    results[(mesh, target)] = (; sm = s, sp)
    @printf(
        "%-5d %-10s %11.4f %11.4f %9.4f %9.4f %10.2e %10.2e\n", mesh, target, sp.Ω, spreads.omega_sawf_A2[i],
        minimum(sp.ω), maximum(sp.ω), smallest_diagonal_overlap(full, U_fbz), spreads.min_diagonal_overlap[i]
    )
end

#=
On ``6^3`` the ranking is As (10.2 Å² on ``4^3``, 11.8 Å² on ``6^3``) < Ga
< empty `4b` < empty `4d`: the valence charge sits closer to the anion,
and an empty site is a poor center. The two empty sites are not equivalent
either: `4b` has four As neighbors at the bond length, `4d` four Ga
neighbors.
=#
lattice = real_lattice(results[(6, "4c")].sm)
Ga, As = setting.atom_positions
distance(x, y) = minimum(norm(lattice * (x - y + [i, j, k])) for i in -1:1, j in -1:1, k in -1:1)
for (site, x) in (("4b", [0.5, 0.5, 0.5]), ("4d", [0.75, 0.75, 0.75]))
    @printf("%s: nearest Ga %.3f Å, nearest As %.3f Å\n", site, distance(x, Ga), distance(x, As))
end

# The centers of the converged `4c`, `4a` and `4b` functions sit on their
# sites (fractional coordinates, ``6^3``):
inv_lattice = inv(lattice)
## `.+ 0.0` turns the -0.0 of a rounded coordinate into 0.0, so that `unique` sees one site
[target => unique(round.(inv_lattice * r; digits = 4) .+ 0.0 for r in results[(6, target)].sp.r) for target in ("4c", "4a", "4b", "4d")]

#=
For `4d` on ``6^3`` only the s center does; the three p centers read
``\tfrac{17}{24}(1,1,1)`` instead of ``\tfrac34(1,1,1)``, a fraction of a
mesh spacing off the site: the finite-difference center of such extended
functions is no longer reliable.

### A vanishing overlap: `4d` on ``4^3``

On the ``4^3`` mesh the `4d` localization does not converge. As the spread
decreases, a diagonal overlap ``\langle u_n(\mathbf k)|u_n(\mathbf k+\mathbf
b)\rangle`` approaches zero, where the phase term ``\operatorname{Im}\ln
M_{nn}`` of the discretized spread is undefined; the gradient grows like
``1/|M_{nn}|``, and L-BFGS stops once an overlap falls below ``10^{-3}``
with `termination_reason = :vanishing_overlap`. The run takes 16 iterations
and is repeated here:
=#
sm_4d = build(4, "4d")
result_4d = solve(Problem(sm_4d, Variance()), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1))

#
row_4d = findfirst(i -> spreads.mesh[i] == 4 && spreads.target[i] == "4d", eachindex(spreads.mesh))
sp_4d = spread(sm_4d, result_4d.solution)
@printf(
    "termination %s (reference %s), %d iterations (reference %d), Ω = %.4f Å² (reference %.4f), |g| = %.1f\n",
    result_4d.termination_reason, spreads.termination_reason[row_4d], result_4d.iterations, spreads.iterations[row_4d],
    sp_4d.Ω, spreads.omega_sawf_A2[row_4d], result_4d.gradient_norm
)

# The centers (fractional) and spreads of the stopped gauge, against the
# reference:
centers_4d = read_table(joinpath(reference_dir, "centers_k4_4d.csv"))
for (n, (r, ω)) in enumerate(zip(sp_4d.r, sp_4d.ω))
    x = inv(lattice) * r
    @printf(
        "WF %d  center %8.5f %8.5f %8.5f  ω = %6.2f Å²   reference %8.5f %8.5f %8.5f  %6.2f\n", n, x..., ω,
        centers_4d.x_frac[n], centers_4d.y_frac[n], centers_4d.z_frac[n], centers_4d.spread_A2[n]
    )
end

#=
The stopped gauge is not a minimum, and neither its spread nor its centers,
the s function at ``-\tfrac1{32}(1,1,1)`` and the three p functions at
``\tfrac7{32}(1,1,1)`` instead of the site ``\tfrac34(1,1,1)``, mean
anything: the ``4^3`` mesh cannot resolve these functions. On ``6^3`` the
same target converges, to the largest spread of the four ``sp^3`` targets.

### A false pass: `4d_s_4c_p` on ``6^3``

The mixed target differs from the bands only at W. On the ``6^3`` mesh,
which misses W, it passes the pointwise test and the localization
converges, but the s orbital on `4d` takes 42 Å² of the 52.5 Å² total and
its center is pulled from ``\tfrac34(1,1,1)`` to ``0.486\,(1,1,1)``: the
obstruction at W, invisible to the mesh, shows up in the spread.
=#
sp_mixed = results[(6, "4d_s_4c_p")].sp
[(round.(inv_lattice * r; digits = 4), round(ω; digits = 3)) for (r, ω) in zip(sp_mixed.r, sp_mixed.ω)]

#
centers_mixed = read_table(joinpath(reference_dir, "centers_k6_4d_s_4c_p.csv"))
hcat(centers_mixed.x_frac, centers_mixed.y_frac, centers_mixed.z_frac, centers_mixed.spread_A2)

#=
## The bond orbitals: a lower, unconstrained minimum

Maximal localization without the symmetry constraint, started from As
``sp^3`` hybrids pointing along the four As–Ga bonds,
``\tfrac12(s + \mathbf d \cdot \mathbf p)`` with ``\mathbf d = (1,1,1),
(-1,-1,1), (-1,1,-1), (1,-1,-1)``, reaches the bond orbitals: four equal
spreads, well below the As-centered SAWF. Each run takes about a dozen
iterations and is repeated here. Started from the As s + p projections
themselves, the symmetric gauge is a stationary point and the MLWF stays at
the SAWF spread of `4c`.
=#
## the model with its projection gauge rotated into the four As sp³ hybrids
function sp3_start(model)
    ## orbital order of the `4c` projections: s, pz, px, py
    directions = [(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)]
    T = hcat([[1, d[3], d[1], d[2]] ./ 2 for d in directions]...)
    gauges = similar(model.gauges)
    for ik in axes(gauges, 3)
        gauges[:, :, ik] = model.gauges[:, :, ik] * T
    end
    return Wannier.Model(model; gauges)
end
mlwf = read_table(joinpath(reference_dir, "mlwf.csv"))
mlwf_results = Dict{Tuple{Int, String}, Any}()
@printf("%-5s %-8s %11s %11s %9s %9s %s\n", "mesh", "start", "Ω (Å²)", "reference", "min ω_n", "max ω_n", "stop")
for i in eachindex(mlwf.mesh)
    mesh, start = Int(mlwf.mesh[i]), String(mlwf.initial_gauge[i])
    model = Wannier.Model(build(mesh, "4c"))
    start == "4c_sp3" && (model = sp3_start(model))
    result = solve(Problem(model, Variance()), OptimLBFGS(; max_iter = 4000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1))
    sp = spread(model, result.solution)
    mlwf_results[(mesh, start)] = sp
    @printf("%-5d %-8s %11.4f %11.4f %9.4f %9.4f %s\n", mesh, start, sp.Ω, mlwf.omega_mlwf_A2[i], minimum(sp.ω), maximum(sp.ω), result.termination_reason)
end

#=
The bond-orbital centers lie on the Ga–As bonds, 61 % of the way from Ga to
As and 0.956 Å from As on ``4^3`` (below: the fractional center, the
fraction of the bond length from Ga, and the distance to As in Å): on the
`16e` line, which is not a maximal position, so no maximal-site target can
reach them.
=#
sp_bond = mlwf_results[(4, "4c_sp3")]
bond_centers = [inv(lattice) * r for r in sp_bond.r]
bond_length = distance(As, Ga)
[(round.(x; digits = 4), round(distance(x, Ga) / bond_length; digits = 4), round(distance(x, As); digits = 4)) for x in bond_centers]

#=
The s orbitals on these four points (site symmetry ``3m`` of `16e`) induce the same
irreps as the bands, and the candidate passes the feasibility test on the
full mesh, without an `.amn`: the bond orbitals are a band representation
induced from `16e`, equal to the ``sp^3`` sets of the maximal positions.
=#
bond_orbitals = [
    WannierIO.HydrogenOrbital(; center = x, n = 1, l = 0, m = 1, α = 1.0, zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0])
        for x in bond_centers
]
println(induced_irreps(bond_orbitals, setting))
println("valence bands: ", bands)
sm_4c = results[(4, "4c")].sm
isfeasible(wannier_feasibility(sm_4c, bond_orbitals))

#=
## Figure

Constrained spreads of the four ``sp^3`` targets and of the mixed target on
both meshes, against the MLWF bond orbitals. The stopped `4d` run on
``4^3`` is marked with a cross.
=#
using CairoMakie

fig = Figure(; size = (860, 400))
ax = Axis(
    fig[1, 1]; xticks = (1:5, ["4c (As)", "4a (Ga)", "4b", "4d", "4d s + 4c p"]), ylabel = "Ω (Å²)",
    yscale = log10, yticks = [5, 10, 20, 50, 100, 200], title = "four valence bands of GaAs",
)
for (mesh, color, dx) in ((4, :steelblue, -0.1), (6, :firebrick, 0.1))
    xs, ys, stopped = Float64[], Float64[], Int[]
    for (x, target) in enumerate(("4c", "4a", "4b", "4d", "4d_s_4c_p"))
        haskey(results, (mesh, target)) || continue
        push!(xs, x + dx)
        push!(ys, results[(mesh, target)].sp.Ω)
        (mesh, target) == (4, "4d") && push!(stopped, length(ys))
    end
    scatter!(ax, xs, ys; color, markersize = 14, label = "SAWF $(mesh)³")
    scatter!(ax, xs[stopped], ys[stopped]; color = :black, marker = :xcross, markersize = 18)
    hlines!(ax, [mlwf_results[(mesh, "4c_sp3")].Ω]; color, linestyle = :dash, label = "MLWF bond orbitals $(mesh)³")
end
Legend(fig[1, 2], ax)
fig

#=
## What to take away

- Silicon's valence bands have one decomposition, `(16c|A₁g)` at the bond
  midpoints; GaAs's have four, the ``sp^3`` sets on `4a`, `4b`, `4c`, `4d`,
  because without inversion the bonds lie on a line that joins them.
- All four are feasible on every mesh; the constrained spread ranks them
  As < Ga < `4b` < `4d`, and on ``4^3`` the `4d` localization stops on a
  vanishing diagonal overlap instead of converging.
- A mesh that misses W lets the mixed `4d` s + As p target pass the
  pointwise test; its spread, concentrated in one orbital, exposes it.
- The unconstrained minimum is lower still: bond orbitals on the `16e`
  line, a band representation of a non-maximal position that maximal-site
  targets cannot reach.
=#
