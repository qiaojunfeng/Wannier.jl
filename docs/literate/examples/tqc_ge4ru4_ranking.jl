# # Band representations: ranking equivalent targets (Ge₄Ru₄)

#=
```@meta
CurrentModule = Wannier
```
=#

#=
The irreps of a group of bands fix its band representation, not the
orbitals that realize it. In a low-symmetry crystal one band representation
can be induced by many sets of trial orbitals, all with the same irreps at
every kpoint and all pointwise feasible. The symmetry analysis then leaves a
choice, and the constrained spread has to make it.

Ge₄Ru₄ (``P2_13``, No. 198) is such a case. Its isolated group of 24
valence bands (QE bands 37–60, below the conduction bands by an indirect
gap of 0.14 eV) is one
band representation, and both Ge and Ru sit on orbits of the Wyckoff
position `4a` ``(x,x,x)`` with the site symmetry 3 of a threefold axis.
The `Ge4Ru4_bandrep` dataset ships four targets with identical symmetry
content, on the ``4^3`` and ``6^3`` meshes. Every number printed below is
compared with the value shipped in its `reference/` folder.

We will

1. decompose the 24 bands into band representations
2. enumerate the orbital sets that induce it with
   [`projection_options`](@ref), with and without chemical restrictions
3. test the candidates for feasibility before any `.amn` is computed
4. rank the four shipped targets by their constrained spread on two meshes,
   and compare with the unconstrained maximal localization
5. compare the interpolated bands of the best target with the DFT bands
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
import Crystalline, Spglib   # the band-representation extension

root = dataset"Ge4Ru4_bandrep"
reference_dir = joinpath(root, "reference")
readdir(root)

#=
The eigenvalues and overlaps of the 24 bands (`kN/Ge4Ru4.{ieig,immn}`) are
shared by all targets; the projections and representation data are
per target (`kN/<target>/`).
=#
build(mesh, target) = read_w90_ibz(
    joinpath(root, "k$mesh", target, "Ge4Ru4")
)
win = read_win(joinpath(root, "k4", "s_pperp", "Ge4Ru4.win"))
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))

#=
## One band representation

The irreps of the 24 bands at the maximal kpoints, identical on both meshes.
The labels such as ``\Gamma_2\Gamma_3`` are time-reversal coreps: pairs of
complex-conjugate irreps that time reversal glues together.
=#
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
irreps_reference = read_table(joinpath(reference_dir, "irreps.csv"))
isym(mesh) = read_isym(joinpath(root, "k$mesh", "s_pperp", "Ge4Ru4.isym"))
band_irreps(mesh) = bloch_irreps(build(mesh, "s_pperp"), setting)
for mesh in (4, 6)
    r = band_irreps(mesh)
    for (klabel, irreps) in zip(r.klabels, r.irreps)
        t = irreps_reference
        row = findfirst(i -> t.mesh[i] == mesh && t.source[i] == "bands" && t.klabel[i] == klabel, eachindex(t.mesh))
        @printf("%d³ %-2s %-16s reference %s\n", mesh, klabel, irrep_string(irreps), t.irreps[row])
    end
end

# The decomposition is unique on both meshes:
bands = band_irreps(4)
decomposition = read_table(joinpath(reference_dir, "decomposition.csv"))
combination = only(decompose_band_representation(bands))

#
[decomposition.mesh decomposition.combination]

#=
Two copies of the ``A_1`` band representation of `4a` and two of the
``{}^1E{}^2E`` one: 2 × 4 + 2 × 8 = 24 bands. The position `4a` has a free
parameter, and Ge and Ru occupy two different orbits of it, so each copy can
sit on either species.

## Many orbital sets

At a site with symmetry 3, [`decompose_site_orbitals`](@ref) splits the
shells into ``A_1`` (along the threefold axis) and ``{}^1E{}^2E`` (the pair
perpendicular to it): s → A₁, p → A₁ + ¹E²E (``p_z`` and ``p_x, p_y``
with the local z along the axis), d → A₁ + 2 ¹E²E (``d_{z^2}``, and the
pairs ``d_{xz}, d_{yz}`` and ``d_{x^2-y^2}, d_{xy}``):
=#
Ru = findfirst(==("Ru"), setting.atom_labels)
decompose_site_orbitals(setting, Ru, 2)

#=
Each ``A_1`` copy can therefore be an s, ``p_z`` or ``d_{z^2}`` orbital, and
each ``{}^1E{}^2E`` copy a p⊥, ``(d_{xz}, d_{yz})`` or ``(d_{x^2-y^2},
d_{xy})`` pair, on Ge or on Ru. [`projection_options`](@ref) enumerates the
distinct sets, sorted by the total angular momentum; there are 225:
=#
options = projection_options(combination, setting; max_options = 1000)
length(options)

# A compact description of an orbital set, by species:
const HARMONICS = (("s",), ("pz", "px", "py"), ("dz2", "dxz", "dyz", "dx2-y2", "dxy"))
function species_of(center)
    distances = [norm((center - x) .- round.(center - x)) for x in setting.atom_positions]
    return setting.atom_labels[argmin(distances)]
end
function describe(projections)
    orbitals = Dict{String, Vector{String}}()
    for p in projections
        push!(get!(orbitals, species_of(p.center), String[]), HARMONICS[p.l + 1][p.m])
    end
    return join(["$species " * join(unique(orbitals[species]), ",") for species in sort(collect(keys(orbitals)))], " + ")
end
describe(first(options))

#=
The first, the lowest angular momenta, is what [`suggest_projections`](@ref)
returns: s and p⊥ orbitals on both species. Chemistry narrows the list. Ge is
a p-block element whose s and p states lie in this energy range, Ru a
transition metal whose valence states here are d; with `orbitals` the
allowed angular momenta per species become
=#
chemical_options = projection_options(combination, setting; orbitals = Dict("Ru" => [2], "Ge" => [0, 1]))
describe.(chemical_options)

#=
nine sets: two of the three ``A_1`` choices (Ge s, Ge ``p_z``, Ru
``d_{z^2}``) times two of the three ``{}^1E{}^2E`` choices (Ge p⊥, and the
two Ru d pairs).

The dataset ships four targets. Two are among the nine chemical options, Ge
s, p with one of the two Ru d pairs; the other two use Ru s and are among
the 225, the tool default `s_pperp` first:
=#
targets = ("sp_dx2y2dxy", "s_dd", "sp_dxzdyz", "s_pperp")
target_projections = Dict(t => read_nnkp(joinpath(root, "k4", t, "Ge4Ru4.nnkp")).projections for t in targets)
for t in targets
    d = describe(target_projections[t])
    @printf(
        "%-12s %-32s option %3s of 225, %s of 9\n", t, d, string(findfirst(o -> describe(o) == d, options)),
        something(findfirst(o -> describe(o) == d, chemical_options), "none")
    )
end

#=
## Feasibility of the candidates

All candidates carry the irreps of the bands at the maximal kpoints by
construction. [`wannier_feasibility`](@ref) of a model and candidate
orbitals checks them at every irreducible kpoint of the mesh, from the
analytic orbital representation, before any `.amn` is computed. All 225
pass on the ``4^3`` mesh (a few seconds):
=#
sm4 = build(4, "s_pperp")
count(p -> isfeasible(wannier_feasibility(sm4, p)), options)

# and so do the four shipped IBZ file sets, with their `.iamn`, on both meshes:
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
for i in eachindex(feasibility.mesh)
    mesh, target = Int(feasibility.mesh[i]), String(feasibility.target[i])
    @printf("%d³ %-12s feasible %-5s reference %s\n", mesh, target, isfeasible(wannier_feasibility(build(mesh, target))), feasibility.feasible[i])
end

#=
Feasibility cannot rank them.

## Ranking by the constrained spread

Each target is localized under the constraint (Schur layout, L-BFGS,
gradient tolerance ``10^{-8}``, at most 2000 iterations, from a seeded
perturbation of the starting gauge). The page reads the stored gauges of
these runs; set `WANNIER_EXAMPLES_RECOMPUTE=1` to rerun them (a few
minutes). Four
runs do not converge, `s_dd` and `s_pperp` on both meshes:
they stop on a vanishing diagonal overlap
``|\langle u_n(\mathbf k)|u_n(\mathbf k+\mathbf b)\rangle| < 10^{-3}``,
where the discretized spread is discontinuous, and their gauges are shipped
as stopped. Their spreads are those of the stop, not of the targets, and
where they stop depends on the seed.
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
## a long run returns its stored result, unless the environment sets
## WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
function sawf_gauge(mesh, target, sm)
    U_ibz = stored(read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_u_ibz.mat")).U) do
        localize(sm; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1, show_every = 0)
    end
    return reconstruct_gauges(U_ibz, sm.constraint), U_ibz
end
results = Dict{Tuple{Int, String}, Any}()
@printf(
    "%-5s %-12s %10s %10s %8s %8s %10s %-18s\n", "mesh", "target", "Ω (Å²)", "reference", "min ω_n", "max ω_n", "min |M_nn|", "stop (reference)"
)
for mesh in (4, 6), target in targets
    row = findfirst(i -> spreads.mesh[i] == mesh && spreads.target[i] == target, eachindex(spreads.mesh))
    local s = build(mesh, target)
    U_fbz, U_ibz = sawf_gauge(mesh, target, s)
    full = Wannier.Model(s)
    sp = spread(full, U_fbz)
    results[(mesh, target)] = (; sm = s, U_fbz, U_ibz, sp, stopped = spreads.termination_reason[row] == "vanishing_overlap")
    @printf(
        "%-5d %-12s %10.4f %10.4f %8.2f %8.2f %10.2e %s, %d it.\n", mesh, target, sp.Ω, spreads.omega_sawf_A2[row],
        minimum(sp.ω), maximum(sp.ω), smallest_diagonal_overlap(full, U_fbz), spreads.termination_reason[row], spreads.iterations[row]
    )
end

#=
One of the stopped runs, the tool default on ``4^3``, is repeated here.
Where such a run stops is not reproducible: the path to the vanishing
overlap amplifies last-bit differences of the input, so the iteration count
of the table above is a record, not a prediction. The gradient norm at the
stop is large, and the warning explains why the result is not a minimum:
=#
result = solve(Problem(sm4, MarzariVanderbilt()), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1))
@printf(
    "termination %s, %d iterations, Ω = %.4f Å², |g| = %.1f\n", result.termination_reason, result.iterations,
    spread(Wannier.Model(sm4), reconstruct_gauges(result.solution, sm4.constraint)).Ω, result.gradient_norm
)

#=
The two converging targets have the same order on both meshes,
`sp_dx2y2dxy` < `sp_dxzdyz`, while `s_dd` and the tool default `s_pperp`
are localizable on neither mesh. Only `sp_dx2y2dxy` gives uniformly compact
functions, with a smallest diagonal overlap near one, and its spread grows
least under refinement (71.21 → 76.06 Å², against 109.38 → 126.72 Å² for
`sp_dxzdyz`). Its per-orbital spreads on ``6^3``:
=#
best = results[(6, "sp_dx2y2dxy")]
function orbital_label(p)
    species = species_of(p.center)
    p.l == 0 && return "$species s"
    p.l == 1 && return p.m == 1 ? "$species p along the axis" : "$species p⊥"
    return "$species d"
end
labels = orbital_label.(target_projections["sp_dx2y2dxy"])
for label in unique(labels)
    ω = best.sp.ω[labels .== label]
    @printf("%-22s %2d functions  ω = %.2f – %.2f Å²\n", label, length(ω), extrema(ω)...)
end

#=
## The unconstrained baseline

Maximal localization without the constraint (`MarzariVanderbilt()` on the
reconstructed full mesh, same solver) reaches a lower minimum from every
start that converges, at the cost of site symmetry: the MLWF centers move to
general positions. Started from the best SAWF gauge, the ``4^3`` run takes
about 160 iterations and is repeated here.
=#
mlwf = read_table(joinpath(reference_dir, "mlwf.csv"))
Ω_mlwf = Dict{Int, Float64}()
@printf("%-5s %-18s %10s %s\n", "mesh", "start", "Ω (Å²)", "stop")
for i in eachindex(mlwf.mesh)
    mesh, start = Int(mlwf.mesh[i]), String(mlwf.initial_gauge[i])
    mlwf.termination_reason[i] == "spread_tolerance" && (Ω_mlwf[mesh] = mlwf.omega_mlwf_A2[i])
    @printf("%-5d %-18s %10.4f %s, %d it.\n", mesh, start, mlwf.omega_mlwf_A2[i], mlwf.termination_reason[i], mlwf.iterations[i])
end

# The ``4^3`` run from the best SAWF gauge, repeated:
best4 = results[(4, "sp_dx2y2dxy")]
mlwf_model = Wannier.Model(best4.sm)
mlwf_model.gauges .= best4.U_fbz
mlwf_result = solve(Problem(mlwf_model, MarzariVanderbilt()), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1))
@printf(
    "4³: Ω_MLWF = %.4f Å² (reference %.4f), %d iterations, %s\n", spread(mlwf_model, mlwf_result.solution).Ω, Ω_mlwf[4],
    mlwf_result.iterations, mlwf_result.termination_reason
)

#=
The MLWF minimum is 62.69 Å² on ``4^3`` and 67.00 Å² on ``6^3``; the
symmetry constraint of the best target costs about 13.5 % of it on both
meshes:
=#
for mesh in (4, 6)
    Ω = results[(mesh, "sp_dx2y2dxy")].sp.Ω
    @printf("%d³: Ω_SAWF − Ω_MLWF = %.2f Å² (%.1f %%)\n", mesh, Ω - Ω_mlwf[mesh], 100 * (Ω - Ω_mlwf[mesh]) / Ω_mlwf[mesh])
end

#=
## Figure

The constrained spreads of the four targets on both meshes; crosses mark the
runs that stopped on a vanishing overlap, dashed lines the MLWF minimum.
=#
using CairoMakie

fig = Figure(; size = (720, 400))
ax = Axis(
    fig[1, 1]; xticks = (1:4, ["Ge s, p\nRu (dx²−y², dxy)", "Ge s\nRu s, d", "Ge s, p\nRu (dxz, dyz)", "Ge s, p⊥\nRu s, p⊥"]),
    ylabel = "Ω (Å²)", title = "24 bands of Ge₄Ru₄, one band representation",
)
for (mesh, color, dx) in ((4, :steelblue, -0.1), (6, :firebrick, 0.1))
    xs = collect(1:4) .+ dx
    ys = [results[(mesh, t)].sp.Ω for t in targets]
    stopped = [results[(mesh, t)].stopped for t in targets]
    scatter!(ax, xs[.!stopped], ys[.!stopped]; color, markersize = 14, label = "SAWF $(mesh)³")
    scatter!(ax, xs[stopped], ys[stopped]; color, marker = :xcross, markersize = 16)
    hlines!(ax, [Ω_mlwf[mesh]]; color, linestyle = :dash, label = "MLWF $(mesh)³")
end
axislegend(ax; position = :lt)
fig

#=
## The band group and its interpolation

The Quantum ESPRESSO band structure of the same calculation, along
Γ–X–M–Γ–R–X|R–M–X₁, is shipped with the `Ge4Ru4` dataset. The 24 bands of the
group are isolated from band 61 by an indirect gap:
=#
using QuantumEspressoIO
qe = QuantumEspressoIO.read_pw_xml(joinpath(dataset"Ge4Ru4", "outputs", "qe_bands.xml"))
E_dft = qe.eigenvalues
@printf("gap from band 60 to 61 along the path: %.3f eV\n", minimum(E_dft[61, :]) - maximum(E_dft[60, :]))

# The SAWF tight-binding model of the best target, `sp_dx2y2dxy` on ``6^3``,
# reproduces the 24 bands along the continuous part of the path,
# Γ–X–M–Γ–R–X:
tb_best = TightBindingModel(best.sm, best.U_ibz; centers = :target)
continuous = 1:656
kpath = KPath(
    reciprocal_lattice(real_lattice(best.sm)), map(Vector{Float64}, qe.kpoints[continuous]),
    [1, 101, 201, 342, 515, 656], ["Γ", "X", "M", "Γ", "R", "X"],
)
E_tb = band_structure(tb_best, kpath).band_energy
residual = band_energy_residual(E_tb, E_dft[:, continuous]; bands = 37:60)
@printf("RMS %.1f meV, max %.1f meV\n", 1000 * residual.rms, 1000 * residual.max)

#
fig, ax, plt = Wannier.get_bandplot(
    kpath, E_dft[37:64, continuous], E_tb;
    kwargs1 = (label = "QE DFT", linecolor = :grey),
    kwargs2 = (label = "SAWF sp_dx2y2dxy, 6³", linecolor = :firebrick, linestyle = :dash),
    fermi_energy = qe.fermi_energy,
)
ylims!(ax, 5.5, 23)
fig

#=
## The chemical reading

The 24 bands are Ge s, p states bonded with the Ru ``(d_{x^2-y^2},
d_{xy})`` pair, the d pair of the trigonal local axes that lies in the
plane perpendicular to the threefold axis. Replacing that pair by the other
Ru d pair, or the Ge p orbitals by Ru s and a second Ru d pair (`s_dd`) or
by Ru s and p⊥ (`s_pperp`), keeps the band representation, and the
feasibility, but gives much larger functions or none that can be localized.

- One band representation, 2×(4a|A₁) + 2×(4a|¹E²E), is induced by 225
  orbital sets; restricting Ru to d and Ge to s, p leaves nine.
- All are pointwise feasible, so the symmetry analysis cannot choose; the
  constrained spread can, and it ranks the targets the same way on both
  meshes.
- The lowest-l default of [`suggest_projections`](@ref) is a valid target
  in symmetry but the worst in localization: its runs stop on a vanishing
  diagonal overlap on both meshes. Check the suggested target against the
  chemically motivated alternatives of [`projection_options`](@ref).
=#
