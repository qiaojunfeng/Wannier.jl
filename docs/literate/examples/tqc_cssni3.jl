# # Band representations: the minimal basis of an energy window (CsSnI₃)

#=
```@meta
CurrentModule = Wannier
```
=#

#=
Transport and electron-phonon calculations need Wannier functions only for
the bands near the gap, and their cost grows at least quadratically with the
number of functions. For the cubic halide perovskite CsSnI₃ the obvious
basis of the bands around the gap is I 5p (9 functions, valence) + Sn 5p
(3, conduction); the EPW example of
[S. Poncé](https://www.samuelponce.com/wannier) shows that 4 symmetry-adapted
functions, Sn 5s + Sn 5p, reproduce the bands at the gap edges. This
tutorial derives that basis instead of guessing it, with the
band-representation tools of Wannier.jl on an *entangled* window:

1. label the bands around the gap at the maximal kpoints,
2. find every band representation that contains the bands inside a frozen
   window and fits in the outer window, from the smallest up,
3. build the candidate bases from one `.iamn` of atomic orbitals, without a
   new `pw2wannier90.x` run per candidate,
4. compare their localization and how well they interpolate the frozen
   bands, and pick the smallest that is good enough.

Every number below is compared with the `reference/` folder of the dataset.
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
import Crystalline, Spglib

root = dataset"CsSnI3"
reference_dir = joinpath(root, "reference")
readdir(root)

#=
The dataset holds, per Γ-centred mesh ``N^3`` (N = 4, 6, 8, 12), the
IBZ files of QE bands 13–40 (the 12 semicore bands
excluded): the 10 valence bands (I 5p + Sn 5s), the Sn 5p conduction
triplet, the Cs 5d bands and higher states. The `atomic` target projects
them onto a superset of atomic orbitals, Cs 6s 5d, Sn 5s 5p and I 5p (19
orbitals); it is read with `orthonormalize_projections = false` so that its
raw projections can be recombined below. `Sn_sp` is the 4-orbital basis
computed by `pw2wannier90.x` itself, for a cross-check.
=#
prefix(mesh, target = "atomic") = joinpath(root, "k$mesh", target, "CsSnI3")
superset(mesh) = read_w90_ibz(prefix(mesh); orthonormalize_projections = false)
sm = superset(4)

## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
irrep_string(irreps) = join([(m == 1 ? "" : string(m)) * label for (label, m) in irreps], "+")

#=
## The standard setting

[`standard_setting`](@ref) puts Cs on `1a`, Sn on `1b` and I on `3c` of
``Pm\bar 3m`` (the input setting is already the standard one).
=#
win = read_win(prefix(4) * ".win")
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))

#=
## The bands around the gap

The band window of the `.isym` holds 28 bands, and its top band cuts a
degenerate multiplet at X on every mesh, as a fixed band count always does
somewhere once the window is wide. [`bloch_irreps`](@ref) therefore takes
an *energy* window, from the bottom of the valence bands to 9 eV, below the
next group of states, and labels at each maximal kpoint the bands inside:
their number varies with the kpoint, and `dimension` is the smallest.
=#
WINDOW = (-6.0, 9.0)
bands = bloch_irreps(sm, setting; window = WINDOW)

#=
The same bands along the DFT path Γ–X–M–Γ–R–X|M–R of `outputs/qe_bands.xml`
(the 12 semicore bands dropped, so the band indices are those of the
window), colored by band group, with the multiplets of the table above
marked at Γ and R by their band indices and irreps; the dotted lines are
the energy window:
=#
using QuantumEspressoIO
using CairoMakie
qe = QuantumEspressoIO.read_pw_xml(joinpath(root, "outputs", "qe_bands.xml"))
E_dft = qe.eigenvalues[13:end, :]   # the semicore bands excluded, as in the window
kpath = KPath(
    reciprocal_lattice(real_lattice(sm)), map(Vector{Float64}, qe.kpoints),
    [1, 41, 81, 137, 206, 262, 263, 303], ["Γ", "X", "M", "Γ", "R", "X", "M", "R"],
)
continuous = 1:262   # Γ–X–M–Γ–R–X, without the X|M jump
kpath_plot = KPath(
    reciprocal_lattice(real_lattice(sm)), map(Vector{Float64}, qe.kpoints[continuous]),
    [1, 41, 81, 137, 206, 262], ["Γ", "X", "M", "Γ", "R", "X"],
)
x = Wannier.CrystalBase.cumulative_distances(kpath_plot)
groups = [(1:1, :darkorange, "band 1: Sn 5s–I 5p bonding"), (2:10, :grey30, "bands 2–10: I 5p"), (11:13, :firebrick, "bands 11–13: Sn 5p at R, Cs 5d at Γ"), (14:28, :grey70, "bands 14–28")]
fig_dft, ax = Wannier.get_bandplot(kpath_plot, E_dft[1:1, continuous]; label = groups[1][3], linecolor = groups[1][2], fermi_energy = qe.fermi_energy)
for (range, color, label) in groups[2:end], (i, n) in enumerate(range)
    lines!(ax, x, E_dft[n, continuous]; color, label = i == 1 ? label : nothing)
end
hlines!(ax, collect(WINDOW); color = :black, linestyle = :dot, label = "energy window")
## multiplet labels at Γ (conduction only, the valence ones crowd) and at R,
## pushed at least 0.5 eV apart
for (klabel, ik, align, keep) in (("Γ", 137, (:right, :center), m -> first(m.bands) >= 11), ("R", 206, (:left, :center), m -> true))
    i = findfirst(==(klabel), bands.klabels)
    multiplets = filter(keep, bands.multiplets[i])
    ys = [m.energy for m in multiplets]
    for j in 2:length(ys)
        ys[j] = max(ys[j], ys[j - 1] + 0.5)
    end
    for (m, y) in zip(multiplets, ys)
        label = (length(m.bands) == 1 ? "$(first(m.bands))" : "$(first(m.bands))–$(last(m.bands))") * " " * irrep_string(m.irreps)
        text!(ax, x[ik] + (align[1] == :left ? 0.03 : -0.03), y; text = label, align, fontsize = 11)
    end
end
Legend(fig_dft[2, 1], ax; orientation = :horizontal, nbanks = 3, merge = true, framevisible = false)
ylims!(ax, -5, 10)
fig_dft

#=
The valence band maximum, 3.77 eV, is the ``R_2^-`` singlet at R (band 10)
and the conduction band minimum the ``R_5^+`` triplet right above it (bands
11–13, Sn 5p). At Γ, however, bands 11–13 are the Cs 5d states
(``\Gamma_1^+``, ``\Gamma_3^+``), and the Sn 5p ``\Gamma_4^-`` triplet lies
above them: the 13 lowest bands are not an isolated group, and no band
representation has their irreps. The 10 valence bands are, uniquely, I 5p +
Sn 5s:
=#
valence = bloch_irreps(sm, setting; bands = 1:10)
decompose_band_representation(valence)

#
println(decompose_band_representation(bloch_irreps(sm, setting; bands = 1:13)))

#=
## Band representations containing a frozen window

For entangled bands the question is not which band representation the
bands *are*, but which is the smallest that *contains* the states we need.
With `frozen`, [`decompose_band_representation`](@ref) solves the pointwise
inequality of disentanglement at the maximal kpoints, ``m_f \le m_w \le
m_b``: the irreps of the multiplets inside the frozen window must be in the
Wannier representation, which must fit in the outer window. By default it
returns the combinations of the smallest dimension that has any.

The EPW example freezes 3.0–5.6 eV: the top of the valence band around R
and the bottom of the conduction bands. The smallest band representation
that contains these states has four bands, and it is unique: ``A_{1g} +
T_{1u}`` induced from the Sn site, i.e. Sn 5s + Sn 5p.
=#
decompose_band_representation(bands; frozen = (3.0, 5.6))

#=
Freezing all valence bands with the conduction band bottom needs 13
functions, Sn 5s 5p + I 5p; the usual I 5p + Sn 5p basis (12) is not the
smallest band representation of any window, because without Sn 5s the
lowest valence band (the Sn 5s–I 5p bonding band at −4.4 to −2.4 eV) cannot
be reproduced; it appears once the bottom of the frozen window excludes
that band and `dimension = 12` is asked for:
=#
decompose_band_representation(bands; frozen = (-6.0, 5.6))

#
decompose_band_representation(bands; frozen = (-1.0, 5.6), dimension = 12)

# Between 4 and 13 functions there are many band representations that
# contain the gap edges; the table lists them all, with the reference:
decomposition_reference = read_table(joinpath(reference_dir, "decomposition.csv"))
all_combinations = decompose_band_representation(bands; frozen = (3.0, 5.6), dimension = 4:13, max_solutions = 1000)
rows = (decomposition_reference.mesh .== 4) .& (decomposition_reference.candidate .== "gap_edges_4_13")
println(length(all_combinations), " combinations, reference ", count(rows))
for c in all_combinations
    println(c)
end

#=
Most of them add orbitals the DFT bands do not need (a second Sn 5s, Cs 6s
or Cs 5d, Sn 5d, or an s orbital at the empty `3d` site); the three
candidates compared below are the smallest band representation of each
frozen window:

| name | frozen window (eV) | combination | WFs |
|------|--------------------|-------------|-----|
| `Sn_sp` | 3.0–5.6 | (1b\|A₁g) + (1b\|T₁ᵤ) | 4 |
| `Ip_Snp` | −1.0–5.6, `dimension = 12` | (3c\|A₂ᵤ) + (3c\|Eᵤ) + (1b\|T₁ᵤ) | 12 |
| `Sn_sp_Ip` | −6.0–5.6 | (3c\|A₂ᵤ) + (3c\|Eᵤ) + (1b\|A₁g) + (1b\|T₁ᵤ) | 13 |
=#
CANDIDATES = [
    (name = "Sn_sp", frozen = (3.0, 5.6), dimension = nothing),
    (name = "Ip_Snp", frozen = (-1.0, 5.6), dimension = 12),
    (name = "Sn_sp_Ip", frozen = (-6.0, 5.6), dimension = nothing),
]
combination(bands, c) = only(decompose_band_representation(bands; c.frozen, c.dimension))

#=
## Candidate bases from one set of projections

[`suggest_projections`](@ref) turns a combination into trial orbitals; for
the I site (`3c`, ``4/mmm``) the ``A_{2u}`` orbital is the p orbital along
the Sn–I–Sn bond and ``E_u`` the pair perpendicular to it, in local axes
adapted to each site.
=#
orbitals = Dict(c.name => suggest_projections(combination(bands, c), setting) for c in CANDIDATES)
print(format_projections(orbitals["Sn_sp"]))

#
print(format_projections(orbitals["Ip_Snp"]))

#=
Computing an `.amn` for each candidate would take one `pw2wannier90.x` run
per basis. Instead, [`SymmetricModel(sm, projections, candidates)`](@ref)
writes every candidate orbital as a linear combination of the superset
projections at its center (a subset here; rotated axes and hybrids work
too), combines the columns of the superset gauge accordingly, projects onto
the covariant subspace of the candidate's Wannier symmetry and
orthonormalizes. The frozen window is then set per candidate with
[`set_disentanglement_states!`](@ref).
=#
projections = read_nnkp(prefix(4) * ".nnkp").projections
function candidate_model(mesh, c)
    model = SymmetricModel(superset(mesh), projections, orbitals[c.name])
    set_disentanglement_states!(
        model; dis_win_min = WINDOW[1], dis_win_max = WINDOW[2], dis_froz_min = c.frozen[1], dis_froz_max = c.frozen[2],
    )
    return model
end
sm_sp = candidate_model(4, CANDIDATES[1])

#=
The cross-check: the `Sn_sp` files computed by `pw2wannier90.x` with
the Sn 5s 5p projections gives, after the same covariant projection and
orthonormalization, the same starting gauge: the projections are the same
columns of the same wave functions.
=#
sm_sp_p2w = read_w90_ibz(prefix(4, "Sn_sp"))
set_disentanglement_states!(sm_sp_p2w; dis_win_min = WINDOW[1], dis_win_max = WINDOW[2], dis_froz_min = 3.0, dis_froz_max = 5.6)
maximum(abs, sm_sp.gauges - sm_sp_p2w.gauges)

#=
## Feasibility

The pointwise condition holds at every irreducible kpoint of every mesh for
the three candidates, as [`wannier_feasibility`](@ref) checks on the
candidate models with their frozen windows; the frozen counts per kpoint
range from 0 (Sn 5s + 5p freezes nothing at Γ, where the Sn 5p states are
8.4 eV) to the full basis.
=#
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
@printf("%-5s %-9s %-4s %-6s %-9s %s\n", "mesh", "basis", "WFs", "frozen", "feasible", "reference")
for i in eachindex(feasibility.mesh)
    mesh, name = Int(feasibility.mesh[i]), String(feasibility.candidate[i])
    local c = CANDIDATES[findfirst(c -> c.name == name, CANDIDATES)]
    local report = wannier_feasibility(candidate_model(mesh, c))
    @printf("%-5d %-9s %-4d %d-%-4d %-9s %s\n", mesh, name, Int(feasibility.n_wann[i]), Int(feasibility.frozen_min[i]), Int(feasibility.frozen_max[i]), isfeasible(report), feasibility.feasible[i])
end

#=
## Localization and interpolation quality

The shipped gauges are the converged symmetry-adapted Wannier functions
(`Variance()` objective, Schur layout, L-BFGS) of each candidate on each
mesh; set `WANNIER_TUTORIAL_OPTIMIZE=1` to re-optimize (a few minutes).
Two numbers judge a basis: the spread, and the error of its interpolated
bands against the DFT bands inside the frozen window along the DFT path
above. At each kpoint the DFT states inside the window are matched one to
one, in energy order, to the interpolated bands that deviate least from
them, so a basis that misses a state is charged for it (a nearest-band
match would let two states share one band).
=#
function frozen_window_error(E_tb, E_dft, frozen)
    errors = Float64[]
    for ik in axes(E_dft, 2)
        inside = [E_dft[n, ik] for n in axes(E_dft, 1) if frozen[1] <= E_dft[n, ik] <= frozen[2]]
        m = length(inside)
        m == 0 && continue
        ## the frozen states are contiguous in energy: match them one to one to
        ## the block of m interpolated bands that deviates least
        tb = sort(E_tb[:, ik])
        best = argmin(j -> sum(abs, view(tb, j:(j + m - 1)) .- inside), 1:(length(tb) - m + 1))
        append!(errors, abs.(view(tb, best:(best + m - 1)) .- inside))
    end
    return (; rms = sqrt(sum(abs2, errors) / length(errors)), max = maximum(errors), n = length(errors))
end

spreads = read_table(joinpath(reference_dir, "spreads.csv"))
optimize = get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
results = Dict{Tuple{Int, String}, Any}()
@printf("%-5s %-9s %-4s %10s %10s %8s %8s %10s %10s\n", "mesh", "basis", "WFs", "Ω (Å²)", "reference", "min ω", "max ω", "rms (meV)", "max (meV)")
for i in eachindex(spreads.mesh)
    mesh, name = Int(spreads.mesh[i]), String(spreads.candidate[i])
    local c = CANDIDATES[findfirst(c -> c.name == name, CANDIDATES)]
    local model = candidate_model(mesh, c)
    U_ibz = optimize ? localize(model; max_iter = 3000, g_tol = 1.0e-8, show_every = 0) :
        read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(name)_u_ibz.mat")).U
    sp = spread(model, U_ibz)   # evaluated on the IBZ
    tb = TightBindingModel(model, U_ibz; centers = :target)
    E_tb = band_structure(tb, kpath).band_energy
    err = frozen_window_error(E_tb, E_dft, c.frozen)
    results[(mesh, name)] = (; model, U_ibz, sp, E_tb, err)
    @printf(
        "%-5d %-9s %-4d %10.4f %10.4f %8.3f %8.3f %10.1f %10.1f\n", mesh, name, Wannier.n_wannier(model), sp.Ω,
        spreads.omega_sawf_A2[i], minimum(sp.ω), maximum(sp.ω), 1000 * err.rms, 1000 * err.max
    )
end

# The same numbers as two mesh × basis tables: the interpolation error inside
# each basis's frozen window (rms / max, meV), and the spread per function
# (Å², the smallest and the largest):
using Markdown
meshes = sort(unique(Int.(spreads.mesh)))
columns = ["`$(c.name)` ($(length(orbitals[c.name])) WFs)" for c in CANDIDATES]
function pivot(title, cell)
    lines = ["**$title**", "", "| mesh | " * join(columns, " | ") * " |", "|---|" * "---|"^length(CANDIDATES)]
    for mesh in meshes
        push!(lines, "| $(mesh)³ | " * join([cell(results[(mesh, c.name)]) for c in CANDIDATES], " | ") * " |")
    end
    return join(lines, "\n") * "\n\n"
end
Markdown.parse(
    pivot("Interpolation error inside the frozen window, rms / max (meV)", r -> @sprintf("%.1f / %.1f", 1000 * r.err.rms, 1000 * r.err.max)) *
        pivot("Spread per function, smallest – largest (Å²)", r -> @sprintf("%.2f – %.2f", minimum(r.sp.ω), maximum(r.sp.ω)))
)

#=
The four Sn 5s 5p functions are large (6.4 Å² for s and 7.1 Å² for each p
on ``12^3``, the EPW example's 6.65 and 7.02 Å², against 2–4 Å² for the
I 5p functions of the other two bases): they describe antibonding Sn–I
states that extend over the octahedron, and the coarse meshes under-sample
them. Their interpolation error inside the frozen window falls by a factor
40 from ``4^3`` to ``12^3``, where it is 9 meV rms (72 meV at worst, at
the top of the window); the 12- and 13-function bases are converged to
below 1 meV rms already on ``6^3``. On the ``12^3`` mesh the 4-function
basis reproduces the gap edges with a third of the functions of the
I 5p + Sn 5p basis: this is the EPW example's conclusion, now derived from
the band representations and quantified, together with its price, the
dense mesh.

## The interpolated bands

The dense-mesh bands of the two extremes, with the DFT bands and the frozen
window of the 4-function basis:
=#
mesh_plot = maximum(Int.(spreads.mesh))
fig, ax, plt = Wannier.get_bandplot(
    kpath_plot, E_dft[:, continuous]; label = "QE DFT", linecolor = :grey, fermi_energy = qe.fermi_energy,
)
for (name, color, label) in (("Sn_sp_Ip", :royalblue, "Sn sp + I p (13)"), ("Sn_sp", :firebrick, "Sn s + Sn p (4)"))
    E = results[(mesh_plot, name)].E_tb
    for n in axes(E, 1)
        lines!(ax, x, E[n, continuous]; color, linestyle = :dash, label = "$label, $(mesh_plot)³")
    end
end
hlines!(ax, [3.0, 5.6]; color = :black, linestyle = :dot, label = "frozen window of Sn s + Sn p")
Legend(fig[2, 1], ax; orientation = :horizontal, nbanks = 2, merge = true, framevisible = false)
ylims!(ax, -6, 10)
fig

#=
## What to take away

- An energy window of entangled bands has no band representation, but the
  smallest band representation *containing* its frozen states is well
  defined: `decompose_band_representation(bands; frozen)` finds it from
  the irreps at the maximal kpoints, with `dimension` for the larger ones.
- For CsSnI₃ the gap edges need 4 functions, Sn 5s + Sn 5p, uniquely; the
  whole valence manifold with the conduction band bottom needs 13.
- One `.amn` of atomic orbitals serves every candidate:
  `SymmetricModel(sm, projections, candidates)` recombines it, and the
  starting gauge equals the one `pw2wannier90.x` computes directly.
- The smallest basis is the most delocalized and needs the densest mesh:
  the interpolation error inside the frozen window, not the spread alone,
  decides which mesh makes it usable.
=#
