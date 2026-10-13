# # Band representations: constructive test, fragile bands in CsAu₃S₂

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial reproduces the CsAu₃S₂ rows of the constructive
band-representation table of the paper on symmetry-adapted Wannier functions
(SAWF) optimized on the irreducible Brillouin zone. Every number printed below
is compared with the value shipped in the `reference/` folder of the dataset.

The four highest occupied spinor bands of CsAu₃S₂ (``P\bar 3m1``) are a
*fragile* topological set: their irrep content is a difference, not a sum,
of elementary band representations. Consequently every four-dimensional
target is rejected somewhere, while adding trivial bands can make the set
Wannierizable. Three levels are tested:

| target | window | WFs | expectation |
|---|---|---|---|
| `frag_S_pz`, `frag_Cs_spz` | the quartet 75–78 | 4 | infeasible (fragile) |
| `comp_Au_pz`, `comp_Au_s` | 71–78, quartet frozen | 6 | `pz` infeasible; `s` feasible but does not localize |
| `comp_AuS_dp` | the isolated block 37–78 | 42 | feasible, converges: the natural composite |
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles

root = dataset"CsAu3S2_soc"
reference_dir = joinpath(root, "reference")
readdir(root)

#=
## Targets on three meshes

Each target has its own projections and representation data; the composite
six-function targets freeze the fragile quartet (bands 5–8 of the eight-band
window). The ``6^3`` mesh contains all maximal k-points Γ, M, K, A, L, H;
the even meshes without K sample Γ, M, A, L.
=#
frozen = Dict("comp_Au_pz" => 5:8, "comp_Au_s" => 5:8)
function build(mesh, target)
    sm = read_w90_ibz(joinpath(root, "k$mesh", target, "CsAu3S2"))
    haskey(frozen, target) && (sm.frozen_states[frozen[target], :] .= true)
    return sm
end

#=
## Feasibility

Both four-dimensional targets are rejected at Γ, A, M, L and along Γ–A, the
Δ line (the Cs target also at K and along K–H, the P line, on the ``6^3`` mesh): the two-dimensional
target irrep at Γ and A has ``(m_f, m_w, m_b) = (0, 1, 0)``, the quartet
contains no copy of it. Of the composites, the Au ``p_z`` pair fails at the
same points, the Au ``s`` pair passes everywhere, and so does the 42-function
Au ``d`` + S ``p`` target.
=#
#=
The offending kpoints are named by the band-representation extension, which
loading `Crystalline` and `Spglib` activates: [`kpoint_locus`](@ref) gives
the BCS label of the kpoint locus (the set of kpoints sharing one little
group) in the standard setting of the crystal ([`standard_setting`](@ref),
more below), with its free parameters off the special points, e.g. `Δ(0.25)`
on the Γ–A line.
=#
import Crystalline, Spglib
path(target) = joinpath(root, "k6", target, "CsAu3S2")
win = read_win(path("frag_S_pz") * ".win")
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
## BCS label of the kpoint locus, with its free parameters off the special points
klabel(k) = string(kpoint_locus(setting, k))
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
@printf("%-5s %-12s %-3s %-9s %-24s %s\n", "mesh", "target", "WFs", "feasible", "infeasible at", "reference")
for mesh in (4, 6, 8), target in ("frag_S_pz", "frag_Cs_spz", "comp_Au_pz", "comp_Au_s", "comp_AuS_dp")
    sm = build(mesh, target)
    report = wannier_feasibility(sm)
    bad = join(unique(klabel.(report.kpoints_ibz[infeasible_kpoints(report)])), ",")
    row = findfirst(i -> feasibility.mesh[i] == mesh && feasibility.target[i] == target, eachindex(feasibility.mesh))
    @printf("%-5d %-12s %-3d %-9s %-24s %s / %s\n", mesh, target, n_wannier(sm), isfeasible(report), bad, feasibility.feasible[row], feasibility.infeasible_kpoints[row])
end

# The offending multiplicities at Γ for the S target on the ``6^3`` mesh:
report = wannier_feasibility(build(6, "frag_S_pz"))
iΓ = findfirst(k -> all(isapprox.(k, 0; atol = 1.0e-8)), report.kpoints_ibz)
report[iΓ]

#=
## Irreps and band representations of the quartet

Spinful irreps are identified numerically (Crystalline has no
double-group tables), with provisional labels that are consistent among
bands, trial orbitals and decompositions; `Γ[1a]Γ[1b]` is a Kramers pair of
complex-conjugate irreps. The ``6^3`` mesh contains every maximal kpoint.
=#
irreps(target) = bloch_irreps(build(6, target), setting)
quartet = irreps("frag_S_pz")

# No non-negative combination of elementary band representations has the
# irreps of the quartet:
decompose_band_representation(quartet)

# An integer combination does exist (the symmetry indicators vanish), so the
# quartet is fragile rather than stably topological:
classify_band_topology(quartet)

# The two four-dimensional targets differ from it at the maximal kpoints
# where the feasibility test rejects them (Γ, A, M, L; the Cs pairs also at K
# and H), as [`irreps_mismatch`](@ref) lists:
induced(target) = induced_irreps(read_nnkp(path(target) * ".nnkp").spinor_projections, setting)
[target => [m.klabel for m in irreps_mismatch(quartet, induced(target))] for target in ("frag_S_pz", "frag_Cs_spz")]

#=
## An irrep-feasible composite that does not localize

The six-function Au ``s`` composite passes the pointwise test at every
k-point, yet its constrained spread is 62, 161 and 164 Å² on the three
meshes, with per-orbital spreads up to 27 Å², while the unconstrained MLWF
of the same window with the same frozen quartet stays at 58, 91 and 74 Å².
Two smooth auxiliary bands exist in the window, but not two that carry the
prescribed Au ``s`` representation together with the quartet: irrep
feasibility at every sampled k-point does not make a set equivalent to a
band representation.

The runs show the failure directly. Only the Schur path on ``4^3``
converges (62.0 Å²); every other `comp_Au_s` localization, in either layout,
stops on a vanishing diagonal overlap and is reported as not converged: the
spreads listed for them are those of the stopped gauges, not minima. The
shipped gauges reproduce the numbers; `WANNIER_TUTORIAL_OPTIMIZE=1` reruns
them.
=#
spreads = read_table(joinpath(reference_dir, "spreads.csv"))
optimize = get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
function sawf_spread(mesh, target, layout_name, sm)
    if optimize
        layout = layout_name == "schur" ? SchurLayout(sm) : SymmetricXYLayout()
        result = solve(Problem(sm, Variance(), layout), OptimLBFGS(; max_iter = 3000, g_tol = 1.0e-7, perturbation = 1.0e-8, seed = 1))
        U_fbz = reconstruct_gauges(result.solution, sm.constraint)
        return spread(Wannier.Model(sm), U_fbz), result.iterations, result.gradient_norm
    end
    U_ibz = read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_sawf_$(layout_name)_u_ibz.mat")).U
    i = findfirst(j -> spreads.mesh[j] == mesh && spreads.target[j] == target && spreads.layout[j] == layout_name, eachindex(spreads.mesh))
    return spread(Wannier.Model(sm), reconstruct_gauges(U_ibz, sm.constraint)), Int(spreads.sawf_iterations[i]), spreads.sawf_gradient_norm[i]
end
@printf("%-5s %-6s %10s %10s %10s %6s %9s   %s\n", "mesh", "layout", "Ω SAWF", "max ω_n", "Ω MLWF", "iters", "|g|", "reference SAWF / MLWF")
for mesh in (4, 6, 8), layout_name in ("schur", "xy")
    sm = build(mesh, "comp_Au_s")
    sp, iters, gnorm = sawf_spread(mesh, "comp_Au_s", layout_name, sm)
    i = findfirst(j -> spreads.mesh[j] == mesh && spreads.target[j] == "comp_Au_s" && spreads.layout[j] == layout_name, eachindex(spreads.mesh))
    @printf("%-5d %-6s %10.4f %10.4f %10.4f %6d %9.1e   %.4f / %.4f\n", mesh, layout_name, sp.Ω, maximum(sp.ω), spreads.omega_mlwf_A2[i], iters, gnorm, spreads.omega_sawf_A2[i], spreads.omega_mlwf_A2[i])
end

#=
## The natural composite: Au ``d`` + S ``p``

The isolated 42-band block 37–78, the Au ``5d`` and S ``3p`` manifold that
terminates in the fragile quartet, is a plain atomic limit: Kramers pairs of
Au ``d`` and S ``p`` orbitals are feasible everywhere and the SAWF spread
converges to within 0.11 Å² of the unconstrained MLWF, with a largest
per-orbital spread of 3 Å².
=#
@printf("%-5s %10s %10s %10s %10s   %s\n", "mesh", "Ω SAWF", "max ω_n", "Ω MLWF", "Ω_SAWF-Ω_MLWF", "reference SAWF / MLWF")
for mesh in (4, 6, 8)
    sm = build(mesh, "comp_AuS_dp")
    sp, _, _ = sawf_spread(mesh, "comp_AuS_dp", "schur", sm)
    i = findfirst(j -> spreads.mesh[j] == mesh && spreads.target[j] == "comp_AuS_dp", eachindex(spreads.mesh))
    @printf("%-5d %10.4f %10.4f %10.4f %10.4f   %.4f / %.4f\n", mesh, sp.Ω, maximum(sp.ω), spreads.omega_mlwf_A2[i], sp.Ω - spreads.omega_mlwf_A2[i], spreads.omega_sawf_A2[i], spreads.omega_mlwf_A2[i])
end

# In band-representation terms: the Au ``d`` + S ``p`` target induces exactly
# the irreps of the 42 bands at every maximal kpoint, and the block
# decomposes into elementary band representations.
block = irreps("comp_AuS_dp")
irreps_mismatch(block, induced("comp_AuS_dp"))

#
decompose_band_representation(block)

# The `:projections` basis keeps the combinations of (site irrep) ⊗ spin ½
# that w90 spinor projections can express; [`suggest_projections`](@ref)
# turns the first into spinor projection lines.
combinations = decompose_band_representation(block; basis = :projections, max_solutions = 5)
println(join(first(split(format_projections(suggest_projections(first(combinations), setting)), "\n"), 4), "\n"))

#=
## The complement of the quartet is atomic too

That the 42-band block is atomic does not by itself make the quartet
fragile rather than stable: stable invariants are additive, so the quartet
and its 38-band complement, bands 37–74, could carry cancelling stable
topology. The loophole closes by Wannierizing the complement with an atomic
target. Its irreps decompose into band representations with vanishing
indicators; every decomposition needs a site outside the Au ``d`` + S ``p``
set, which is the fragile structure (the quartet is the 42-band atomic limit
minus a band representation that is not a subset of it). The chemical
choice is four Kramers pairs on Au, the S ``p`` shell and a Kramers ``s``
pair on Cs.
=#
complement = bloch_irreps(build(6, "comp_AuS_dp"), setting; bands = 1:38)
classify_band_topology(complement)

#
terms(c) = join(string.(c.terms), " + ")
chemical = filter(
    c -> occursin("4×(3f|2a(s½))", terms(c)) && occursin("(2d|2b(p½))", terms(c)) && occursin("(1b|2a(s½))", terms(c)) && !occursin("3e", terms(c)),
    decompose_band_representation(complement)
)
terms(only(chemical))

#=
The shipped gauges give the constrained spread against the unconstrained
MLWF of the same 38 bands, with a constraint cost of about one percent on
every mesh, the Cs pair being the most extended function. Note the
`start` column: the symmetrized MLWF converges only on ``4^3``; on the finer
meshes the initial gauge is the converged gauge of the coarser mesh carried
over with [`transfer_gauges`](@ref) through the 42-band gauges of both
meshes (`start_covariant_move` is how far it was from covariant). The
quartic energy ratio ``Q_4/\Omega^2`` at the constrained minimum decreases
with the mesh as for the 42-band block, and the gap to the unconstrained
quartic minimum shrinks, the opposite of the growth that marks the
obstruction of Bi₂Se₃ under Θ.
=#
comp = read_table(joinpath(reference_dir, "complement.csv"))
compq = read_table(joinpath(reference_dir, "complement_quartic.csv"))
@printf("%-5s %10s %10s %10s %8s   %-22s %8s   %8s %8s\n", "mesh", "Ω SAWF", "max ω_n", "Ω MLWF", "cost", "start", "move", "Q4/Ω²", "ΔQ4 (%)")
for (i, mesh) in enumerate(comp.mesh)
    q = compq.quartic_sawf_min_A4[i] / comp.omega_sawf_A2[i]^2
    Δ = 100 * (compq.quartic_sawf_min_A4[i] - compq.quartic_free_min_A4[i]) / compq.quartic_free_min_A4[i]
    @printf(
        "%-5d %10.4f %10.4f %10.4f %8.4f   %-22s %8.3f   %8.3f %8.1f\n", mesh, comp.omega_sawf_A2[i], comp.omega_sawf_n_max_A2[i],
        comp.omega_mlwf_A2[i], comp.omega_sawf_A2[i] - comp.omega_mlwf_A2[i], comp.start[i], comp.start_covariant_move[i], q, Δ
    )
end

# The transfer itself, between the shipped gauges of the ``6^3`` and ``8^3``
# meshes: the real-space map keeps most of its weight in the home cell, the
# transferred frame is close to orthonormal, and the covariant projection
# barely moves it.
sm6, sm8 = build(6, "comp_AuS_dp"), build(8, "comp_AuS_dp")
B6 = reconstruct_gauges(read_u_mat(joinpath(root, "gauges", "k6_comp_AuS_dp_sawf_schur_u_ibz.mat")).U, sm6.constraint)
B8 = reconstruct_gauges(read_u_mat(joinpath(root, "gauges", "k8_comp_AuS_dp_sawf_schur_u_ibz.mat")).U, sm8.constraint)
U6 = read_u_mat(joinpath(root, "gauges", "k6_complement_sawf_schur_u.mat")).U   # the complement gauge on the full mesh
U8_dst, W = transfer_gauges(U6, B6, sm6.constraint.kpoint_stars.kpoints_fbz, B8, sm8.constraint.kpoint_stars.kpoints_fbz)
@printf(
    "home-cell fraction %.3f, singular values %.3f–%.3f\n", sum(abs2, W[zero(Wannier.Vec3{Int})]) / 38,
    minimum(minimum(svdvals(U8_dst[1:38, :, ik])) for ik in axes(U8_dst, 3)), maximum(maximum(svdvals(U8_dst[1:38, :, ik])) for ik in axes(U8_dst, 3))
)

#=
## What to take away

- A fragile set is rejected by every atomic-limit target of its own
  dimension, at Γ, A, M and L here.
- Irrep feasibility at every sampled k-point is necessary, not sufficient:
  the Au ``s`` composite passes and still does not localize, while the
  unconstrained MLWF of the same window does.
- The chemically natural 42-band composite is a converged atomic limit, so
  the fragile quartet is Wannierizable together with the bands it is
  entangled with.
- Its 38-band complement is an atomic limit as well, which makes the
  quartet fragile by the definition and not only by its eigenvalues; the
  constrained run on the finer meshes is seeded by transferring the
  coarser mesh's gauge through the 42-band gauges.
=#
