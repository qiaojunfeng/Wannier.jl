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
using WannierIO: WannierIO
using LinearAlgebra
using Printf
using DelimitedFiles

println("Wannier.jl ", pkgversion(Wannier), ", WannierIO.jl ", pkgversion(WannierIO), ", Julia ", VERSION)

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
build(mesh, target) = read_w90_ibz(
    joinpath(root, "k$mesh", target, "CsAu3S2"); frozen_state_indices = get(frozen, target, nothing)
)
function klabel(k)
    kk = mod.(k, 1)
    near(a, b) = all(isapprox.(a, b; atol = 1.0e-6))
    near(kk, [0, 0, 0]) && return "Γ"
    near(kk, [0, 0, 0.5]) && return "A"
    near(kk[1:2], [0, 0]) && return "Γ-A"
    third(x) = isapprox(x, 1 / 3; atol = 1.0e-6) || isapprox(x, 2 / 3; atol = 1.0e-6)
    if third(kk[1]) && third(kk[2])
        isapprox(kk[3], 0; atol = 1.0e-6) && return "K"
        isapprox(kk[3], 0.5; atol = 1.0e-6) && return "H"
        return "K-H"
    end
    if sort(kk[1:2]) ≈ [0.0, 0.5] || kk[1:2] ≈ [0.5, 0.5]
        isapprox(kk[3], 0; atol = 1.0e-6) && return "M"
        isapprox(kk[3], 0.5; atol = 1.0e-6) && return "L"
        return "M-L"
    end
    return string(round.(kk; digits = 3))
end

#=
## Feasibility

Both four-dimensional targets are rejected at Γ, A, M, L and along Γ–A (the
Cs target also at K and along K–H on the ``6^3`` mesh): the two-dimensional
target irrep at Γ and A has ``(m_f, m_w, m_b) = (0, 1, 0)``, the quartet
contains no copy of it. Of the composites, the Au ``p_z`` pair fails at the
same points, the Au ``s`` pair passes everywhere, and so does the 42-function
Au ``d`` + S ``p`` target.
=#
feasibility = readdlm(joinpath(reference_dir, "feasibility.csv"), ','; skipstart = 1)
@printf("%-5s %-12s %-3s %-9s %-24s %s\n", "mesh", "target", "WFs", "feasible", "infeasible at", "reference")
for mesh in (4, 6, 8), target in ("frag_S_pz", "frag_Cs_spz", "comp_Au_pz", "comp_Au_s", "comp_AuS_dp")
    sm = build(mesh, target)
    report = feasibility_report(sm)
    bad = join(unique(klabel.(report.kpoints_ibz[infeasible_kpoints(report)])), ",")
    row = findfirst(i -> feasibility[i, 1] == mesh && feasibility[i, 2] == target, axes(feasibility, 1))
    @printf("%-5d %-12s %-3d %-9s %-24s %s / %s\n", mesh, target, n_wannier(sm), isfeasible(report), bad, feasibility[row, 6], feasibility[row, 7])
end

# The offending multiplicities at Γ for the S target on the ``6^3`` mesh:
report = feasibility_report(build(6, "frag_S_pz"))
iΓ = findfirst(k -> all(isapprox.(k, 0; atol = 1.0e-8)), report.kpoints_ibz)
report[iΓ]

#=
## Irreps and band representations of the quartet

Loading `Crystalline` and `Spglib` activates the band-representation
extension. Spinful irreps are identified numerically (Crystalline has no
double-group tables), with provisional labels that are consistent among
bands, trial orbitals and decompositions; `Γ[1a]Γ[1b]` is a Kramers pair of
complex-conjugate irreps. The ``6^3`` mesh contains every maximal kpoint.
=#
import Crystalline, Spglib
path(target) = joinpath(root, "k6", target, "CsAu3S2")
setting = standard_setting(read_win(path("frag_S_pz") * ".win"))
irreps(target) = maximal_kpoint_irreps(read_isym(path(target) * ".isym"), read_eig(path(target) * ".ieig"), setting)
quartet = irreps("frag_S_pz")

# No non-negative combination of elementary band representations has the
# irreps of the quartet:
decompose_band_representation(quartet)

# An integer combination does exist (the symmetry indicators vanish), so the
# quartet is fragile rather than stably topological:
classify_band_topology(quartet)

# The two four-dimensional targets differ from it at the maximal kpoints
# where the feasibility test rejects them (Γ, A, M, L; the Cs pairs also at K
# and H):
function differing(bands, target)
    induced = maximal_kpoint_irreps(read_nnkp(path(target) * ".nnkp")["spinor_projections"], setting)
    return [k for (k, a) in zip(bands.klabels, bands.irreps) if Dict(a) != Dict(induced.irreps[findfirst(==(k), induced.klabels)])]
end
[target => differing(quartet, target) for target in ("frag_S_pz", "frag_Cs_spz")]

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

The runs also illustrate a practical caveat. From the atomic-projection
start the Schur-parametrized L-BFGS stops on the objective-change criterion
with a gradient norm of order ``10^2``–``10^3`` on the two larger meshes,
whereas the projector layout (`SymmetricXYLayout`) converges to 68.74 Å² on
the ``6^3`` mesh and the Schur path to 62.0 Å² on ``4^3``. Convergence must
be judged by the gradient norm, not by the objective change. The shipped
gauges reproduce the numbers; `WANNIER_TUTORIAL_OPTIMIZE=1` reruns them.
=#
spreads = readdlm(joinpath(reference_dir, "spreads.csv"), ','; skipstart = 1)
optimize = get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
function sawf_spread(mesh, target, layout_name, sm)
    if optimize
        layout = layout_name == "schur" ? SchurLayout(sm) : SymmetricXYLayout()
        result = solve(Problem(sm, Variance(), layout), OptimLBFGS(; max_iter = 3000, g_tol = 1.0e-7))
        return spread(sm.model, result.solution[1]), result.iterations, result.gradient_norm
    end
    U_ibz = WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_sawf_$(layout_name)_u_ibz.mat")).U
    i = findfirst(j -> spreads[j, 1] == mesh && spreads[j, 2] == target && spreads[j, 3] == layout_name, axes(spreads, 1))
    return spread(sm.model, reconstruct_gauges(U_ibz, sm.constraint)), Int(spreads[i, 13]), spreads[i, 14]
end
@printf("%-5s %-6s %10s %10s %10s %6s %9s   %s\n", "mesh", "layout", "Ω SAWF", "max ω_n", "Ω MLWF", "iters", "|g|", "reference SAWF / MLWF")
for mesh in (4, 6, 8), layout_name in ("schur", "xy")
    sm = build(mesh, "comp_Au_s")
    sp, iters, gnorm = sawf_spread(mesh, "comp_Au_s", layout_name, sm)
    i = findfirst(j -> spreads[j, 1] == mesh && spreads[j, 2] == "comp_Au_s" && spreads[j, 3] == layout_name, axes(spreads, 1))
    @printf("%-5d %-6s %10.4f %10.4f %10.4f %6d %9.1e   %.4f / %.4f\n", mesh, layout_name, sp.Ω, maximum(sp.ω), spreads[i, 6], iters, gnorm, spreads[i, 11], spreads[i, 6])
end

#=
## The natural composite: Au ``d`` + S ``p``

The isolated 42-band block 37–78, the Au ``5d`` and S ``3p`` manifold that
terminates in the fragile quartet, is a plain atomic limit: Kramers pairs of
Au ``d`` and S ``p`` orbitals are feasible everywhere and the SAWF spread
converges to within 0.03 Å² of the unconstrained MLWF, with a largest
per-orbital spread of 3 Å².
=#
@printf("%-5s %10s %10s %10s %10s   %s\n", "mesh", "Ω SAWF", "max ω_n", "Ω MLWF", "Ω_SAWF-Ω_MLWF", "reference SAWF / MLWF")
for mesh in (4, 6, 8)
    sm = build(mesh, "comp_AuS_dp")
    sp, _, _ = sawf_spread(mesh, "comp_AuS_dp", "schur", sm)
    i = findfirst(j -> spreads[j, 1] == mesh && spreads[j, 2] == "comp_AuS_dp", axes(spreads, 1))
    @printf("%-5d %10.4f %10.4f %10.4f %10.4f   %.4f / %.4f\n", mesh, sp.Ω, maximum(sp.ω), spreads[i, 6], sp.Ω - spreads[i, 6], spreads[i, 11], spreads[i, 6])
end

# In band-representation terms: the Au ``d`` + S ``p`` target induces exactly
# the irreps of the 42 bands at every maximal kpoint, and the block
# decomposes into elementary band representations.
block = irreps("comp_AuS_dp")
differing(block, "comp_AuS_dp")

#
decompose_band_representation(block)

# The `:projections` basis keeps the combinations of (site irrep) ⊗ spin ½
# that w90 spinor projections can express; [`suggest_projections`](@ref)
# turns the first into spinor projection lines.
combinations = decompose_band_representation(block; basis = :projections, max_solutions = 5)
println(join(first(split(format_projections(suggest_projections(first(combinations), setting)), "\n"), 4), "\n"))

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
=#
