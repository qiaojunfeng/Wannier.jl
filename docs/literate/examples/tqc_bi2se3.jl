# # Constructive band-representation tests: Bi₂Se₃

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial reproduces the Bi₂Se₃ rows of the constructive
band-representation table of the paper on symmetry-adapted Wannier functions
(SAWF) optimized on the irreducible Brillouin zone. Every number printed below
is compared with the value shipped in the `reference/` folder of the dataset.

Bi₂Se₃ is the textbook ``\mathbb Z_2`` topological insulator: a single
Kramers pair has changed parity at Γ relative to the atomic limit. Here that
band inversion appears not as a parity product but as an *infeasible target*:
the 18 occupied ``p``-derived spinor bands cannot be represented by Kramers
pairs of Se ``p`` orbitals under the full magnetic group ``D_{3d} \times
\Theta``, because at Γ one two-dimensional double-group irrep is asked for
four times but present three times, and its parity partner twice against
three. Without the symmetry constraint the same bands do localize, into
time-reversal-breaking Wannier functions.
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using WannierIO: WannierIO
using LinearAlgebra
using Printf
using DelimitedFiles

println("Wannier.jl ", pkgversion(Wannier), ", WannierIO.jl ", pkgversion(WannierIO), ", Julia ", VERSION)

root = dataset"Bi2Se3_soc"
reference_dir = joinpath(root, "reference")
readdir(root)

#=
## The spinor irreducible interface

Three meshes, ``4^3``, ``6^3`` and ``8^3``, each with the 18 occupied
``p`` bands (QE bands 61–78) and 18 spinor projections, Kramers pairs of
``p`` orbitals on the three Se atoms. The Wannier centers are read from the
`spinor_projections` block of the `.nnkp` file.
=#
build(mesh) = read_w90_ibz(joinpath(root, "k$mesh", "Bi2Se3"))
sm = build(6)
symops = sm.constraint.wannier_symmetry.symops
(n_bands(sm), n_wannier(sm), n_kpoints(sm), Wannier.n_kpoints_ibz(sm), length(symops), count(op -> op.time_reversal, symops))

#=
## The obstruction as an infeasible target

[`feasibility_report`](@ref) rejects the Se-``p`` target at Γ and only
there, on every mesh. The multiplicities of the two two-dimensional irreps of
opposite parity are ``(m_f, m_w, m_b) = (0, 4, 3)`` and ``(0, 2, 3)``: one
Kramers pair has moved from one parity to the other. This is the band
inversion of Fu and Kane, read off from the band representation.
=#
report = feasibility_report(sm)

#
feasibility = readdlm(joinpath(reference_dir, "feasibility.csv"), ','; skipstart = 1)
for (i, mesh) in enumerate((4, 6, 8))
    r = feasibility_report(build(mesh))
    bad = infeasible_kpoints(r)
    entries = ["d=$(c.dim) ($(c.mf),$(c.mw),$(c.mb))" for iki in bad for c in r[iki] if !c.feasible]
    @printf(
        "mesh %d^3: infeasible at %d of %d kpoints, k = %s, %s   (reference: %s)\n", mesh, length(bad), length(r),
        join(string.(r.kpoints_ibz[bad]), " "), join(entries, ", "), feasibility[i, 7]
    )
end

#=
Since the parity count belongs to inversion, no subgroup containing inversion
can restore feasibility; a ``C_{3v}``-only constraint would probe the mirror
Chern number instead and is not part of this dataset.

## The unconstrained positive control

The same 18 bands, reconstructed from the identical irreducible data, do
localize once no symmetry is imposed: the spread is about ``5`` Å² per
Wannier function from the ``6^3`` mesh on (88.2 and 92.4 Å² on ``6^3`` and
``8^3``), with time-reversal-breaking Wannier functions. The ``4^3`` value is
a finite-difference artifact of a mesh far too coarse for the 9.8 Å
rhombohedral cell.

Two practical points. The Se-``p`` projection is singular at Γ, precisely
because the target is infeasible there, so its Löwdin orthonormalization
already breaks time reversal and the optimizer is not trapped on the
symmetric manifold (contrast the Kane–Mele tutorial, where a parallel-transport
start is needed). And the reference runs stop on the gradient norm alone
(`f_tol = 0`): with the default objective-change criterion L-BFGS halts the
``6^3`` run at 91.4 Å² with a gradient norm of 12, far from the minimum.
The shipped gauges are used unless `WANNIER_TUTORIAL_OPTIMIZE=1` is set
(the ``8^3`` optimization takes about twenty minutes).
=#
spreads = readdlm(joinpath(reference_dir, "spreads.csv"), ','; skipstart = 1)
optimize = get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
@printf("%-5s %8s %14s %14s %14s\n", "mesh", "N_k IBZ", "Ω projection", "Ω MLWF", "reference")
for (i, mesh) in enumerate((4, 6, 8))
    s = build(mesh)
    model = s.model
    U = optimize ? localize(model; max_iter = 5000, g_tol = 1.0e-6, f_tol = 0.0) :
        WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_mlwf_u.mat")).U
    @printf("%-5d %8d %14.4f %14.6f %14.6f\n", mesh, Wannier.n_kpoints_ibz(s), spread(model).Ω, spread(model, U).Ω, spreads[i, 5])
end

#=
The MLWF gauge is far from covariant under the magnetic group, as it must
be: a covariant gauge does not exist for these bands.
=#
U8 = WannierIO.read_u_mat(joinpath(root, "gauges", "k8_mlwf_u.mat")).U
constraint_residual(U8, build(8))

#=
## What to take away

- The ``\mathbb Z_2`` band inversion of Bi₂Se₃ is an infeasible band
  representation: the Se-``p`` target fails Eq. (feasibility) at Γ with a
  parity pair exchanged, on every mesh.
- The rejection is conclusive at the single k-point where it occurs; the
  unconstrained MLWF confirms that localization itself is not the obstacle.
=#
