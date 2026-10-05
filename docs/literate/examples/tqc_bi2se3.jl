# # Band representations: constructive test, Bi₂Se₃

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
using LinearAlgebra
using Printf
using DelimitedFiles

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
(n_bands(sm), n_wannier(sm), n_kpoints(sm), n_kpoints(sm), length(symops), count(op -> op.time_reversal, symops))

#=
## The obstruction as an infeasible target

[`feasibility_report`](@ref) rejects the Se-``p`` target at Γ and only
there, on every mesh. The multiplicities of the two two-dimensional irreps of
opposite parity are ``(m_f, m_w, m_b) = (3, 4, 3)`` and ``(3, 2, 3)``: every
state of the isolated bands is frozen, and the target has 4 and 2 copies where
the bands have 3 and 3, so one Kramers pair has moved from one parity to the
other. This is the band
inversion of Fu and Kane, read off from the band representation.
=#
report = feasibility_report(sm)

#
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
for mesh in (4, 6, 8)
    i = findfirst(==(mesh), feasibility.mesh)
    r = feasibility_report(build(mesh))
    bad = infeasible_kpoints(r)
    entries = ["d=$(c.dim) ($(c.mf),$(c.mw),$(c.mb))" for iki in bad for c in r[iki] if !c.feasible]
    @printf(
        "mesh %d^3: infeasible at %d of %d kpoints, k = %s, %s   (reference: %s)\n", mesh, length(bad), length(r),
        join(string.(r.kpoints_ibz[bad]), " "), join(entries, ", "), feasibility.infeasible_irreps[i]
    )
end

#=
Since the parity count belongs to inversion, no subgroup containing inversion
can restore feasibility; a ``C_{3v}``-only constraint would probe the mirror
Chern number instead and is not part of this dataset.

## Irreps and band representations

The feasibility test compares representation matrices without naming them.
Loading `Crystalline` and `Spglib` activates the band-representation
extension, which labels the irreps at the maximal kpoints and decomposes
them into band representations. Crystalline has no double-group irreps, so
spinful irreps are identified numerically, from the elementary band
representations induced by the spinor shells at the maximal Wyckoff
positions; the labels (`Γ[2a]`, and `Γ[1a]Γ[1b]` for a Kramers pair of
complex-conjugate irreps) are provisional, not BCS names, but consistent
among bands, trial orbitals and decompositions.
=#
import Crystalline, Spglib
prefix6 = joinpath(root, "k6", "Bi2Se3")
win = read_win(prefix6 * ".win")
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
bands = maximal_kpoint_irreps(read_isym(prefix6 * ".isym"), read_eig(prefix6 * ".ieig"), setting)

# The Se-``p`` target, Kramers pairs from the `.nnkp` spinor projections,
# induces the same irreps as the bands at T, L and F, and differs at Γ only:
target = maximal_kpoint_irreps(read_nnkp(prefix6 * ".nnkp").spinor_projections, setting)
for (k, content) in zip(bands.klabels, bands.irreps)
    other = target.irreps[findfirst(==(k), target.klabels)]
    @printf("%-2s bands %-44s Se p %-44s %s\n", k, Wannier._irrep_string(content), Wannier._irrep_string(other), Dict(content) == Dict(other) ? "" : "differ")
end

# No combination of elementary band representations reproduces the band
# irreps: the 18 bands are not a band representation, the strong
# ``\mathbb Z_2`` phase seen by topological quantum chemistry.
decompose_band_representation(bands)

# Not even an integer combination exists: the symmetry indicators, in
# ``\mathbb Z_2 \times \mathbb Z_4``, are nonzero. The values are
# coordinates in the Smith basis of the band-representation matrix, not the
# conventionally named indices.
classify_band_topology(bands)

#=
## The unconstrained positive control

The same 18 bands, reconstructed from the identical irreducible data, do
localize once no symmetry is imposed: the spread is about ``5`` Å² per
Wannier function from the ``6^3`` mesh on (88.2 and 92.4 Å² on ``6^3`` and
``8^3``), with time-reversal-breaking Wannier functions. The ``4^3`` mesh is
far too coarse for the 9.8 Å rhombohedral cell for its value to mean much.

The localization does not start from the Se-``p`` projection. That
projection is singular at Γ, precisely because the target is infeasible
there, so its Löwdin orthonormalization is fixed by rounding rather than by
the data, and the minimum reached from it changes with the Julia version. As
in the Kane–Mele tutorial, the start is a parallel transport of the Bloch
states instead, here along the flux-adapted tree of the whole 3D mesh (the
plain comb tree starts at a much larger spread and ends in a worse minimum),
plus a seeded perturbation (`OptimLBFGS(; perturbation, seed)`) so that the
seed, not roundoff, picks the direction in which time reversal is broken.
The shipped gauges are used unless `WANNIER_TUTORIAL_OPTIMIZE=1` is set.
=#
spreads = read_table(joinpath(reference_dir, "spreads.csv"))
optimize = get(ENV, "WANNIER_TUTORIAL_OPTIMIZE", "0") == "1"
function transport_mlwf(model)
    U0 = localize(model, ParallelTransport(; tree = :flux_adapted_3d))
    start = Wannier.Model(model, model.kneighbors, model.overlaps, U0)
    return localize(start; max_iter = 5000, g_tol = 1.0e-6, f_tol = 0.0, perturbation = 1.0e-8, seed = 1, show_every = 0)
end
@printf("%-5s %8s %14s %14s %14s\n", "mesh", "N_k IBZ", "Ω start", "Ω MLWF", "reference")
for mesh in (4, 6, 8)
    i = findfirst(==(mesh), spreads.mesh)
    s = build(mesh)
    model = Wannier.Model(s)
    U = optimize ? transport_mlwf(model) : read_u_mat(joinpath(root, "gauges", "k$(mesh)_mlwf_u.mat")).U
    @printf("%-5d %8d %14.4f %14.6f %14.6f\n", mesh, n_kpoints(s), spreads.omega_start_A2[i], spread(model, U).Ω, spreads.omega_mlwf_A2[i])
end

#=
The MLWF gauge is far from covariant under the magnetic group, as it must
be: a covariant gauge does not exist for these bands.
=#
U8 = read_u_mat(joinpath(root, "gauges", "k8_mlwf_u.mat")).U
symmetry_residual(U8, build(8))

#=
## What to take away

- The ``\mathbb Z_2`` band inversion of Bi₂Se₃ is an infeasible band
  representation: the Se-``p`` target fails Eq. (feasibility) at Γ with a
  parity pair exchanged, on every mesh.
- The rejection is conclusive at the single k-point where it occurs; the
  unconstrained MLWF confirms that localization itself is not the obstacle.
=#
