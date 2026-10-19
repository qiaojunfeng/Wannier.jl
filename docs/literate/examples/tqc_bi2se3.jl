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

Under time reversal alone the same target passes the pointwise test at every
k-point: the obstruction becomes eigenvalue-invisible, as in the
[Kane–Mele model](@ref "Band representations: constructive test, the Kane–Mele model").
In three dimensions the Kramers-paired spread stays bounded and does not
expose it either; the quartic gradient energy does, through the gap between
its constrained and its unconstrained minimum, which grows with the mesh
(see the [lattice Dirac model](@ref "Quartic gradient energy: lattice Dirac model")
for the mechanism on an analytic model).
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
## The spinor IBZ files

Three meshes, ``4^3``, ``6^3`` and ``8^3``, each with the 18 occupied
``p`` bands (QE bands 61–78) and 18 spinor projections, Kramers pairs of
``p`` orbitals on the three Se atoms. The Wannier centers are read from the
`spinor_projections` block of the `.nnkp` file.
=#
build(mesh) = read_w90_ibz(joinpath(root, "k$mesh", "Bi2Se3"))
sm = build(6)
symops = symmetry_operations(sm)
(n_bands(sm), n_wannier(sm), n_kpoints(sm), n_kpoints(sm), length(symops), count(op -> op.time_reversal, symops))

#=
## The obstruction as an infeasible target

[`wannier_feasibility`](@ref) rejects the Se-``p`` target at Γ and only
there, on every mesh. The multiplicities of the two two-dimensional irreps of
opposite parity are ``(m_f, m_w, m_b) = (3, 4, 3)`` and ``(3, 2, 3)``: every
state of the isolated bands is frozen, and the target has 4 and 2 copies where
the bands have 3 and 3, so one Kramers pair has moved from one parity to the
other. This is the band
inversion of Fu and Kane, read off from the band representation.
=#
report = wannier_feasibility(sm)

#
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
for mesh in (4, 6, 8)
    i = findfirst(==(mesh), feasibility.mesh)
    r = wannier_feasibility(build(mesh))
    bad = infeasible_kpoints(r)
    entries = ["d=$(c.dim) ($(c.mf),$(c.mw),$(c.mb))" for iki in bad for c in r[iki] if !c.feasible]
    @printf(
        "mesh %d^3: infeasible at %d of %d kpoints, k = %s, %s   (reference: %s)\n", mesh, length(bad), length(r),
        join(string.(r.kpoints_ibz[bad]), " "), join(entries, ", "), feasibility.infeasible_irreps[i]
    )
end

#=
Since the parity count belongs to inversion, no subgroup containing inversion
can restore feasibility. Without inversion the verdict changes: under time
reversal alone the target is feasible at every k-point, and the obstruction
has to be found otherwise ([below](@ref "Time reversal alone: an eigenvalue-invisible obstruction")).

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
bands = bloch_irreps(sm, setting)

# The Se-``p`` target, Kramers pairs from the `.nnkp` spinor projections,
# induces the same irreps as the bands at T, L and F, and differs at Γ only
# ([`irreps_mismatch`](@ref) lists the kpoints where two irrep tables differ):
target = induced_irreps(read_nnkp(prefix6 * ".nnkp").spinor_projections, setting)
irreps_mismatch(bands, target)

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
The page reads the stored gauges of these runs unless
`WANNIER_EXAMPLES_RECOMPUTE=1` is set.
=#
spreads = read_table(joinpath(reference_dir, "spreads.csv"))
## a long run returns its stored result, unless the environment sets
## WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
function transport_mlwf(model)
    U0 = localize(model, ParallelTransport(; tree = :flux_adapted_3d))
    start = Wannier.Model(model; gauges = U0)
    return localize(start; max_iter = 5000, g_tol = 1.0e-6, f_tol = 0.0, perturbation = 1.0e-8, seed = 1, show_every = 0)
end
@printf("%-5s %8s %14s %14s %14s\n", "mesh", "N_k IBZ", "Ω start", "Ω MLWF", "reference")
for mesh in (4, 6, 8)
    i = findfirst(==(mesh), spreads.mesh)
    s = build(mesh)
    model = Wannier.Model(s)
    U = stored(() -> transport_mlwf(model), read_u_mat(joinpath(root, "gauges", "k$(mesh)_mlwf_u.mat")).U)
    @printf("%-5d %8d %14.4f %14.6f %14.6f\n", mesh, n_kpoints(s), spreads.omega_start_A2[i], spread(model, U).Ω, spreads.omega_mlwf_A2[i])
end

#=
## Time reversal alone: an eigenvalue-invisible obstruction

[`SymmetricModel(sm, operations)`](@ref) restricts the ``D_{3d} \times
\Theta`` data to a subgroup of their operations, with no new Bloch data:
the same states and target, more irreducible kpoints, fewer constraints.
The subgroup ``\{E, \Theta\}`` consists of the two operations with the
identity rotation and no translation. Under it the only constraint is
Kramers pairing, and the Se-``p`` target passes the pointwise test at every
k-point of every mesh.

Its constrained minima are shipped in `gauges/`: the minimizer of the
quartic gradient energy ([`Quartic`](@ref), [`quartic_energy`](@ref))
``Q_4 = \langle\rho_{\mathbf k}^2\rangle``, the mesh average of the square of
the spread density whose average is ``\Omega``, under ``\Theta`` alone (on
the IBZ of ``\{E, \Theta\}``) and without constraint (on the full mesh, started
from the MLWF gauge). Here the stored minima are evaluated; with
`WANNIER_EXAMPLES_RECOMPUTE=1` both minimizations are redone, which takes
tens of minutes (the runs need hundreds to a few thousand L-BFGS
iterations).
=#
quartic_reference = read_table(joinpath(reference_dir, "quartic.csv"))
theta_operations(sm) = findall(op -> op.W == I && all(iszero, op.v), symmetry_operations(sm))
quartic_lbfgs() = OptimLBFGS(; max_iter = 10000, g_tol = 1.0e-6, f_tol = 0.0, perturbation = 1.0e-8, seed = 1)
function quartic_minima(mesh)
    sm = build(mesh)
    sm_theta = SymmetricModel(sm, theta_operations(sm))
    model = Wannier.Model(sm)
    ## the Θ-constrained minimum from the Kramers-paired projection start
    U_theta = stored(read_u_mat(joinpath(root, "gauges", "k$(mesh)_quartic_theta_u_ibz.mat")).U) do
        solve(Problem(sm_theta, Quartic()), quartic_lbfgs()).solution
    end
    ## the unconstrained one, warm-started from the MLWF gauge
    U_free = stored(read_u_mat(joinpath(root, "gauges", "k$(mesh)_quartic_free_u.mat")).U) do
        U_mlwf = read_u_mat(joinpath(root, "gauges", "k$(mesh)_mlwf_u.mat")).U
        solve(Problem(Wannier.Model(model; gauges = U_mlwf), Quartic()), quartic_lbfgs()).solution
    end
    return sm_theta, model, U_theta, U_free
end

@printf(
    "%-5s %7s %8s %11s %11s %8s   %-17s %10s %10s\n", "mesh", "N_k IBZ", "feasible", "Q4 Θ", "Q4 free", "ΔQ4",
    "reference ΔQ4", "Ω(Q4 Θ)", "residual"
)
for mesh in (4, 6, 8)
    sm_theta, model, U_theta, U_free = quartic_minima(mesh)
    i = findfirst(==(mesh), quartic_reference.mesh)
    Q4_theta, Q4_free = quartic_energy(sm_theta, U_theta).Q4, quartic_energy(model, U_free).Q4
    @printf(
        "%-5d %7d %8s %11.3f %11.3f %8.3f   %-17.3f %10.4f %10.1e\n", mesh, n_kpoints(sm_theta), isfeasible(wannier_feasibility(sm_theta)),
        Q4_theta, Q4_free, Q4_theta - Q4_free, quartic_reference.delta_A4[i], spread(sm_theta, U_theta).Ω, covariance_residual(U_theta, sm_theta)
    )
end

#=
The constrained gauge is an exact Kramers-paired gauge (residual at
rounding level), and its quartic gradient energy exceeds the unconstrained
minimum by ``\Delta Q_4`` = 13, 26 and 47 Å⁴ on the ``4^3``, ``6^3`` and
``8^3`` meshes. ``Q_4`` itself is dominated by ``\Omega^2 \approx 10^4``
Å⁴ and both minima still rise with the mesh, because the inverted region
around Γ is narrower than these mesh spacings; the gap subtracts that
background. A stricter test of its linear rate needs finer meshes.

The spread does not show the obstruction. The Kramers-paired spread minimum
(the spread minimization under ``\Theta`` alone warm-started from the quartic
minimizer, column `omega_theta_from_quartic_A2` of the reference) stays
within 0.03 Å² of the time-reversal-breaking MLWF on every mesh, bounded as
it must be in three dimensions:
=#
@printf("%-5s %18s %12s %12s   %s\n", "mesh", "Ω Kramers-paired", "Ω MLWF", "difference", "Q4 free from the kicked Θ minimizer")
for mesh in (4, 6, 8)
    i, j = findfirst(==(mesh), quartic_reference.mesh), findfirst(==(mesh), spreads.mesh)
    Ω_theta, Ω_mlwf = quartic_reference.omega_theta_from_quartic_A2[i], spreads.omega_mlwf_A2[j]
    @printf("%-5d %18.4f %12.4f %12.4f   %.3f (Q4 Θ %.3f)\n", mesh, Ω_theta, Ω_mlwf, Ω_theta - Ω_mlwf, quartic_reference.quartic_free_from_theta_A4[i], quartic_reference.quartic_theta_A4[i])
end

#=
The last column is a local-minimum test from the reference: an unconstrained
minimization of ``Q_4`` started from the constrained minimizer after a random
time-reversal-breaking rotation of size 0.1 (`perturb_gauges`) returns to the
constrained value. The Kramers-paired minimizer is thus a local minimum of
the unconstrained landscape, and the time-reversal-breaking global minimum
lies ``\Delta Q_4`` below it: the constraint costs globally, not locally.

## What to take away

- The ``\mathbb Z_2`` band inversion of Bi₂Se₃ is an infeasible band
  representation: the Se-``p`` target fails Eq. (feasibility) at Γ with a
  parity pair exchanged, on every mesh.
- The rejection is conclusive at the single k-point where it occurs; the
  unconstrained MLWF confirms that localization itself is not the obstacle.
- Under time reversal alone no k-point rejects the target and the
  Kramers-paired spread converges, so neither eigenvalues nor the spread see
  the obstruction. The quartic gradient energy does: its constrained minimum
  lies above the unconstrained one by a gap that grows with the mesh, while
  the constrained minimizer is still a local minimum of the free landscape.
=#
