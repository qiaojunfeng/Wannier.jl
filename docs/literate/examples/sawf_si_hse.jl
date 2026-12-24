# # Representation noise: silicon with HSE

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial reproduces the silicon HSE benchmark of the paper on
symmetry-adapted Wannier functions (SAWF) optimized on the irreducible
Brillouin zone (IBZ): the Supplementary Material table `tab:siliconSM` and
the noise numbers of its section "Representation noise and load-time
cleaning". Every number printed below is compared with the value shipped in
the `reference/` folder of the dataset. Nothing is optimized; the whole page
runs in well under a minute.

Silicon here is computed with the HSE hybrid functional. Exact exchange makes
every wavefunction, and every overlap between them, expensive, so the
saving that matters most is the first one: the *ab initio* code computes
the overlaps ``M^{(\mathbf{k},\mathbf{b})}``, the projections and the
eigenvalues only at the 29 irreducible points of the 8 × 8 × 8 mesh, not at
all 512, and Wannier.jl reconstructs the rest from the little-group
representation matrices ``d(\hat{h}, \mathbf{k}) = ⟨ψ_m|\hat{h} ψ_n⟩`` stored
in the `.isym` file.

Those matrices come out of the DFT run with finite accuracy, and that
accuracy, not the algorithm, sets the floor of every downstream symmetry
check: the idempotence of the covariance projector, the covariance of the
gauge, the agreement of the full-mesh and IBZ-factorized evaluations of the
spread. This dataset keeps its noise on purpose, as the realistic
default-setting case. We will

1. read the IBZ files and the sizes of the problem
2. measure the noise and trace it to loosely converged empty bands, by
   comparing with a rerun of the same SCF with `diago_full_acc`
3. clean the representations at load time and see what it repairs (and what
   it cannot)
4. compare raw and cleaned representations on the projector, the starting
   gauge, and the two evaluations of the spread and its gradient
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
using TOML

prefix = dataset"Si2_hse/Si2"
prefix_full_acc = dataset"Si2_hse/diago_full_acc/Si2"
reference_dir = dataset"Si2_hse/reference"
readdir(dataset"Si2_hse")

## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
noise_table = read_table(joinpath(reference_dir, "table_noise.csv"))
cleaning_table = read_table(joinpath(reference_dir, "table_cleaning.csv"))
summary = TOML.parsefile(joinpath(reference_dir, "summary.toml"))

#=
## The IBZ files

[`read_w90_ibz`](@ref) reads the six IBZ files into a
[`SymmetricModel`](@ref). By default it cleans the representations as it
loads them; we first switch that off to look at the data as they come out of
`pw2wannier90.x`.
=#
sm_raw = read_w90_ibz(prefix; clean_representations = false)

#=
The magnetic group is the 48 operations of ``O_h`` times time reversal, so
half of the 96 operations are antiunitary. The outer space is all 16
computed bands, mapped to 8 Si-centered ``s``- and ``p``-like Wannier
functions.
=#
symops = symmetry_operations(sm_raw)
sizes = (;
    n_bands = n_bands(sm_raw), n_wannier = n_wannier(sm_raw),
    n_kpoints_fbz = n_kpoints_fbz(sm_raw), n_kpoints_ibz = n_kpoints(sm_raw),
    n_symmetry_operations = length(symops),
    n_antiunitary = count(g -> g.time_reversal, symops),
)
for (key, value) in pairs(sizes)
    @printf("%-22s %4d   reference %4d\n", key, value, summary[String(key)])
end

#=
## Where the noise comes from

For energy multiplets that lie entirely inside the band space, each
``d(\hat{h}, \mathbf{k})`` is *exactly* block diagonal over degenerate
multiplets and *exactly* unitary within each block.
[`littlegroup_unitarity_residual`](@ref) measures how far the stored blocks
are from unitary, ``\max \lVert B^\dagger B - I \rVert_2``, leaving out
multiplets that the band window cuts (their blocks are contractions, not
noisy unitaries). [`overlap_hermiticity_residual`](@ref) tests a second
exact identity, ``M^{(\mathbf{k}+\mathbf{b},-\mathbf{b})} =
M^{(\mathbf{k},\mathbf{b})\dagger}`` for every Hermiticity pair, on the
overlaps reconstructed on the full mesh; it holds in any gauge.

The SCF of this dataset computes exactly the 16 bands of the window, without
`diago_full_acc`. Quantum ESPRESSO then converges the empty bands 5–16 only
to its looser default threshold, and the highest bands least: the worst
states sit at the top of the window. An inaccurate state is not an exact
eigenstate, so its symmetry images and its overlaps no longer fit together.
The dataset also ships the IBZ files of the same SCF with
`diago_full_acc = .true.` (folder `diago_full_acc/`), which converges the
empty bands as tightly as the occupied ones.
=#
function noise_residuals(prefix)
    isym = read_isym("$prefix.isym")
    δd = littlegroup_unitarity_residual(isym.littlegroup_reps, read_eig("$prefix.ieig"))
    δM = overlap_hermiticity_residual(read_w90_ibz(prefix; clean_representations = false))
    return δd, δM
end
noise = (; default = noise_residuals(prefix), diago_full_acc = noise_residuals(prefix_full_acc))
@printf("%-15s %12s %10s %12s %10s\n", "", "d unitarity", "reference", "Hermiticity", "reference")
for (row, key) in enumerate(keys(noise))
    δd, δM = noise[key]
    @printf(
        "%-15s %12.2e %10.2e %12.2e %10.2e\n", key, δd, noise_table.max_d_unitarity_residual[row],
        δM, noise_table.max_overlap_hermiticity_residual[row]
    )
end

#=
Converging the empty bands lowers the unitarity residual of the ``d``
blocks by five orders of magnitude and the Hermiticity residual of the
overlaps by more than two. Converging the empty bands, or computing a few
bands beyond the selected space, is therefore the first remedy, and it costs
little: here the SCF took 11 instead of 2 minutes.

The overlap error sits almost entirely between the two highest bands. Leaving
out bands 15 and 16 (on top of the bands the covariance projector already
drops, those of multiplets cut by the window) brings the default data to the
level of the converged run:
=#
covariant_bands = sm_raw.constraint.projector.covariant_bands
fbz2ibz = sm_raw.constraint.kpoint_stars.fbz2ibz
bands_below_15 = [intersect(findall(covariant_bands[first(p)]), 1:14) for p in fbz2ibz]
overlap_hermiticity_residual(Wannier.Model(sm_raw); bands = bands_below_15)

#=
## Load-time cleaning

The two exact properties above give something to clean against.
[`clean_littlegroup_reps!`](@ref) clusters the bands at each IBZ point by
energy gaps, zeroes every entry that couples two different degeneracy blocks,
and replaces each block by its closest unitary (the Löwdin polar factor). It
does so only when the block is already unitary to within
``\lVert B^\dagger B - I \rVert_2 \le 10^{-2}``, so that multiplets the window
genuinely truncates stay contractions and remain visible to the band-space
masking of the [`SymmetryConstraint`](@ref). After cleaning, the unitarity
residual is at roundoff:
=#
isym = read_isym("$prefix.isym")
eigenvalues_ibz = read_eig("$prefix.ieig")
clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues_ibz)
littlegroup_unitarity_residual(isym.littlegroup_reps, eigenvalues_ibz)

#=
Unitarizing every matrix on its own still leaves the products slightly
inconsistent: ``d(\hat{g})\, \mathcal{K}_g[d(\hat{h})] = ω(\hat{g},
\hat{h})\, d(\hat{g}\hat{h})`` holds only to the noise of the data.
`read_w90_ibz(prefix; clean_representations = true)`, the default, therefore
follows the per-matrix cleaning by a second step that restores this group
law on every multiplet the window keeps whole.

Cleaning repairs the representations, not the wavefunctions. The overlaps
are read from the `.immn` file as they are, so their Hermiticity residual is
unchanged; only `diago_full_acc` lowers it:
=#
sm_clean = read_w90_ibz(prefix)
overlap_hermiticity_residual(sm_clean)

#=
## What cleaning repairs

Three diagnostics compare the raw and the cleaned representations, all at the
starting point, without optimization.

*Projector idempotence.* The covariance projector ``\mathcal{P}``
([`project_covariant`](@ref project_covariant!)) is built from the ``d`` matrices and is an
exact projector only when they form an exact representation. Its
idempotence residual ``\lVert \mathcal{P}(\mathcal{P}X) - \mathcal{P}X
\rVert`` is measured on a random complex probe ``X`` shipped with the
dataset (`reference/probe_u_ibz.mat`, drawn with a fixed seed).

*Full-mesh versus IBZ-factorized evaluation.* The same objective,
[`MarzariVanderbilt`](@ref), in the same projector layout
([`SymmetricXYLayout`](@ref)), evaluated at the same point in two
independently assembled ways: on the full mesh reconstructed from the IBZ
([`FBZEvaluation`](@ref), the reference) and factorized over the IBZ
([`IBZEvaluation`](@ref)). The two are equal in exact arithmetic; we compare
the spread ``|\Delta\Omega|`` and the relative norm of the gradient
difference. The [Ge₄Ru₄ example](@ref "Symmetry-adapted Wannier functions: Ge₄Ru₄")
benchmarks the cost of the two evaluations along whole optimizations.
=#
probe = read_u_mat(joinpath(reference_dir, "probe_u_ibz.mat")).U

function cleaning_diagnostics(sm, X)
    PX = project_covariant(X, sm.constraint)
    idempotence = norm(project_covariant(PX, sm.constraint) - PX)
    reference = Problem(sm, MarzariVanderbilt(), SymmetricXYLayout(); evaluation = FBZEvaluation())
    factorized = Problem(sm, MarzariVanderbilt(), SymmetricXYLayout(); evaluation = IBZEvaluation())
    x = initial_variables(factorized)
    G_reference, G_factorized = zero(x), zero(x)
    Ω_reference = objective_and_gradient!(G_reference, reference, x)
    Ω_factorized = objective_and_gradient!(G_factorized, factorized, x)
    return (;
        projector_idempotence_residual = idempotence,
        spread_mismatch_A2 = abs(Ω_reference - Ω_factorized),
        relative_gradient_mismatch = norm(G_reference - G_factorized) / norm(G_reference),
    )
end
diagnostics = (; raw = cleaning_diagnostics(sm_raw, probe), clean = cleaning_diagnostics(sm_clean, probe))

@printf("%-34s %10s %10s %10s %10s\n", "", "raw", "reference", "clean", "reference")
for name in keys(diagnostics.raw)
    @printf(
        "%-34s %10.2e %10.2e %10.2e %10.2e\n", name,
        diagnostics.raw[name], getproperty(cleaning_table, name)[1],
        diagnostics.clean[name], getproperty(cleaning_table, name)[2]
    )
end

#=
Cleaning lowers the three residuals by five to eight orders of magnitude, and
the two independently assembled evaluations then agree near machine
precision. With the raw matrices, the difference between them is not an
error of either evaluation: it measures the noise of the representations.

The starting gauge shows the same thing. [`read_w90_ibz`](@ref) projects
the `.iamn` trial matrix covariantly and Löwdin orthonormalizes it; with
the raw representations that gauge is covariant only to their noise,
[`covariance_residual`](@ref):
=#
@printf(
    "raw   %.2e\nclean %.2e\n",
    covariance_residual(sm_raw.gauges, sm_raw), covariance_residual(sm_clean.gauges, sm_clean)
)

#=
## Summary

- Representation noise is a convergence setting more than a precision limit:
  without `diago_full_acc`, the highest computed bands are the least accurate,
  and a calculation whose band count equals the window puts them at its top.
  Set `diago_full_acc = .true.`, or compute a few more bands than the window
  keeps.
- Load-time cleaning, on by default in [`read_w90_ibz`](@ref), removes what
  remains from the representations: projector, starting gauge, and the
  full-mesh and IBZ-factorized evaluations then agree to roundoff.
- Cleaning does not touch the overlaps; their Hermiticity residual
  ([`overlap_hermiticity_residual`](@ref)) stays a direct measure of how well
  the DFT run converged the states of the window.
=#
