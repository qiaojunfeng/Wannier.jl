# Symmetry noise in the input files

```@meta
CurrentModule = Wannier
```

A crystal symmetry holds exactly, but the files a calculation is read from
hold it only as well as their numbers do. Rounded coordinates and loosely
converged states each leave a small violation, and that violation, not the
algorithm, then sets the floor of every symmetry check: the covariance of a
symmetry-adapted gauge, the degeneracies of interpolated bands, the agreement
of the full-mesh and IBZ evaluations of the spread.

This page lists where the noise comes from, what the readers remove on their
own, and what only better input files can remove.

## Sources

| source | size | where it enters | handled by |
|:-------|:-----|:----------------|:-----------|
| kpoints printed with 8 decimals in `.nnkp` (`0.14285714` for 1/7) | ``10^{-8}`` | the phases ``e^{-2πi\,\mathbf{k}·\mathbf{R}}`` of every Fourier sum and symmetry operation; about ``10^{-7}`` eV in interpolated bands, seen as splittings of protected degeneracies off the mesh | [`snap_kpoints`](@ref), on by default |
| lattice printed with 7 digits in `.nnkp`, projection centers and axes with fewer | ``10^{-8}`` tilt of rotation axes that are not along a principal axis of the strain, such as the in-plane twofold axes of a hexagonal cell | the orbital representations and the phases of the expansion matrices | [`snap_nnkp`](@ref) and [`snap_centers`](@ref), on by default |
| geometry printed with few digits in the DFT input | up to ``10^{-6}`` for threefold axes | the orbital representation matrices ``D(\hat{g})`` stored in `.isym` | analytic [`orbital_reps`](@ref), the default of [`read_w90_ibz`](@ref) |
| loosely converged states, usually the highest empty bands | set by the DFT thresholds | the little-group matrices ``d(\hat{h}, \mathbf{k})`` of `.isym`, and the overlaps | [`clean_littlegroup_reps!`](@ref) for the matrices, on by default; nothing for the overlaps |

## What the readers do

[`read_w90`](@ref) and [`read_w90_ibz`](@ref) restore what a file has only
rounded, from the file that has it exactly:

- **Kpoints.** Every kpoint of the `.win`, `.nnkp` and `.isym` is replaced by
  the nearest point of the `mp_grid` mesh ([`snap_kpoints`](@ref)).
- **Lattice and projections.** The `.nnkp` takes the lattice, kpoints and
  projections of the `.win` it was written from ([`snap_nnkp`](@ref)), and
  centers on special Wyckoff coordinates are snapped to simple fractions
  ([`snap_centers`](@ref)). The `.nnkp` then contributes only its neighbor
  tables and the list of projections.
- **Orbital representations.** With `orbital_reps = :analytic`, the default,
  [`read_w90_ibz`](@ref) computes ``D(\hat{g})`` exactly from the projections
  and uses the matrices of the `.isym` only as a check of the conventions
  ([`orbital_reps_mismatch`](@ref)). When the projections cannot be
  interpreted, the matrices of the file are used, with a warning.
- **Little-group representations.** With `clean_representations = true`, the
  default, each energy-multiplet block of ``d(\hat{h}, \mathbf{k})`` is made
  unitary and the products are made to obey the group law. Multiplets that
  the band window cuts are left as they are.

None of this changes the overlaps or the eigenvalues. A state that the DFT
run did not converge is not an exact eigenstate, and its overlaps do not fit
the symmetry however clean the representation matrices are.

## What to check

| quantity | function | zero when |
|:---------|:---------|:----------|
| unitarity of the stored ``d(\hat{h}, \mathbf{k})`` blocks | [`littlegroup_unitarity_residual`](@ref) | the states of the window are converged |
| ``M^{(\mathbf{k}+\mathbf{b},-\mathbf{b})} = M^{(\mathbf{k},\mathbf{b})\dagger}`` on the reconstructed full mesh | [`overlap_hermiticity_residual`](@ref) | the overlaps are those of exact eigenstates |
| analytic against stored ``D(\hat{g})`` | [`orbital_reps_mismatch`](@ref) | the geometry of the files is exact; a deviation of order one is a convention mismatch, not noise |
| covariance of an IBZ gauge | [`covariance_residual`](@ref) | the gauge is symmetry-adapted |
| symmetry of a full-mesh gauge | [`symmetry_residual`](@ref) | the gauge is symmetry-adapted |

The first three measure the input files; the last two measure a gauge, and
cannot go below the floor the first three set.

## Writing cleaner input files

- **Generate the `.nnkp` with Wannier.jl.** [`generate_nnkp`](@ref), or the
  `wannier nnkp` command, prints every real number at full precision, so the
  projection code reads the lattice, kpoints and projection axes without
  rounding.
- **Write the cell and the atomic positions with all their digits** in the
  DFT input, and the same numbers in the `.win`. This matters most for
  hexagonal and trigonal cells, where a rounded ``\sqrt{3}/2`` breaks the
  threefold axis.
- **Converge the states of the window.** With Quantum ESPRESSO, set
  `diago_full_acc = .true.` in the non-self-consistent run, or compute a few
  more bands than the window keeps: without it the highest computed bands are
  the least accurate.

The tutorial
[Representation noise: silicon with HSE](../examples/sawf_si_hse.md) measures
the last source on a dataset that keeps its noise on purpose, and shows what
load-time cleaning repairs and what it cannot.
