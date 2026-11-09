export read_w90_ibz

"""
    projection_centers(nnkp)

Fractional centers of the projections in a parsed `.nnkp` (`read_nnkp`
output): the `spinor_projections` block when present, else `projections`.
"""
function projection_centers(nnkp::WannierIO.Nnkp)
    projections = something(nnkp.spinor_projections, nnkp.projections)
    return [projection.center for projection in projections]
end

"""
    read_w90_ibz(prefix; centers=nothing,
                 orthonormalize_projections=true, clean_representations=true,
                 orbital_reps=:analytic, atol_orbital_reps=1e-3)

Read the Wannier90 files on the irreducible Brillouin zone (the IBZ files) and construct a
[`SymmetricModel`](@ref) ready for symmetry-constrained localization.

The files `prefix.nnkp`, `prefix.isym`, `prefix.iamn`, `prefix.win`,
`prefix.ieig` and `prefix.immn` must exist. The two Bloch-only files (`.ieig`,
`.immn`) depend on the DFT bands but not on the target projections; several
targets on one mesh share them by symlinking one copy into each target
directory. The reader normalizes the little-group matrices, constructs the
symmetry constraint, and keeps the overlaps, eigenvalues and initial gauge on
the IBZ kpoints; [`Model(::SymmetricModel)`](@ref) reconstructs the full mesh
when needed.

The full mesh is the `kpoints` block of `.win` and the irreducible points
are those of `.isym`, both restored to the exact `mp_grid` mesh by
[`snap_kpoints`](@ref): the `.nnkp` prints eight decimals and the `.isym`
ten, and a rounding of ``10^{-8}`` in a kpoint leaves symmetry defects of
order ``10^{-7}`` eV in every interpolant. The `.nnkp` contributes only the
neighbor tables and the projections.

By default, WF centers come from the projections in `.nnkp` (the
`spinor_projections` block when present, `projections` otherwise), restored
to full precision by [`snap_centers`](@ref) with the `atoms_frac` of `.win`
(the `.nnkp` prints five decimals, which does not preserve special Wyckoff
coordinates). With `atom_proj` of pw2wannier90 the `.nnkp` has no projection
block (`auto_projections`), and the optional `prefix.orb`
(`WannierIO.read_orb`) lists the atomic projectors of the `.iamn` columns:
their atoms, at full precision, are then the centers, frozen bands come from `dis_froz_min`/`dis_froz_max` in
`.win`, and the included states from its outer window `dis_win_min`/`dis_win_max`;
with `dis_froz_proj` both come from the projectability of `.iamn` averaged over
each degenerate multiplet, as in [`disentanglement_states`](@ref). Pass exact
fractional `centers` to bypass the snapping. To change the windows afterwards
use [`set_disentanglement_states!`](@ref), or edit `sm.frozen_states` in
place for a band selection no window describes.

`orbital_reps` selects the orbital representation matrices ``D(ĝ)`` of the
symmetry constraint. `:analytic` (default) computes them exactly from the
`.nnkp` projections with [`orbital_reps`](@ref) and checks them against the
matrices stored in `.isym` (from the `prefix.orb` projectors when the `.nnkp`
has no projection block): a deviation larger than `atol_orbital_reps`
signals a convention mismatch and throws an `ArgumentError`, otherwise the
analytic matrices replace the file's, whose entries carry the finite printed
digits of the geometry (up to ``10^{-6}`` for threefold axes) and floor the
covariance residual of symmetry-adapted gauges. When the `.nnkp` projections cannot be interpreted
(no projection block, `random` projections, unsupported orbitals) the file's
matrices are used with a warning (likewise without projection block and
`prefix.orb`). `:isym` always uses the file's matrices.

With `clean_representations = true` (default) the little-group matrices
``d(ĥ, k)`` are cleaned twice: [`clean_littlegroup_reps!`](@ref) makes every
energy-multiplet block of each matrix unitary, and the products are then
made to obey the group law ``d(ĝ) 𝒦_g[d(ĥ)] = ω(ĝ, ĥ) d(ĝĥ)`` with the factor
system of the operations, which the per-matrix cleaning leaves violated by
the noise of the data. Multiplets that the window truncates are left
untouched by both steps. Without the second step the covariance projector
and the Schur parametrization of a [`SymmetricModel`](@ref) disagree by
that noise. `false` only normalizes the diagonal phases.

The initial gauge is the covariant projection of `.iamn`, Löwdin
orthonormalized unless `orthonormalize_projections = false`; both steps
preserve covariance. With `false`, `sm.gauges` is generally not semi-unitary,
so quantities evaluated on it, such as [`spread`](@ref), are meaningless; it
serves only as a starting point for [`localize`](@ref), whose layouts
orthonormalize it (and enforce the frozen states) in `initial_variables`.
The two choices then give different starting points whenever there are
frozen states.
"""
function read_w90_ibz(
        prefix::AbstractString;
        centers = nothing,
        orthonormalize_projections::Bool = true,
        clean_representations::Bool = true,
        orbital_reps::Symbol = :analytic,
        atol_orbital_reps::Real = 1.0e-3,
    )
    for path in (
            "$prefix.nnkp", "$prefix.isym", "$prefix.iamn", "$prefix.win",
            "$prefix.ieig", "$prefix.immn",
        )
        isfile(path) || error("$path file does not exist")
    end

    nnkp = read_nnkp("$prefix.nnkp")
    win = read_win("$prefix.win")
    # the full mesh comes from the .win, restored to the exact mp_grid: the
    # .nnkp prints eight decimals, and the rounding would enter the phases of
    # every expansion matrix and Fourier sum (the .isym kpoints are restored
    # by BlochSymmetry)
    kpoints = snap_kpoints(win["kpoints"], win["mp_grid"])
    length(nnkp.kpoints) == length(kpoints) || error(
        "$prefix.nnkp and $prefix.win list different numbers of kpoints"
    )
    all(isapprox.(nnkp.kpoints, kpoints; atol = 1.0e-5)) ||
        error("$prefix.nnkp and $prefix.win list different kpoints")
    kneighbors = KpointNeighbors(
        reciprocal_lattice(win["unit_cell_cart"]), kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym("$prefix.isym")
    eigenvalues_ibz = read_eig("$prefix.ieig")
    if clean_representations
        clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues_ibz)
        _restore_group_law!(
            isym.littlegroup_reps, eigenvalues_ibz, isym.symops, BlochSymmetry(isym).kpoints_ibz;
            isym.spinors,
        )
    else
        normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    end

    # with atom_proj the .nnkp has no projection block; pw2wannier90 lists the
    # atomic projectors of the .iamn columns in prefix.orb instead
    orb = _read_orb_without_nnkp_projections(prefix, nnkp)
    reps = _select_orbital_reps(nnkp, orb, isym, win["unit_cell_cart"], orbital_reps, atol_orbital_reps)

    target_centers = if !isnothing(centers)
        collect(centers)
    elseif !isnothing(orb)
        [o.center for o in orb.orbitals]
    else
        snap_centers(projection_centers(nnkp), win["atoms_frac"])
    end
    wannier_symmetry = WannierSymmetry(isym.symops, reps, target_centers; isym.spinors)
    constraint = SymmetryConstraint(kneighbors, BlochSymmetry(isym), wannier_symmetry)

    # The .immn lists the neighbors of every IBZ kpoint in the global b order of
    # the stencil. Its headers name only the IBZ representative of k + b, which
    # does not identify b, so the order cannot be recovered from them: check it.
    immn = read_mmn("$prefix.immn")
    (; ikpb_fbz) = constraint.neighbor_stars
    immn.kpb_k == [first(constraint.kpoint_stars.fbz2ibz[ikf]) for ikf in ikpb_fbz] || error(
        "$prefix.immn does not list the neighbors in the b-vector order of $prefix.nnkp " *
            "at its first kpoint"
    )

    projections_ibz = read_amn("$prefix.iamn").A
    projectability_ibz = if get(win, "dis_froz_proj", false)
        # raw projections, averaged over each multiplet: the projectability of
        # one state of a degenerate multiplet is not symmetry invariant
        _multiplet_average(total_projectability(projections_ibz), eigenvalues_ibz)
    end
    projections_ibz = project_covariant(projections_ibz, constraint)
    # Löwdin commutes with the reconstruction U(kf) = 𝒦_f[U(ki) L], L unitary
    if orthonormalize_projections
        projections_ibz = lowdin_orthonormalize(projections_ibz)
    end

    frozen, included = disentanglement_states(
        eigenvalues_ibz, projectability_ibz; _disentanglement_keywords(win)...
    )

    return SymmetricModel(
        Crystal(win["unit_cell_cart"], win["atoms_frac"]), constraint,
        immn.M, projections_ibz, eigenvalues_ibz, frozen, included,
    )
end

# Average each column of `values` over the degenerate multiplets of the sorted
# eigenvalues `E`, grouped as in `clean_littlegroup_reps!`.
function _multiplet_average(values::AbstractMatrix, E::AbstractMatrix; atol_degeneracy::Real = 1.0e-4)
    size(values) == size(E) || throw(DimensionMismatch("values and E have different sizes"))
    out = similar(values, float(eltype(values)))
    for ik in axes(E, 2)
        first_band = 1
        for n in axes(E, 1)
            if n == size(E, 1) || E[n + 1, ik] - E[n, ik] > atol_degeneracy
                multiplet = first_band:n
                out[multiplet, ik] .= sum(view(values, multiplet, ik)) / length(multiplet)
                first_band = n + 1
            end
        end
    end
    return out
end

"""
Whether the `.nnkp` lists projections: wannier90 writes an empty block with
`auto_projections` (`atom_proj` of pw2wannier90).
"""
function _has_nnkp_projections(nnkp::WannierIO.Nnkp)
    projections = something(nnkp.spinor_projections, nnkp.projections, Some(nothing))
    return !isnothing(projections) && !isempty(projections)
end

"""
The `prefix.orb` of `read_w90_ibz` when the `.nnkp` lists no projections
(`atom_proj` of pw2wannier90) and the file exists, `nothing` otherwise.
"""
function _read_orb_without_nnkp_projections(prefix::AbstractString, nnkp::WannierIO.Nnkp)
    _has_nnkp_projections(nnkp) && return nothing
    path = "$prefix.orb"
    return isfile(path) ? read_orb(path) : nothing
end

"""
Orbital representation matrices for `read_w90_ibz`: the file's
(`choice = :isym`) or the analytic ones verified against the file
(`choice = :analytic`), from the `.nnkp` projections or, without them, from
the atomic projectors of `orb` (a `prefix.orb`, or `nothing`). Falls back to
the file's matrices with a warning when neither can be interpreted. The
Cartesian rotations come from `lattice`, the `.win` cell: the 7 digits of the
`.nnkp` lattice tilt the threefold rotations of a hexagonal cell by ~1e-8,
which the analytic matrices would carry into every covariance check.
"""
function _select_orbital_reps(
        nnkp::WannierIO.Nnkp, orb, isym, lattice::AbstractMatrix, choice::Symbol, atol::Real,
    )
    choice === :isym && return isym.orbital_reps
    choice === :analytic || throw(
        ArgumentError("orbital_reps must be :analytic or :isym, got $(repr(choice))")
    )
    if !_has_nnkp_projections(nnkp) && isnothing(orb)
        @warn "the .nnkp lists no projections and there is no .orb file; using the " *
            "orbital representations of the .isym file"
        return isym.orbital_reps
    end
    source = isnothing(orb) ? ".nnkp projections" : ".orb projectors"
    analytic = try
        projections = isnothing(orb) ?
            something(nnkp.spinor_projections, nnkp.projections) : orb.orbitals
        orbital_reps(projections, isym.symops, lattice)
    catch err
        err isa ArgumentError || rethrow()
        @warn "cannot build analytic orbital representations from the $source; " *
            "using the orbital representations of the .isym file" exception = err
        return isym.orbital_reps
    end
    n_analytic, n_file = size(analytic[1].D, 1), size(isym.orbital_reps[1].D, 1)
    if n_analytic != n_file
        @warn "the $source are $n_analytic orbitals but the .isym has $n_file Wannier " *
            "functions; using the orbital representations of the .isym file"
        return isym.orbital_reps
    end
    mismatch = orbital_reps_mismatch(analytic, isym.orbital_reps)
    mismatch <= atol || throw(
        ArgumentError(
            "the analytic orbital representations deviate from the .isym file by " *
                "$mismatch > atol_orbital_reps = $atol; the $source and the " *
                ".isym matrices follow different conventions (pass orbital_reps = :isym " *
                "to use the file's matrices)",
        ),
    )
    return analytic
end
