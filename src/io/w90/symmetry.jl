export read_w90_ibz

"""
    projection_centers(nnkp)

Fractional centers of the projections in a parsed `.nnkp` (`read_nnkp`
output): the `spinor_projections` block when present, else `projections`.
"""
function projection_centers(nnkp::AbstractDict)
    key = haskey(nnkp, "spinor_projections") ? "spinor_projections" : "projections"
    return [projection.center for projection in nnkp[key]]
end

"""
    read_w90_ibz(prefix; bloch_prefix=prefix, centers=nothing,
                 frozen_state_indices=nothing, frozen_states=nothing,
                 orthonormalize_projections=true, clean_representations=true,
                 orbital_reps=:analytic, atol_orbital_reps=1e-3)

Read the irreducible-mesh Wannier90 interface files and construct a
[`SymmetricModel`](@ref) ready for symmetry-constrained localization.

The files `prefix.nnkp`, `prefix.isym`, `prefix.iamn`, `prefix.win` and
`bloch_prefix.ieig`, `bloch_prefix.immn` must exist. The two Bloch-only files
(`.ieig`, `.immn`) depend on the DFT bands but not on the target projections,
so several targets on one mesh can share them through `bloch_prefix`. The
reader normalizes the little-group matrices, constructs the symmetry
constraint, reconstructs the full-mesh overlaps, eigenvalues, and initial
gauge, and uses the global b-vector ordering required by the symmetry
kernels.

By default, WF centers come from the projections in `.nnkp` (the
`spinor_projections` block when present, `projections` otherwise), restored
to full precision by [`snap_centers`](@ref) with the `atoms_frac` of `.win`
(the `.nnkp` prints five decimals, which does not preserve special Wyckoff
coordinates), frozen bands come from `dis_froz_min`/`dis_froz_max` in
`.win`, and the included states from its outer window `dis_win_min`/`dis_win_max`. Pass exact fractional `centers` to bypass the snapping. A fixed band
selection can be supplied through `frozen_state_indices`; alternatively,
`frozen_states` accepts a complete `n_bands × n_kpoints_fbz` Boolean mask.

`orbital_reps` selects the orbital representation matrices ``D(ĝ)`` of the
symmetry constraint. `:analytic` (default) computes them exactly from the
`.nnkp` projections with [`orbital_reps`](@ref) and checks them against the
matrices stored in `.isym`: a deviation larger than `atol_orbital_reps`
signals a convention mismatch and throws an `ArgumentError`, otherwise the
analytic matrices replace the file's, whose angular quadrature is off by up
to ``10^{-6}`` for 3-fold axes and floors the covariance residual of
symmetry-adapted gauges. When the `.nnkp` projections cannot be interpreted
(no projection block, `random` projections, unsupported orbitals) the file's
matrices are used with a warning. `:isym` always uses the file's matrices.
"""
function read_w90_ibz(
        prefix::AbstractString;
        bloch_prefix::AbstractString = prefix,
        centers = nothing,
        frozen_state_indices = nothing,
        frozen_states = nothing,
        orthonormalize_projections::Bool = true,
        clean_representations::Bool = true,
        orbital_reps::Symbol = :analytic,
        atol_orbital_reps::Real = 1.0e-3,
    )
    for path in (
            "$prefix.nnkp", "$prefix.isym", "$prefix.iamn", "$prefix.win",
            "$bloch_prefix.ieig", "$bloch_prefix.immn",
        )
        isfile(path) || error("$path file does not exist")
    end

    nnkp = read_nnkp("$prefix.nnkp")
    stencil_ibz = KSpaceStencil(
        nnkp["recip_lattice"], nnkp["kpoints"], nnkp["kpb_k"], nnkp["kpb_G"]
    )
    isym = read_isym("$prefix.isym")
    eigenvalues_ibz = read_eig("$bloch_prefix.ieig")
    if clean_representations
        clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues_ibz)
    else
        normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    end

    isym = _with_orbital_reps(
        isym, _select_orbital_reps(nnkp, isym, orbital_reps, atol_orbital_reps)
    )

    win = read_win("$prefix.win")
    target_centers = if isnothing(centers)
        snap_centers(projection_centers(nnkp), win["atoms_frac"])
    else
        collect(centers)
    end
    constraint = SymmetryConstraint(stencil_ibz, isym, target_centers)

    overlaps_ibz = read_mmn("$bloch_prefix.immn").M
    overlaps_fbz = reconstruct_overlaps(overlaps_ibz, constraint)
    eigenvalues_fbz = unfold_eigvals(
        eigenvalues_ibz, [collect(pair) for pair in constraint.fbz2ibz]
    )

    projections_ibz = read_amn("$prefix.iamn").A
    projections_ibz = project_covariant(projections_ibz, constraint)
    projections_fbz = reconstruct_gauges(projections_ibz, constraint)
    if orthonormalize_projections
        projections_fbz = lowdin_orthonormalize(projections_fbz)
    end

    nbands, nkpoints_fbz = size(eigenvalues_fbz)
    frozen = if !isnothing(frozen_states)
        isnothing(frozen_state_indices) || throw(
            ArgumentError("pass either frozen_states or frozen_state_indices, not both")
        )
        size(frozen_states) == size(eigenvalues_fbz) || throw(
            DimensionMismatch(
                "frozen_states must have size $(size(eigenvalues_fbz)), got $(size(frozen_states))"
            )
        )
        BitMatrix(frozen_states)
    elseif !isnothing(frozen_state_indices)
        frozen_mask = falses(nbands, nkpoints_fbz)
        frozen_mask[frozen_state_indices, :] .= true
        frozen_mask
    else
        frozen_max = get(win, "dis_froz_max", nothing)
        if isnothing(frozen_max)
            falses(nbands, nkpoints_fbz)
        else
            get_frozen_states(
                eigenvalues_fbz, frozen_max, get(win, "dis_froz_min", -Inf)
            )
        end
    end

    model = Model(
        Crystal(win["unit_cell_cart"], win["atoms_frac"]),
        globalize_bvector_ordering(stencil_ibz),
        overlaps_fbz,
        projections_fbz,
        eigenvalues_fbz,
        frozen,
        get_included_states(
            eigenvalues_fbz, get(win, "dis_win_max", Inf), get(win, "dis_win_min", -Inf)
        ),
    )
    return SymmetricModel(model, constraint)
end

"""
Orbital representation matrices for `read_w90_ibz`: the file's
(`choice = :isym`) or the analytic ones verified against the file
(`choice = :analytic`, falling back to the file's with a warning when the
`.nnkp` projections cannot be interpreted).
"""
function _select_orbital_reps(nnkp::AbstractDict, isym, choice::Symbol, atol::Real)
    choice === :isym && return isym.orbital_reps
    choice === :analytic || throw(
        ArgumentError("orbital_reps must be :analytic or :isym, got $(repr(choice))")
    )
    if !haskey(nnkp, "projections") && !haskey(nnkp, "spinor_projections")
        @warn "the .nnkp has no projection block; using the orbital representations of the .isym file"
        return isym.orbital_reps
    end
    analytic = try
        orbital_reps(nnkp, isym.symops)
    catch err
        err isa ArgumentError || rethrow()
        @warn "cannot build analytic orbital representations from the .nnkp projections; " *
            "using the orbital representations of the .isym file" exception = err
        return isym.orbital_reps
    end
    n_analytic, n_file = size(analytic[1].D, 1), size(isym.orbital_reps[1].D, 1)
    if n_analytic != n_file
        @warn "the .nnkp has $n_analytic projections but the .isym has $n_file Wannier " *
            "functions; using the orbital representations of the .isym file"
        return isym.orbital_reps
    end
    mismatch = orbital_reps_mismatch(analytic, isym.orbital_reps)
    mismatch <= atol || throw(
        ArgumentError(
            "the analytic orbital representations deviate from the .isym file by " *
                "$mismatch > atol_orbital_reps = $atol; the .nnkp projections and the " *
                ".isym matrices follow different conventions (pass orbital_reps = :isym " *
                "to use the file's matrices)",
        ),
    )
    return analytic
end

"""`isym` with its `orbital_reps` replaced (the struct is immutable)."""
function _with_orbital_reps(isym::WannierIO.Isym, reps::AbstractVector{<:WannierIO.OrbitalRep})
    return WannierIO.Isym(
        isym.header, isym.n_symops, isym.spinors, isym.symops, isym.nkpts_ibz,
        isym.kpoints_ibz, isym.n_bands, isym.littlegroup_reps, isym.n_wann,
        Vector(reps),
    )
end
