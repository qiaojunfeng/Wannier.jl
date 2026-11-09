export reconstruct_fbz_files

"""
    $(SIGNATURES)

Reconstruct the full-mesh `eig`, `amn`, `mmn` from the IBZ files.

Reconstruct the full-Brillouin-zone (FBZ) files from those computed in the
irreducible Brillouin zone (IBZ).

# Arguments
- `prefix`: prefix of the input files, e.g. `wannier`.
- `out_prefix`: prefix of the output files, default to be the same as `prefix`.

# Input files
- `prefix.nnkp`: nearest neighbor kpoint file.
- `prefix.isym`: symmetry operation file.
- `prefix.ieig`: eigenvalue file in IBZ.
- `prefix.iamn`: projection matrix in IBZ.
- `prefix.immn`: overlap matrix element file in IBZ.
- `prefix.orb`: the atomic projectors of `atom_proj`, read for their centers
    when the `nnkp` lists no projections.

# Output
- `prefix.eig`: eigenvalue file in FBZ.
- `prefix.amn`: projection matrix in FBZ.
- `prefix.mmn`: overlap matrix in FBZ, with the neighbors of each kpoint in
    the order of the input `nnkp` file.
"""
@command "ibz2fbz" function reconstruct_fbz_files(
        prefix::AbstractString, out_prefix::AbstractString = prefix
    )
    nnkp = read_nnkp("$prefix.nnkp")
    kneighbors = Wannier.KpointNeighbors(nnkp)

    isym = read_isym("$prefix.isym")
    # Preserve the legacy diagonal normalization without applying the optional,
    # energy-informed representation cleaning.
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)

    bloch_symmetry = Wannier.BlochSymmetry(isym)
    (; symops, littlegroup_reps, orbital_reps) = isym
    kpoints_ibz = bloch_symmetry.kpoints_ibz
    stars = Wannier.KpointStars(kneighbors.kpoints, kpoints_ibz, symops; kneighbors.kstencil.kgrid)
    f2i = stars.fbz2ibz

    # eig
    Ei = read_eig("$prefix.ieig")
    Ef = Wannier.reconstruct_eigenvalues(Ei, f2i)
    write_eig("$out_prefix.eig", Ef)

    # amn
    Ai = WannierIO.read_amn("$prefix.iamn").A
    # The factor exp(-i kᵢ R_{n'}) appearing in CPC Eq. 9
    centers = _projection_centers(prefix, nnkp)
    Rs = Wannier.orbital_translations(symops, orbital_reps, centers)
    Asymm = Wannier.symmetrize_gauges(Ai, kpoints_ibz, symops, littlegroup_reps, orbital_reps, Rs)
    Af = Wannier.reconstruct_gauges(Asymm, kpoints_ibz, f2i, symops, orbital_reps, Rs)
    write_amn("$out_prefix.amn", Af)

    # mmn
    # The IBZ mmn lists the neighbors of every IBZ kpoint in the global b order
    # of the stencil, i.e. the order of the nnkp file at its first kpoint.
    mmn_i = read_mmn("$prefix.immn")
    neighbor_stars = Wannier.NeighborStars(kneighbors, stars, bloch_symmetry)
    mmn_i.kpb_k == [first(f2i[ikf]) for ikf in neighbor_stars.ikpb_fbz] ||
        error("$prefix.immn does not list the neighbors in the b-vector order of $prefix.nnkp")
    Mf = Wannier.reconstruct_overlaps(mmn_i.M, stars, neighbor_stars, bloch_symmetry)
    order = Wannier.bvector_order(kneighbors, nnkp.kpb_k, nnkp.kpb_G)
    write_mmn("$out_prefix.mmn", Mf, kneighbors; order)

    return nothing
end

# The centers of the projections of the `.iamn` columns: the `nnkp` projections
# (spinor runs list them in the `spinor_projections` block) or, with `atom_proj`,
# whose `nnkp` lists none, the atomic projectors of `prefix.orb`
function _projection_centers(prefix::AbstractString, nnkp::WannierIO.Nnkp)
    orb = Wannier._read_orb_without_nnkp_projections(prefix, nnkp)
    isnothing(orb) || return [o.center for o in orb.orbitals]
    Wannier._has_nnkp_projections(nnkp) || throw(
        ArgumentError("$prefix.nnkp lists no projections and there is no $prefix.orb to take their centers from")
    )
    return [p.center for p in something(nnkp.spinor_projections, nnkp.projections)]
end
