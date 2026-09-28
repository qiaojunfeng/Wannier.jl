export unfold

"""
    $(SIGNATURES)

Unfold the files computed in the irreducible Brillouin zone (IBZ) to the
full Brillouin zone (FBZ).

Ref: T. Koretsune, CPC 2023, 108645.
https://doi.org/10.1016/j.cpc.2022.108645

# Arguments
- `prefix`: prefix of the input files, e.g. `wannier`.
- `out_prefix`: prefix of the output files, default to be the same as `prefix`.

# Input files
- `prefix.nnkp`: nearest neighbor kpoint file.
- `prefix.isym`: symmetry operation file.
- `prefix.ieig`: eigenvalue file in IBZ.
- `prefix.iamn`: projection matrix in IBZ.
- `prefix.immn`: overlap matrix element file in IBZ.

# Output
- `prefix.eig`: eigenvalue file in FBZ.
- `prefix.amn`: projection matrix in FBZ.
- `prefix.mmn`: overlap matrix in FBZ, with the neighbors of each kpoint in
    the order of the input `nnkp` file.
"""
function unfold(
        prefix::AbstractString, out_prefix::AbstractString = prefix
    )
    nnkp = read_nnkp("$prefix.nnkp")
    kstencil = Wannier.KSpaceStencil(
        nnkp["recip_lattice"], nnkp["kpoints"], nnkp["kpb_k"], nnkp["kpb_G"]
    )

    isym = read_isym("$prefix.isym")
    # Preserve the legacy diagonal normalization without applying the optional,
    # energy-informed representation cleaning.
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)

    kpoints_ibz = isym.kpoints_ibz
    symops = isym.symops
    littlegroup_reps = isym.littlegroup_reps
    orbital_reps = isym.orbital_reps

    f2i = map_fbz_to_ibz(kstencil.kpoints, kpoints_ibz, symops)

    # eig
    Ei = read_eig("$prefix.ieig")
    Ef = Wannier.unfold_eigvals(Ei, f2i)
    write_eig("$out_prefix.eig", Ef)

    # amn
    Ai = WannierIO.read_amn("$prefix.iamn").A
    # The factor exp(-i kᵢ R_{n'}) appearing in CPC Eq. 9
    centers = [p.center for p in nnkp["projections"]]
    Rs = Wannier.find_wf_symmetry_translations(centers, symops, orbital_reps)
    Asymm = Wannier.symmetrize_gauges(Ai, kpoints_ibz, symops, littlegroup_reps, orbital_reps, Rs)
    Af = Wannier.unfold_gauges(Asymm, kpoints_ibz, f2i, symops, orbital_reps, Rs)
    write_amn("$out_prefix.amn", Af)

    # mmn
    # The IBZ mmn lists the neighbors of every IBZ kpoint in the global b order
    # of the stencil, i.e. the order of the nnkp file at its first kpoint.
    mmn_i = read_mmn("$prefix.immn")
    Mf = Wannier.reconstruct_overlaps(
        mmn_i.M, mmn_i.kpb_k, mmn_i.kpb_G, kpoints_ibz,
        get_bvectors(kstencil; fractional = true), kstencil.kpoints,
        f2i, isym.spinors, symops, littlegroup_reps,
    )
    order = Wannier.bvector_order(kstencil, nnkp["kpb_k"], nnkp["kpb_G"])
    write_mmn("$out_prefix.mmn", Mf, kstencil; order)

    return nothing
end
