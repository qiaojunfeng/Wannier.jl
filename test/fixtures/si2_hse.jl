@testmodule Si2HSE begin
    # The Si2_hse symmetry data most symmetry and IBZ localization tests start
    # from, built once per worker. Two variants of the little-group matrices:
    # `isym`/`sc` with the diagonal normalization alone, `isym_cleaned`/
    # `sc_cleaned` cleaned with the IBZ eigenvalues (as `read_w90_ibz` does).
    # Shared by every test item that sets it up: read them, never mutate them.
    # Nothing is exported, so a test item takes what it needs by name, e.g.
    # `(; kneighbors, sc) = Si2HSE`, and its own globals never collide.
    using Wannier, WannierIO, Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G)
    centers = [p.center for p in nnkp.projections]
    eigenvalues_ibz = read_eig(dataset"Si2_hse/Si2.ieig")

    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
    sc = SymmetryConstraint(kneighbors, BlochSymmetry(isym), WannierSymmetry(isym, centers))

    isym_cleaned = read_isym(dataset"Si2_hse/Si2.isym")
    clean_littlegroup_reps!(isym_cleaned.littlegroup_reps, eigenvalues_ibz)
    sc_cleaned = SymmetryConstraint(
        kneighbors, BlochSymmetry(isym_cleaned), WannierSymmetry(isym_cleaned, centers)
    )
end
