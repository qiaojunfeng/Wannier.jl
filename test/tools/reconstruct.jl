@testmodule ReconstructCheck begin
    import Wannier
    using Wannier.Tools: reconstruct_fbz_files
    using WannierIO
    using LinearAlgebra

    export fbz_mismatch, opengrid_mismatch

    """
    Reconstruct the full-mesh files from the IBZ files `ibz_prefix.{isym,ieig,immn,iamn,nnkp}`
    and compare them with the full-mesh files `fbz_prefix.{eig,amn,mmn}`, written on the
    kpoints of the IBZ nnkp. The reconstructed states differ from those of the reference by a
    unitary gauge at each kpoint, which the singular values of `A(k)` and `M(k, b)` do not
    see. Returns the largest mismatches, and whether the reconstructed mmn lists the
    neighbors in the order of the nnkp.
    """
    function fbz_mismatch(ibz_prefix, fbz_prefix)
        nnkp = Wannier.read_nnkp("$ibz_prefix.nnkp")
        kneighbors = Wannier.KpointNeighbors(nnkp)
        return mktempdir() do directory
            out = joinpath(directory, "out")
            reconstruct_fbz_files(ibz_prefix, out)
            eig = maximum(abs, read_eig("$out.eig") - read_eig("$fbz_prefix.eig"))
            A, A_ref = read_amn("$out.amn").A, read_amn("$fbz_prefix.amn").A
            amn = maximum(norm(svdvals(A[:, :, ik]) - svdvals(A_ref[:, :, ik])) for ik in axes(A, 3))
            # both overlaps in the b order of the stencil
            mmn, mmn_ref = read_mmn("$out.mmn"), read_mmn("$fbz_prefix.mmn")
            stencil_order(f) = Wannier.invpermute_bvectors(f.M, Wannier.bvector_order(kneighbors, f.kpb_k, f.kpb_G))
            M, M_ref = stencil_order(mmn), stencil_order(mmn_ref)
            overlap = maximum(
                norm(svdvals(M[:, :, ib, ik]) - svdvals(M_ref[:, :, ib, ik])) for ib in axes(M, 3), ik in axes(M, 4)
            )
            (; eig, amn, mmn = overlap, order = mmn.kpb_k == nnkp.kpb_k)
        end
    end

    """
    Compare the full mesh reconstructed from the IBZ files `ibz_prefix` entry by entry with
    the files `og_prefix.{eig,amn,mmn,nnkp}` that `open_grid.x` + pw2wannier90 produce from
    the same IBZ wavefunctions. open_grid builds ψ(kf) = s ĝ′ ψ(ki) with its own choice of
    ĝ′ among the operations that map ki to kf, and its own spinor sign s = ±1; both are read
    off `A(kf)`, which must single out one (ĝ′, s). With ĝ₀ the operation of the
    reconstruction and ĝ₀⁻¹ĝ′ = c ĥ (ĥ in the little group of ki), the open_grid states are
    ψ(kf) T(kf) with T = s 𝒦₀[c d(ĥ, ki)], so that A′ = T†A and M′(k, b) = T(k)† M(k, b) T(k+b).
    Returns the largest mismatches and whether every (ĝ′, s) was unique.
    """
    function opengrid_mismatch(ibz_prefix, og_prefix)
        nnkp = Wannier.read_nnkp("$ibz_prefix.nnkp")
        kneighbors = Wannier.KpointNeighbors(nnkp)
        isym = read_isym("$ibz_prefix.isym")
        Wannier.normalize_diagonal_littlegroup_reps!(isym.littlegroup_reps)
        bloch_symmetry = Wannier.BlochSymmetry(isym)
        (; symops, littlegroup_reps, orbital_reps) = isym
        kpoints_ibz = bloch_symmetry.kpoints_ibz
        stars = Wannier.KpointStars(kneighbors.kpoints, kpoints_ibz, symops; kneighbors.kstencil.kgrid)
        centers = [p.center for p in something(nnkp.spinor_projections, nnkp.projections)]
        Rs = Wannier.orbital_translations(symops, orbital_reps, centers)
        A_ibz = Wannier.symmetrize_gauges(read_amn("$ibz_prefix.iamn").A, kpoints_ibz, symops, littlegroup_reps, orbital_reps, Rs)
        A = Wannier.reconstruct_gauges(A_ibz, kpoints_ibz, stars.fbz2ibz, symops, orbital_reps, Rs)
        M = Wannier.reconstruct_overlaps(read_mmn("$ibz_prefix.immn").M, stars, Wannier.NeighborStars(kneighbors, stars, bloch_symmetry), bloch_symmetry)
        E = Wannier.reconstruct_eigenvalues(read_eig("$ibz_prefix.ieig"), stars.fbz2ibz)

        # open_grid writes the same mesh in its own coordinates (wrapped into [-1/2, 1/2)):
        # its kpoints matched to ours, its overlaps in the b order of the stencil
        kpoints_og = Wannier.read_nnkp("$og_prefix.nnkp").kpoints
        f2o = Wannier.match_kpoints(stars.kpoints_fbz, kpoints_og)
        A_og, mmn_og = read_amn("$og_prefix.amn").A, read_mmn("$og_prefix.mmn")
        M_og = Wannier.invpermute_bvectors(mmn_og.M, Wannier.bvector_order(kneighbors, kpoints_og, mmn_og.kpb_k, mmn_og.kpb_G))
        eig = maximum(abs, E - read_eig("$og_prefix.eig")[:, f2o])

        ig2jh = Wannier._littlegroup_positions(bloch_symmetry)
        unique = true
        T = map(eachindex(f2o)) do ikf
            iki, ig0 = stars.fbz2ibz[ikf]
            ki = kpoints_ibz[iki]
            choices = [
                (ig, s) for ig in eachindex(symops) for s in (1, -1)
                    if Wannier.isequivalent(Wannier.rotate_kpoint(ki, symops[ig]), stars.kpoints_fbz[ikf]) &&
                    maximum(abs, s * Wannier.reconstruct_gauges(A_ibz, kpoints_ibz, [(iki, ig)], symops, orbital_reps, Rs)[:, :, 1] - A_og[:, :, f2o[ikf]]) < 1.0e-6
            ]
            length(choices) == 1 || (unique = false; return fill(complex(NaN), size(A, 1), size(A, 1)))
            ig, s = only(choices)
            ih, factor, T_lat = Wannier.compose_symops(Wannier.isspinor(bloch_symmetry), symops, [ig0, ig], [true, false])
            cd = factor * cispi(2 * dot(ki, T_lat)) * bloch_symmetry.littlegroup_d[iki][ig2jh[iki][ih]]
            s * (symops[ig0].time_reversal ? conj(cd) : cd)
        end
        amn = maximum(maximum(abs, T[ikf]' * A[:, :, ikf] - A_og[:, :, f2o[ikf]]) for ikf in eachindex(f2o))
        mmn = maximum(
            maximum(abs, T[ikf]' * M[:, :, ib, ikf] * T[kneighbors.kpb_k[ib, ikf]] - M_og[:, :, ib, f2o[ikf]])
                for ib in axes(M, 3), ikf in axes(M, 4)
        )
        return (; eig, amn, mmn, unique)
    end
end

@testitem "reconstruct_fbz_files matches the symWannier reconstruction of Si2_hse" setup = [ReconstructCheck] begin
    using Wannier.Datasets

    # the full-mesh Si2_hse files were reconstructed from the same IBZ files by
    # symWannier, so this compares two implementations of the reconstruction
    mktempdir() do directory
        prefix = joinpath(directory, "Si2")
        for extension in ("isym", "ieig", "immn", "iamn")
            symlink(joinpath(dirname(dataset"Si2_hse/Si2.isym"), "Si2.$extension"), "$prefix.$extension")
        end
        symlink(dataset"Si2_hse/outputs/Si2.nnkp", "$prefix.nnkp")
        mismatch = fbz_mismatch(prefix, joinpath(dirname(dataset"Si2_hse/Si2.eig"), "Si2"))
        @test mismatch.order
        @test mismatch.eig == 0
        @test mismatch.amn < 1.0e-10
        @test mismatch.mmn < 1.0e-10
    end
end

@testitem "reconstruct_fbz_files matches independent full-mesh pw2wannier90 runs with spinors" setup = [ReconstructCheck] begin
    using Wannier.Datasets

    # IBZ and full-mesh routes from one SCF on a coarse mesh: ZrSiS (nonsymmorphic,
    # time reversal with Kramers pairs) and ferromagnetic Fe (time reversal only
    # combined with a rotation); the two NSCF runs diagonalize independently
    for (dataset_dir, seedname) in ((dataset"ZrSiS_soc", "ZrSiS"), (dataset"Fe_soc_sawf", "Fe"))
        test_dir = joinpath(dataset_dir, "test")
        mismatch = fbz_mismatch(joinpath(test_dir, "ibz", seedname), joinpath(test_dir, "fbz", seedname))
        @test mismatch.order
        @test mismatch.eig < 1.0e-8
        @test mismatch.amn < 1.0e-6
        @test mismatch.mmn < 1.0e-6
    end
end

@testitem "reconstruct_fbz_files matches open_grid.x entry by entry with spinors" setup = [ReconstructCheck] begin
    using Wannier.Datasets

    # open_grid.x unfolds the IBZ wavefunctions of the same run, so every entry agrees once
    # its choice of operation and spinor sign is taken; ZrSiS only, since open_grid.x
    # produces inconsistent overlaps for the magnetic operations of Fe
    test_dir = joinpath(dataset"ZrSiS_soc", "test")
    mismatch = opengrid_mismatch(joinpath(test_dir, "ibz", "ZrSiS"), joinpath(test_dir, "opengrid", "ZrSiS"))
    @test mismatch.unique
    @test mismatch.eig < 1.0e-10
    @test mismatch.amn < 1.0e-6
    @test mismatch.mmn < 1.0e-6
end

@testitem "reconstruct_fbz_files takes the atom_proj centers from prefix.orb" begin
    using Wannier.Datasets
    using Wannier.Tools: reconstruct_fbz_files
    using WannierIO: read_amn

    # with atom_proj the nnkp lists no projections: the centers come from GaAs.orb, and
    # the reconstructed amn is the full-mesh gauge of the IBZ model with raw projections
    source = joinpath(dataset"GaAs_soc", "atom_proj")
    mktempdir() do directory
        for file in readdir(source)
            symlink(realpath(joinpath(source, file)), joinpath(directory, file))
        end
        prefix = joinpath(directory, "GaAs")
        reconstruct_fbz_files(prefix, joinpath(directory, "out"))
        sm = read_w90_ibz(prefix; orthonormalize_projections = false)
        A = read_amn(joinpath(directory, "out.amn")).A
        @test size(A) == (40, 16, 512)
        @test maximum(abs, A - Wannier.Model(sm).gauges) < 1.0e-9   # 5e-11

        rm("$prefix.orb")
        @test_throws ArgumentError reconstruct_fbz_files(prefix, joinpath(directory, "out"))
    end
end
