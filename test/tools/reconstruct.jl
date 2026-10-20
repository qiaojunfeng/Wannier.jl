@testmodule ReconstructCheck begin
    import Wannier
    using Wannier.Tools: reconstruct_fbz_files
    using WannierIO
    using LinearAlgebra

    export fbz_mismatch, opengrid_mismatch

    """
    Reconstruct the full-mesh files from the IBZ files `ibz_prefix.{isym,ieig,immn,iamn,nnkp}`
    and compare them with the full-mesh files `fbz_prefix.{eig,amn,mmn}`. The reconstructed
    states differ from those of the reference by a unitary gauge at each kpoint, which the
    singular values of `A(k)` and `M(k, b)` do not see; the reference may list the neighbors
    in its own order, so they are matched by (k+b, G). Returns the largest mismatches.
    """
    function fbz_mismatch(ibz_prefix, fbz_prefix)
        return mktempdir() do directory
            out = joinpath(directory, "out")
            reconstruct_fbz_files(ibz_prefix, out)
            eig = maximum(abs, read_eig("$out.eig") - read_eig("$fbz_prefix.eig"))
            A, A_ref = read_amn("$out.amn").A, read_amn("$fbz_prefix.amn").A
            amn = maximum(norm(svdvals(A[:, :, ik]) - svdvals(A_ref[:, :, ik])) for ik in axes(A, 3))
            mmn, mmn_ref = read_mmn("$out.mmn"), read_mmn("$fbz_prefix.mmn")
            order = mmn.kpb_k == read_nnkp("$ibz_prefix.nnkp").kpb_k
            overlap = 0.0
            for ik in axes(mmn.kpb_k, 2), ib in axes(mmn.kpb_k, 1)
                jb = findfirst(
                    j -> (mmn_ref.kpb_k[j, ik], mmn_ref.kpb_G[j, ik]) == (mmn.kpb_k[ib, ik], mmn.kpb_G[ib, ik]),
                    axes(mmn_ref.kpb_k, 1),
                )
                overlap = max(overlap, norm(svdvals(mmn.M[:, :, ib, ik]) - svdvals(mmn_ref.M[:, :, jb, ik])))
            end
            (; eig, amn, mmn = overlap, order)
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

        # open_grid lists the same mesh in its own coordinates (wrapped into [-1/2, 1/2))
        kpoints_og = Wannier.read_nnkp("$og_prefix.nnkp").kpoints
        same(a, b) = all(x -> abs(x - round(x)) < 1.0e-8, a - b)
        f2o = [findfirst(q -> same(q, k), kpoints_og) for k in stars.kpoints_fbz]
        A_og, mmn_og = read_amn("$og_prefix.amn").A, read_mmn("$og_prefix.mmn")
        eig = maximum(abs, E - read_eig("$og_prefix.eig")[:, f2o])

        ig2jh = Wannier._littlegroup_positions(bloch_symmetry)
        unique = true
        T = map(eachindex(f2o)) do ikf
            iki, ig0 = stars.fbz2ibz[ikf]
            ki = kpoints_ibz[iki]
            choices = [
                (ig, s) for ig in eachindex(symops) for s in (1, -1)
                    if same(Wannier.rotate_kpoint(ki, symops[ig]), stars.kpoints_fbz[ikf]) &&
                    maximum(abs, s * Wannier.reconstruct_gauges(A_ibz, kpoints_ibz, [(iki, ig)], symops, orbital_reps, Rs)[:, :, 1] - A_og[:, :, f2o[ikf]]) < 1.0e-6
            ]
            length(choices) == 1 || (unique = false; return fill(complex(NaN), size(A, 1), size(A, 1)))
            ig, s = only(choices)
            ih, factor, T_lat = Wannier.compose_symops(Wannier.isspinor(bloch_symmetry), symops, [ig0, ig], [true, false])
            cd = factor * cispi(2 * dot(ki, T_lat)) * bloch_symmetry.littlegroup_d[iki][ig2jh[iki][ih]]
            s * (symops[ig0].time_reversal ? conj(cd) : cd)
        end
        amn = maximum(maximum(abs, T[i]' * A[:, :, i] - A_og[:, :, f2o[i]]) for i in eachindex(f2o))
        recip = kneighbors.kstencil.recip_lattice
        mmn = 0.0
        for ikf in axes(M, 4), ib in axes(M, 3)
            b = inv(recip) * kneighbors.kstencil.bvectors[ib]
            io = f2o[ikf]
            jb = findfirst(j -> isapprox(kpoints_og[mmn_og.kpb_k[j, io]] + mmn_og.kpb_G[j, io] - kpoints_og[io], b; atol = 1.0e-8), axes(mmn_og.kpb_k, 1))
            ikb = findfirst(q -> same(q, stars.kpoints_fbz[ikf] + b), stars.kpoints_fbz)
            mmn = max(mmn, maximum(abs, T[ikf]' * M[:, :, ib, ikf] * T[ikb] - mmn_og.M[:, :, jb, io]))
        end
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
