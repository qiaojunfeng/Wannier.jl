@testmodule ReconstructCheck begin
    using Wannier.Tools: reconstruct_fbz_files
    using WannierIO
    using LinearAlgebra

    export fbz_mismatch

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
