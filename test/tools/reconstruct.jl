@testitem "reconstruct_fbz_files matches the full-mesh files of pw2wannier90" begin
    using Wannier.Datasets
    using Wannier.Tools: reconstruct_fbz_files
    using WannierIO
    using LinearAlgebra

    mktempdir() do directory
        prefix = joinpath(directory, "Si2")
        for extension in ("isym", "ieig", "immn", "iamn")
            symlink(joinpath(dirname(dataset"Si2_hse/Si2.isym"), "Si2.$extension"), "$prefix.$extension")
        end
        symlink(dataset"Si2_hse/outputs/Si2.nnkp", "$prefix.nnkp")
        out_prefix = joinpath(directory, "out")
        reconstruct_fbz_files(prefix, out_prefix)

        @test read_eig("$out_prefix.eig") == read_eig(dataset"Si2_hse/Si2.eig")

        # the reconstructed states differ from those of pw2wannier90 by a
        # unitary gauge at each kpoint, which the singular values do not see
        A = read_amn("$out_prefix.amn").A
        A_ref = read_amn(dataset"Si2_hse/Si2.amn").A
        @test maximum(norm(svdvals(A[ik]) - svdvals(A_ref[ik])) for ik in eachindex(A)) < 1.0e-10

        # the reference lists the neighbors in its own order: match by (k+b, G)
        mmn = read_mmn("$out_prefix.mmn")
        mmn_ref = read_mmn(dataset"Si2_hse/Si2.mmn")
        @test mmn.kpb_k == read_nnkp("$prefix.nnkp").kpb_k
        mismatch = 0.0
        for ik in axes(mmn.kpb_k, 2), ib in axes(mmn.kpb_k, 1)
            jb = findfirst(
                j -> (mmn_ref.kpb_k[j, ik], mmn_ref.kpb_G[j, ik]) == (mmn.kpb_k[ib, ik], mmn.kpb_G[ib, ik]),
                axes(mmn_ref.kpb_k, 1),
            )
            mismatch = max(mismatch, norm(svdvals(mmn.M[:, :, ib, ik]) - svdvals(mmn_ref.M[:, :, jb, ik])))
        end
        @test mismatch < 1.0e-10
    end
end
