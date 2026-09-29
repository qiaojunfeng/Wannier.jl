function compute_MU_Mt!(
        MU::AbstractArray{<:Number, 4},
        Mt::AbstractArray{<:Number, 4},
        neighbors,
        M::AbstractArray{<:Number, 4},
        U::AbstractArray{<:Number, 3},
    )
    kpb_k = neighbors.kpb_k
    n_bvecs = size(kpb_k, 1)

    @inbounds for ik in axes(U, 3)
        Uk = view(U, :, :, ik)
        for ib in 1:n_bvecs
            ikpb = kpb_k[ib, ik]
            Ukpb = view(U, :, :, ikpb)
            MUkb = view(MU, :, :, ib, ik)
            Mtkb = view(Mt, :, :, ib, ik)
            mul!(MUkb, view(M, :, :, ib, ik), Ukpb)
            mul!(Mtkb, Uk', MUkb)
        end
    end
    return MU, Mt
end

function compute_MU_Mt!(workspace, neighbors, M, U)
    return compute_MU_Mt!(workspace.MU, workspace.Mt, neighbors, M, U)
end
