# to extend these methods
import WannierIO: write_chk

"""
    $(SIGNATURES)

Write a `Model` to a wannier90 `chk` file.

# Arguments
- `filename`: filename of the `.chk` file
- `model`: a `Model` struct
- `U`: gauge transformation matrices, default is `model.U`.

# Keyword Arguments
- `exclude_bands`: a list of band indices to be excluded.
- `binary`: write the `chk` file in binary format
- `header`: header of the `chk` file

!!! note

    The `exclude_bands` is totally not used throughout the code.
    However, if one want to use wannier90 to restart from the written `chk` file,
    the `exclude_bands` must be consistent with that in wannier90 `win` file.
    The wannier90 `exclude_bands` input parameter in only used in the pw2wannier90
    step to remove some bands (usually semicore states) when computing `amn`/`mmn`/`eig`
    files, therefore this `exclude_bands` is totally irrelevant to our `Model` struct.
"""
function write_chk(
        filename::AbstractString,
        model::Model,
        gauges::AbstractArray{<:Complex, 3} = model.gauges;
        exclude_bands::AbstractVector = default_exclude_bands(),
        binary::Bool = false,
        header = default_header(),
    )
    checkpoint = "postwann"
    have_disentangled = isentangled(model)
    Ω = spread(model, gauges)

    Udis, Uml = _w90_gauge_split(model, gauges)
    have_disentangled && (Udis = _w90_dis_order(Udis, model.included_states))
    # the chk file indexes the neighbors in the per-kpoint order of wannier90
    overlaps = permute_bvectors(
        transform_gauge(model.overlaps, kpb_k(model), gauges),
        w90_bvector_order(model.kneighbors),
    )

    chk = WannierIO.Chk(
        header,
        exclude_bands,
        real_lattice(model),
        reciprocal_lattice(model),
        kgrid(model),
        kpoints(model),
        checkpoint,
        have_disentangled,
        Ω.ΩI,
        model.included_states,
        Udis,
        Uml,
        overlaps,
        Ω.r,
        Ω.ω,
    )

    return WannierIO.write_chk(filename, chk; binary)
end

"""
    $(SIGNATURES)

Construct a `Model` from a `WannierIO.Chk` struct.

# Arguments
- `chk`: a `WannierIO.Chk` struct

# Keyword Arguments
- `kmesh_tol`: wannier90's `kmesh_tol` of the calculation, to regenerate its
    b-vectors
- `atol_hermiticity`: tolerance of the check that the overlaps satisfy
    ``M(\\mathbf{k}+\\mathbf{b}, -\\mathbf{b}) = M(\\mathbf{k}, \\mathbf{b})^†``
    ([`overlap_hermiticity_residual`](@ref)); a violation throws an
    `ArgumentError`, since it means the neighbors of the `chk` are not in
    the per-kpoint order of released wannier90

!!! warning

    The `Chk` struct does not contain eigenvalues, and the `Model.E`
    will be set to zeros.

    Moreover, the `M` matrix in `Chk` is already rotated by the gauge
    transformation, thus by default, the `U` matrix is set to identity.
    Note that although maximal localization, or disentanglement (after
    frozen states are chosen), do not require eigenvalues (so the user
    can still Wannierize the `Model`), it is required when writing the
    `Model` to a `chk` file, in [`write_chk`](@ref).

    Additionally, be careful that the `M` matrix is rotated, and this
    rotation needs to make sure that the rotated Hamiltonian is diagonal
    so that `E` stores the diagonal eigenvalues of the Hamiltonian.
"""
function Model(
        chk::WannierIO.Chk; kmesh_tol::Union{Nothing, Real} = nothing,
        atol_hermiticity = 1.0e-6,
    )
    crystal = Crystal(chk.lattice, Vec3{Float64}[], String[])
    @warn "chk file does not contain info on atom positions and labels, set them to empty"

    # I try to generate bvectors, but it might happen that the generated bvectors
    # are different from the calculation corresponding to the chk file,
    # e.g. kmesh_tol is different
    kstencil, atol = _kspace_stencil_with_tol(
        chk.recip_lattice, chk.kgrid, chk.kpoints, default_kstencil_algo(); atol = kmesh_tol
    )
    # the chk does not record `gamma_only`; half of the b-vectors at the Γ
    # point alone means it
    if chk.n_kpts == 1 && n_bvectors(kstencil) == 2 * chk.n_bvecs
        kstencil, atol = _kspace_stencil_with_tol(
            chk.recip_lattice, chk.kgrid, chk.kpoints, default_kstencil_algo();
            atol = kmesh_tol, gamma_only = true,
        )
    end
    kneighbors = KpointNeighbors(kstencil, chk.kpoints)
    @warn "The generated bvectors might be different from that used in the " *
        "chk file, if the wannier90 input parameter `kmesh_tol` is different from " *
        "its default value."
    @assert n_bvectors(kstencil) == chk.n_bvecs "n_bvecs different from chk file"

    # the model lives in the Wannier gauge, with n_wann states per kpoint
    frozen_states = falses(chk.n_wann, chk.n_kpts)
    @warn "chk file does not contain info on frozen bands, set all to false"

    # the M in chk is already rotated by the U matrix, and indexes the
    # neighbors in the per-kpoint order of wannier90
    overlaps = invpermute_bvectors(chk.M, w90_bvector_order(kneighbors; atol))
    residual = overlap_hermiticity_residual(overlaps, kneighbors)
    residual <= atol_hermiticity || throw(
        ArgumentError(
            "the chk overlaps violate M(k+b, -b) = M(k, b)' by $residual: they are not " *
                "in the per-kpoint neighbor order of wannier90, e.g. a chk of a wannier90 " *
                "development build of 2024-04 to 2025-11, which lists the neighbors in one " *
                "global order, or one written with a different kmesh_tol",
        ),
    )
    # set U matrix as identity
    T = eltype(overlaps)
    gauges = identity_gauge(T, chk.n_wann, chk.n_kpts)
    @warn "chk file only contains `overlaps` matrix rotated by the gauge " *
        "transformation, thus the `gauges` matrix is set to identity."

    # no eig in chk file
    eigenvalues = zeros(real(T), chk.n_wann, chk.n_kpts)
    @warn "chk file does not contain energy eigenvalues, set all to zero"

    return Model(
        crystal,
        kneighbors,
        overlaps,
        gauges,
        eigenvalues,
        frozen_states,
    )
end

"""
The wannier90 pair `(Udis, Uml)` of `gauges`, with `Udis * Uml = gauges`: for
an entangled `model`, the disentanglement gauge `Udis` rotates the Hamiltonian
to a diagonal one, as wannier90 requires of its `chk`; for an
isolated one, `Udis` is unused and zero, as in a `chk`, and `Uml = gauges`.
"""
function _w90_gauge_split(model::Model, gauges::AbstractArray{<:Complex, 3})
    if isentangled(model)
        # W90 has a special convention that the rotated Hamiltonian (by the Udis),
        # i.e., the Hamiltonian rotated by the gauge matrix from disentanglement,
        # needs to be diagonal. If I just store the whole unitary matrices Uᵈ*Uml
        # into the Udis of chk, W90 will interpolate wrongly the band structure from
        # the written chk file.
        # Here, I first diagonalize the Hamiltonian Udis' * E * Udis, and store the
        # corresponding rotations into the Uml part of chk, to satisfy such convention.
        @assert !iszero(model.eigenvalues) "E is all zero, cannot write chk file"

        H = transform_gauge(model.eigenvalues, gauges)
        if all(ik -> isdiag(view(H, :, :, ik)), axes(H, 3))
            # Udis saved as disentanglement matrix, Uml saved as max loc matrix
            Udis = gauges
            Uml = identity_gauge(eltype(gauges), n_wannier(model), n_kpoints(model))
        else
            n_kpts = size(H, 3)
            n_wann = size(H, 1)
            V = zeros(eltype(H), n_wann, n_wann, n_kpts)
            for ik in 1:n_kpts
                V[:, :, ik] .= eigen(Hermitian(H[:, :, ik])).vectors
            end
            Udis = merge_gauge(gauges, V)
            Uml = zeros(eltype(V), n_wann, n_wann, n_kpts)
            for ik in 1:n_kpts
                Uml[:, :, ik] .= view(V, :, :, ik)'
            end
        end
    else
        Udis = zeros_gauge(eltype(gauges), n_wannier(model), n_kpoints(model))
        Uml = gauges
    end
    return Udis, Uml
end

"""
The rows of the disentanglement gauge `Udis` in the order wannier90 stores
them in its `chk`: at each kpoint, the bands inside the outer
window (`included_states`) first, each group in band order. This is the
inverse of the permutation of `WannierIO.gauge_matrices_dis`.
"""
function _w90_dis_order(Udis::AbstractArray{<:Number, 3}, included_states::AbstractMatrix{Bool})
    Udis_w90 = similar(Udis)
    for ik in axes(Udis, 3)
        # stable, so the bands keep their order within and outside the window
        p = sortperm(view(included_states, :, ik); rev = true)
        Udis_w90[:, :, ik] = Udis[p, :, ik]
    end
    return Udis_w90
end
