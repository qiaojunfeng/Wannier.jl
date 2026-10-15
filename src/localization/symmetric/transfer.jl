export transfer_gauges

# Transfer a Wannier gauge between kpoint meshes through a reference gauge
# U_ref, a second, already converged Wannier gauge of the same band space that
# exists on both meshes (SM "Gauge transfer between meshes", Eqs.
# (transfer_W)–(transfer_U0)); `Uref` = U_ref.

"""
    transfer_gauges(U_src, Uref_src, kpoints_src, Uref_dst, kpoints_dst) -> (U_dst, W)

Seed the gauge `U_dst` on the destination mesh from the gauge `U_src` on the
source mesh, through a *reference gauge* ``U_{\\rm ref}``: a Wannier gauge of
the same band space that is converged on both meshes (`Uref_src`, `Uref_dst`;
all gauges `n_bands × n × nk` full-mesh arrays in the band basis of their own
mesh).

The band bases of two meshes, and of two DFT runs, carry unrelated Bloch
phases, so a gauge matrix ``U(k)`` cannot be interpolated between meshes. The
overlap of the two Wannier-gauge frames at one kpoint of one mesh,
``W(k) = U_{\\rm ref}(k)^† U(k)``, is phase free, and it is the Bloch sum of
the real-space overlaps between the two Wannier sets,
``W(k) = Σ_R e^{ik·R} W(R)``, ``W_{mn}(R) = ⟨w^{\\rm ref}_m(0)|w_n(R)⟩``, with
``w_n`` the Wannier functions of ``U``. When both
sets are localized, ``W(R)`` is short ranged, so it is computed on the source
mesh (over the minimum-image cell of its Born–von Kármán supercell), ``W`` is
interpolated on the destination mesh, and the destination gauge is
``U_{dst}(k) = U_{\\rm ref}^{dst}(k) W(k)``: the destination's band basis and
phases enter only through ``U_{\\rm ref}^{dst}``. The result is a starting
point: it is not orthonormal (the singular values of ``U_{dst}(k)`` measure
how far it is from one) and inherits the mesh-convergence difference of the
reference gauge. When
the destination mesh is a subset of the source mesh (fine to coarse), ``W``
is sampled rather than interpolated and the transferred frame is exactly
orthonormal; coarse to fine, the interpolation between source kpoints is
what the singular values measure.

Returns the transferred gauge and the real-space overlaps `W` as a
`Dict{Vec3{Int}, Matrix}` over the lattice vectors of that cell;
`sum(abs2, W[zero(Vec3{Int})]) / n` is the home-cell fraction of the map
(``Σ_R ‖W(R)‖_F^2 = n`` when the columns of `U_src` lie in the span of
`Uref_src`).

    transfer_gauges(sm_dst::SymmetricModel, U_ibz_src, sm_src::SymmetricModel,
                    Uref_src, Uref_dst; orthonormalize = true) -> (U_ibz_dst, info)

The same between two [`SymmetricModel`](@ref)s of the same bands and target on
two meshes, with the IBZ gauge of the target on the source mesh (`U_ibz_src`)
and the reference gauges on the *full* meshes (`Uref_src`, `Uref_dst`, e.g.
`reconstruct_gauges` of their own IBZ gauges; the reference gauge may carry
another Wannier symmetry and another number of functions, such as a larger
atomic composite of the same block): the target gauge is expanded, transferred, restricted
to the included states of `sm_dst`, pulled back to its IBZ, projected onto its
covariant subspace and Löwdin-orthonormalized. `info` reports the home-cell
fraction of the map, the range of singular values of the transferred frame,
and the relative change the covariant projection made, `covariant_move`; a
value well below one says the transferred start already carries the target's
representation, which is the case when both Wannier sets are symmetric.

Used to start a constrained localization on a fine mesh from the solution on
a coarse one when projections or a symmetrized unconstrained gauge give a
start the optimizer cannot leave (stopping on a vanishing overlap); the
provenance of the start does not enter the result, which is validated on the
destination mesh alone.
"""
function transfer_gauges(
        U_src::AbstractArray{<:Complex, 3}, Uref_src::AbstractArray{<:Complex, 3},
        kpoints_src::AbstractVector, Uref_dst::AbstractArray{<:Complex, 3}, kpoints_dst::AbstractVector,
    )
    nk_src, nk_dst = length(kpoints_src), length(kpoints_dst)
    size(U_src, 3) == nk_src && size(Uref_src, 3) == nk_src || throw(
        DimensionMismatch("source gauges have $(size(U_src, 3)) and $(size(Uref_src, 3)) kpoints, the source mesh $nk_src")
    )
    size(Uref_dst, 3) == nk_dst || throw(DimensionMismatch("destination reference gauge has $(size(Uref_dst, 3)) kpoints, the mesh $nk_dst"))
    size(U_src, 1) == size(Uref_src, 1) || throw(DimensionMismatch("source gauges act on different numbers of bands"))
    size(Uref_dst, 2) == size(Uref_src, 2) || throw(DimensionMismatch("the reference gauges have different numbers of Wannier functions"))
    kgrid = guess_kgrid(kpoints_src)
    # minimum-image cell of the source supercell (ties on its boundary are
    # assigned to the lower side; the map is a start, not an observable)
    Rs = [
        Vec3(i, j, k) for i in (-(kgrid[1] ÷ 2)):((kgrid[1] - 1) ÷ 2)
            for j in (-(kgrid[2] ÷ 2)):((kgrid[2] - 1) ÷ 2) for k in (-(kgrid[3] ÷ 2)):((kgrid[3] - 1) ÷ 2)
    ]
    CT = promote_type(eltype(U_src), eltype(Uref_src), eltype(Uref_dst))
    W = Dict(R => zeros(CT, size(Uref_src, 2), size(U_src, 2)) for R in Rs)
    for (ik, k) in enumerate(kpoints_src)
        Wk = view(Uref_src, :, :, ik)' * view(U_src, :, :, ik)
        for R in Rs
            W[R] .+= exp(-2π * im * dot(k, R)) .* Wk
        end
    end
    for R in Rs
        W[R] ./= nk_src
    end
    U_dst = zeros(CT, size(Uref_dst, 1), size(U_src, 2), nk_dst)
    for (ik, k) in enumerate(kpoints_dst)
        Wk = sum(exp(2π * im * dot(k, R)) .* W[R] for R in Rs)
        U_dst[:, :, ik] .= view(Uref_dst, :, :, ik) * Wk
    end
    return U_dst, W
end

function transfer_gauges(
        sm_dst::SymmetricModel, U_ibz_src::AbstractArray{<:Complex, 3}, sm_src::SymmetricModel,
        Uref_src::AbstractArray{<:Complex, 3}, Uref_dst::AbstractArray{<:Complex, 3};
        orthonormalize::Bool = true,
    )
    n_bands(sm_src) == n_bands(sm_dst) || throw(DimensionMismatch("the two models have different numbers of bands"))
    size(U_ibz_src, 2) == n_wannier(sm_dst) || throw(
        DimensionMismatch("the source gauge has $(size(U_ibz_src, 2)) Wannier functions, the destination model $(n_wannier(sm_dst))")
    )
    sc_src, sc_dst = sm_src.constraint, sm_dst.constraint
    U_src = reconstruct_gauges(U_ibz_src, sc_src)
    U_dst, W = transfer_gauges(U_src, Uref_src, sc_src.kpoint_stars.kpoints_fbz, Uref_dst, sc_dst.kpoint_stars.kpoints_fbz)
    # restrict to the included states of the destination
    iki = [first(p) for p in sc_dst.kpoint_stars.fbz2ibz]
    for ik in axes(U_dst, 3)
        U_dst[.!view(sm_dst.included_states, :, iki[ik]), :, ik] .= 0
    end
    sv = [svdvals(view(U_dst, :, :, ik)) for ik in axes(U_dst, 3)]
    G = pullback_gauges!(similar(U_dst, n_bands(sm_dst), size(U_dst, 2), n_kpoints(sc_dst)), U_dst, sc_dst)
    for (i, m) in enumerate(sc_dst.kpoint_stars.members)
        view(G, :, :, i) ./= length(m)
    end
    Gc = project_covariant(copy(G), sc_dst)
    info = (;
        home_cell_fraction = sum(abs2, W[zero(Vec3{Int})]) / size(U_dst, 2),
        singular_values = (minimum(minimum.(sv)), maximum(maximum.(sv))),
        covariant_move = norm(Gc - G) / norm(G),
    )
    return (orthonormalize ? lowdin_orthonormalize(Gc) : Gc), info
end
