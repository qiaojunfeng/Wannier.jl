# Restriction of a symmetry constraint to a subgroup of its operations: the
# constraint of the same bands and the same Wannier representation under
# fewer operations, built from the full-group data without new DFT input.
#
# The full-mesh Bloch states of a constraint are the reconstructed states
# ψ(kf) = ĝ₀(kf) ψ(ki) (`reconstruct_overlaps`, `_tb_reconstructed_states`).
# The subgroup H has more irreducible kpoints; at a new representative kf,
# reached from the full-group representative ki by g₀, the little-group
# representation of ĥ ∈ H_kf on those states is
#
#   d_H(ĥ, kf) = ⟨ĝ₀ψ(ki)| ĥ ĝ₀ ψ(ki)⟩ = 𝒦_{g₀}[ ⟨ψ(ki)| ĝ₀⁻¹ ĥ ĝ₀ ψ(ki)⟩ ],
#
# with 𝒦_{g₀} the conjugation when g₀ is antiunitary. The composite
# ĝ₀⁻¹ ĥ ĝ₀ is in the little group of ki; `compose_symops` writes it as
# ±ĝ_{h'} ∘ t_T with a stored operation ĝ_{h'}, the double-group sign and a
# lattice translation t_T, whose Bloch phase on ψ(ki) is e^{−2πi ki·T},
# conjugated when ĝ_{h'} is antiunitary (the convention of `NeighborStars`):
#
#   d_H(ĥ, kf) = 𝒦_{g₀}[ ± 𝒦_{h'}[e^{−2πi ki·T}] d_G(ĝ_{h'}, ki) ].
#
# Everything else of the subgroup constraint (stars, neighbor stars, Schur
# basis, feasibility) follows from the ordinary constructor on these
# representations.
#
# The same conjugation relates the two band gauges of the full mesh. The
# subgroup reconstructs the state at a member q of its star as
# ψ_H(q) = ĥ₀ ψ(kf) = ĥ₀ ĝ₀(kf) ψ(ki), the group as ψ_G(q) = ĝ₀(q) ψ(ki); with
# ĝ₀(q)⁻¹ ĥ₀ ĝ₀(kf) = ± ĝ_{h'} ∘ t_T they differ by the band rotation
#
#   ψ_H(q) = ψ_G(q) V(q),   V(q) = 𝒦_{g₀(q)}[ ± 𝒦_{h'}[e^{−2πi ki·T}] d_G(ĝ_{h'}, ki) ],
#
# which `SymmetricModel(sm, operations)` applies to the ket side of the
# overlaps it slices from the full mesh (V = 1 at the subgroup's
# representatives, whose states are those of the group).

"""
    SymmetryConstraint(sc::SymmetryConstraint, operations; eigenvalues = nothing, atol_degeneracy = 1e-4)

The constraint of the subgroup `operations` (indices into
`symmetry_operations(sc)`, a set closed under products and inverses that
contains the identity) on the same bands and the same Wannier representation
as `sc`. Its irreducible kpoints are those of the subgroup, with the full-mesh
kpoint of lowest index representing each star, and its little-group
representations are those of the reconstructed states
``ψ(\\mathbf{k}_f) = \\hat g_0 ψ(\\mathbf{k}_i)`` of `sc`, derived from the
full-group ones by conjugation with ``\\hat g_0``; no new Bloch data are
needed. `eigenvalues` are the full-mesh eigenvalues (`n_bands × n_kpoints`),
which extend the covariance projector's band mask to whole energy multiplets
as in the primary constructor.

The usual use is a control calculation under part of the symmetry: time
reversal alone, which keeps a Kramers pairing but no spatial constraint, is
`SymmetryConstraint(sc, findall(op -> op.W == I, symmetry_operations(sc)))`;
the unitary subgroup is `findall(op -> !op.time_reversal, …)`.
[`SymmetricModel(sm, operations)`](@ref) restricts a whole model.
"""
function SymmetryConstraint(
        sc::SymmetryConstraint{T}, operations::AbstractVector{<:Integer};
        eigenvalues::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        atol_degeneracy::Real = 1.0e-4,
    ) where {T}
    G = symmetry_operations(sc)
    spinors = isspinor(sc)
    igs = sort(unique(Int.(operations)))
    all(in(eachindex(G)), igs) || throw(ArgumentError("operation indices must be in 1:$(length(G))"))
    H = _subgroup_symops(G, igs, spinors)

    bloch = sc.bloch_symmetry
    kpts_fbz = sc.kpoint_stars.kpoints_fbz
    kstencil = sc.neighbor_stars.kstencil
    ibz_H = IrreducibleKpoints(kstencil.kgrid, H, kpts_fbz)
    (; fbz2ibz) = sc.kpoint_stars
    ig2jh = _littlegroup_positions(bloch)

    reps = LittleGroupRep[]
    for (jki, ikf) in enumerate(ibz_H.ibz2fbz)
        kf = kpts_fbz[ikf]
        ig0 = fbz2ibz[ikf][2]
        for (jh, igh) in enumerate(igs)
            isequivalent(rotate_kpoint(kf, G[igh]), kf) || continue
            d = _conjugated_littlegroup_rep(bloch, ig2jh, ig0, igh, ig0, fbz2ibz[ikf][1])
            push!(reps, LittleGroupRep(jki, jh, d))
        end
    end
    bloch_H = BlochSymmetry(H, reps, kpoints(ibz_H); spinors)
    wannier_H = WannierSymmetry(
        H, sc.wannier_symmetry.orbital_reps[igs], sc.wannier_symmetry.centers; spinors
    )
    kneighbors = KpointNeighbors(kstencil, kpts_fbz)
    eig_ibz = eigenvalues === nothing ? nothing : eigenvalues[:, ibz_H.ibz2fbz]
    return SymmetryConstraint(kneighbors, bloch_H, wannier_H; eig_ibz, atol_degeneracy)
end

# ⟨ĝ_a ψ(ki)| ĝ_b ĝ_c ψ(ki)⟩ for the operations `ig_a`, `ig_b`, `ig_c` of the
# full group `bloch`, with ĝ_a⁻¹ ĝ_b ĝ_c in the little group of IBZ kpoint
# `iki`: the matrix 𝒦_a[± 𝒦_{h'}[e^{−2πi ki·T}] d_G(ĝ_{h'}, ki)] of the header.
# `ig2jh` is `_littlegroup_positions(bloch)`.
function _conjugated_littlegroup_rep(bloch::BlochSymmetry, ig2jh, ig_a, ig_b, ig_c, iki)
    G = symmetry_operations(bloch)
    ihp, factor, T_lat = compose_symops(isspinor(bloch), G, [ig_a, ig_b, ig_c], [true, false, false])
    jhp = ig2jh[iki][ihp]
    jhp == 0 && error("the composite operation is not in the little group of IBZ kpoint $iki")
    phase = cispi(-2 * dot(bloch.kpoints_ibz[iki], T_lat))
    G[ihp].time_reversal && (phase = conj(phase))
    d = (factor * phase) .* bloch.littlegroup_d[iki][jhp]
    G[ig_a].time_reversal && (d = conj.(d))
    return Matrix{ComplexF64}(d)
end

"""
The band rotations `V[q]` of the header at every full-mesh kpoint:
`ψ_H(q) = ψ_G(q) V[q]`, the subgroup-reconstructed states of `sc_H` (the
constraint of the operations `igs` of `sc`) in terms of the group-reconstructed
ones of `sc`. The identity at the representatives of `sc_H`.
"""
function _subgroup_band_rotations(sc::SymmetryConstraint, sc_H::SymmetryConstraint, igs::AbstractVector{Int})
    bloch = sc.bloch_symmetry
    ig2jh = _littlegroup_positions(bloch)
    fbz2ibz_G = sc.kpoint_stars.fbz2ibz
    (; fbz2ibz, ibz2fbz) = sc_H.kpoint_stars
    return map(eachindex(fbz2ibz)) do q
        jki, jh0 = fbz2ibz[q]
        ikf = ibz2fbz[jki]
        iki, ig0_q = fbz2ibz_G[q]
        ig0_kf = fbz2ibz_G[ikf][2]
        _conjugated_littlegroup_rep(bloch, ig2jh, ig0_q, igs[jh0], ig0_kf, iki)
    end
end

# The operations `igs` of `G` renumbered as a group of their own, in the order
# of `igs`; throws unless they contain the identity and are closed under
# inverses and products.
function _subgroup_symops(G::AbstractVector{SymOp}, igs::AbstractVector{Int}, spinors::Bool)
    _identity_index(G) in igs || throw(ArgumentError("the subgroup must contain the identity"))
    new_index = Dict(ig => j for (j, ig) in enumerate(igs))
    for ig in igs
        haskey(new_index, G[ig].ig_inv) ||
            throw(ArgumentError("the subgroup is not closed under inverses: the inverse of $(G[ig].comment) is missing"))
    end
    for a in igs, b in igs
        ih, _, _ = compose_symops(spinors, G, [a, b], [false, false])
        haskey(new_index, ih) || throw(
            ArgumentError("the subgroup is not closed under products: $(G[a].comment) ∘ $(G[b].comment) is missing")
        )
    end
    return [
        SymOp(op.comment, op.W, op.v, op.Wk, op.time_reversal, op.u, new_index[op.ig], new_index[op.ig_inv])
            for op in G[igs]
    ]
end
