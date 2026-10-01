using LinearAlgebra
using SparseArrays: SparseMatrixCSC, sparse, droptol!, rowvals, nonzeros, nzrange
using WannierIO: SymOp, OrbitalRep, LittleGroupRep

export SymmetryConstraint, feasibility_report, FeasibilityReport, isfeasible, infeasible_kpoints
export covariance_residual, reconstruction_residual, symmetry_residual
export symmetry_overlap, kramers_overlap
export reconstruct_gauges, extract_ibz_gauges, project_covariant

# -----------------------------------------------------------------------------
# Symmetry-constrained (SAWF) localization on the irreducible Brillouin zone.
#
# Implements the design of `unfold/ibz_variational_sawf.tex`: the gauge is
# optimized only at IBZ kpoints, subject to the little-group covariance
# constraint (enforced by the projector 𝒫 = `project_covariant!`), and the
# spread functional is evaluated either by `FullMeshEvaluation`—expanding the
# gauge to the full mesh, running the standard kernels, and pulling the gradient
# back to the IBZ—or by `IBZFactorizedEvaluation`, which keeps every
# band-dimensional product on the IBZ and reaches star members through
# precomputed nw×nw star expansion matrices (`Lmat`, `Rmat`) and phases.
#
# Conventions follow src/symmetry/operations.jl (standard Seitz; `rotate_gauge`,
# `reconstruct_overlaps`, `compose_symops`). Time-reversal (antiunitary) operations
# are supported through explicit conjugation flags; 𝒦_x[A] below denotes
# conj(A) if flag x is set.
#
# Key identities in code objects. 𝓛_g(k) ≡ D̃(g⁻¹, k) is the nw×nw expansion
# matrix of `_expansion_matrix(symmetry, g, k)` (SM Eq. (momentum_transport)),
# with U(gk) = 𝒦_g[U(k) · 𝓛_g(k)]; in particular Uf = 𝒦_f[Ui · L] (SM Eq. (C2)):
#   M^{(kf,bf)}  = phase · 𝒦_f[ M^{(ki,bi)} · 𝒦_bi[d(ĥ,kb)] ]     (F3)
#   MU^{(kf,bf)} = phase · 𝒦_f[ MU_i · R ],   MU_i = M^{(ki,bi)} U(ki+bi)
#   M̃^{(kf,bf)} = phase · 𝒦_f[ L† · M̃_i · R ],  M̃_i = U(ki)† MU_i
# with the expansion matrix L = 𝓛(kf) = 𝓛_{g₀(kf)}(ki) and the composite one
#   R = 𝒦_bi[ 𝓛(ki+bi)† · 𝒦_h[ 𝓛_ĥ(kb)† · 𝓛(kf+bf) ] ]       (SM Eq. (Rdef)),
# where 𝓛(ki+bi) = 𝓛_{g₀(ki+bi)}(kb) and 𝓛(kf+bf) = 𝓛_{g₀(kf+bf)}(kb).
# The R identity uses the covariance constraint (SM Eq. (C1))
#   U(ki) = d(ĥ,ki) · 𝒦_h[ U(ki) · 𝓛_ĥ(ki) ]   ∀ ĥ ∈ G_{ki},
# whose group average is exactly `project_covariant!`.
# -----------------------------------------------------------------------------

# `SymmetryConstraint` is assembled from components, each depending only on
# those before it: the Wannier-basis symmetry (no k), the star geometry of the
# kpoints and of the neighbor pairs (k, k + b) (index maps only, no Wannier
# basis), then the representation matrices at the IBZ kpoints (the little-group
# projector), at the star members kf and at the star members (kf, bf). The
# star reps are the expansion matrix 𝓛 (`Lmat`, SM Eq. (C2)) and the composite
# expansion matrix 𝓡 (`Rmat`, SM Eq. (Rdef)), together the star expansion matrices.

"""
Stars of the kpoints: the full-mesh kpoints `kpoints_fbz`, their IBZ
representatives `kpoints_ibz`, and the index maps between them. The matrices
that carry a gauge along a star are the [`KpointStarReps`](@ref).

# Fields
$(FIELDS)
"""
struct KpointStars{T <: Real}
    """the full-mesh kpoints, the index space of `fbz2ibz` and `members`"""
    kpoints_fbz::Vector{Vec3{T}}

    """the IBZ kpoints as full-mesh kpoints, `kpoints_fbz[ibz2fbz]`, the index
    space of `ibz2fbz` and `members`. They may differ from the `.isym` IBZ list
    by a reciprocal lattice vector, which leaves every ``e^{-2πi k·T}`` with
    integer ``T`` unchanged."""
    kpoints_ibz::Vector{Vec3{T}}

    """`ikf -> (iki, isym)` with `kf = g₀(kf) ki`, `g₀(kf) = symops[isym]`"""
    fbz2ibz::Vector{Tuple{Int, Int}}

    """`iki -> ikf` with `kpoints_fbz[ikf] == kpoints_ibz[iki]` (the identity
    map member)"""
    ibz2fbz::Vector{Int}

    """`iki ->` all star members `ikf`"""
    members::Vector{Vector{Int}}
end

"""
Stars of the neighbor pairs (k, k + b): for every full-mesh pair (kf, bf) its
IBZ representative (ki, bi), and for every IBZ pair the IBZ point kb whose
star reaches ki + bi. Index maps only, in the b order of `kstencil`; the
matrices are the [`NeighborStarReps`](@ref). The IBZ counterpart of the
`kpb_k`/`kpb_G` tables of [`KpointNeighbors`](@ref).

`ikpb_fbz` and `minus_b` are the Hermiticity-pair tables for the pass-0
halving of `_fg_factorized_core!`. The partner map they induce,
`P(iki, ibi) = (ikb[ibi, iki], ibi_of[minus_b[ibi], ikpb_fbz[ibi, iki]])`,
is generally *not* an involution (P² can land on a little-group-related b at
ki); `_fg_factorized_core!` derives only the 2-cycle pairs of P and needs the
dagger member to star-map to the stored kb (asserted at build time).

# Fields
$(FIELDS)
"""
struct NeighborStars{T <: Real}
    """the stencil whose b order every table follows"""
    kstencil::KSpaceStencil{T}

    """per (ibf, ikf): the b index at the IBZ source, `bi = g₀(kf)⁻¹ bf`"""
    ibi_of::Matrix{Int}

    """pass-0 table, per (ibi, iki): the IBZ point kb whose star member is
    ki + bi, `U(ki+bi) = 𝒦_ib[U(kb) · Aib]`"""
    ikb::Matrix{Int}

    """Hermiticity-pair table, per (ibi, iki): `ikpb_fbz[ibi, iki]` is the FBZ
    index of ki + bi, the base point of the dagger member (ki+bi, −bi) of the
    pair (ki, bi)"""
    ikpb_fbz::Matrix{Int}

    """Hermiticity-pair table: `minus_b[ib]` is the index of −b[ib] in the
    global b shell"""
    minus_b::Vector{Int}
end

"""
The covariance projector ``𝒫`` at the IBZ kpoints: the little-group
representations and the band mask it averages with, and the fixed number of
averages it applies ([`project_covariant!`](@ref)).

# Fields
$(FIELDS)
"""
struct CovarianceProjector{T <: Real}
    """per IBZ kpoint: `(d̂(ĥ), 𝓛_ĥ(ki), trev(ĥ))` for ĥ ∈ G_ki, with d̂ the
    little-group matrix masked on symmetry-broken bands and 𝓛_ĥ(ki) = D̃(ĥ⁻¹, ki)
    the expansion matrix of ĥ. Stored sparse: d̂ is block-diagonal over
    degenerate multiplets and 𝓛 is block monomial, so the
    group average costs O(nnz) instead of dense GEMMs."""
    entries::Vector{Vector{Tuple{SparseMatrixCSC{Complex{T}, Int}, SparseMatrixCSC{Complex{T}, Int}, Bool}}}

    """bands whose symmetry partners are fully inside the window (per IBZ
    kpoint). A covariant gauge cannot carry weight on the others (their
    little-group rows/columns are truncated), so the projector masks them
    out."""
    covariant_bands::Vector{BitVector}

    """per IBZ kpoint, `(band indices, V)` for every masked energy multiplet
    that still contains an invariant subspace (a window cutting an accidental
    degeneracy of inequivalent irreps): the orthonormal columns of `V` span the
    eigenvalue-one eigenspace of the multiplet's `⟨d(ĥ)†d(ĥ)⟩` block, and the
    projector keeps that span. Empty unless such a cut occurs."""
    covariant_subspaces::Vector{Vector{Tuple{Vector{Int}, Matrix{Complex{T}}}}}

    """per IBZ kpoint, the indices (into the symmetry operations) of its
    little-group elements, in the order of `entries`"""
    littlegroup_ops::Vector{Vector{Int}}

    """per IBZ kpoint, the unmasked little-group matrices
    `d(ĥ, ki) = ⟨ψ_ki|ĥ ψ_ki⟩` in the order of `littlegroup_ops`; on a cut
    multiplet these are contractions (the part of ĥψ inside the band space)"""
    littlegroup_d::Vector{Vector{SparseMatrixCSC{Complex{T}, Int}}}

    """number of [`group_average!`](@ref) iterations the projector applies.
    Fixed at build time (probed to stagnation on a test vector) so that 𝒫 is
    *exactly* linear — an input-dependent iteration count would make the
    objective composition Ω∘expand∘𝒫 only approximately differentiable."""
    iterations::Int
end

"""
Representations of the star operations at the full-mesh kpoints: the
phase-dressed orbital representation that carries a gauge from its IBZ
representative, U(kf) = 𝒦_f[U(ki) · Lmat[ikf]] (C2).

# Fields
$(FIELDS)
"""
struct KpointStarReps{T <: Real}
    """per full-mesh kpoint ikf: the `n_wann × n_wann` expansion matrix 𝓛 of
    `U(kf) = 𝒦_f[U(ki) · Lmat[ikf]]`. Block monomial (permutation of site
    blocks × small dense blocks), hence stored sparse; same for the
    composite expansion matrices `Rmat` of [`NeighborStarReps`](@ref)."""
    Lmat::Vector{SparseMatrixCSC{Complex{T}, Int}}

    """the conjugation flag 𝒦_f of each star member"""
    trev::BitVector
end

"""
Representations of the star operations at the full-mesh neighbor pairs: the
matrices that carry the overlaps and the Wannier-gauge overlaps M̃ along the
[`NeighborStars`](@ref).

The pass-0 tables `Aib` and `trev_kb` are indexed per (ibi, iki), with
U(ki+bi) = 𝒦_ib[U(kb) · Aib]; `phase`, `Rmat` and `dmat` per (ibf, ikf).

# Fields
$(FIELDS)
"""
struct NeighborStarReps{T <: Real}
    """pass-0 table, per (ibi, iki): the expansion matrix of
    `U(ki+bi) = 𝒦_ib[U(kb) · Aib]`"""
    Aib::Matrix{Matrix{Complex{T}}}

    """pass-0 table, per (ibi, iki): the conjugation flag of *this* table,
    i.e. of the operation carrying the IBZ point kb to ki + bi"""
    trev_kb::BitMatrix

    """per (ibf, ikf): the unfolding phase (± sign of `compose_symops` folded
    in)"""
    phase::Matrix{Complex{T}}

    """per (ibf, ikf): the composite expansion matrix R (𝓡 of the SM), stored sparse
    like `Lmat` of [`KpointStarReps`](@ref)"""
    Rmat::Matrix{SparseMatrixCSC{Complex{T}, Int}}

    """per (ibf, ikf): the band-space d(ĥ, kb), stored already conjugated when
    it passes through an antiunitary operation (needed to reconstruct the full
    M^{(kf,bf)}; the IBZ-factorized evaluation itself only needs R)"""
    dmat::Matrix{Matrix{Complex{T}}}
end

"""
Precomputed symmetry tables for IBZ-constrained localization.

Built once by the `SymmetryConstraint(kneighbors, isym, centers)` constructor
below; consumed by the full-mesh/IBZ-factorized objective evaluations and by
[`project_covariant!`](@ref). The components, each depending only on those
before it:
- `wannier_symmetry`: the [`WannierSymmetry`](@ref) of the Wannier basis, no k;
- `kpoint_stars`, `neighbor_stars`: the star geometry of the kpoints and of
  the neighbor pairs (k, k + b), index maps only;
- `projector`: the [`CovarianceProjector`](@ref), the little-group
  representations at the IBZ kpoints;
- `kpoint_star_reps`, `neighbor_star_reps`: the representations of the star
  operations at the full-mesh kpoints and neighbor pairs.
All orbital-space matrices are `n_wann × n_wann`; the band-space little-group
`d` matrices are stored per (IBZ kpoint, little-group element) for the
projector, and per (FBZ kpoint, b-vector) for the IBZ-factorized seeds.
The sizes are read off these tables: `n_kpoints` (IBZ), [`n_kpoints_fbz`](@ref),
`n_bvectors`, `n_bands` and `n_wannier`.

# Fields
$(FIELDS)
"""
struct SymmetryConstraint{T <: Real}
    """the [`WannierSymmetry`](@ref) of the Wannier basis (no k), shared with
    real-space interpolation. Every field below this one is specific to
    IBZ-constrained localization."""
    wannier_symmetry::WannierSymmetry{T}

    """the star geometry of the kpoints: full-mesh ↔ IBZ index maps"""
    kpoint_stars::KpointStars{T}

    """the star geometry of the neighbor pairs (k, k + b): index maps only"""
    neighbor_stars::NeighborStars{T}

    """the covariance projector 𝒫: the little-group representations at the
    IBZ kpoints"""
    projector::CovarianceProjector{T}

    """the representations of the star operations at the full-mesh kpoints
    (the expansion matrices 𝓛)"""
    kpoint_star_reps::KpointStarReps{T}

    """the representations of the star operations at the full-mesh neighbor
    pairs (phases, composite expansion matrices 𝓡 and band-space d)"""
    neighbor_star_reps::NeighborStarReps{T}
end

# The sizes are read off the tables rather than stored beside them, so they
# cannot disagree with them. `n_kpoints` is the IBZ count, the mesh the gauge
# of a symmetric model lives on.
n_kpoints(sc::SymmetryConstraint) = length(sc.kpoint_stars.kpoints_ibz)
n_kpoints_fbz(sc::SymmetryConstraint) = length(sc.kpoint_stars.kpoints_fbz)
n_bvectors(sc::SymmetryConstraint) = n_bvectors(sc.neighbor_stars.kstencil)
n_bands(sc::SymmetryConstraint) = length(first(sc.projector.covariant_bands))
n_wannier(sc::SymmetryConstraint) = n_wannier(sc.wannier_symmetry)
kpoints(sc::SymmetryConstraint) = sc.kpoint_stars.kpoints_ibz

_kconj(A::AbstractArray, trev::Bool) = trev ? conj.(A) : A
_kconj(a::Number, trev::Bool) = trev ? conj(a) : a

function _opposite_bvector_indices(bvecs_frac)
    minus_b = map(bvecs_frac) do b
        # b vectors are displacements, not k points: do not compare them
        # modulo reciprocal lattice vectors. This matters when one mesh
        # dimension is 1, for which +G and -G reach the same k point.
        ib2 = findfirst(x -> isapprox(x, -b; atol = 1.0e-8), bvecs_frac)
        isnothing(ib2) && error("b shell is not inversion-closed: -b missing for b = $b")
        ib2
    end
    minus_b[minus_b] == 1:length(bvecs_frac) || error("minus_b is not an involution")
    return minus_b
end

function _overlap_factorized_seed(factor, θ1, θ2, d, trev)
    # The double-group composition sign is part of the scalar unfolding phase.
    # Keep the little-group matrix free of that factor so it enters exactly once.
    phase = factor * exp(-im * 2π * (θ1 + θ2))
    dmat = _kconj(d, trev)
    return phase, dmat
end

"""
    $(SIGNATURES)

Build the [`SymmetryConstraint`](@ref) tables from the full-mesh kpoint neighbors,
the symmetry data of an `.isym` file, and the WF centers (fractional).

This is the only constructor users call; the inner constructor takes the
already-built tables positionally.

# Arguments
- `kneighbors`: full-mesh [`KpointNeighbors`](@ref) (defines kpoints and the b shell).
- `isym`: named tuple from `WannierIO.read_isym` (with `littlegroup_reps`
  normalized by `normalize_diagonal_littlegroup_reps!` beforehand).
- `centers`: WF centers in fractional coordinates (from the `.nnkp`
  projections), used for the orbital translation vectors.
"""
function SymmetryConstraint(
        kneighbors::KpointNeighbors{T},
        isym,
        centers::AbstractVector;
        eig_ibz::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        atol_degeneracy::Real = 1.0e-4,
    ) where {T}
    wannier_symmetry = WannierSymmetry(isym, centers)
    symops = wannier_symmetry.symops
    kpts_ibz = isym.kpoints_ibz
    kpts_fbz = kneighbors.kpoints
    littlegroup_reps = isym.littlegroup_reps
    spinors = wannier_symmetry.spinors

    nk_fbz = length(kpts_fbz)
    nk_ibz = length(kpts_ibz)
    nwann = n_wannier(wannier_symmetry)
    nbands = size(littlegroup_reps[1].d, 1)

    Rs = wannier_symmetry.translations
    f2i_raw = map_fbz_to_ibz(kpts_fbz, kpts_ibz, symops)
    fbz2ibz = [Tuple(x) for x in f2i_raw]

    # The b shell of the stencil, in its global order: all symmetry tables (and
    # the IBZ overlaps, cf. `reconstruct_overlaps`) index b by this order at
    # every kpoint.
    bvecs_frac = get_bvectors(kneighbors; fractional = true)
    nbvecs = length(bvecs_frac)

    # stars and IBZ representatives inside the FBZ mesh
    stars = [Int[] for _ in 1:nk_ibz]
    for (ikf, (iki, _)) in enumerate(fbz2ibz)
        push!(stars[iki], ikf)
    end
    ibz2fbz = zeros(Int, nk_ibz)
    # Every star representative is reached from itself by the identity. Pinning
    # that choice (rather than whichever little-group element `map_fbz_to_ibz`
    # met first) makes `reconstruct_overlaps` copy the IBZ data verbatim to the
    # representatives, so the IBZ overlaps are an index slice of the full-mesh
    # ones — the restriction `SymmetricModel(model, sc)` relies on it.
    isym_identity = findfirst(
        op -> op.W == I && all(iszero, op.v) && !op.time_reversal, symops
    )
    isnothing(isym_identity) && error("symmetry operations do not contain the identity")
    for (iki, ki) in enumerate(kpts_ibz)
        ikf = findfirst(isequivalent(ki), kpts_fbz)
        isnothing(ikf) && error("IBZ kpoint $iki not found in the FBZ mesh")
        ibz2fbz[iki] = ikf
        fbz2ibz[ikf] = (iki, isym_identity)
    end

    # little-group (projector) tables
    ikisym2ih = WannierIO.build_mapping_ik_isym(
        littlegroup_reps; nkpts_ibz = nk_ibz, n_symops = length(symops)
    )
    CT = Complex{T}
    SM = SparseMatrixCSC{CT, Int}
    projector = Vector{Vector{Tuple{SM, SM, Bool}}}(undef, nk_ibz)
    covariant_bands = Vector{BitVector}(undef, nk_ibz)
    covariant_subspaces = Vector{Vector{Tuple{Vector{Int}, Matrix{CT}}}}(undef, nk_ibz)
    littlegroup_ops = Vector{Vector{Int}}(undef, nk_ibz)
    littlegroup_d = Vector{Vector{SM}}(undef, nk_ibz)
    for iki in 1:nk_ibz
        entries = Tuple{Matrix{CT}, Matrix{CT}, Bool}[]
        littlegroup_ops[iki] = Int[]
        for (isym, op) in enumerate(symops)
            ih = ikisym2ih[iki][isym]
            isnothing(ih) && continue
            d = Matrix{CT}(littlegroup_reps[ih].d)
            L = _expansion_matrix(wannier_symmetry, isym, kpts_ibz[iki])
            push!(entries, (d, L, op.time_reversal))
            push!(littlegroup_ops[iki], isym)
        end
        littlegroup_d[iki] = [droptol!(sparse(d), 1.0e-12) for (d, _, _) in entries]
        # Bands whose multiplet is cut by the window have non-unit row/column
        # norms in some d(ĥ); a covariant gauge has zero weight there. Masking
        # those rows/columns makes the remaining d's exactly unitary (energy
        # blocks decouple), so one group average is idempotent.
        ok = trues(nbands)
        for (d, _, _) in entries, n in 1:nbands
            if abs(1 - sum(abs2, view(d, :, n))) > 1.0e-4 ||
                    abs(1 - sum(abs2, view(d, n, :))) > 1.0e-4
                ok[n] = false
            end
        end
        # With eigenvalues available, extend the mask to whole energy
        # multiplets: symmetry can only be broken multiplet-wise, so a
        # partially flagged degenerate cluster is masked in full (robust
        # against representation-matrix noise around the detection threshold).
        # A masked multiplet can still contain directions that every ĥ keeps
        # inside the band space: a window cutting an accidental degeneracy of
        # inequivalent irreps. Those directions are kept as a subspace (the
        # eigenvalue-one eigenspace of the multiplet's Q = ⟨d†d⟩ block) when
        # its spectrum separates cleanly; otherwise the multiplet stays masked
        # in full. Unflagged multiplets are never touched.
        # Without eigenvalues, the multiplets are the connected components of
        # the coupling graph of the d's, and only fully flagged ones qualify.
        subspaces = Tuple{Vector{Int}, Matrix{CT}}[]
        clusters = if eig_ibz === nothing
            _coupling_clusters(entries, nbands)
        else
            _energy_clusters(view(eig_ibz, :, iki), atol_degeneracy)
        end
        for idx in clusters
            eig_ibz === nothing || (any(!, view(ok, idx)) && (ok[idx] .= false))
            any(view(ok, idx)) && continue
            V = _invariant_subspace(entries, idx)
            isnothing(V) || push!(subspaces, (collect(idx), V))
        end
        projector[iki] = map(entries) do (d, L, trev)
            dm = copy(d)
            dm[.!ok, :] .= 0
            dm[:, .!ok] .= 0
            for (idx, V) in subspaces
                P = V * V'
                dm[idx, idx] .= P * d[idx, idx] * (trev ? conj(P) : P)
            end
            # entries below the data noise floor of the representation
            # matrices are dropped; they only add cost, not accuracy
            (droptol!(sparse(dm), 1.0e-8), droptol!(sparse(L), 1.0e-8), trev)
        end
        covariant_bands[iki] = ok
        covariant_subspaces[iki] = subspaces
    end

    # Probe how many group averages reach the (data-limited) fixed point.
    probe = ComplexF64.(reshape(1:(nbands * nwann * nk_ibz), nbands, nwann, nk_ibz))
    probe ./= norm(probe)
    for iki in 1:nk_ibz
        _mask_bands!(view(probe, :, :, iki), covariant_bands[iki], covariant_subspaces[iki])
    end
    projector_iterations = 1
    resid = Inf
    for _ in 1:30
        prev = copy(probe)
        _group_average_entries!(probe, projector, nk_ibz)
        r = norm(probe - prev)
        (r <= 1.0e-11 || r > 0.5 * resid) && break
        resid = r
        projector_iterations += 1
    end

    # gauge expansion tables (C2)
    Lmat = Vector{SM}(undef, nk_fbz)
    trev_f = falses(nk_fbz)
    for ikf in 1:nk_fbz
        iki, isym = fbz2ibz[ikf]
        Lmat[ikf] = droptol!(
            sparse(_expansion_matrix(wannier_symmetry, isym, kpts_ibz[iki])),
            1.0e-12,
        )
        trev_f[ikf] = symops[isym].time_reversal
    end

    # per-(ibf, ikf) star tables and per-(ibi, iki) pass-0 tables
    b2b = bvector_permutations(bvecs_frac, symops)
    ikb = zeros(Int, nbvecs, nk_ibz)
    Aib = Matrix{Matrix{CT}}(undef, nbvecs, nk_ibz)
    trev_kb = falses(nbvecs, nk_ibz)
    ikpb_fbz = zeros(Int, nbvecs, nk_ibz)
    minus_b = _opposite_bvector_indices(bvecs_frac)
    ibi_of = zeros(Int, nbvecs, nk_fbz)
    phase = zeros(CT, nbvecs, nk_fbz)
    Rmat = Matrix{SM}(undef, nbvecs, nk_fbz)
    dmat = Matrix{Matrix{CT}}(undef, nbvecs, nk_fbz)

    for (ikf, kf) in enumerate(kpts_fbz)
        iki, isym_kf = fbz2ibz[ikf]
        ki = kpts_ibz[iki]
        for (ibf, bf) in enumerate(bvecs_frac)
            ibi = b2b[ibf, isym_kf]
            bi = bvecs_frac[ibi]

            ikbi_fbz = findfirst(isequivalent(ki + bi), kpts_fbz)
            ikbi_ibz, isym_kbi = fbz2ibz[ikbi_fbz]
            kb = kpts_ibz[ikbi_ibz]
            ikbf_fbz = findfirst(isequivalent(kf + bf), kpts_fbz)
            isym_kbf = fbz2ibz[ikbf_fbz][2]

            # ĥ = g₀⁻¹(ki+bi) ∘ g₀⁻¹(kf) ∘ g₀(kf+bf) ∈ G_kb  (up to t_T)
            isym_h, factor, T_lat = compose_symops(
                spinors, symops, [isym_kbi, isym_kf, isym_kbf], [true, true, false]
            )
            ih = ikisym2ih[ikbi_ibz][isym_h]
            isnothing(ih) && error("ĥ is not in the little group of kb")

            # phases exactly as in `reconstruct_overlaps`
            θ1 = dot(bf, symops[isym_kf].v)
            θ2 = dot(kb, T_lat)
            if symops[isym_kbf].time_reversal
                θ2 = -θ2
            end

            # composite expansion matrix R = 𝒦_bi[ L_bi† · 𝒦_h[ L_h† · L_bf ] ]
            # (SM Eq. (Rdef)): L_bi = 𝓛(ki+bi), L_h = 𝓛_ĥ(kb), L_bf = 𝓛(kf+bf)
            L_h = _expansion_matrix(wannier_symmetry, isym_h, kb)
            L_bi = _expansion_matrix(wannier_symmetry, isym_kbi, kb)
            L_bf = _expansion_matrix(wannier_symmetry, isym_kbf, kb)
            inner = _kconj(L_h' * L_bf, symops[isym_h].time_reversal)
            R = _kconj(L_bi' * inner, symops[isym_kbi].time_reversal)

            ibi_of[ibf, ikf] = ibi
            Rmat[ibf, ikf] = droptol!(sparse(R), 1.0e-12)
            phase[ibf, ikf], dmat[ibf, ikf] = _overlap_factorized_seed(
                factor,
                θ1,
                θ2,
                Matrix{CT}(littlegroup_reps[ih].d),
                symops[isym_kbi].time_reversal,
            )

            # pass-0 tables (fill once per (ibi, iki); star members agree)
            if ikb[ibi, iki] == 0
                ikb[ibi, iki] = ikbi_ibz
                Aib[ibi, iki] = L_bi
                trev_kb[ibi, iki] = symops[isym_kbi].time_reversal
                ikpb_fbz[ibi, iki] = ikbi_fbz
            end
        end
    end
    any(iszero, ikb) && error("Some (ibi, iki) pass-0 entries were never filled")
    # Hermiticity-pair consistency: the dagger member (ki+bi, −bi) of the
    # pair (ki, bi) must star-map to the same IBZ point kb as the pass-0
    # tables (so `_fg_factorized_core!` can read the partner M̃ at (kb, ibi2)).
    for iki in 1:nk_ibz, ibi in 1:nbvecs
        fbz2ibz[ikpb_fbz[ibi, iki]][1] == ikb[ibi, iki] ||
            error("Hermiticity-pair map inconsistent at (ibi = $ibi, iki = $iki)")
    end

    return SymmetryConstraint{T}(
        wannier_symmetry,
        KpointStars{T}(kpts_fbz, kpts_fbz[ibz2fbz], fbz2ibz, ibz2fbz, stars),
        NeighborStars{T}(kneighbors.kstencil, ibi_of, ikb, ikpb_fbz, minus_b),
        CovarianceProjector{T}(
            projector, covariant_bands, covariant_subspaces, littlegroup_ops,
            littlegroup_d, projector_iterations,
        ),
        KpointStarReps{T}(Lmat, trev_f),
        NeighborStarReps{T}(Aib, trev_kb, phase, Rmat, dmat),
    )
end

# -----------------------------------------------------------------------------
# Covariance projector 𝒫 and gauge expansion / pullback
# -----------------------------------------------------------------------------

# Degenerate clusters of the sorted eigenvalues `E`, as index ranges.
function _energy_clusters(E::AbstractVector{<:Real}, atol::Real)
    clusters = UnitRange{Int}[]
    lo = 1
    for n in eachindex(E)
        if n == lastindex(E) || E[n + 1] - E[n] > atol
            push!(clusters, lo:n)
            lo = n + 1
        end
    end
    return clusters
end

# Connected components of the bands coupled by any |d(ĥ)_{mn}| > atol, as
# sorted index vectors: the multiplets when no eigenvalues are available.
function _coupling_clusters(entries, nbands::Integer; atol::Real = 1.0e-3)
    parent = collect(1:nbands)
    root(n) = parent[n] == n ? n : (parent[n] = root(parent[n]))
    for (d, _, _) in entries, n in 1:nbands, m in 1:nbands
        abs(d[m, n]) > atol || continue
        a, b = root(m), root(n)
        a == b || (parent[max(a, b)] = min(a, b))
    end
    groups = Dict{Int, Vector{Int}}()
    for n in 1:nbands
        push!(get!(groups, root(n), Int[]), n)
    end
    return sort!(collect(values(groups)); by = first)
end

# Thresholds of `_invariant_subspace`: Q eigenvalues within `KEEP_TOL` of one
# are kept, those at most `DROP_BELOW` are dropped, anything in between leaves
# the multiplet masked in full.
const INVARIANT_SUBSPACE_KEEP_TOL = 1.0e-4
const INVARIANT_SUBSPACE_DROP_BELOW = 0.9

# Largest little-group-invariant subspace of the band states `idx` (an energy
# multiplet whose rows fail the unit-norm test), as orthonormal columns in the
# `idx` coordinates, or `nothing` when there is none or it is ill-separated.
# A unit vector v stays inside the band space under every ĥ iff
# v†Qv = 1 for Q = ⟨d(ĥ)†d(ĥ)⟩ (conjugated for antiunitary ĥ, which act on
# conj(v)); these vectors span the eigenvalue-one eigenspace of Q.
function _invariant_subspace(entries, idx::AbstractVector{Int}; rtol::Real = 1.0e-3)
    CT = eltype(first(first(entries)))
    Q = zeros(CT, length(idx), length(idx))
    for (d, _, trev) in entries
        dc = d[:, idx]
        Q .+= trev ? conj(dc' * dc) : dc' * dc
    end
    Q ./= length(entries)
    λ, W = eigen(Hermitian(Q))
    keep = λ .>= 1 - INVARIANT_SUBSPACE_KEEP_TOL
    any(keep) || return nothing
    all(keep .| (λ .<= INVARIANT_SUBSPACE_DROP_BELOW)) || return nothing
    V = W[:, keep]
    for (d, _, trev) in entries
        dV = d[idx, idx] * (trev ? conj(V) : V)
        norm(dV - V * (V' * dV)) <= rtol * max(1, norm(dV)) || return nothing
    end
    return Matrix{CT}(V)
end

# Restrict the band rows of one IBZ gauge to the covariant band space: zero
# the masked rows, then restore the projection onto each kept subspace.
function _mask_bands!(Uk::AbstractMatrix, ok::AbstractVector{Bool}, subspaces)
    kept = [V * (V' * Uk[idx, :]) for (idx, V) in subspaces]
    Uk[.!ok, :] .= 0
    for ((idx, _), Ui) in zip(subspaces, kept)
        Uk[idx, :] .= Ui
    end
    return Uk
end

"""
    $(SIGNATURES)

One group average of the little-group action,
`𝒜[U](ki) = (1/N_h) Σ_ĥ d(ĥ) 𝒦_h[U(ki) 𝓛_ĥ(ki)]`. For exact
representation matrices on the masked (covariant) band space it is the
orthogonal projector onto the covariant gauges, self-adjoint w.r.t. the real
inner product `Re tr(X†Y)`. With representation noise of size ε it is
self-adjoint and idempotent only up to O(ε); its iterates do not converge to
a projector as m → ∞ (an eigenvalue 1 − ε decays), but for 1 ≪ m ≪ 1/ε they
approximate it to O(mε) — see [`project_covariant!`](@ref).
"""
function _group_average_entries!(U_ibz, projector, nk_ibz)
    nb, nw = size(U_ibz, 1), size(U_ibz, 2)
    Uk = similar(U_ibz, nb, nw)
    UL = similar(U_ibz, nb, nw)
    acc = similar(U_ibz, nb, nw)
    for iki in 1:nk_ibz
        Uk .= view(U_ibz, :, :, iki)
        fill!(acc, 0)
        for (d, L, trev) in projector[iki]
            mul!(UL, Uk, L)
            trev && (UL .= conj.(UL))
            mul!(acc, d, UL, true, true)
        end
        view(U_ibz, :, :, iki) .= acc ./ length(projector[iki])
    end
    return U_ibz
end

"""
    $(SIGNATURES)

One little-group average of an IBZ gauge,
`U(ki) ← (1/|G_ki|) Σ_g d(g) 𝒦_g[U(ki) 𝓛_g(ki)]` over the entries of
`sc.projector.entries`. Overwrites `U_ibz`; [`project_covariant!`](@ref) applies it a
fixed number of times.
"""
group_average!(U_ibz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint) =
    _group_average_entries!(U_ibz, sc.projector.entries, n_kpoints(sc))

"""
    $(SIGNATURES)

Covariance projector ``𝒫``: restrict the band rows to the covariant band
space (zero the symmetry-broken bands, keep the invariant subspaces of cut
multiplets), then apply [`group_average!`](@ref) a *fixed* number of times
(`sc.projector.iterations`, probed at build time). Idempotent and
self-adjoint to the numerical quality of the `d` matrices; its image is the
space of covariant gauges. The
fixed iteration count keeps 𝒫 exactly linear, so objective compositions
through 𝒫 are exactly differentiable. Overwrites `U_ibz`.
"""
function project_covariant!(
        U_ibz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint;
        niter::Integer = sc.projector.iterations,
    )
    for iki in 1:n_kpoints(sc)
        _mask_bands!(
            view(U_ibz, :, :, iki), sc.projector.covariant_bands[iki],
            sc.projector.covariant_subspaces[iki],
        )
    end
    for _ in 1:niter
        group_average!(U_ibz, sc)
    end
    return U_ibz
end

project_covariant(U_ibz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint; kwargs...) =
    project_covariant!(copy(U_ibz), sc; kwargs...)

"""
    $(SIGNATURES)

Residual `max_k ‖U(ki) − 𝒫[U](ki)‖` measuring how far the gauge is from
covariance (0 for a symmetry-adapted gauge).
"""
function covariance_residual(U_ibz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint)
    P = project_covariant(U_ibz, sc)
    return maximum(norm(view(U_ibz, :, :, ik) - view(P, :, :, ik)) for ik in 1:n_kpoints(sc))
end

"""
    reconstruction_residual(U_fbz, U_ibz, sc)

`max_k ‖U(kf) − 𝒦_f[U(ki) Lmat(kf)]‖`: how far a full-mesh gauge is from
the reconstruction of an IBZ gauge on the full mesh. It is 0 for
`U_fbz = reconstruct_gauges(U_ibz, sc)`.
"""
function reconstruction_residual(
        U_fbz::AbstractArray{<:Complex, 3}, U_ibz::AbstractArray{<:Complex, 3},
        sc::SymmetryConstraint,
    )
    size(U_fbz, 3) == n_kpoints_fbz(sc) && size(U_ibz, 3) == n_kpoints(sc) ||
        throw(DimensionMismatch("reconstruction_residual expects a full-mesh and an IBZ gauge"))
    reconstructed = reconstruct_gauges(U_ibz, sc)
    return maximum(
        norm(view(U_fbz, :, :, ik) - view(reconstructed, :, :, ik)) for ik in 1:n_kpoints_fbz(sc)
    )
end

"""
    symmetry_residual(U_fbz, sc) -> (; covariance, reconstruction)

How far a full-mesh gauge is from the symmetry constraint. `covariance` is
[`covariance_residual`](@ref) of its IBZ slices (the representatives at
`sc.kpoint_stars.ibz2fbz`); `reconstruction` is
[`reconstruction_residual`](@ref) against the covariant projection of those
representatives,
`max_k ‖U(kf) − 𝒦_f[𝒫U(ki) Lmat(kf)]‖`, how far the gauge on the star
members is from the covariant reconstruction of its own representatives.
Both are 0 for a symmetry-adapted gauge. An ordinary MLWF gauge is
constrained by neither; when it breaks the symmetry, `reconstruction` is
usually the larger, since the star members are optimized independently of
their representatives.

Both are measured against the fixed phase convention of the target matrices:
for an antiunitary constraint a common factor `i` on a covariant gauge, which
changes no Wannier function physically, already gives the maximal
`covariance` (√2 for a Kramers pair). Use [`kramers_overlap`](@ref) or the
block singular values of [`symmetry_overlap`](@ref) for a convention-free
measure.
"""
function symmetry_residual(U_fbz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint)
    size(U_fbz, 3) == n_kpoints_fbz(sc) ||
        throw(DimensionMismatch("symmetry_residual expects a full-mesh gauge with $(n_kpoints_fbz(sc)) kpoints"))
    representative = extract_ibz_gauges(U_fbz, sc)
    projected = project_covariant(representative, sc)
    # covariance_residual(representative, sc), inlined to reuse `projected`
    # below instead of projecting twice
    covariance = maximum(
        norm(view(representative, :, :, ik) - view(projected, :, :, ik)) for ik in 1:n_kpoints(sc)
    )
    reconstruction = reconstruction_residual(U_fbz, projected, sc)
    return (; covariance, reconstruction)
end

"""
    symmetry_overlap(U_fbz, sc, isym) -> Matrix

Overlaps of the Wannier functions of the full-mesh gauge `U_fbz` with their
images under the symmetry operation `isym`,
`O[m, n] = ⟨w_{m, R_m} | ĝ w_{n, 0}⟩`, where `R_m` is the lattice vector of
the home-cell image prescribed by the target representation
(`sc.wannier_symmetry.translations`). `U_fbz` is expressed in the unfolded
band basis `ψ(k) = ĝ₀(k) ψ(ki)` of the constraint, i.e. that of
`Model(sm)` and [`reconstruct_gauges`](@ref).

For a gauge that satisfies the constraint, `O` equals the target matrix
`D(ĝ)` up to the phase convention of the target. Unlike the covariance
defect of [`symmetry_residual`](@ref), which is measured against that fixed
convention, the singular values of the blocks of `O` do not depend on the
phase, or any unitary mixing, of the Wannier functions within a block; see
[`kramers_overlap`](@ref). Band components outside the window are dropped:
for a band space cut through a multiplet, `O` is the overlap with the part of
`ĝ w_n` inside it.
"""
function symmetry_overlap(
        U_fbz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint{T}, isym::Integer,
    ) where {T}
    size(U_fbz, 3) == n_kpoints_fbz(sc) ||
        throw(DimensionMismatch("symmetry_overlap expects a full-mesh gauge with $(n_kpoints_fbz(sc)) kpoints"))
    size(U_fbz, 1) == n_bands(sc) && size(U_fbz, 2) == n_wannier(sc) ||
        throw(DimensionMismatch("gauge is not n_bands × n_wannier"))
    (; symops, orbital_reps, translations) = sc.wannier_symmetry
    (; kpoints_fbz, kpoints_ibz, fbz2ibz) = sc.kpoint_stars
    op = symops[isym]
    nw = n_wannier(sc)
    # R_m of every row m: the image cell prescribed by the target
    D = orbital_reps[isym].D
    Rrow = zeros(Vec3{Int}, nw)
    for n in 1:nw, m in 1:nw
        abs(D[m, n]) > 1.0e-8 && (Rrow[m] = translations[isym][n])
    end
    O = zeros(Complex{T}, nw, nw)
    for (ik, k) in enumerate(kpoints_fbz)
        iki, isym_k = fbz2ibz[ik]
        ik2 = findfirst(isequivalent(rotate_kpoint(k, op)), kpoints_fbz)
        isnothing(ik2) && error("mesh is not closed under operation $isym")
        k2 = kpoints_fbz[ik2]
        fbz2ibz[ik2][1] == iki || error("k and ĝk are not in the same star")
        isym_k2 = fbz2ibz[ik2][2]
        # ĝ ĝ₀(k) = ĝ₀(ĝk) ∘ (factor · ĥ ∘ t_T),  ĥ ∈ G_ki
        isym_h, factor, T_lat = compose_symops(
            sc.wannier_symmetry.spinors, symops, [isym_k2, isym, isym_k], [true, false, false]
        )
        ih = findfirst(==(isym_h), sc.projector.littlegroup_ops[iki])
        isnothing(ih) && error("ĥ is not in the little group of IBZ kpoint $iki")
        ki = kpoints_ibz[iki]
        trev_h = symops[isym_h].time_reversal
        c = factor * _kconj(cis(-2π * dot(ki, T_lat)), trev_h)
        # ĝ ψ(k) = ψ(ĝk) B,  B = 𝒦_{ĝ₀(ĝk)}[c d(ĥ, ki)]
        B = _kconj(c * Matrix(sc.projector.littlegroup_d[iki][ih]), symops[isym_k2].time_reversal)
        Uk = _kconj(view(U_fbz, :, :, ik), op.time_reversal)
        phases = [cis(2π * dot(k2, R)) for R in Rrow]
        O .+= Diagonal(phases) * (view(U_fbz, :, :, ik2)' * (B * Uk))
    end
    return O ./ n_kpoints_fbz(sc)
end

"""
    kramers_overlap(U_fbz, sc) -> Vector

Convention-free time-reversal diagnostic of the full-mesh gauge `U_fbz`, one
value per Wannier function `n`: the smallest singular value of the block of
[`symmetry_overlap`](@ref)`(U_fbz, sc, iθ)` that maps `n` (with the functions
the target couples to it under time reversal θ) onto its prescribed image.
For a Kramers pair `(w_1, w_2)` both entries are `|⟨w_1|θ w_2⟩|`: independent
of the phase of either function, and 1 exactly when θ w_2 equals w_1 up to a
phase. It is 1 for a time-reversal-covariant gauge and below 1 for Wannier
functions that are not time-reversal images of each other, whereas the
covariance defect of [`symmetry_residual`](@ref) also counts a mere phase
convention (a common factor `i` on a covariant Kramers pair gives its maximum
√2). The Wannier functions must keep the labels of the target, as an
optimization started from its projections does; a relabeled gauge compares
the wrong partners.
"""
function kramers_overlap(U_fbz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint)
    symops = sc.wannier_symmetry.symops
    iθ = findfirst(op -> op.time_reversal && op.W == I && all(iszero, op.v), symops)
    isnothing(iθ) && throw(ArgumentError("the symmetry operations contain no pure time reversal"))
    O = symmetry_overlap(U_fbz, sc, iθ)
    D = sc.wannier_symmetry.orbital_reps[iθ].D
    overlap = zeros(real(eltype(O)), n_wannier(sc))
    for (rows, cols) in _orbital_blocks(D)
        overlap[cols] .= minimum(svdvals(O[rows, cols]))
    end
    return overlap
end

# Blocks (rows, columns) of a block-monomial orbital matrix: the connected
# components of its nonzero pattern, columns mapped onto rows.
function _orbital_blocks(D::AbstractMatrix; atol::Real = 1.0e-8)
    n = size(D, 2)
    seen = falses(n)
    blocks = Tuple{Vector{Int}, Vector{Int}}[]
    for n0 in 1:n
        seen[n0] && continue
        cols, rows = Int[n0], Int[]
        seen[n0] = true
        i = 1
        while i <= length(cols)
            for m in findall(x -> abs(x) > atol, view(D, :, cols[i]))
                m in rows && continue
                push!(rows, m)
                for c in findall(x -> abs(x) > atol, view(D, m, :))
                    seen[c] || (seen[c] = true; push!(cols, c))
                end
            end
            i += 1
        end
        push!(blocks, (sort!(rows), sort!(cols)))
    end
    return blocks
end

"""
    $(SIGNATURES)

Reconstruct IBZ gauges on the full mesh, `U(kf) = 𝒦_f[U(ki) Lmat(kf)]` (C2).
Writes into `U_fbz` and returns it.
"""
function reconstruct_gauges!(
        U_fbz::AbstractArray{<:Complex, 3},
        U_ibz::AbstractArray{<:Complex, 3},
        sc::SymmetryConstraint,
    )
    (; fbz2ibz) = sc.kpoint_stars
    (; Lmat) = sc.kpoint_star_reps
    trev_f = sc.kpoint_star_reps.trev
    for ikf in 1:n_kpoints_fbz(sc)
        iki = fbz2ibz[ikf][1]
        Uf = view(U_fbz, :, :, ikf)
        mul!(Uf, view(U_ibz, :, :, iki), Lmat[ikf])
        trev_f[ikf] && (Uf .= conj.(Uf))
    end
    return U_fbz
end

"""
    $(SIGNATURES)

Allocating version of [`reconstruct_gauges!`](@ref): the full-mesh gauge
`U(kf) = 𝒦_f[U(ki) Lmat(kf)]` reconstructed from the IBZ gauge `U_ibz`.
"""
reconstruct_gauges(U_ibz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint) =
    reconstruct_gauges!(
    similar(U_ibz, size(U_ibz, 1), size(U_ibz, 2), n_kpoints_fbz(sc)), U_ibz, sc
)

"""
    $(SIGNATURES)

Reconstruct the full-mesh eigenvalues from the `n_bands × n_kpoints_ibz`
IBZ eigenvalues: every FBZ kpoint takes the eigenvalues of its IBZ kpoint.
"""
reconstruct_eigenvalues(eigenvalues_ibz::AbstractMatrix, sc::SymmetryConstraint) =
    reconstruct_eigenvalues(eigenvalues_ibz, sc.kpoint_stars.fbz2ibz)

"""
    $(SIGNATURES)

Pull a full-mesh canonical gradient `dΩ/dU*(kf)` back to the IBZ variables:
`G(ki) = Σ_{kf ∈ star(ki)} 𝒦_f[G(kf)] Lmat(kf)†` (adjoint of the expansion).
The covariance projector is *not* applied here.
"""
function pullback_gauges!(
        G_ibz::AbstractArray{<:Complex, 3},
        G_fbz::AbstractArray{<:Complex, 3},
        sc::SymmetryConstraint,
    )
    fill!(G_ibz, 0)
    (; fbz2ibz) = sc.kpoint_stars
    (; Lmat) = sc.kpoint_star_reps
    trev_f = sc.kpoint_star_reps.trev
    for ikf in 1:n_kpoints_fbz(sc)
        iki = fbz2ibz[ikf][1]
        Gf = _kconj(view(G_fbz, :, :, ikf), trev_f[ikf])
        mul!(view(G_ibz, :, :, iki), Gf, Lmat[ikf]', true, true)
    end
    return G_ibz
end

"""
    $(SIGNATURES)

Extract the IBZ slices of a full-mesh gauge array (at the representative
FBZ indices of the IBZ kpoints).
"""
function extract_ibz_gauges(U_fbz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint)
    return U_fbz[:, :, sc.kpoint_stars.ibz2fbz]
end

"""
    $(SIGNATURES)

Reconstruct the full-mesh overlaps from the IBZ overlaps using the cached
[`SymmetryConstraint`](@ref) tables,
`M^{(kf,bf)} = phase · 𝒦_f[M^{(ki,bi)} · d]` — the same result as the
symop-driven `reconstruct_overlaps` methods of src/symmetry/operations.jl, but
table-driven. Returns only `M_fbz` (the k+b bookkeeping is already fixed by
the constraint's global b ordering).
"""
function reconstruct_overlaps(
        M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint
    )
    nb = size(M_ibz, 1)
    (; fbz2ibz) = sc.kpoint_stars
    (; ibi_of) = sc.neighbor_stars
    trev_f = sc.kpoint_star_reps.trev
    (; phase, dmat) = sc.neighbor_star_reps
    Mf = zeros_overlap(eltype(M_ibz), nb, n_bvectors(sc), n_kpoints_fbz(sc))
    for ikf in 1:n_kpoints_fbz(sc)
        iki = fbz2ibz[ikf][1]
        for ibf in 1:n_bvectors(sc)
            ibi = ibi_of[ibf, ikf]
            Mv = view(Mf, :, :, ibf, ikf)
            mul!(Mv, view(M_ibz, :, :, ibi, iki), dmat[ibf, ikf])
            trev_f[ikf] && (Mv .= conj.(Mv))
            Mv .*= phase[ibf, ikf]
        end
    end
    return Mf
end

# -----------------------------------------------------------------------------
# Full-mesh evaluation: reconstruct the IBZ gauge on the full mesh, run the standard
# full-mesh spread/gradient kernels, and pull the gradient back to the IBZ.
# -----------------------------------------------------------------------------

"""
Scratch buffers for symmetry-constrained localization. `full` carries the
standard [`FullMeshWorkspace`](@ref) (its `U`/`GU`/`MU`/`Mt` buffers are
used by the full-mesh kernels); the `*_ibz` arrays hold the IBZ variables in
the `(X, Y)` disentanglement layout.

# Fields
$(FIELDS)
"""
struct SymmetricFullMeshWorkspace{T} <: Workspace
    """the full-mesh model the ordinary kernels run on"""
    model::Model{T}

    """the standard [`FullMeshWorkspace`](@ref) of `model`, whose
    `U`/`GU`/`MU`/`Mt` buffers the full-mesh kernels use"""
    full::FullMeshWorkspace{T}

    """the covariant gauge at the IBZ kpoints,
    `n_bands × n_wann × n_kpoints_ibz`"""
    U_ibz::Array{Complex{T}, 3}

    """the canonical gradient `dΩ/dU*(ki)` pulled back to the IBZ kpoints,
    `n_bands × n_wann × n_kpoints_ibz`"""
    G_ibz::Array{Complex{T}, 3}

    """dense scratch of the `X` factor of the `(X, Y)` layout at the IBZ
    kpoints, `n_wann × n_wann × n_kpoints_ibz`"""
    X_ibz::Array{Complex{T}, 3}

    """dense scratch of the `Y` factor of the `(X, Y)` layout at the IBZ
    kpoints, `n_bands × n_wann × n_kpoints_ibz`"""
    Y_ibz::Array{Complex{T}, 3}

    """frozen-state mask at the IBZ kpoints, `n_bands × n_kpoints_ibz`"""
    frozen_ibz::BitMatrix

    """static ranges and row maps of the compact `(X, Y)` storage at the IBZ
    kpoints"""
    xy::_XYStructure
end

_smallest_diagonal_overlap(ws::SymmetricFullMeshWorkspace) = _smallest_diagonal_overlap(ws.full)

# NOTE: the full-mesh path (this workspace + `_fg_fullmesh_core!`) is the only place in
# this file that takes a `Model`, and it reads nothing beyond the size
# accessors, `model.kneighbors`, `model.overlaps`, and `model.frozen_states`
# (via `FullMeshWorkspace(model)` and `compute_MU_Mt!`/`omega_grad!`). Everything
# else in this file acts on gauge arrays + `SymmetryConstraint` only. The
# workspace keeps `model`, e.g. `Model(sm)` reconstructed once from a
# `SymmetricModel`.
function SymmetricFullMeshWorkspace(model::Model{T}, sc::SymmetryConstraint{T}) where {T}
    nb, nw = n_bands(model), n_wannier(model)
    nb == n_bands(sc) && nw == n_wannier(sc) ||
        error("model and symmetry constraint sizes do not match")
    n_kpoints(model) == n_kpoints_fbz(sc) ||
        error("model must live on the full mesh of the symmetry constraint")
    full = FullMeshWorkspace(model)
    U_ibz = zeros(Complex{T}, nb, nw, n_kpoints(sc))
    G_ibz = zeros(Complex{T}, nb, nw, n_kpoints(sc))
    X_ibz = zeros(Complex{T}, nw, nw, n_kpoints(sc))
    Y_ibz = zeros(Complex{T}, nb, nw, n_kpoints(sc))
    frozen_ibz = model.frozen_states[:, sc.kpoint_stars.ibz2fbz]
    included_ibz = model.included_states[:, sc.kpoint_stars.ibz2fbz]
    _check_included_multiplets(included_ibz, sc)
    xy = _xy_structure(frozen_ibz, nw, included_ibz)
    _initialize_compact_y!(Y_ibz, xy)
    return SymmetricFullMeshWorkspace(model, full, U_ibz, G_ibz, X_ibz, Y_ibz, frozen_ibz, xy)
end

"""
Full-mesh-path core: value and (unprojected) canonical gradient `dΩ/dU*(ki)` for the
covariant gauge already stored in `ws.U_ibz` — reconstruct it on the full mesh, run
the standard full-mesh kernels, pull the gradient back to the IBZ. Writes the
gradient into `G_ibz` when given. Counterpart of [`_fg_factorized_core!`](@ref).
"""
_fg_fullmesh_core!(F, G_ibz, model::Model, sc::SymmetryConstraint, ws::SymmetricFullMeshWorkspace) =
    _fg_fullmesh_core!(F, G_ibz, (r, _) -> r, model, sc, ws)

function _fg_fullmesh_core!(
        F, G_ibz, penalty::Function,
        model::Model, sc::SymmetryConstraint, ws::SymmetricFullMeshWorkspace,
    )
    reconstruct_gauges!(ws.full.U, ws.U_ibz, sc)

    kneighbors, overlaps = model.kneighbors, model.overlaps
    compute_MU_Mt!(ws.full, kneighbors, overlaps, ws.full.U)

    if G_ibz !== nothing
        omega_grad!(penalty, ws.full.GU, kneighbors, overlaps, ws.full)
        pullback_gauges!(G_ibz, ws.full.GU, sc)
    end

    F === nothing && return nothing
    # value of the *plain* spread; penalty terms are the objective's to add
    # (the WF centers are left in `ws.full.r` for it)
    return omega!(kneighbors, overlaps, ws.full).Ω
end

# -----------------------------------------------------------------------------
# IBZ-factorized evaluation: all band-dimension products stay on the IBZ; star
# members are reached through the nw×nw star expansion matrices (factorization
# identity, SM Theorem "overlap reconstruction")
#   M̃^{(kf,bf)} = phase · 𝒦_f[ L† M̃_i R ],
# and the gradient seeds are accumulated back onto the IBZ pairs,
#   𝒦^{(ki,bi)} = Σ_{kf ∈ star} (4 w_b/N_k) 𝒦_f[phase] · R 𝒦_f[diag T] L†,
#   dΩ/dU*(ki) = Σ_bi MU_i 𝒦^{(ki,bi)}  (then projected).
# -----------------------------------------------------------------------------

"""
Scratch buffers for the IBZ-factorized evaluation. All arrays are IBZ-sized except
the reconstructed diagonals `tdiag`, which live on the full mesh but hold only
`n_wann` numbers per (kpoint, b-vector).

The pass-0 buffers `Ukb`, `MU`, `Mt` and the seed accumulators `K` are
indexed per (ibi, iki) in their last two dimensions.

# Fields
$(FIELDS)
"""
struct IBZFactorizedWorkspace{T} <: Workspace
    """the covariant gauge at the IBZ kpoints,
    `n_bands × n_wann × n_kpoints_ibz`"""
    U_ibz::Array{Complex{T}, 3}

    """the canonical gradient `dΩ/dU*(ki)` at the IBZ kpoints,
    `n_bands × n_wann × n_kpoints_ibz`"""
    G_ibz::Array{Complex{T}, 3}

    """dense scratch of the `X` factor of the `(X, Y)` layout at the IBZ
    kpoints, `n_wann × n_wann × n_kpoints_ibz`"""
    X_ibz::Array{Complex{T}, 3}

    """dense scratch of the `Y` factor of the `(X, Y)` layout at the IBZ
    kpoints, `n_bands × n_wann × n_kpoints_ibz`"""
    Y_ibz::Array{Complex{T}, 3}

    """frozen-state mask at the IBZ kpoints, `n_bands × n_kpoints_ibz`"""
    frozen_ibz::BitMatrix

    """static ranges and row maps of the compact `(X, Y)` storage at the IBZ
    kpoints"""
    xy::_XYStructure

    """U(ki+bi) per (ibi, iki), `n_bands × n_wann × n_bvectors × n_kpoints_ibz`"""
    Ukb::Array{Complex{T}, 4}

    """MU_i = M^{(ki,bi)} U(ki+bi) per (ibi, iki),
    `n_bands × n_wann × n_bvectors × n_kpoints_ibz`"""
    MU::Array{Complex{T}, 4}

    """M̃_i = U(ki)† MU_i per (ibi, iki),
    `n_wann × n_wann × n_bvectors × n_kpoints_ibz`"""
    Mt::Array{Complex{T}, 4}

    """per-(ibi, iki) seed accumulators 𝒦,
    `n_wann × n_wann × n_bvectors × n_kpoints_ibz`"""
    K::Array{Complex{T}, 4}

    """reconstructed diagonals t_n^{(kf, bf)} on the full mesh,
    `n_wann × n_bvectors × n_kpoints`"""
    tdiag::Array{Complex{T}, 3}

    """WF centers of the last evaluation, Cartesian (Å), length `n_wann`"""
    r::Vector{Vec3{T}}

    """fixed guiding centers for Im-log branches (zeros = principal branch)"""
    guiding_centers::Vector{Vec3{T}}

    """`n_wann × n_wann` scratch"""
    tmp1::Matrix{Complex{T}}

    """`n_wann × n_wann` scratch"""
    tmp2::Matrix{Complex{T}}
end

# the reconstructed full-mesh diagonals of the last evaluation
_smallest_diagonal_overlap(ws::IBZFactorizedWorkspace) = minimum(abs, ws.tdiag)

# `frozen_ibz` and `included_ibz` are the masks at the IBZ kpoints
function IBZFactorizedWorkspace(
        frozen_ibz::AbstractMatrix{Bool}, sc::SymmetryConstraint{T},
        included_ibz::AbstractMatrix{Bool} = trues(size(frozen_ibz)),
    ) where {T}
    nb, nw, nki, nkf, nbv = n_bands(sc), n_wannier(sc), n_kpoints(sc), n_kpoints_fbz(sc), n_bvectors(sc)
    size(frozen_ibz) == size(included_ibz) == (nb, nki) || throw(
        DimensionMismatch("masks must have size ($nb, $nki), got $(size(frozen_ibz))")
    )
    CT = Complex{T}
    frozen_ibz = BitMatrix(frozen_ibz)
    _check_included_multiplets(included_ibz, sc)
    xy = _xy_structure(frozen_ibz, nw, included_ibz)
    Y_ibz = zeros(CT, nb, nw, nki)
    _initialize_compact_y!(Y_ibz, xy)
    return IBZFactorizedWorkspace(
        zeros(CT, nb, nw, nki), zeros(CT, nb, nw, nki),
        zeros(CT, nw, nw, nki), Y_ibz, frozen_ibz, xy,
        zeros(CT, nb, nw, nbv, nki), zeros(CT, nb, nw, nbv, nki),
        zeros(CT, nw, nw, nbv, nki), zeros(CT, nw, nw, nbv, nki),
        zeros(CT, nw, nbv, nkf), zeros(Vec3{T}, nw), zeros(Vec3{T}, nw),
        zeros(CT, nw, nw), zeros(CT, nw, nw),
    )
end

"""
IBZ-factorized core: value and (unprojected) canonical gradient `dΩ/dU*(ki)` for the
covariant gauge already stored in `ws.U_ibz`. Writes the gradient into
`G_ibz` when given. The `penalty` function hooks a WF-center penalty into the
gradient seeds' `q_n`, exactly as in the penalty-aware `omega_grad!` of
src/spread.jl (the value of the penalty term is the objective's to add; the
WF centers are left in `ws.r` for it). The identity default is a no-op.
"""
_fg_factorized_core!(
    F, G_ibz,
    M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint,
    ws::IBZFactorizedWorkspace,
) = _fg_factorized_core!(F, G_ibz, (r, _) -> r, M_ibz, sc, ws)

function _fg_factorized_core!(
        F, G_ibz, penalty::Function,
        M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint{T},
        ws::IBZFactorizedWorkspace{T},
    ) where {T}
    nw, nki, nkf, nbv = n_wannier(sc), n_kpoints(sc), n_kpoints_fbz(sc), n_bvectors(sc)
    (; fbz2ibz) = sc.kpoint_stars
    (; ibi_of, ikb, ikpb_fbz, minus_b) = sc.neighbor_stars
    (; Lmat) = sc.kpoint_star_reps
    trev_f = sc.kpoint_star_reps.trev
    (; Aib, trev_kb, phase, Rmat) = sc.neighbor_star_reps
    bvecs, wb = sc.neighbor_stars.kstencil.bvectors, sc.neighbor_stars.kstencil.bweights

    # Pass 0 (heavy, IBZ only): U(ki+bi), MU_i, M̃_i — with Hermiticity-pair
    # halving of the band-dimension GEMMs. The pair (ki, bi) has its dagger
    # member at the FBZ point ikpb = ikpb_fbz[ibi, iki] with b-vector −bi:
    # in the fixed gauge M̃^{(ikpb, −bi)} = (M̃_i^{(iki,ibi)})† exactly. The
    # star tables at (ib2, ikpb), ib2 = minus_b[ibi], map that same object
    # to the IBZ pair p = (kb, ibi2) = (ikb[ibi,iki], ibi_of[ib2,ikpb]):
    #   (M̃_q)† = phase2 · 𝒦_2[ L2† · M̃_p · R2 ],   q = (iki, ibi),
    # with phase2 = phase[ib2,ikpb], L2 = Lmat[ikpb],
    # R2 = Rmat[ib2,ikpb], 𝒦_2 flag trev_f[ikpb]. Solving (L2, R2
    # unitary) gives the partner M̃ as a cheap nw-dimensional conjugation:
    #   M̃_q = conj(phase2) · 𝒦_2[ R2† · M̃_p† · L2 ]                     (HP)
    #
    # The partner map q ↦ p is not an involution: P² can land on a
    # little-group-related b at ki. Where q and p form a true 2-cycle
    # (P(p) = q) the stored overlaps are Hermiticity-consistent and (HP) is
    # machine-exact (max 5e-12 on Si2_hse, 3e-13 on Ge4Ru4); along P-chains
    # the two data entries are related only through a little-group rotation,
    # so (HP) holds only to the data's symmetry noise (4e-7 on Ge4Ru4, 7e-4
    # on Si2_hse). Only 2-cycle pairs are therefore *derived* (the member
    # with the larger linear key (iki−1)·nbv + ibi); everything else —
    # including self-paired pairs — is *canonical* and computed directly,
    # which keeps the IBZ-factorized value/gradient identical to the full-mesh path instead of
    # only data-noise-close.
    pair_key(jki, jbi) = (jki - 1) * nbv + jbi
    partner_of(jki, jbi) =
        (ikb[jbi, jki], ibi_of[minus_b[jbi], ikpb_fbz[jbi, jki]])
    function pair_derived(jki, jbi)
        kb, jbi2 = partner_of(jki, jbi)
        return pair_key(kb, jbi2) < pair_key(jki, jbi) &&
            partner_of(kb, jbi2) == (jki, jbi)
    end

    # Loop A (all pairs): U(ki+bi); and MU_i when the gradient is requested —
    # the gradient assembly needs MU for every pair, so there is no halving
    # there. The value-only path skips MU here entirely and skips U(ki+bi)
    # for the derived pairs (unused there) — that is where the pass-0 gain
    # lives.
    for iki in 1:nki, ibi in 1:nbv
        G_ibz === nothing && pair_derived(iki, ibi) && continue
        kb = ikb[ibi, iki]
        Uk = view(ws.Ukb, :, :, ibi, iki)
        mul!(Uk, view(ws.U_ibz, :, :, kb), Aib[ibi, iki])
        trev_kb[ibi, iki] && (Uk .= conj.(Uk))
        if G_ibz !== nothing
            mul!(view(ws.MU, :, :, ibi, iki), view(M_ibz, :, :, ibi, iki), Uk)
        end
    end
    # Loop B (canonical pairs only): M̃_i = U(ki)† (M·U(ki+bi)); on the
    # value-only path the M·U product is formed here, for the canonical
    # pairs only, reusing the MU slice as scratch.
    for iki in 1:nki, ibi in 1:nbv
        pair_derived(iki, ibi) && continue
        MUv = view(ws.MU, :, :, ibi, iki)
        if G_ibz === nothing
            mul!(MUv, view(M_ibz, :, :, ibi, iki), view(ws.Ukb, :, :, ibi, iki))
        end
        mul!(view(ws.Mt, :, :, ibi, iki), view(ws.U_ibz, :, :, iki)', MUv)
    end
    # Loop C (derived pairs): M̃ from the canonical partner via the
    # Hermiticity-pair identity (HP) — no band-dimension GEMM. The partner of a derived pair is the
    # smaller-key member of a 2-cycle, hence canonical and already computed.
    for iki in 1:nki, ibi in 1:nbv
        pair_derived(iki, ibi) || continue
        kb, ibi2 = partner_of(iki, ibi)
        ikpb = ikpb_fbz[ibi, iki]
        ib2 = minus_b[ibi]
        Mq = view(ws.Mt, :, :, ibi, iki)
        ws.tmp1 .= view(ws.Mt, :, :, ibi2, kb)'
        mul!(ws.tmp2, Rmat[ib2, ikpb]', ws.tmp1)
        mul!(Mq, ws.tmp2, Lmat[ikpb])
        trev_f[ikpb] && (Mq .= conj.(Mq))
        Mq .*= conj(phase[ib2, ikpb])
    end

    # Sweep 1 (light, full mesh): reconstructed diagonals and centers.
    # `ws.guiding_centers` fixes the Im-log branches (cf. spread.jl; zeros by default).
    rg = ws.guiding_centers
    fill!(ws.r, zero(Vec3{T}))
    for ikf in 1:nkf
        iki = fbz2ibz[ikf][1]
        L = Lmat[ikf]
        Lrv, Lnz = rowvals(L), nonzeros(L)
        for ibf in 1:nbv
            ibi = ibi_of[ibf, ikf]
            R = Rmat[ibf, ikf]
            Rrv, Rnz = rowvals(R), nonzeros(R)
            Mt = view(ws.Mt, :, :, ibi, iki)
            ph = phase[ibf, ikf]
            trev = trev_f[ikf]
            # t_n = (L e_n)† M̃_i (R e_n): O(s²) per diagonal via the sparse
            # columns of the block-monomial expansion matrices
            @inbounds for n in 1:nw
                t = zero(Complex{T})
                for iL in nzrange(L, n), iR in nzrange(R, n)
                    t += conj(Lnz[iL]) * Mt[Lrv[iL], Rrv[iR]] * Rnz[iR]
                end
                trev && (t = conj(t))
                t *= ph
                ws.tdiag[n, ibf, ikf] = t
                gl = imaglog_guided(t, bvecs[ibf] ⋅ rg[n])
                ws.r[n] -= gl * (wb[ibf] * bvecs[ibf])
            end
        end
    end
    ws.r ./= nkf

    Ω = nothing
    if F !== nothing
        Ω = zero(T)
        @inbounds for ikf in 1:nkf, ibf in 1:nbv, n in 1:nw
            t = ws.tdiag[n, ibf, ikf]
            gl = imaglog_guided(t, bvecs[ibf] ⋅ rg[n])
            Ω += wb[ibf] * (1 - abs2(t) + gl^2)
        end
        Ω = Ω / nkf - sum(r -> sum(abs2, r), ws.r)
    end

    if G_ibz !== nothing
        # Sweep 2: accumulate the seeds 𝒦 on the IBZ pairs
        fill!(ws.K, 0)
        Tn = zeros(Complex{T}, nw)
        for ikf in 1:nkf
            iki = fbz2ibz[ikf][1]
            L = Lmat[ikf]
            Lrv, Lnz = rowvals(L), nonzeros(L)
            trev = trev_f[ikf]
            for ibf in 1:nbv
                ibi = ibi_of[ibf, ikf]
                c = 4 * wb[ibf] / nkf
                # 𝒦_f[phase · diag(T)]: both factors conjugated for
                # time-reversal star members, neither otherwise
                ph = _kconj(phase[ibf, ikf], trev)
                @inbounds for n in 1:nw
                    t = ws.tdiag[n, ibf, ikf]
                    q = imaglog_guided(t, bvecs[ibf] ⋅ rg[n]) +
                        bvecs[ibf] ⋅ penalty(ws.r[n], n)
                    s = -im * q / t - conj(t)
                    trev && (s = conj(s))
                    Tn[n] = c * ph * s
                end
                # 𝒦 += R diag(Tn) L† = Σ_n Tn[n] (R e_n)(L e_n)†:
                # O(s²) outer products over the sparse columns
                R = Rmat[ibf, ikf]
                Rrv, Rnz = rowvals(R), nonzeros(R)
                Kv = view(ws.K, :, :, ibi, iki)
                @inbounds for n in 1:nw
                    for iR in nzrange(R, n)
                        rt = Rnz[iR] * Tn[n]
                        m = Rrv[iR]
                        for iL in nzrange(L, n)
                            Kv[m, Lrv[iL]] += rt * conj(Lnz[iL])
                        end
                    end
                end
            end
        end
        # assembly: dΩ/dU*(ki) = Σ_bi MU_i 𝒦
        fill!(G_ibz, 0)
        for iki in 1:nki, ibi in 1:nbv
            mul!(
                view(G_ibz, :, :, iki), view(ws.MU, :, :, ibi, iki),
                view(ws.K, :, :, ibi, iki), true, true,
            )
        end
    end

    return Ω
end

"""
    spread_ibz(M_ibz, U_ibz, sc) -> Spread

The full-mesh MV spread of the covariant IBZ gauge `U_ibz`, evaluated on the
IBZ: the value sweep of [`_fg_factorized_core!`](@ref) followed by the
decomposition of `omega!` (src/spread.jl). The full-mesh overlaps
`M̃^{(kf,bf)} = phase · 𝒦_f[L† M̃_i R]` have the Frobenius norm of their IBZ
source `M̃_i`, since the expansion matrices `L`, `R` are unitary and `|phase| = 1`; so
ΩI and the off-diagonal sum come from the IBZ `M̃`, and the diagonal parts
from the reconstructed diagonals `t_n^{(kf,bf)}` of the sweep.
"""
function spread_ibz(
        M_ibz::AbstractArray{<:Complex, 4}, U_ibz::AbstractArray{<:Complex, 3},
        sc::SymmetryConstraint{T},
    ) where {T}
    nb, nw, nki, nkf, nbv = n_bands(sc), n_wannier(sc), n_kpoints(sc), n_kpoints_fbz(sc), n_bvectors(sc)
    (; fbz2ibz) = sc.kpoint_stars
    (; ibi_of) = sc.neighbor_stars
    bvecs = sc.neighbor_stars.kstencil.bvectors
    # the masks only shape the gradient layout, not the value
    ws = IBZFactorizedWorkspace(falses(nb, nki), sc)
    copyto!(ws.U_ibz, U_ibz)
    # the sweep fills `ws.Mt`, the reconstructed diagonals `ws.tdiag` and the centers
    _fg_factorized_core!(nothing, nothing, M_ibz, sc, ws)

    wb, rg, r = sc.neighbor_stars.kstencil.bweights, ws.guiding_centers, copy(ws.r)
    frobenius = [sum(abs2, view(ws.Mt, :, :, ibi, iki)) for ibi in 1:nbv, iki in 1:nki]
    r² = zeros(T, nw)
    ΩI = ΩOD = ΩD = zero(T)
    @inbounds for ikf in 1:nkf, ibf in 1:nbv
        b = bvecs[ibf]
        f = frobenius[ibi_of[ibf, ikf], fbz2ibz[ikf][1]]
        diagonal = zero(T)
        for n in 1:nw
            t = ws.tdiag[n, ibf, ikf]
            gl = imaglog_guided(t, b ⋅ rg[n])
            diagonal += abs2(t)
            r²[n] += wb[ibf] * (1 - abs2(t) + gl^2)
            ΩD += wb[ibf] * (-gl - b ⋅ r[n])^2
        end
        ΩI += wb[ibf] * (nw - f)
        ΩOD += wb[ibf] * (f - diagonal)
    end
    r² ./= nkf
    ΩI /= nkf
    ΩOD /= nkf
    ΩD /= nkf
    ω = r² - map(x -> sum(abs2, x), r)
    return Spread(ΩI + ΩOD + ΩD, ΩI, ΩOD, ΩD, ΩOD + ΩD, ω, r)
end

"""
    $(SIGNATURES)

Transverse residual of the ambient spread gradient at a covariant IBZ gauge:
`‖G − 𝒫[G]‖ / ‖G‖`, with `G = dΩ/dU*` pulled back to the IBZ and `𝒫` the
covariance projector. An implementation diagnostic: `G` includes the
component normal to the orthonormal manifold, which depends on how the spread
formula extends off that manifold and which no admissible update can follow,
so the ratio is not an intrinsic measure of how strongly the gauge wants to
break the symmetry. Use [`constraint_release`](@ref) for that. Overwrites the
scratch buffers `ws.U_ibz` and `ws.G_ibz`.
"""
function symmetry_breaking_force!(
        M_ibz::AbstractArray{<:Complex, 4},
        sc::SymmetryConstraint,
        U_ibz::AbstractArray{<:Complex, 3},
        ws::IBZFactorizedWorkspace,
    )
    ws.U_ibz .= U_ibz
    _fg_factorized_core!(nothing, ws.G_ibz, M_ibz, sc, ws)
    G = copy(ws.G_ibz)
    P = project_covariant(G, sc)
    return norm(G - P) / norm(G)
end

# Orthogonal projection (real inner product Re tr) of an ambient gradient `G`
# onto the tangent space, at `U`, of the admissible gauges of one kpoint:
# U†U = I, the frozen states inside the range of U, the excluded states
# outside it. Tangent vectors are U A (A anti-Hermitian, a rotation among the
# Wannier functions) plus (P_inc − UU†) Z (1 − F F†), a motion of the subspace
# that keeps the frozen directions F = U[frozen, :]† of the Wannier space fixed.
function _admissible_tangent(
        U::AbstractMatrix, G::AbstractMatrix,
        frozen::AbstractVector{Bool}, included::AbstractVector{Bool},
    )
    UG = U' * G
    T = U * ((UG .- UG') ./ 2)
    R = copy(G)
    R[.!included, :] .= 0
    R .-= U * UG
    if any(frozen)
        F = U[frozen, :]'
        R .-= (R * F) * F'
    end
    return T .+ R
end

# Split a full-mesh tangent field `g` at the covariant gauge
# U(kf) = 𝒦_f[U(ki) L(kf)] into its symmetry-allowed part, the orthogonal
# projection onto the variations E[δU_ibz] of the expansion (C2) with δU_ibz a
# covariant tangent vector at the IBZ, and the rest. With E* the pullback,
# E*E = |star(ki)|, so the projection is E 𝒫 T (E* g / |star|). Returns the
# allowed part.
function _symmetric_part(
        g::AbstractArray{<:Complex, 3}, U_ibz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint,
        frozen_ibz::AbstractMatrix{Bool}, included_ibz::AbstractMatrix{Bool},
    )
    gi = pullback_gauges!(similar(U_ibz), g, sc)
    for iki in 1:n_kpoints(sc)
        view(gi, :, :, iki) ./= length(sc.kpoint_stars.members[iki])
    end
    project_covariant!(gi, sc)
    for iki in 1:n_kpoints(sc)
        view(gi, :, :, iki) .= _admissible_tangent(
            view(U_ibz, :, :, iki), view(gi, :, :, iki),
            view(frozen_ibz, :, iki), view(included_ibz, :, iki),
        )
    end
    return reconstruct_gauges(gi, sc)
end

# -----------------------------------------------------------------------------
# Schur (per-irrep block) parametrization — "Phase B" of the design doc.
#
# At each IBZ kpoint the unitary little subgroup acts on the (unmasked) band
# space by d̂(ĥ) and on the orbital space by W(ĥ) = 𝓛_ĥ(ki)† = D̃(ĥ, ki). Simultaneous
# block diagonalization (via eigenspaces of a generic commutant element)
# splits both into irrep copies; aligning every copy to a per-class reference
# irrep turns the covariance constraint into Schur block form
#   U(ki) = Σ_λ Σ_{j=1..dλ} Bb_λ[j] · C_λ · Bo_λ[j]†,
# with C_λ (m_b × m_o) free up to the Stiefel + frozen conditions, which are
# handled by the per-block DLL (X, Y) parametrization. Unitary-subgroup
# covariance is then exact by construction.
#
# Anti-unitary little-group elements â₀ (action ρ(â₀)[U] = d_a · conj(U A_a))
# permute the unitary-subgroup irrep classes, so the fixed-point condition
# U = ρ(â₀)[U] is block-wise antilinear ("corepresentation Schur blocks"):
# for every class λ there is a partner class λ′ and unitary intertwiners
# (S_b, S_o) on the copy spaces — Kronecker factors of the stacked-basis
# intertwiners, by Schur's lemma — such that
#   C_{λ′} = S_b · conj(C_λ) · S_o†.
# Pairing type (λ′ ≠ λ): C_{λ′} is derived from C_λ during gauge assembly (S_b/S_o
# absorbed into the λ′ bases), halving those parameters. Self-paired classes
# (λ′ = λ) satisfy an antilinear block involution K[C] = S_b conj(C) S_o†
# with K² = ω = ±1 (Wigner type, S conj(S) = ω·1 with consistent signs):
#   real type (ω = +1): Takagi-factorize S = W Wᵀ and absorb W into the
#     bases — the block becomes conj(C̃) = C̃, i.e. REAL (X, Y) parameters;
#   quaternionic type (ω = −1): Youla-factorize S = W J Wᵀ (J the standard
#     interleaved symplectic form) and absorb W — the block becomes
#     conj(C̃) = J_b C̃ J_o†, i.e. quaternion-structured (X, Y) stored by
#     their independent quaternion components.
# The flat parameter vector `x` is therefore REAL: unconstrained blocks
# store re/im pairs, real-type blocks store real entries, quaternionic
# blocks store the (a, b) components of q = [a b; -conj(b) conj(a)].
# Anti-unitary covariance is encoded in the classified blocks. Failed
# classification is an error: linear averaging would violate the nonlinear
# semiunitarity and frozen-subspace constraints.
# -----------------------------------------------------------------------------

using Random: MersenneTwister, randn!

"""
How a Schur block carries the anti-unitary part of the little group
(assigned by `_classify_aop`):

- `ANTIUNITARY_NONE`: purely unitary little group, or an unclassified
  intermediate block (rejected for magnetic little groups).
- `ANTIUNITARY_PAIRING_SOURCE`: pairing source — the block keeps its free
  parameters and its partner class is derived from them.
- `ANTIUNITARY_PAIRING_DERIVED`: pairing derived — no parameters of its own
  (S_b/S_o are absorbed into `Bb`/`Bo`), the block value is `conj(C)` of the
  source block named by `partner`.
- `ANTIUNITARY_WIGNER_REAL`: self-paired, Wigner real type (ω = +1); the
  Takagi factor W is absorbed into the bases, leaving a REAL block.
- `ANTIUNITARY_WIGNER_QUATERNIONIC`: self-paired, Wigner quaternionic type
  (ω = −1); the Youla factor W is absorbed, leaving a quaternion-structured
  block.
"""
@enum AntiunitaryKind begin
    ANTIUNITARY_NONE
    ANTIUNITARY_PAIRING_SOURCE
    ANTIUNITARY_PAIRING_DERIVED
    ANTIUNITARY_WIGNER_REAL
    ANTIUNITARY_WIGNER_QUATERNIONIC
end

"""
One irrep class at one IBZ kpoint: partner-stacked band/orbital bases.

# Fields
$(FIELDS)
"""
struct SchurBlock{T}
    """irrep dimension dλ"""
    dim::Int

    """band multiplicity (frozen copies first)"""
    mb::Int

    """orbital multiplicity"""
    mo::Int

    """frozen band multiplicity"""
    mf::Int

    """band bases: dλ matrices, `n_bands × mb`"""
    Bb::Vector{Matrix{Complex{T}}}

    """orbital bases: dλ matrices, `n_wann × mo`"""
    Bo::Vector{Matrix{Complex{T}}}

    """how the block carries the anti-unitary part of the little group; see
    `AntiunitaryKind`, `_classify_aop`"""
    akind::AntiunitaryKind

    """class index of the pairing partner (pairing kinds), else 0"""
    partner::Int
end

SchurBlock{T}(dim, mb, mo, mf, Bb, Bo) where {T} =
    SchurBlock{T}(dim, mb, mo, mf, Bb, Bo, ANTIUNITARY_NONE, 0)

"""
Schur-adapted bases for all IBZ kpoints. Every magnetic block must have a
verified corepresentation classification.

# Fields
$(FIELDS)
"""
struct SchurBasis{T}
    """per IBZ kpoint, the [`SchurBlock`](@ref) of each irrep class"""
    blocks::Vector{Vector{SchurBlock{T}}}

    """number of REAL parameters (see `_block_nparams`)"""
    nx::Int
end

# eigenvalue clustering: indices grouped by gaps
function _cluster(E::AbstractVector{<:Real}; rtol = 1.0e-4)
    tol = rtol * (E[end] - E[1] + 1)
    groups = Vector{UnitRange{Int}}()
    lo = 1
    for i in 1:(length(E) - 1)
        if E[i + 1] - E[i] > tol
            push!(groups, lo:i)
            lo = i + 1
        end
    end
    push!(groups, lo:length(E))
    return groups
end

# One for an irreducible representation; an integer greater than one for a
# reducible sum (character orthogonality, allowing for noisy input matrices).
function _character_norm(ρs)
    return sum(abs2(tr(ρ)) for ρ in ρs) / length(ρs)
end

# Irrep copies of the unitary representation ρs (list of dim×dim matrices):
# eigenspaces of a generic commutant element. A rare accidental collision of
# distinct commutant eigenvalues can merge copies, so validate the resulting
# blocks by character orthogonality and redraw in that case.
function _irrep_copies(ρs::Vector{Matrix{CT}}, rng; max_attempts = 8) where {CT}
    dim = size(ρs[1], 1)
    for _ in 1:max_attempts
        H = randn(rng, CT, dim, dim)
        H = Matrix(Hermitian(H + H'))
        Hc = zeros(CT, dim, dim)
        for ρ in ρs
            Hc .+= ρ * H * ρ'
        end
        Hc ./= length(ρs)
        E, V = eigen(Hermitian((Hc + Hc') / 2))
        copies = Tuple{Matrix{CT}, Vector{Matrix{CT}}}[]
        for g in _cluster(E)
            Q = V[:, g]
            ρQ = [Q' * ρ * Q for ρ in ρs]
            push!(copies, (Q, ρQ))
        end
        all(abs(_character_norm(ρQ) - 1) < 0.25 for (_, ρQ) in copies) &&
            return copies
    end
    error("failed to separate irreducible copies after $max_attempts commutant draws")
end

# SM, "Constructing the adapted bases": character orthogonality decides
# equivalence; the one-dimensional nullspace of a*S - S*b gives the aligner.
# Both irreps must use the same ordered group and projective factor system.
# `rtol` measures representation noise, not the size of a random probe.
function _align_to(
        ρQ::Vector{Matrix{CT}}, ρref::Vector{Matrix{CT}}; rtol::Real = 1.0e-3
    ) where {CT}
    0 < rtol < 0.5 || throw(ArgumentError("irrep alignment requires 0 < rtol < 0.5"))
    isempty(ρQ) && throw(ArgumentError("cannot align an empty representation"))
    length(ρQ) == length(ρref) || throw(DimensionMismatch("representation group sizes differ"))
    d = size(ρQ[1], 1)
    size(ρref[1], 1) == d || return nothing
    for ρ in (ρQ, ρref)
        abs(_character_norm(ρ) - 1) <= rtol ||
            error("irrep character norm is inconsistent with irreducibility; check representation accuracy")
    end
    c = sum(conj(tr(a)) * tr(b) for (a, b) in zip(ρQ, ρref)) / length(ρQ)
    abs(c) <= rtol && return nothing
    abs(c - 1) <= rtol ||
        error("ambiguous irrep character overlap $c; check representation accuracy")

    # Column-major vec(a*S - S*b) = (I ⊗ a - transpose(b) ⊗ I) vec(S).
    # Dividing by sqrt(2|H|) gives exact singular values 0 (once) and 1
    # for equivalent unitary irreps, providing a fixed residual scale.
    identity = Matrix{CT}(I, d, d)
    L = reduce(
        vcat, [
            kron(identity, a) - kron(transpose(b), identity) for (a, b) in zip(ρQ, ρref)
        ]
    ) / sqrt(2 * length(ρQ))
    F = svd(L)
    last(F.S) <= rtol ||
        error("equivalent characters but no accurate intertwiner; residual $(last(F.S))")
    (d == 1 || F.S[end - 1] > rtol) ||
        error("intertwiner nullspace is not one-dimensional; check irrep decomposition")
    S = reshape(F.V[:, end], d, d)
    # For an irreducible pair, a unit-Frobenius-norm intertwiner obeys
    # S†S = I/d. Reject a spurious or rank-deficient null vector before polar.
    norm(d * S' * S - I) / sqrt(d) <= rtol ||
        error("intertwiner is not proportional to a unitary; check representation accuracy")
    u = lowdin_orthonormalize(S)
    residual = maximum(norm(a * u - u * b) for (a, b) in zip(ρQ, ρref)) / sqrt(d)
    residual <= rtol || error("irrep alignment residual $residual exceeds tolerance $rtol")
    return u
end

# Kronecker factors of an irrep-class intertwiner T ≈ kron(R, S), with R
# (d × d) acting on the partner index and S (m2 × m) on the copy index —
# exact by Schur's lemma since every copy carries the same reference irrep.
function _kron_factor(T::AbstractMatrix, d::Int, m2::Int, m::Int)
    blk(j2, j) = T[((j2 - 1) * m2 + 1):(j2 * m2), ((j - 1) * m + 1):(j * m)]
    nrm, j2m, jm = -1.0, 1, 1
    for j2 in 1:d, j in 1:d
        n = norm(blk(j2, j))
        n > nrm && ((nrm, j2m, jm) = (n, j2, j))
    end
    S = blk(j2m, jm) .* (sqrt(m) / nrm)
    R = [sum(conj.(S) .* blk(j2, j)) / m for j2 in 1:d, j in 1:d]
    return R, S, norm(kron(R, S) - T)
end

# standard interleaved symplectic form: blkdiag([0 1; -1 0], …), n even
function _jmat(::Type{CT}, n::Int) where {CT}
    J = zeros(CT, n, n)
    for i in 1:2:n
        J[i, i + 1] = 1
        J[i + 1, i] = -1
    end
    return J
end

# Takagi factor of a unitary SYMMETRIC S: unitary W with W Wᵀ = S, via the
# principal square root with the branch cut placed in the largest spectral gap
function _takagi_unitary(S::Matrix{CT}) where {CT}
    n = size(S, 1)
    n == 0 && return zeros(CT, 0, 0)
    θ = sort(angle.(eigvals(S)))
    gaps = [(i == n ? θ[1] + 2π : θ[i + 1]) - θ[i] for i in 1:n]
    i = argmax(gaps)
    α = θ[i] + gaps[i] / 2 - π
    return Matrix(sqrt(Matrix(cis(-α) .* S)) .* cis(α / 2))
end

# Youla factor of a unitary ANTISYMMETRIC S (n even): unitary W with
# W J Wᵀ = S, built two columns at a time from w₂ = -S conj(w₁)
function _youla_unitary(S::Matrix{CT}) where {CT}
    n = size(S, 1)
    W = zeros(CT, n, 0)
    for _ in 1:(n ÷ 2)
        k = argmin(vec(sum(abs2, W; dims = 2)))   # least-covered canonical axis
        v = -W * conj.(W[k, :])
        v[k] += 1
        v ./= norm(v)
        w = -S * conj.(v)
        w .-= W * (W' * w)
        w .-= v .* (v' * w)
        w ./= norm(w)
        W = hcat(W, v, w)
    end
    return W
end

# quaternion-structured (2p)×(2q) matrix M (conj(M) = J M J† in the
# interleaved convention) from its quaternion components q = [a b; -b̄ ā]
function _quat_assemble(A::AbstractMatrix{CT}, B::AbstractMatrix{CT}) where {CT}
    p, q = size(A)
    M = zeros(CT, 2p, 2q)
    for k in 1:q, i in 1:p
        M[2i - 1, 2k - 1] = A[i, k]
        M[2i - 1, 2k] = B[i, k]
        M[2i, 2k - 1] = -conj(B[i, k])
        M[2i, 2k] = conj(A[i, k])
    end
    return M
end

# inverse of `_quat_assemble` (with symmetrization = structure projection)
function _quat_extract(M::AbstractMatrix)
    p, q = size(M, 1) ÷ 2, size(M, 2) ÷ 2
    A = [(M[2i - 1, 2k - 1] + conj(M[2i, 2k])) / 2 for i in 1:p, k in 1:q]
    B = [(M[2i - 1, 2k] - conj(M[2i, 2k - 1])) / 2 for i in 1:p, k in 1:q]
    return A, B
end

# Kramers partner J·conj(v) in the interleaved convention
function _jconj(v::AbstractVector)
    w = similar(v)
    for i in 1:2:length(v)
        w[i] = conj(v[i + 1])
        w[i + 1] = -conj(v[i])
    end
    return w
end

# structured orthonormal basis (ncols columns, in Kramers pairs) of the
# column range of a quaternion-structured matrix M
function _quat_range(M::Matrix{CT}, ncols::Int) where {CT}
    n = size(M, 1)
    W = zeros(CT, n, ncols)
    nw = 0
    R = copy(M)
    while nw < ncols
        k = argmax(vec(sum(abs2, R; dims = 1)))
        v = R[:, k] ./ norm(R[:, k])
        w = -_jconj(v)   # col 2k = -J conj(col 2k-1), the `_quat_assemble` pairing
        Wv = view(W, :, 1:nw)
        w .-= Wv * (Wv' * w)
        w .-= v .* (v' * w)
        w ./= norm(w)
        W[:, nw + 1] .= v
        W[:, nw + 2] .= w
        nw += 2
        Wv = view(W, :, 1:nw)
        R .= M .- Wv * (Wv' * M)
    end
    return W
end

# Corepresentation classification of the Schur classes at one IBZ kpoint.
#
# The anti-unitary coset representative â₀ maps the isotypic component of
# class c antilinearly onto that of a partner class c′: on the stacked bases,
#   d_a · conj([Bb_c[1] … Bb_c[d]]) = [Bb_c′[1] … Bb_c′[d]] · kron(R_b, S_b),
#   A_aᵀ · conj([Bo_c[1] … Bo_c[d]]) = [Bo_c′[1] … Bo_c′[d]] · kron(R_o, S_o),
# with R_b R_o† = φ·1 (the φ is folded into S_b below). The fixed point
# U = ρ(â₀)[U] then reads block-wise C_{c′} = S_b · conj(C_c) · S_o†.
#
# Pairing type (c′ ≠ c): the lower-index class of the pair keeps its free
# parameters (`ANTIUNITARY_PAIRING_SOURCE`); the partner block becomes
# derived (`ANTIUNITARY_PAIRING_DERIVED`) with S_b/S_o absorbed into its
# bases, so its assembly is simply Σ_j Bb′[j] · conj(C_c) · Bo′[j]†.
#
# Self-paired classes (c′ = c): Wigner classification by the sign ω of
# S conj(S) = ω·1. Real type (ω = +1): Takagi factors W (per frozen block on
# the band side) are absorbed into the bases, making the block constraint
# conj(C̃) = C̃ (`ANTIUNITARY_WIGNER_REAL`). Quaternionic type (ω = −1):
# Youla factors W with the interleaved symplectic J are absorbed, making the
# constraint conj(C̃) = J_b C̃ J_o† (`ANTIUNITARY_WIGNER_QUATERNIONIC`).
#
# Every derived identity is verified numerically (tolerance `rtol`, loose
# enough for noisy isym data); failures leave `ANTIUNITARY_NONE`, which
# the Schur-basis constructor rejects before optimization.
function _classify_aop(
        blks::Vector{SchurBlock{T}}, da::Matrix{Complex{T}},
        Aa::Matrix{Complex{T}}, rng; rtol = 1.0e-3,
    ) where {T}
    CT = Complex{T}
    ncl = length(blks)
    SBb = [hcat(b.Bb...) for b in blks]
    SBo = [hcat(b.Bo...) for b in blks]
    Yb = [da * conj.(S) for S in SBb]
    Yo = [transpose(Aa) * conj.(S) for S in SBo]

    # intertwiner pair (S_b, S_o) mapping class c onto class c2, polished to
    # exact unitarity and to the exact frozen split of S_b; nothing if the
    # numerical Kronecker/phase structure fails
    function block_maps(c, c2)
        b, b2 = blks[c], blks[c2]
        (b.dim == b2.dim && b.mb == b2.mb && b.mo == b2.mo && b.mf == b2.mf) ||
            return nothing
        Tb = SBb[c2]' * Yb[c]
        To = SBo[c2]' * Yo[c]
        tolb, tolo = rtol * sqrt(b.dim * b.mb), rtol * sqrt(b.dim * b.mo)
        (norm(Tb' * Tb - I) < tolb && norm(To' * To - I) < tolo) || return nothing
        Rb, Sb, resb = _kron_factor(Tb, b.dim, b2.mb, b.mb)
        Ro, So, reso = _kron_factor(To, b.dim, b2.mo, b.mo)
        (resb < tolb && reso < tolo) || return nothing
        φ = tr(Rb * Ro') / b.dim
        (norm(Rb * Ro' - φ * I) < rtol * sqrt(b.dim) && abs(abs(φ) - 1) < rtol) ||
            return nothing
        # â₀ preserves the frozen (energy-window) subspace, so S_b is exactly
        # frozen-block-diagonal; enforce the split and polish per block
        mf = b.mf
        r = (mf + 1):b.mb
        (norm(Sb[1:mf, r]) + norm(Sb[r, 1:mf])) < tolb || return nothing
        Sb2 = zeros(CT, b.mb, b.mb)
        Sb2[1:mf, 1:mf] .= lowdin_orthonormalize(Sb[1:mf, 1:mf])
        Sb2[r, r] .= lowdin_orthonormalize(Sb[r, r])
        Sb2 .*= φ / abs(φ)
        return Sb2, Matrix{CT}(lowdin_orthonormalize(So))
    end

    out = copy(blks)
    assigned = falses(ncl)
    for c in 1:ncl
        assigned[c] && continue
        assigned[c] = true
        # partner class: the antilinear image of the copy spaces of c must
        # lie in the span of exactly one class (same on band/orbital sides)
        reso = [norm(SBo[c2] * (SBo[c2]' * Yo[c]) - Yo[c]) / norm(Yo[c]) for c2 in 1:ncl]
        c2 = argmin(reso)
        resb = norm(SBb[c2] * (SBb[c2]' * Yb[c]) - Yb[c]) / norm(Yb[c])
        (reso[c2] < rtol && resb < rtol) || continue
        if c2 == c
            # Wigner classification of the self-paired antilinear involution
            fw = block_maps(c, c)
            fw === nothing && continue
            Sb, So = fw
            b = blks[c]
            mf = b.mf
            r = (mf + 1):b.mb
            tolb, tolo = rtol * sqrt(b.mb), rtol * sqrt(b.mo)
            ωb = real(tr(Sb * conj.(Sb))) / b.mb
            ωo = real(tr(So * conj.(So))) / b.mo
            (
                abs(abs(ωb) - 1) < rtol && abs(ωb - ωo) < rtol &&
                    norm(Sb * conj.(Sb) - ωb * I) < tolb &&
                    norm(So * conj.(So) - ωo * I) < tolo
            ) || continue
            Wb = zeros(CT, b.mb, b.mb)
            local Wo, kind, Ct
            if ωb > 0   # real type: S = W Wᵀ
                Wb[1:mf, 1:mf] .= _takagi_unitary(Sb[1:mf, 1:mf])
                Wb[r, r] .= _takagi_unitary(Sb[r, r])
                Wo = _takagi_unitary(So)
                (
                    norm(Wb * transpose(Wb) - Sb) < tolb &&
                        norm(Wo * transpose(Wo) - So) < tolo
                ) || continue
                kind = ANTIUNITARY_WIGNER_REAL
                Ct = Matrix{CT}(randn(rng, T, b.mb, b.mo))
            else        # quaternionic type: S = W J Wᵀ
                (iseven(mf) && iseven(b.mb) && iseven(b.mo)) || continue
                Wb[1:mf, 1:mf] .= _youla_unitary(Sb[1:mf, 1:mf])
                Wb[r, r] .= _youla_unitary(Sb[r, r])
                Wo = _youla_unitary(So)
                (
                    norm(Wb * _jmat(CT, b.mb) * transpose(Wb) - Sb) < tolb &&
                        norm(Wo * _jmat(CT, b.mo) * transpose(Wo) - So) < tolo
                ) ||
                    continue
                kind = ANTIUNITARY_WIGNER_QUATERNIONIC
                Ct = _quat_assemble(
                    randn(rng, CT, b.mb ÷ 2, b.mo ÷ 2),
                    randn(rng, CT, b.mb ÷ 2, b.mo ÷ 2),
                )
            end
            Bb2 = [B * Wb for B in b.Bb]
            Bo2 = [B * Wo for B in b.Bo]
            # end-to-end: a random structured block value must give an
            # exactly â₀-invariant contribution
            D = sum(Bb2[j] * Ct * Bo2[j]' for j in 1:b.dim)
            norm(da * conj.(D * Aa) - D) < rtol * norm(D) || continue
            out[c] = SchurBlock{T}(b.dim, b.mb, b.mo, b.mf, Bb2, Bo2, kind, 0)
            continue
        end
        assigned[c2] && continue
        fw = block_maps(c, c2)
        bw = block_maps(c2, c)
        assigned[c2] = true
        # the two directions must invert each other (ρ(â₀)² acts trivially
        # on covariant gauges) up to a common phase μ on both sides — each
        # (S_b, S_o) pair is itself only defined up to a common phase
        fw !== nothing && bw !== nothing || continue
        Pb = bw[1] * conj.(fw[1])
        Po = bw[2] * conj.(fw[2])
        μ = tr(Pb) / blks[c].mb
        (
            norm(Pb - μ * I) < rtol * sqrt(blks[c].mb) &&
                norm(Po - μ * I) < rtol * sqrt(blks[c].mo) &&
                abs(abs(μ) - 1) < rtol
        ) || continue
        b, b2 = blks[c], blks[c2]
        Bb2 = [B * fw[1] for B in b2.Bb]
        Bo2 = [B * fw[2] for B in b2.Bo]
        # end-to-end check on a random block value C: the â₀ image of the
        # class-c contribution must equal the derived class-c2 contribution
        Ct = randn(rng, CT, b.mb, b.mo)
        Dc = sum(b.Bb[j] * Ct * b.Bo[j]' for j in 1:b.dim)
        Dc2 = sum(Bb2[j] * conj.(Ct) * Bo2[j]' for j in 1:b.dim)
        norm(da * conj.(Dc * Aa) - Dc2) < rtol * norm(Dc) || continue
        out[c] = SchurBlock{T}(
            b.dim, b.mb, b.mo, b.mf, b.Bb, b.Bo, ANTIUNITARY_PAIRING_SOURCE, c2
        )
        out[c2] = SchurBlock{T}(
            b2.dim, b2.mb, b2.mo, b2.mf, Bb2, Bo2, ANTIUNITARY_PAIRING_DERIVED, c
        )
    end
    return out
end

# Irrep classes at one IBZ kpoint, shared by `schur_basis` and
# `feasibility_report`. Returns `(classes, band_only)`: `classes` holds one
# entry `(ρref, orbital copies Qo, band copies Qb, n frozen band copies)` per
# irrep present in the orbital (target-Wannier) representation, in the order
# the irreps were first found; `band_only` holds the same tuple (with empty
# `Qo`) for irreps that occur in the band space but not in the target
# representation. Frozen band copies are stored first in `Qb`.
function _schur_classes(
        sc::SymmetryConstraint{T}, frozen_ibz::AbstractMatrix{Bool}, iki::Int, rng;
        rtol::Real = 1.0e-3, included_ibz::AbstractMatrix{Bool} = trues(size(frozen_ibz)),
    ) where {T}
    CT = Complex{T}
    nb = n_bands(sc)
    entries = sc.projector.entries[iki]
    uidx = findall(e -> !e[3], entries)

    # orbital representation W(ĥ) = 𝓛_ĥ(ki)† = D̃(ĥ, ki)
    Wo = [Matrix(entries[i][2])' for i in uidx]
    db = [Matrix(entries[i][1]) for i in uidx]

    # excluded states are dropped like the symmetry-broken ones
    ok = sc.projector.covariant_bands[iki] .& view(included_ibz, :, iki)
    f = frozen_ibz[:, iki] .& ok
    r = ok .& .!f
    # band-space bases: the coordinate states of `f` and `r`, plus the kept
    # subspaces of cut multiplets (never frozen: a frozen state outside the
    # covariant space is reported as omitted by `schur_basis`)
    Ib = Matrix{CT}(I, nb, nb)
    Bf = Ib[:, f]
    Br = Ib[:, r]
    for (idx, V) in sc.projector.covariant_subspaces[iki]
        all(view(included_ibz, idx, iki)) || continue
        any(view(frozen_ibz, idx, iki)) && continue
        Vb = zeros(CT, nb, size(V, 2))
        Vb[idx, :] .= V
        Br = hcat(Br, Vb)
    end
    # the frozen subspace must be invariant (energy blocks)
    for d in db
        norm(Bf' * d * Br) < 1.0e-5 * max(1, norm(d)) ||
            error("frozen window cuts a degenerate multiplet at IBZ kpoint $iki")
    end

    ClassT = Tuple{Vector{Matrix{CT}}, Vector{Matrix{CT}}, Vector{Matrix{CT}}, Int}
    # copies: orbital side (defines the references), then band side
    ocopies = _irrep_copies([Matrix{CT}(w) for w in Wo], rng)
    classes = ClassT[]
    for (Q, ρQ) in ocopies
        matched = false
        for cl in classes
            u = _align_to(ρQ, cl[1]; rtol)
            if u !== nothing
                push!(cl[2], Q * u)
                matched = true
                break
            end
        end
        matched || push!(classes, (ρQ, [Q], Matrix{CT}[], 0))
    end
    # band side: frozen subspace first, then the rest
    band_only = ClassT[]
    for (B, is_froz) in ((Bf, true), (Br, false))
        size(B, 2) == 0 && continue
        ρsub = [B' * d * B for d in db]
        for (Qs, ρQ) in _irrep_copies(ρsub, rng)
            Q = B * Qs
            matched = false
            for cls in (classes, band_only), (ci, cl) in enumerate(cls)
                u = _align_to(ρQ, cl[1]; rtol)
                if u !== nothing
                    if is_froz
                        insert!(cl[3], cl[4] + 1, Q * u)
                        cls[ci] = (cl[1], cl[2], cl[3], cl[4] + 1)
                    else
                        push!(cl[3], Q * u)
                    end
                    matched = true
                    break
                end
            end
            # unmatched band copies carry irreps absent from the orbitals:
            # a covariant gauge has no weight there; `schur_basis` drops them,
            # `feasibility_report` lists them.
            matched || push!(band_only, (ρQ, Matrix{CT}[], [Q], is_froz ? 1 : 0))
        end
    end
    return classes, band_only
end

const FeasibilityEntry = @NamedTuple{dim::Int, mf::Int, mw::Int, mb::Int, feasible::Bool}

"""
    FeasibilityReport

Result of [`feasibility_report`](@ref): one vector of per-irrep entries
`(dim, mf, mw, mb, feasible)` per IBZ kpoint, indexable and iterable like a
`Vector` over IBZ kpoints, plus the IBZ kpoint coordinates when the caller
knows them (`nothing` otherwise) and the number of little-group operations at
each kpoint. [`isfeasible`](@ref) gives the single verdict; `show` prints a
table.

# Fields
$(FIELDS)
"""
struct FeasibilityReport{T <: Real}
    """per IBZ kpoint, one `(dim, mf, mw, mb, feasible)` entry per irrep: the
    irrep dimension and its multiplicities in the frozen subspace, the target
    Wannier representation and the band space (see
    [`feasibility_report`](@ref))"""
    entries::Vector{Vector{FeasibilityEntry}}

    """the IBZ kpoints in fractional coordinates, when the caller knows them;
    `nothing` otherwise. Only labels the printed table."""
    kpoints_ibz::Union{Nothing, Vector{Vec3{T}}}

    """number of little-group operations at each IBZ kpoint"""
    n_littlegroup::Vector{Int}
end

Base.length(r::FeasibilityReport) = length(r.entries)
Base.size(r::FeasibilityReport) = size(r.entries)
Base.getindex(r::FeasibilityReport, i) = r.entries[i]
Base.firstindex(r::FeasibilityReport) = firstindex(r.entries)
Base.lastindex(r::FeasibilityReport) = lastindex(r.entries)
Base.iterate(r::FeasibilityReport, state...) = iterate(r.entries, state...)
Base.eltype(::Type{<:FeasibilityReport}) = Vector{FeasibilityEntry}
Base.keys(r::FeasibilityReport) = keys(r.entries)

"""
    isfeasible(report::FeasibilityReport)
    isfeasible(report, iki)

Whether `m_f ≤ m_w ≤ m_b` holds for every irrep at every IBZ kpoint (or at
kpoint `iki`).
"""
isfeasible(r::FeasibilityReport) = all(isfeasible(r, iki) for iki in eachindex(r.entries))
isfeasible(r::FeasibilityReport, iki::Integer) = all(c.feasible for c in r.entries[iki])

"""IBZ kpoint indices at which the constraint is infeasible."""
infeasible_kpoints(r::FeasibilityReport) = [iki for iki in eachindex(r.entries) if !isfeasible(r, iki)]

function Base.show(io::IO, ::MIME"text/plain", r::FeasibilityReport)
    bad = infeasible_kpoints(r)
    println(
        io, "FeasibilityReport: ", length(r), " IBZ kpoints, ",
        isempty(bad) ? "feasible everywhere" : "infeasible at $(length(bad)) kpoint(s) $(bad)"
    )
    println(io, "  per kpoint: irrep (m_f, m_w, m_b) with dimension d; ✗ marks m_f ≤ m_w ≤ m_b violated")
    for (iki, rows) in enumerate(r.entries)
        if isnothing(r.kpoints_ibz)
            @printf(io, "  k%-3d", iki)
        else
            @printf(io, "  k%-3d (%7.4f %7.4f %7.4f)", iki, r.kpoints_ibz[iki]...)
        end
        @printf(io, " |G_k|=%2d :", r.n_littlegroup[iki])
        for c in rows
            @printf(io, "  d=%d (%d,%d,%d)%s", c.dim, c.mf, c.mw, c.mb, c.feasible ? "" : " ✗")
        end
        iki == length(r.entries) || println(io)
    end
    return nothing
end

"""
    feasibility_report(sc, frozen_ibz; rtol = 1e-3, kpoints_ibz = nothing) -> FeasibilityReport

Per-irrep multiplicity counts of the pointwise feasibility condition
`m_f ≤ m_w ≤ m_b` at every IBZ kpoint, without throwing. `frozen_ibz` is the
frozen-band mask at the IBZ kpoints. The [`FeasibilityReport`](@ref) holds,
per IBZ kpoint, a vector of named tuples `(dim, mf, mw, mb, feasible)` with
the irrep dimension `dim`, the multiplicities of that irrep in the frozen
subspace (`mf`), the target Wannier representation (`mw`), and the band space
(`mb`). Irreps present in the band space but absent from the target
representation are listed with `mw = 0`. The little-group irreps are
identified numerically from the representation matrices in `sc`; the same
`rtol` as [`schur_basis`](@ref) controls the matching. [`isfeasible`](@ref)
gives the single verdict. `kpoints_ibz` only labels the printed table.
"""
function feasibility_report(
        sc::SymmetryConstraint{T}, frozen_ibz::AbstractMatrix{Bool};
        rtol::Real = 1.0e-3, kpoints_ibz = nothing,
    ) where {T}
    rng = MersenneTwister(20260819)
    entries = Vector{Vector{FeasibilityEntry}}(undef, n_kpoints(sc))
    for iki in 1:n_kpoints(sc)
        classes, band_only = _schur_classes(sc, frozen_ibz, iki, rng; rtol)
        rows = FeasibilityEntry[]
        for (ρref, Qos, Qbs, nf) in vcat(classes, band_only)
            mw, mb, mf = length(Qos), length(Qbs), nf
            push!(rows, (dim = size(ρref[1], 1), mf = mf, mw = mw, mb = mb, feasible = mf <= mw <= mb))
        end
        entries[iki] = rows
    end
    kpts = isnothing(kpoints_ibz) ? nothing : Vector{Vec3{T}}(collect(kpoints_ibz))
    return FeasibilityReport{T}(entries, kpts, [length(sc.projector.entries[iki]) for iki in 1:n_kpoints(sc)])
end

"""
    $(SIGNATURES)

Build the Schur-adapted bases for every IBZ kpoint. `frozen_ibz` is the
frozen-band mask at the IBZ kpoints. Errors when the frozen window cuts a
degenerate multiplet (the frozen subspace must be little-group invariant) or
when the feasibility counts `m_f ≤ m_o ≤ m_b` fail for some irrep.
The relative tolerance `rtol` controls the character, normalized intertwiner,
and corepresentation checks for numerical representation data (default
`1e-3`). Irrep matching uses characters and SVD, not random probes. Failed
magnetic classification or omitted frozen states cause an error; no coset
average is applied to the assembled gauge.
"""
function schur_basis(
        sc::SymmetryConstraint{T}, frozen_ibz::AbstractMatrix{Bool}; rtol::Real = 1.0e-3,
        included_ibz::AbstractMatrix{Bool} = trues(size(frozen_ibz)),
    ) where {T}
    CT = Complex{T}
    rng = MersenneTwister(20260819)
    arng = MersenneTwister(20260820)   # separate stream: keep `rng` draws stable
    nb, nw = n_bands(sc), n_wannier(sc)
    blocks = Vector{Vector{SchurBlock{T}}}(undef, n_kpoints(sc))

    for iki in 1:n_kpoints(sc)
        classes, _ = _schur_classes(sc, frozen_ibz, iki, rng; rtol, included_ibz)
        entries = sc.projector.entries[iki]
        aidx = findall(e -> e[3], entries)

        blks = SchurBlock{T}[]
        for (ρref, Qos, Qbs, nf) in classes
            isempty(Qos) && continue   # band-only irrep classes carry no gauge weight
            dλ = size(ρref[1], 1)
            mo, mb, mf = length(Qos), length(Qbs), nf
            mf <= mo <= mb || error(
                "infeasible symmetry constraint at IBZ kpoint $iki: " *
                    "irrep with (m_f, m_o, m_b) = ($mf, $mo, $mb) violates m_f ≤ m_o ≤ m_b; " *
                    "see feasibility_report"
            )
            Bo = [hcat((Q[:, j] for Q in Qos)...) for j in 1:dλ]
            Bb = [hcat((Q[:, j] for Q in Qbs)...) for j in 1:dλ]
            push!(blks, SchurBlock{T}(dλ, mb, mo, mf, Bb, Bo))
        end
        sum(b.dim * b.mf for b in blks) == count(frozen_ibz[:, iki]) ||
            error("Schur basis omits frozen states at IBZ kpoint $iki; check symmetry compatibility")
        if !isempty(aidx)
            da, Aa, _ = entries[first(aidx)]
            blks = _classify_aop(blks, Matrix(da), Matrix(Aa), arng; rtol)
            failed = findall(b -> b.akind == ANTIUNITARY_NONE, blks)
            isempty(failed) || error(
                "corepresentation classification failed at IBZ kpoint $iki for classes $failed; " *
                    "check representation accuracy and antiunitary closure. " *
                    "Schur parameterization cannot use a coset average without violating gauge constraints; " *
                    "SymmetricXYLayout() optimizes through the covariance projector instead"
            )
        end
        blocks[iki] = blks
    end

    nx = sum(sum(_block_nparams(blk)) for blks in blocks for blk in blks)
    return SchurBasis{T}(blocks, nx)
end

# REAL parameter counts (nX, nY) of a block: complex entries as re/im pairs
# for unconstrained/pairing-source blocks, one real per entry for real-type
# blocks, 4 reals per quaternion (= one real per complex entry) for
# quaternionic blocks; derived pairing partners carry none
function _block_nparams(blk::SchurBlock)
    blk.akind == ANTIUNITARY_PAIRING_DERIVED && return (0, 0)
    nX = blk.mo^2
    nY = (blk.mb - blk.mf) * (blk.mo - blk.mf)
    structured = blk.akind == ANTIUNITARY_WIGNER_REAL ||
        blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
    fac = structured ? 1 : 2
    return (fac * nX, fac * nY)
end

# iterate the flat REAL parameter vector over the parameter-bearing blocks:
# yields (iki, blk, Xrange, Yrange)
function _schur_ranges(sb::SchurBasis)
    out = Tuple{Int, SchurBlock, UnitRange{Int}, UnitRange{Int}}[]
    off = 0
    for (iki, blks) in enumerate(sb.blocks), blk in blks
        blk.akind == ANTIUNITARY_PAIRING_DERIVED && continue
        nX, nY = _block_nparams(blk)
        push!(out, (iki, blk, (off + 1):(off + nX), (off + nX + 1):(off + nX + nY)))
        off += nX + nY
    end
    return out
end

_blockC(blk, X, Y) = vcat(X[1:blk.mf, :], Y * X[(blk.mf + 1):end, :])

# materialize / store the (X, Y) block matrices from / into the flat REAL
# parameter vector, per `AntiunitaryKind` storage layout. `grad = true` applies the
# gradient convention: real-type gradients are Re-projected, quaternionic
# component gradients carry the factor 2 from the two copies of each
# component in the structured matrix.
function _schur_getM(x::AbstractVector{T}, blk, r, m1::Int, m2::Int) where {T}
    if blk.akind == ANTIUNITARY_WIGNER_REAL
        return Matrix(reshape(view(x, r), m1, m2))
    elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
        v = reinterpret(Complex{T}, view(x, r))
        h = (m1 ÷ 2) * (m2 ÷ 2)
        return _quat_assemble(
            reshape(v[1:h], m1 ÷ 2, m2 ÷ 2), reshape(v[(h + 1):end], m1 ÷ 2, m2 ÷ 2)
        )
    else
        return Matrix(reshape(reinterpret(Complex{T}, view(x, r)), m1, m2))
    end
end

function _schur_setM!(x::AbstractVector{T}, blk, r, M; grad::Bool = false) where {T}
    if blk.akind == ANTIUNITARY_WIGNER_REAL
        reshape(view(x, r), size(M)) .= real.(M)
    elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
        A, B = _quat_extract(M)
        grad && (A .*= 2; B .*= 2)
        v = reinterpret(Complex{T}, view(x, r))
        h = length(A)
        v[1:h] .= vec(A)
        v[(h + 1):end] .= vec(B)
    else
        reshape(reinterpret(Complex{T}, view(x, r)), size(M)) .= M
    end
    return x
end

_schur_getX(x, blk, rX) = _schur_getM(x, blk, rX, blk.mo, blk.mo)
_schur_getY(x, blk, rY) = _schur_getM(x, blk, rY, blk.mb - blk.mf, blk.mo - blk.mf)

"""
    $(SIGNATURES)

Assemble the covariant IBZ gauge `U_ibz` from the real Schur parameters `x`.
"""
function assemble_gauge!(
        U_ibz::AbstractArray{<:Complex, 3}, sb::SchurBasis, x::AbstractVector{<:Real}
    )
    fill!(U_ibz, 0)
    for (iki, blk, rX, rY) in _schur_ranges(sb)
        X = _schur_getX(x, blk, rX)
        Y = _schur_getY(x, blk, rY)
        C = _blockC(blk, X, Y)
        for j in 1:blk.dim
            mul!(view(U_ibz, :, :, iki), blk.Bb[j] * C, blk.Bo[j]', true, true)
        end
        if blk.akind == ANTIUNITARY_PAIRING_SOURCE
            pb = sb.blocks[iki][blk.partner]
            Cc = conj.(C)
            for j in 1:pb.dim
                mul!(view(U_ibz, :, :, iki), pb.Bb[j] * Cc, pb.Bo[j]', true, true)
            end
        end
    end
    return U_ibz
end

"""
    $(SIGNATURES)

Pull the canonical IBZ gradient `G_ibz = dΩ/dU*` back to the Schur parameter
gradient `g` (the layout of `x`).
"""
function pullback_gradient!(
        g::AbstractVector{<:Real}, sb::SchurBasis,
        x::AbstractVector{<:Real}, G_ibz::AbstractArray{<:Complex, 3},
    )
    for (iki, blk, rX, rY) in _schur_ranges(sb)
        X = _schur_getX(x, blk, rX)
        Y = _schur_getY(x, blk, rY)
        GC = zeros(eltype(G_ibz), blk.mb, blk.mo)
        for j in 1:blk.dim
            mul!(GC, blk.Bb[j]', view(G_ibz, :, :, iki) * blk.Bo[j], true, true)
        end
        if blk.akind == ANTIUNITARY_PAIRING_SOURCE
            pb = sb.blocks[iki][blk.partner]
            GCp = zeros(eltype(G_ibz), blk.mb, blk.mo)
            for j in 1:pb.dim
                mul!(GCp, pb.Bb[j]', view(G_ibz, :, :, iki) * pb.Bo[j], true, true)
            end
            GC .+= conj.(GCp)
        end
        # C = J(Y) X: GX = J† GC ; GY = (GC X†) bottom-right block
        GX = vcat(GC[1:blk.mf, :], Y' * GC[(blk.mf + 1):end, :])
        GCXt = GC * X'
        GY = GCXt[(blk.mf + 1):end, (blk.mf + 1):end]
        _schur_setM!(g, blk, rX, GX; grad = true)
        _schur_setM!(g, blk, rY, GY; grad = true)
    end
    return g
end

"""
    $(SIGNATURES)

Construct initial Schur parameters from an IBZ gauge (its covariant block content).
"""
function initial_parameters(
        U_ibz::AbstractArray{CT, 3}, sb::SchurBasis{T}
    ) where {CT <: Complex, T}
    x = zeros(T, sb.nx)
    for (iki, blk, rX, rY) in _schur_ranges(sb)
        C = zeros(CT, blk.mb, blk.mo)
        for j in 1:blk.dim
            mul!(C, blk.Bb[j]', view(U_ibz, :, :, iki) * blk.Bo[j], true, true)
        end
        C ./= blk.dim
        # direct (empty-shape-safe) construction of the per-block (X, Y):
        # Y spans the dominant non-frozen row space of C, X aligns J(Y)† C;
        # for constrained blocks C is first projected onto the structure and
        # Y is built structure-preserving (real / Kramers-paired columns)
        mf, mo, mb = blk.mf, blk.mo, blk.mb
        if blk.akind == ANTIUNITARY_WIGNER_REAL
            Cs = real.(C)
            Y = zeros(T, mb - mf, mo - mf)
            if mo > mf && mb > mf
                Cr = Cs[(mf + 1):end, :]
                E, V = eigen(Symmetric(Cr * transpose(Cr)))
                Y .= V[:, (end - (mo - mf) + 1):end]
            end
        elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
            Jb = cat(_jmat(CT, mf), _jmat(CT, mb - mf); dims = (1, 2))
            Cs = (C .+ Jb * conj.(C) * transpose(_jmat(CT, mo))) ./ 2
            Y = zeros(CT, mb - mf, mo - mf)
            if mo > mf && mb > mf
                Y .= _quat_range(Cs[(mf + 1):end, :], mo - mf)
            end
        else
            Cs = C
            Y = zeros(CT, mb - mf, mo - mf)
            if mo > mf && mb > mf
                Cr = Cs[(mf + 1):end, :]
                E, V = eigen(Hermitian(Cr * Cr'))
                Y .= V[:, (end - (mo - mf) + 1):end]
            end
        end
        JtC = vcat(Cs[1:mf, :], Y' * Cs[(mf + 1):end, :])
        X = lowdin_orthonormalize(JtC)
        _schur_setM!(x, blk, rX, X)
        _schur_setM!(x, blk, rY, Y)
    end
    return x
end

"""
Product-of-Stiefel manifold over the per-(kpoint, irrep) Schur blocks.

# Fields
$(FIELDS)
"""
struct SchurManifold <: Optim.Manifold
    """per parameterized block, `(iki, blk, rX, rY)`: the IBZ kpoint index,
    the [`SchurBlock`](@ref), and the ranges of its `X` and `Y` parameters in
    the flat REAL parameter vector (from `_schur_ranges`, which skips
    pairing-derived blocks)"""
    ranges::Vector{Tuple{Int, SchurBlock, UnitRange{Int}, UnitRange{Int}}}
end
SchurManifold(sb::SchurBasis) = SchurManifold(_schur_ranges(sb))

function Optim.retract!(M::SchurManifold, x)
    for (_, blk, rX, rY) in M.ranges
        _schur_setM!(x, blk, rX, lowdin_orthonormalize(_schur_getX(x, blk, rX)))
        if !isempty(rY)
            _schur_setM!(x, blk, rY, lowdin_orthonormalize(_schur_getY(x, blk, rY)))
        end
    end
    return x
end

function Optim.project_tangent!(M::SchurManifold, g, x)
    for (_, blk, rX, rY) in M.ranges
        X = _schur_getX(x, blk, rX)
        GX = _schur_getX(g, blk, rX)
        GX .-= X * ((X' * GX .+ GX' * X) ./ 2)
        _schur_setM!(g, blk, rX, GX)
        if !isempty(rY)
            Y = _schur_getY(x, blk, rY)
            GY = _schur_getY(g, blk, rY)
            GY .-= Y * ((Y' * GY .+ GY' * Y) ./ 2)
            _schur_setM!(g, blk, rY, GY)
        end
    end
    return g
end
