using LinearAlgebra
using SparseArrays: SparseMatrixCSC, sparse, droptol!, rowvals, nonzeros, nzrange
using WannierIO: SymOp, OrbitalRep, LittleGroupRep

export SymmetryConstraint
export covariance_residual, reconstruction_residual, symmetry_residual
export symmetry_overlap, kramers_overlap
export reconstruct_gauges, extract_ibz_gauges, project_covariant

# -----------------------------------------------------------------------------
# Symmetry-constrained (SAWF) localization on the irreducible Brillouin zone.
#
# Implements the design of the IBZ SAWF manuscript, whose supplemental
# material "SM Eq." below cites (TODO: cite the paper once published): the
# gauge is optimized only at IBZ kpoints, subject to the little-group
# covariance constraint (enforced by the projector 𝒫 = `project_covariant!`),
# and the spread functional is evaluated either by `FBZEvaluation`—
# expanding the gauge to the full mesh, running the standard kernels, and
# pulling the gradient back to the IBZ—or by `IBZEvaluation`, which keeps every
# band-dimensional product on the IBZ and reaches star members through
# precomputed nw×nw star expansion matrices (`Lmat`, `Rmat`) and phases.
#
# Conventions follow src/symmetry/symops.jl (standard Seitz; `rotate_gauge`,
# `reconstruct_overlaps`, `compose_symops`), including the operation indices
# `ig`, `ih` and `jh`. Time-reversal (antiunitary) operations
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
# those before it: the two symmetries it pairs, of the Bloch states at the IBZ
# kpoints and of the Wannier basis (no k), the stars of the kpoints and of the
# links (k, k + b) (index maps, conjugation flags and phases, built
# from the operations and the Bloch symmetry alone, no Wannier basis), then the
# representation matrices at the IBZ kpoints (the little-group projector), at
# the star members kf and at the star members (kf, bf). The star reps are the
# expansion matrix 𝓛 (`Lmat`, SM Eq. (C2)) and the composite expansion matrix
# 𝓡 (`Rmat`, SM Eq. (Rdef)), together the star expansion matrices: the only
# star tables that need the Wannier basis.

"""
    KpointStars(kpoints_fbz, kpoints_ibz, symops; kgrid)

Stars of the kpoints: the full-mesh kpoints `kpoints_fbz`, their IBZ
representatives `kpoints_ibz`, the index maps between them and the
conjugation flag of each star member, on the Γ-centered `kgrid` mesh (as in
[`IrreducibleKpoints`](@ref) with given representatives). The matrices that carry a gauge along a star are
the [`KpointStarReps`](@ref).

Every star representative is reached from itself by the identity, so
[`reconstruct_overlaps`](@ref) copies the IBZ data verbatim to the
representatives and the IBZ overlaps are an index slice of the full-mesh ones
(the restriction `SymmetricModel(model, sc)` relies on it).

# Fields
$(FIELDS)
"""
struct KpointStars{T <: Real}
    """the full-mesh kpoints, the index space of `fbz2ibz` and `members`"""
    kpoints_fbz::Vector{Vec3{T}}

    """the IBZ kpoints as full-mesh kpoints, `kpoints_fbz[ibz2fbz]`, the index
    space of `ibz2fbz` and `members`. They may differ from the `kpoints_ibz` of
    the [`BlochSymmetry`](@ref) (those of the `.isym` file) by a reciprocal
    lattice vector, which leaves every ``e^{-2πi k·T}`` with
    integer ``T`` unchanged."""
    kpoints_ibz::Vector{Vec3{T}}

    """`ikf -> (iki, ig)` with `kf = g₀(kf) ki`, `g₀(kf) = symops[ig]`"""
    fbz2ibz::Vector{Tuple{Int, Int}}

    """`iki -> ikf` with `kpoints_fbz[ikf] == kpoints_ibz[iki]` (the identity
    map member)"""
    ibz2fbz::Vector{Int}

    """`iki ->` all star members `ikf`"""
    members::Vector{Vector{Int}}

    """per full-mesh kpoint ikf: the conjugation flag 𝒦_f, set when
    `g₀(kf)` is antiunitary"""
    trev::BitVector
end

function KpointStars(
        kpoints_fbz::AbstractVector, kpoints_ibz::AbstractVector, symops::AbstractVector{SymOp};
        kgrid::AbstractVector{<:Integer},
    )
    T = float(eltype(eltype(kpoints_fbz)))
    kpts = Vector{Vec3{T}}(kpoints_fbz)
    fbz2ibz, ibz2fbz = _map_fbz_to_ibz(kpts, kpoints_ibz, symops, kgrid)
    members = [Int[] for _ in eachindex(kpoints_ibz)]
    for (ikf, (iki, _)) in enumerate(fbz2ibz)
        push!(members[iki], ikf)
    end
    trev = BitVector([symops[ig].time_reversal for (_, ig) in fbz2ibz])
    return KpointStars{T}(kpts, kpts[ibz2fbz], fbz2ibz, ibz2fbz, members, trev)
end

"""
    NeighborStars(kneighbors, kpoint_stars, bloch_symmetry)

Stars of the links (k, k + b): for every full-mesh link (kf, bf) its
IBZ representative (ki, bi), the little-group element ĥ and the phase that
carry the overlaps between them, and for every IBZ link the full-mesh point
ki + bi. In the b order of `kstencil`; the matrices that need the Wannier
basis are the [`NeighborStarReps`](@ref). The IBZ counterpart of the
`kpb_k`/`kpb_G` tables of [`KpointNeighbors`](@ref).

With `ikb = first(fbz2ibz[ikpb_fbz[ibi, iki]])`, the IBZ representative kb of
ki + bi, the overlaps are reconstructed as (SM Eq. (F3))
`M^{(kf,bf)} = phase · 𝒦_f[ M^{(ki,bi)} · 𝒦_bi[d(ĥ, kb)] ]`, where
`d(ĥ, kb) = bloch_symmetry.littlegroup_d[ikb][jh[ibf, ikf]]` and 𝒦_bi is the
conjugation flag of the full-mesh point ki + bi
([`reconstruct_overlaps`](@ref)).

The gauge at ki + bi is that of any full-mesh point, read through the
[`KpointStars`](@ref) and [`KpointStarReps`](@ref) of `ikf = ikpb_fbz[ibi, iki]`:
`U(ki+bi) = 𝒦_f[U(kb) · Lmat[ikf]]` with `kb = first(fbz2ibz[ikf])` and the flag
`trev[ikf]`. `ikpb_fbz` and `minus_b` are also the Hermiticity-pair tables for
the pass-0 halving of `_fg_factorized_core!`: the dagger member of the link
(ki, bi) is (ki+bi, −bi). The partner map they induce,
`P(iki, ibi) = (first(fbz2ibz[ikf]), ibi_of[minus_b[ibi], ikf])`, is generally
*not* an involution (P² can land on a little-group-related b at ki);
`_fg_factorized_core!` derives only the 2-cycle links of P.

# Fields
$(FIELDS)
"""
struct NeighborStars{T <: Real}
    """the stencil whose b order every table follows"""
    kstencil::KSpaceStencil{T}

    """per (ibf, ikf): the b index at the IBZ source, `bi = g₀(kf)⁻¹ bf`"""
    ibi_of::Matrix{Int}

    """per (ibi, iki): the full-mesh index of ki + bi, the neighbor whose gauge
    pass 0 needs and the base point of the dagger member (ki+bi, −bi) of the
    link (ki, bi)"""
    ikpb_fbz::Matrix{Int}

    """Hermiticity-pair table: `minus_b[ib]` is the index of −b[ib] in the
    global b shell"""
    minus_b::Vector{Int}

    """per (ibf, ikf): the position `jh` of
    ĥ = g₀⁻¹(ki+bi) ∘ g₀⁻¹(kf) ∘ g₀(kf+bf) in the little group of kb, the IBZ
    representative of ki + bi"""
    jh::Matrix{Int}

    """per (ibf, ikf): the reconstruction phase, with the ± sign of
    `compose_symops` folded in"""
    phase::Matrix{Complex{T}}

    """per (ibf, ikf): the full-mesh index of kf + bf, the `kpb_k` table of
    the full-mesh neighbors; the reverse link of (kf, bf) is
    (`kpb_fbz[ibf, ikf]`, `minus_b[ibf]`)"""
    kpb_fbz::Matrix{Int}
end

function NeighborStars(
        kneighbors::KpointNeighbors{T}, stars::KpointStars, bloch_symmetry::BlochSymmetry
    ) where {T}
    symops = symmetry_operations(bloch_symmetry)
    kpts_ibz = bloch_symmetry.kpoints_ibz
    (; fbz2ibz, ibz2fbz) = stars
    nk_fbz, nk_ibz = length(fbz2ibz), length(ibz2fbz)
    nk_fbz == length(kneighbors.kpoints) || throw(DimensionMismatch("the stars and the neighbors have different meshes"))

    # The b shell of the stencil, in its global order: all symmetry tables (and
    # the IBZ overlaps, cf. `reconstruct_overlaps`) index b by this order at
    # every kpoint, as do the `kpb_k` tables of `kneighbors`.
    bvecs_frac = bvectors(kneighbors; fractional = true)
    nbvecs = length(bvecs_frac)
    b2b = bvector_permutations(bvecs_frac, symops)
    ig2jh = _littlegroup_positions(bloch_symmetry)

    ibi_of = zeros(Int, nbvecs, nk_fbz)
    ikpb_fbz = zeros(Int, nbvecs, nk_ibz)
    jh = zeros(Int, nbvecs, nk_fbz)
    phase = zeros(Complex{T}, nbvecs, nk_fbz)
    for ikf in 1:nk_fbz
        iki, ig_kf = fbz2ibz[ikf]
        for (ibf, bf) in enumerate(bvecs_frac)
            ibi = b2b[ibf, ig_kf]
            ikbi_fbz = kneighbors.kpb_k[ibi, ibz2fbz[iki]]
            ikbi_ibz, ig_kbi = fbz2ibz[ikbi_fbz]
            ig_kbf = fbz2ibz[kneighbors.kpb_k[ibf, ikf]][2]

            ih, phase[ibf, ikf] = _reconstruction_phase(
                isspinor(bloch_symmetry), symops, ig_kf, ig_kbi, ig_kbf, bf, kpts_ibz[ikbi_ibz]
            )
            jh[ibf, ikf] = ig2jh[ikbi_ibz][ih]
            jh[ibf, ikf] == 0 && error("ĥ is not in the little group of kb")

            ibi_of[ibf, ikf] = ibi
            # every star member of (ki, bi) reaches the same point ki + bi
            ikpb_fbz[ibi, iki] = ikbi_fbz
        end
    end
    any(iszero, ikpb_fbz) && error("Some (ibi, iki) pass-0 entries were never filled")
    return NeighborStars{T}(
        kneighbors.kstencil, ibi_of, ikpb_fbz, _opposite_bvector_indices(bvecs_frac), jh, phase,
        Matrix{Int}(kneighbors.kpb_k),
    )
end

"""
    _reconstruction_phase(spinors, symops, ig_kf, ig_kbi, ig_kbf, bf, kb) -> (ih, phase)

The little-group residual and the phase of the overlap reconstruction of
the full-mesh link (kf, bf) from its IBZ link (ki, bi) (SM Eq.
(Mreconstruction)), given the table entries `ig_kf`, `ig_kbi` and `ig_kbf`
of kf, ki + bi and kf + bf, the fractional `bf` and the IBZ representative
`kb` of ki + bi. The residual ĥ = g₀⁻¹(ki+bi) ∘ g₀⁻¹(kf) ∘ g₀(kf+bf) ∘ t_T⁻¹
(index `ih` in `symops`) is the stored operation the composite equals up to
a lattice translation t_T on its *right* (`compose_symops`).

The phase is e^{-i b_f·v₀}, with v₀ the translation of g₀(kf), identical for
unitary and antiunitary g₀(kf), times e^{-i k_b·T} from t_T, conjugated once
for each antiunitary operation it passes through: t_T acts first on the kb
states, so the c-number passes through ĥ, g₀(ki+bi) and the final g₀(kf)
conjugation, a net sign (-1)^(trev_h ⊻ trev_kbi ⊻ trev_kf) = (-1)^(trev_kbf).
Had the translation been split off on the left of ĥ, the sign would be
(-1)^(trev_kbi ⊻ trev_kf) instead (the two differ by k_b·(S_h T) ≡ ±k_b·T).
The double-group sign of the composition is part of the phase, so it enters
exactly once. M^{(kf,bf)} = phase · 𝒦_f[ M^{(ki,bi)} · 𝒦_kbi[d(ĥ,kb)] ].
"""
function _reconstruction_phase(
        spinors::Bool, symops::AbstractVector{SymOp}, ig_kf::Integer, ig_kbi::Integer,
        ig_kbf::Integer, bf::AbstractVector, kb::AbstractVector,
    )
    ih, factor, T_lat = compose_symops(spinors, symops, [ig_kbi, ig_kf, ig_kbf], [true, true, false])
    θ1 = dot(bf, symops[ig_kf].v)
    θ2 = dot(kb, T_lat)
    symops[ig_kbf].time_reversal && (θ2 = -θ2)
    return ih, factor * cispi(-2 * (θ1 + θ2))
end

"""
The covariance projector ``𝒫`` at the IBZ kpoints: the masked little-group
representations, fused with the expansion matrices, and the band mask it
averages with, and the fixed number of averages it applies
([`project_covariant!`](@ref)). The unmasked representations are those of the
[`BlochSymmetry`](@ref), whose `littlegroup_ops` order `entries`.

# Fields
$(FIELDS)
"""
struct CovarianceProjector{T <: Real}
    """per IBZ kpoint: `(d̂(ĥ), 𝓛_ĥ(ki), trev(ĥ))` for ĥ ∈ G_ki, in the order
    of the `littlegroup_ops` of the [`BlochSymmetry`](@ref), with d̂ the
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

    """number of [`group_average!`](@ref) iterations the projector applies.
    Fixed at build time (probed to stagnation on a test vector) so that 𝒫 is
    *exactly* linear — an input-dependent iteration count would make the
    objective composition Ω∘expand∘𝒫 only approximately differentiable."""
    iterations::Int
end

"""
Representations of the star operations at the full-mesh kpoints: the
phase-dressed orbital representation that carries a gauge from its IBZ
representative, U(kf) = 𝒦_f[U(ki) · Lmat[ikf]] (C2), with the conjugation
flag 𝒦_f of the [`KpointStars`](@ref).

# Fields
$(FIELDS)
"""
struct KpointStarReps{T <: Real}
    """per full-mesh kpoint ikf: the `n_wann × n_wann` expansion matrix 𝓛 of
    `U(kf) = 𝒦_f[U(ki) · Lmat[ikf]]`. Block monomial (permutation of site
    blocks × small dense blocks), hence stored sparse; same for the
    composite expansion matrices `Rmat` of [`NeighborStarReps`](@ref)."""
    Lmat::Vector{SparseMatrixCSC{Complex{T}, Int}}
end

"""
Representations of the star operations at the full-mesh links: the
matrices that carry the Wannier-gauge overlaps M̃ along the
[`NeighborStars`](@ref), whose phases they share.

Indexed per (ibf, ikf); the expansion matrix of the pass-0 neighbor ki + bi is
that of its full-mesh point, see [`NeighborStars`](@ref).

# Fields
$(FIELDS)
"""
struct NeighborStarReps{T <: Real}
    """per (ibf, ikf): the composite expansion matrix R (𝓡 of the SM), stored sparse
    like `Lmat` of [`KpointStarReps`](@ref)"""
    Rmat::Matrix{SparseMatrixCSC{Complex{T}, Int}}
end

"""
Precomputed symmetry tables for IBZ-constrained localization.

Built once by the `SymmetryConstraint(kneighbors, bloch_symmetry,
wannier_symmetry)` constructor below; consumed by the full-mesh/IBZ-factorized
objective evaluations and by [`project_covariant!`](@ref). The components,
each depending only on those before it:
- `bloch_symmetry`: the [`BlochSymmetry`](@ref) of the bands, the little-group
  representations at the IBZ kpoints;
- `wannier_symmetry`: the [`WannierSymmetry`](@ref) of the Wannier basis, no k;
- `kpoint_stars`, `neighbor_stars`: the stars of the kpoints and of the
  links (k, k + b): index maps, conjugation flags and phases;
- `projector`: the [`CovarianceProjector`](@ref), the masked little-group
  representations at the IBZ kpoints fused with the expansion matrices;
- `kpoint_star_reps`, `neighbor_star_reps`: the representations of the star
  operations at the full-mesh kpoints and links.
All orbital-space matrices are `n_wann × n_wann`; the band-space little-group
`d` matrices are stored per (IBZ kpoint, little-group element) in
`bloch_symmetry` (masked in the projector), and per (FBZ kpoint, b-vector) for
the IBZ-factorized seeds.
The sizes are read off these tables: `n_kpoints` (IBZ), [`n_kpoints_fbz`](@ref),
`n_bvectors`, `n_bands` and `n_wannier`.

# Fields
$(FIELDS)
"""
struct SymmetryConstraint{T <: Real}
    """the [`BlochSymmetry`](@ref) of the bands: the little-group
    representations ``d(\\hat{h}, \\mathbf{k})`` at the IBZ kpoints"""
    bloch_symmetry::BlochSymmetry{T}

    """the [`WannierSymmetry`](@ref) of the Wannier basis (no k), shared with
    R-space interpolation. Every field below this one is specific to
    IBZ-constrained localization."""
    wannier_symmetry::WannierSymmetry{T}

    """the star geometry of the kpoints: full-mesh ↔ IBZ index maps"""
    kpoint_stars::KpointStars{T}

    """the star geometry of the links (k, k + b): index maps only"""
    neighbor_stars::NeighborStars{T}

    """the covariance projector 𝒫: the masked little-group representations at
    the IBZ kpoints, fused with the expansion matrices"""
    projector::CovarianceProjector{T}

    """the representations of the star operations at the full-mesh kpoints
    (the expansion matrices 𝓛)"""
    kpoint_star_reps::KpointStarReps{T}

    """the representations of the star operations on the full-mesh
    links (phases, composite expansion matrices 𝓡 and band-space d)"""
    neighbor_star_reps::NeighborStarReps{T}
end

# The sizes are read off the tables rather than stored beside them, so they
# cannot disagree with them. `n_kpoints` is the IBZ count, the mesh the gauge
# of a symmetric model lives on.
n_kpoints(sc::SymmetryConstraint) = length(sc.kpoint_stars.kpoints_ibz)
n_kpoints_fbz(sc::SymmetryConstraint) = length(sc.kpoint_stars.kpoints_fbz)
n_bvectors(sc::SymmetryConstraint) = n_bvectors(sc.neighbor_stars.kstencil)
n_bands(sc::SymmetryConstraint) = n_bands(sc.bloch_symmetry)
n_wannier(sc::SymmetryConstraint) = n_wannier(sc.wannier_symmetry)
symmetry_operations(sc::SymmetryConstraint) = symmetry_operations(sc.wannier_symmetry)
n_symmetry_operations(sc::SymmetryConstraint) = n_symmetry_operations(sc.wannier_symmetry)
isspinor(sc::SymmetryConstraint) = isspinor(sc.wannier_symmetry)
kpoints(sc::SymmetryConstraint) = sc.kpoint_stars.kpoints_ibz

# The components have only a one-line form, which the REPL also uses as their
# `text/plain` display: their tables are plumbing, read through `sc`'s display.
function Base.show(io::IO, stars::KpointStars)
    return print(
        io, "KpointStars(", length(stars.kpoints_ibz), " IBZ of ",
        length(stars.kpoints_fbz), " kpoints)",
    )
end

function Base.show(io::IO, stars::NeighborStars)
    n_bvecs, n_kpts = size(stars.ibi_of)
    return print(io, "NeighborStars(", n_kpts, " kpoints × ", n_bvecs, " b-vectors)")
end

function Base.show(io::IO, projector::CovarianceProjector)
    return print(
        io, "CovarianceProjector(", length(projector.entries), " IBZ kpoints, ",
        length(first(projector.covariant_bands)), " bands, ", projector.iterations,
        projector.iterations == 1 ? " iteration)" : " iterations)",
    )
end

function Base.show(io::IO, reps::KpointStarReps)
    n_wann = size(first(reps.Lmat), 1)
    return print(io, "KpointStarReps(", length(reps.Lmat), " kpoints, ", n_wann, " × ", n_wann, ")")
end

function Base.show(io::IO, reps::NeighborStarReps)
    n_bvecs, n_kpts = size(reps.Rmat)
    return print(io, "NeighborStarReps(", n_kpts, " kpoints × ", n_bvecs, " b-vectors)")
end

function Base.show(io::IO, ::MIME"text/plain", sc::SymmetryConstraint{T}) where {T}
    println(
        io, "SymmetryConstraint{", T, "}: ", n_bands(sc), " bands → ", n_wannier(sc),
        " WFs, ", n_kpoints(sc), " IBZ kpoints (", join(sc.neighbor_stars.kstencil.kgrid, " × "),
        "), ", n_bvectors(sc), " b-vectors",
    )
    _show_constraint_body(io, sc)
    return nothing
end

function Base.show(io::IO, sc::SymmetryConstraint)
    return print(
        io, "SymmetryConstraint(", n_symmetry_operations(sc), " symops, ",
        n_bands(sc), " bands, ", n_wannier(sc), " WFs, ", n_kpoints(sc), "/",
        n_kpoints_fbz(sc), " kpoints)",
    )
end

# The sections of `sc`'s display below its summary line, shared with the
# display of a `SymmetricModel`, in the order of `sc`'s fields: the Wannier
# symmetry, one row per IBZ kpoint (its star size, little-group order and, if
# any, the number of bands the projector masks because the window cuts their
# multiplet), the full-mesh k-space stencil of the neighbor stars, and the
# projector.
function _show_constraint_body(io::IO, sc::SymmetryConstraint)
    stars, projector = sc.kpoint_stars, sc.projector
    show_nested(io, sc.wannier_symmetry)
    println(io)

    n_masked = [n_bands(sc) - count(bands) for bands in projector.covariant_bands]
    header = ["k (frac)", "star", "|G_k|"]
    columns = [
        fmt_vec3_column(stars.kpoints_ibz),
        string.(length.(stars.members)),
        string.(length.(sc.bloch_symmetry.littlegroup_ops)),
    ]
    if any(!iszero, n_masked)
        push!(header, "masked")
        push!(columns, [iszero(n) ? "" : string(n) for n in n_masked])
    end
    table = sprint() do table_io
        show_indexed_table(table_io, header, columns; indent = "    ")
    end
    get(io, :limit, false) && (table = truncate_table_rows(table))
    println(io, "  IBZ kpoints:")
    println(io, rstrip(table))
    show_nested(io, sc.neighbor_stars.kstencil)
    println(io)

    n_iterations = projector.iterations
    print(
        io, "  projector: ", n_iterations,
        n_iterations == 1 ? " group-average iteration" : " group-average iterations",
    )
    # the cut kpoints are listed, as a truncated table may hide their rows
    cut = findall(!iszero, n_masked)
    if !isempty(cut)
        print(io, ", window cuts multiplets at ", length(cut), " of ", n_kpoints(sc), " IBZ kpoints")
        length(cut) <= 10 && print(io, " ", cut)
        n_subspaces = sum(length, projector.covariant_subspaces)
        n_subspaces > 0 && print(io, " (", n_subspaces, " invariant subspaces kept)")
    end
    return nothing
end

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

"""
    $(SIGNATURES)

Build the [`SymmetryConstraint`](@ref) tables from the full-mesh kpoint
neighbors and the two symmetries the constraint pairs: that of the bands and
the Wannier representation it enforces.

This is the only constructor users call; the inner constructor takes the
already-built tables positionally. From a `.isym` file `isym = read_isym(...)`
and the WF centers `centers`,
`SymmetryConstraint(kneighbors, BlochSymmetry(isym), WannierSymmetry(isym, centers))`.

# Arguments
- `kneighbors`: full-mesh [`KpointNeighbors`](@ref) (defines kpoints and the b shell).
- `bloch_symmetry`: the [`BlochSymmetry`](@ref) of the bands (with the
  little-group representations normalized by
  `normalize_diagonal_littlegroup_reps!` or cleaned by
  [`clean_littlegroup_reps!`](@ref) beforehand).
- `wannier_symmetry`: the [`WannierSymmetry`](@ref) of the Wannier
  functions, with the same operations.

# Keyword Arguments
- `eig_ibz`: the IBZ eigenvalues, which extend the band mask of the projector
  to whole energy multiplets.
- `atol_degeneracy`: the energy tolerance of those multiplets.
"""
function SymmetryConstraint(
        kneighbors::KpointNeighbors{T},
        bloch_symmetry::BlochSymmetry,
        wannier_symmetry::WannierSymmetry;
        eig_ibz::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        atol_degeneracy::Real = 1.0e-4,
    ) where {T}
    _check_same_operations(bloch_symmetry, wannier_symmetry)
    symops = wannier_symmetry.symops
    kpts_ibz = bloch_symmetry.kpoints_ibz
    kpts_fbz = kneighbors.kpoints

    nk_fbz = length(kpts_fbz)
    nk_ibz = length(kpts_ibz)
    nwann = n_wannier(wannier_symmetry)
    nbands = n_bands(bloch_symmetry)

    kpoint_stars = KpointStars(kpts_fbz, kpts_ibz, symops; kneighbors.kstencil.kgrid)
    neighbor_stars = NeighborStars(kneighbors, kpoint_stars, bloch_symmetry)
    (; fbz2ibz) = kpoint_stars
    nbvecs = n_bvectors(kneighbors)

    # little-group (projector) tables
    CT = Complex{T}
    SM = SparseMatrixCSC{CT, Int}
    projector = Vector{Vector{Tuple{SM, SM, Bool}}}(undef, nk_ibz)
    covariant_bands = Vector{BitVector}(undef, nk_ibz)
    covariant_subspaces = Vector{Vector{Tuple{Vector{Int}, Matrix{CT}}}}(undef, nk_ibz)
    for iki in 1:nk_ibz
        entries = Tuple{Matrix{CT}, Matrix{CT}, Bool}[]
        for (ig, d) in zip(bloch_symmetry.littlegroup_ops[iki], bloch_symmetry.littlegroup_d[iki])
            L = _expansion_matrix(wannier_symmetry, ig, kpts_ibz[iki])
            push!(entries, (Matrix{CT}(d), L, symops[ig].time_reversal))
        end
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
            V = _invariant_subspace(entries, idx; iki)
            isnothing(V) || push!(subspaces, (collect(idx), V))
        end
        projector[iki] = map(entries) do (d, L, trev)
            dm = copy(d)
            dm[.!ok, :] .= 0
            dm[:, .!ok] .= 0
            for (idx, V) in subspaces
                P = V * V'
                dm[idx, idx] .= P * d[idx, idx] * _kconj(P, trev)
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
    Lmat = map(fbz2ibz) do (iki, ig)
        droptol!(sparse(_expansion_matrix(wannier_symmetry, ig, kpts_ibz[iki])), 1.0e-12)
    end

    # composite expansion matrices R = 𝒦_bi[ L_bi† · 𝒦_h[ L_h† · L_bf ] ]
    # (SM Eq. (Rdef)): L_bi = 𝓛(ki+bi), L_h = 𝓛_ĥ(kb), L_bf = 𝓛(kf+bf)
    (; ibi_of, ikpb_fbz, jh) = neighbor_stars
    Rmat = Matrix{SM}(undef, nbvecs, nk_fbz)
    for ikf in 1:nk_fbz, ibf in 1:nbvecs
        iki = fbz2ibz[ikf][1]
        ikbi_ibz, ig_kbi = fbz2ibz[ikpb_fbz[ibi_of[ibf, ikf], iki]]
        ig_kbf = fbz2ibz[kneighbors.kpb_k[ibf, ikf]][2]
        ih = bloch_symmetry.littlegroup_ops[ikbi_ibz][jh[ibf, ikf]]
        kb = kpts_ibz[ikbi_ibz]
        L_h = _expansion_matrix(wannier_symmetry, ih, kb)
        L_bi = _expansion_matrix(wannier_symmetry, ig_kbi, kb)
        L_bf = _expansion_matrix(wannier_symmetry, ig_kbf, kb)
        inner = _kconj(L_h' * L_bf, symops[ih].time_reversal)
        R = _kconj(L_bi' * inner, symops[ig_kbi].time_reversal)
        Rmat[ibf, ikf] = droptol!(sparse(R), 1.0e-12)
    end

    return SymmetryConstraint{T}(
        bloch_symmetry,
        wannier_symmetry,
        kpoint_stars,
        neighbor_stars,
        CovarianceProjector{T}(
            projector, covariant_bands, covariant_subspaces, projector_iterations,
        ),
        KpointStarReps{T}(Lmat),
        NeighborStarReps{T}(Rmat),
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
# are kept; every other eigenvalue must lie at least `GAP` below one, so that
# representation noise ε perturbs the kept eigenvectors by only O(ε/GAP),
# which the invariance test below then validates. A spectrum with an
# eigenvalue in between is ambiguous and leaves the multiplet masked in full
# (with a warning): the data cannot tell a slightly truncated direction from
# a noisy invariant one.
const INVARIANT_SUBSPACE_KEEP_TOL = 1.0e-4
const INVARIANT_SUBSPACE_GAP = 1.0e-2

# Largest little-group-invariant subspace of the band states `idx` (an energy
# multiplet whose rows fail the unit-norm test), as orthonormal columns in the
# `idx` coordinates, or `nothing` when there is none or it is ill-separated.
# A unit vector v stays inside the band space under every ĥ iff
# v†Qv = 1 for Q = ⟨d(ĥ)†d(ĥ)⟩ (conjugated for antiunitary ĥ, which act on
# conj(v)); these vectors span the eigenvalue-one eigenspace of Q. Eigenvalues
# below one belong to truncated directions, which are dropped whatever their
# value; only the gap to the kept cluster matters.
function _invariant_subspace(entries, idx::AbstractVector{Int}; rtol::Real = 1.0e-3, iki::Union{Int, Nothing} = nothing)
    CT = eltype(first(first(entries)))
    Q = zeros(CT, length(idx), length(idx))
    for (d, _, trev) in entries
        dc = d[:, idx]
        Q .+= _kconj(dc' * dc, trev)
    end
    Q ./= length(entries)
    λ, W = eigen(Hermitian(Q))
    keep = λ .>= 1 - INVARIANT_SUBSPACE_KEEP_TOL
    any(keep) || return nothing
    where = isnothing(iki) ? "" : " at IBZ kpoint $iki"
    if !all(keep .| (λ .<= 1 - INVARIANT_SUBSPACE_GAP))
        @warn "cut multiplet$where masked in full: the spectrum of Q = ⟨d†d⟩ has eigenvalues " *
            "between $(1 - INVARIANT_SUBSPACE_GAP) and $(1 - INVARIANT_SUBSPACE_KEEP_TOL), too close to one " *
            "to separate invariant from truncated directions; this masking is conservative, not a " *
            "proof that no intertwining gauge exists on these bands" λ = round.(λ; sigdigits = 6)
        return nothing
    end
    V = W[:, keep]
    for (d, _, trev) in entries
        dV = d[idx, idx] * _kconj(V, trev)
        if norm(dV - V * (V' * dV)) > rtol * max(1, norm(dV))
            @warn "cut multiplet$where masked in full: the eigenvalue-one eigenspace of Q = ⟨d†d⟩ is " *
                "not mapped into itself by every d(ĥ) to within $rtol (representation noise); " *
                "this masking is conservative, not a proof that no intertwining gauge exists on these bands"
            return nothing
        end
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
    _foreach_chunk(_kpoint_chunks(nk_ibz)) do _, kis
        Uk = similar(U_ibz, nb, nw)
        UL = similar(U_ibz, nb, nw)
        acc = similar(U_ibz, nb, nw)
        for iki in kis
            Uk .= view(U_ibz, :, :, iki)
            fill!(acc, 0)
            for (d, L, trev) in projector[iki]
                mul!(UL, Uk, L)
                trev && (UL .= conj.(UL))
                mul!(acc, d, UL, true, true)
            end
            view(U_ibz, :, :, iki) .= acc ./ length(projector[iki])
        end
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
    _foreach_chunk(_kpoint_chunks(n_kpoints(sc))) do _, kis
        for iki in kis
            _mask_bands!(
                view(U_ibz, :, :, iki), sc.projector.covariant_bands[iki],
                sc.projector.covariant_subspaces[iki],
            )
        end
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

Residual `max_k ‖U(ki) − 𝒫[U](ki)‖_F` measuring how far the gauge is from
covariance (0 for a symmetry-adapted gauge).

This is also the intertwining residual: `𝒫` projects onto the intertwiners of
the little-group representations at each irreducible kpoint, and the full-mesh
gauge is reconstructed from those kpoints, so intertwining there is equivalent
to covariance of the whole gauge field.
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
    symmetry_overlap(U_fbz, sc, ig) -> Matrix

Overlaps of the Wannier functions of the full-mesh gauge `U_fbz` with their
images under the symmetry operation `ig`,
`O[m, n] = ⟨w_{m, R_m} | ĝ w_{n, 0}⟩`, where `R_m` is the lattice vector of
the home-cell image prescribed by the Wannier representation
(`sc.wannier_symmetry.translations`). `U_fbz` is expressed in the
reconstructed band basis `ψ(k) = ĝ₀(k) ψ(ki)` of the constraint, i.e. that of
`Model(sm)` and [`reconstruct_gauges`](@ref).

For a gauge that satisfies the constraint, `O` equals the target matrix
`D(ĝ)` up to the phase convention of the target. Unlike the covariance
residual of [`symmetry_residual`](@ref), which is measured against that fixed
convention, the singular values of the blocks of `O` do not depend on the
phase, or any unitary mixing, of the Wannier functions within a block; see
[`kramers_overlap`](@ref). Band components outside the window are dropped:
for a band space cut through a multiplet, `O` is the overlap with the part of
`ĝ w_n` inside it.
"""
function symmetry_overlap(
        U_fbz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint{T}, ig::Integer,
    ) where {T}
    size(U_fbz, 3) == n_kpoints_fbz(sc) ||
        throw(DimensionMismatch("symmetry_overlap expects a full-mesh gauge with $(n_kpoints_fbz(sc)) kpoints"))
    size(U_fbz, 1) == n_bands(sc) && size(U_fbz, 2) == n_wannier(sc) ||
        throw(DimensionMismatch("gauge is not n_bands × n_wannier"))
    symops = sc.wannier_symmetry.symops
    (; kpoints_fbz, kpoints_ibz, fbz2ibz) = sc.kpoint_stars
    op = symops[ig]
    nw = n_wannier(sc)
    # R_m of every row m: the image cell prescribed by the target
    Rrow = _row_translations(sc.wannier_symmetry, ig)
    # ĝk on the mesh, through the integer action of ĝ on the mesh coordinates
    kgrid = sc.neighbor_stars.kstencil.kgrid
    action = only(_mesh_actions(kgrid, [op]))
    k_xyz, xyz_k = kpoint_mappings(kpoints_fbz, kgrid)
    O = zeros(Complex{T}, nw, nw)
    for (ik, k) in enumerate(kpoints_fbz)
        iki, ig_k = fbz2ibz[ik]
        ik2 = xyz_k[(mod.(action * (k_xyz[ik] .- 1), kgrid) .+ 1)...]
        k2 = kpoints_fbz[ik2]
        fbz2ibz[ik2][1] == iki || error("k and ĝk are not in the same star")
        ig_k2 = fbz2ibz[ik2][2]
        # ĝ ĝ₀(k) = ĝ₀(ĝk) ∘ (factor · ĥ ∘ t_T),  ĥ ∈ G_ki
        ih, factor, T_lat = compose_symops(
            sc.wannier_symmetry.spinors, symops, [ig_k2, ig, ig_k], [true, false, false]
        )
        jh = findfirst(==(ih), sc.bloch_symmetry.littlegroup_ops[iki])
        isnothing(jh) && error("ĥ is not in the little group of IBZ kpoint $iki")
        ki = kpoints_ibz[iki]
        trev_h = symops[ih].time_reversal
        c = factor * _kconj(cis(-2π * dot(ki, T_lat)), trev_h)
        # ĝ ψ(k) = ψ(ĝk) B,  B = 𝒦_{ĝ₀(ĝk)}[c d(ĥ, ki)]
        B = _kconj(c * sc.bloch_symmetry.littlegroup_d[iki][jh], symops[ig_k2].time_reversal)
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
[`symmetry_overlap`](@ref)`(U_fbz, sc, ig_trev)`, with `ig_trev` the pure
time reversal θ, that maps `n` (with the functions
the target couples to it under time reversal θ) onto its prescribed image.
For a Kramers pair `(w_1, w_2)` both entries are `|⟨w_1|θ w_2⟩|`: independent
of the phase of either function, and 1 exactly when θ w_2 equals w_1 up to a
phase. It is 1 for a time-reversal-covariant gauge and below 1 for Wannier
functions that are not time-reversal images of each other, whereas the
covariance residual of [`symmetry_residual`](@ref) also counts a mere phase
convention (a common factor `i` on a covariant Kramers pair gives its maximum
√2). The Wannier functions must keep the labels of the target, as an
optimization started from its projections does; a relabeled gauge compares
the wrong partners.
"""
function kramers_overlap(U_fbz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint)
    symops = sc.wannier_symmetry.symops
    ig_trev = findfirst(op -> op.time_reversal && op.W == I && all(iszero, op.v), symops)
    isnothing(ig_trev) && throw(ArgumentError("the symmetry operations contain no pure time reversal"))
    O = symmetry_overlap(U_fbz, sc, ig_trev)
    D = sc.wannier_symmetry.orbital_reps[ig_trev].D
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
    trev_f = sc.kpoint_stars.trev
    _foreach_chunk(_kpoint_chunks(n_kpoints_fbz(sc))) do _, kfs
        for ikf in kfs
            iki = fbz2ibz[ikf][1]
            Uf = view(U_fbz, :, :, ikf)
            mul!(Uf, view(U_ibz, :, :, iki), Lmat[ikf])
            trev_f[ikf] && (Uf .= conj.(Uf))
        end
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
    (; members) = sc.kpoint_stars
    (; Lmat) = sc.kpoint_star_reps
    trev_f = sc.kpoint_stars.trev
    # gathered per IBZ kpoint over its star, members in ascending order
    _foreach_chunk(_kpoint_chunks(n_kpoints(sc))) do _, kis
        for iki in kis, ikf in members[iki]
            Gf = _kconj(view(G_fbz, :, :, ikf), trev_f[ikf])
            mul!(view(G_ibz, :, :, iki), Gf, Lmat[ikf]', true, true)
        end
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
    reconstruct_overlaps(M_ibz, sc::SymmetryConstraint)
    reconstruct_overlaps(M_ibz, kpoint_stars, neighbor_stars, bloch_symmetry)

Reconstruct the full-mesh overlaps from the IBZ overlaps `M_ibz`, with the b
vectors in the global order of the stencil at every kpoint (that of the
`.immn` file):
```math
M^{(k_f, b_f)} = \\mathrm{phase} · 𝒦_f\\big[M^{(k_i, b_i)} · 𝒦_{bi}[d(\\hat{h}, k_b)]\\big]
```
(SM Eq. (F3)), with the phases and little-group elements of the
[`NeighborStars`](@ref), the conjugation flags of the [`KpointStars`](@ref)
and the little-group matrices ``d`` of the [`BlochSymmetry`](@ref). The
Wannier basis plays no part: the second form needs no
[`WannierSymmetry`](@ref).
"""
function reconstruct_overlaps(
        M_ibz::AbstractArray{<:Complex, 4}, stars::KpointStars, neighbor_stars::NeighborStars,
        bloch_symmetry::BlochSymmetry,
    )
    (; fbz2ibz, trev) = stars
    (; ibi_of, ikpb_fbz, jh, phase) = neighbor_stars
    nbvecs, nk_fbz = size(ibi_of)
    Mf = zeros_overlap(eltype(M_ibz), size(M_ibz, 1), nbvecs, nk_fbz)
    for ikf in 1:nk_fbz
        iki = fbz2ibz[ikf][1]
        for ibf in 1:nbvecs
            ibi = ibi_of[ibf, ikf]
            ikpb = ikpb_fbz[ibi, iki]
            # d(ĥ, kb) passes through g₀(ki+bi): conjugate when antiunitary
            d = _kconj(bloch_symmetry.littlegroup_d[first(fbz2ibz[ikpb])][jh[ibf, ikf]], trev[ikpb])
            Mv = view(Mf, :, :, ibf, ikf)
            mul!(Mv, view(M_ibz, :, :, ibi, iki), d)
            trev[ikf] && (Mv .= conj.(Mv))
            Mv .*= phase[ibf, ikf]
        end
    end
    return Mf
end

reconstruct_overlaps(M_ibz::AbstractArray{<:Complex, 4}, sc::SymmetryConstraint) =
    reconstruct_overlaps(M_ibz, sc.kpoint_stars, sc.neighbor_stars, sc.bloch_symmetry)
