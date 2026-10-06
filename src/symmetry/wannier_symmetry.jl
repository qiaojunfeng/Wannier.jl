export WannierSymmetry, symmetry_operations, n_symmetry_operations, isspinor, symmetry_sectors, center_covariance_residual, centroid_covariance_residual

# Symmetry of the Wannier basis: the operations, the orbital representations
# D(ĝ) and the orbital translations of the target centers, independent of any
# kpoint. Conventions in `symops.jl`.

"""
    $(SIGNATURES)

Find the R-vectors ``R_{n^\\prime}`` for each symmetry
operation ``\\hat{g}``.

The WFs are transformed according to the ``D`` matrices (around CPC Eq. 9):
```math
\\hat{g} w_{ n \\mathbf{0} }(\\mathbf{r}) =
\\sum_{n^\\prime} D_{n^\\prime n}(\\hat{g})
w_{n^\\prime \\mathbf{0}}( \\mathbf{r} - \\mathbf{R}_{n^\\prime} )
```
so that ``\\hat{g} \\tau_n = \\tau_{n^\\prime} + R_{n^\\prime}(\\hat{g})``,
where ``\\tau_n`` are the WF centers.

# Arguments
- `symops`: vector of symmetry operations.
- `orbital_reps`: representation matrices `D(ĝ)` acting on the Wannier functions.
- `centers`: vector of Wannier function centers in fractional coordinates.

# Return
- `Rs`: a vector of length `n_symops`, each element is a vector of length `n_wann`,
    where `Rs[ig][iw]` is the translation vector
    ``R_{n^\\prime}(\\hat{g}_{ig}) = \\hat{g}_{ig} \\tau_{iw} - \\tau_{n^\\prime}``
    for the row block ``n^\\prime`` connected to the `iw`-th *column* of
    ``D(\\hat{g}_{ig})``.
"""
function orbital_translations(
        symops::AbstractVector{SymOp},
        orbital_reps::AbstractVector{<:OrbitalRep},
        centers::AbstractVector;
        atol::Real = 1.0e-4,
    )
    nwann = length(centers)
    nsymm = length(symops)

    Rs = [[zeros(Int, 3) for _ in 1:nwann] for _ in 1:nsymm]
    for ig in 1:nsymm
        for iw in 1:nwann
            # Find the rows n′ connected to column iw: D_{n′,iw}(ĝ) ≠ 0 iff
            # ĝ τ_iw = τ_{n′} + R with R an integer lattice vector
            jws = findall(!iszero, orbital_reps[ig].D[:, iw])
            # These WFs should have the same centers
            c = centers[jws[1]]
            @assert all(isapprox(c; atol), [centers[jw] for jw in jws])
            # Rotated center in the standard Seitz convention: ĝ τ = W τ + v
            Sw = symops[ig].W * centers[iw] + symops[ig].v
            d = Sw - c
            # They should be integer translations, but `all(isinteger.(d))` is too strict
            # QE detects symmetry with a 1e-5 tolerance on positions, so `.isym`
            # translations (printed with limited precision) and nnkp centers agree
            # only to roughly that level
            if isapprox(d, round.(d); atol)
                Rs[ig][iw] = round.(d)
            else
                error(
                    "Cannot find integer translation vector for WF $iw under symmetry $ig, d = $d",
                )
            end
        end
    end
    return Rs
end

"""
    WannierSymmetry(isym, centers)
    WannierSymmetry(symops, orbital_reps, centers; spinors)

Symmetry data intrinsic to a Wannier basis. `centers` are the prescribed
Wannier centers in fractional crystal coordinates. The object stores the
space-group operations, whether they act on spinors, their Wannier-orbital
representations, and the integer cell shifts induced on the orbitals. The
`isym` form takes the operations, orbital representations and `spinors` flag
of a `WannierIO.read_isym` result.

Unlike [`SymmetryConstraint`](@ref), this object contains no k-mesh,
little-group, overlap, or localization-parameterization tables, so it can be
shared by localization and interpolation.

# Fields
Using these acronyms,
    - `n_symops`: number of symmetry operations
    - `n_wannier`: number of Wannier functions
the fields are defined as follows:
$(FIELDS)
"""
struct WannierSymmetry{T <: Real}
    """symmetry operations ``\\hat{g} = \\{W|\\mathbf{v}\\}``, length
    `n_symops`, stored in operation order (`symops[ig].ig == ig`). Standard
    (ITA) Seitz convention in fractional coordinates,
    ``\\hat{g} \\mathbf{r} = W \\mathbf{r} + \\mathbf{v}``"""
    symops::Vector{SymOp}

    """whether the Wannier functions are spinors, so that `symops` act through
    the double group (fixes the signs of [`compose_symops`](@ref))"""
    spinors::Bool

    """orbital representations, length `n_symops`, in the order of `symops`.
    `orbital_reps[ig].D` is the `n_wannier × n_wannier` matrix
    ``D(\\hat{g}_{ig})`` with
    ``\\hat{g} w_n = \\sum_{n^\\prime} D_{n^\\prime n} w_{n^\\prime}(\\mathbf{r} - \\mathbf{R}_{n^\\prime})``;
    the column is the original Wannier function"""
    orbital_reps::Vector{OrbitalRep}

    """prescribed Wannier centers ``\\tau_n``, length `n_wannier`, in
    fractional coordinates; `n` indexes the columns of `D`"""
    centers::Vector{Vec3{T}}

    """integer lattice translations induced on the orbitals, derived from the
    other fields. `translations[ig][n]` is
    ``\\hat{g}_{ig} \\tau_n - \\tau_{n^\\prime}`` in fractional coordinates, for
    every row ``n^\\prime`` with ``D_{n^\\prime n}(\\hat{g}_{ig}) \\neq 0``;
    `n` is the *column* of ``D``. See [`orbital_translations`](@ref)."""
    translations::Vector{Vector{Vec3{Int}}}
end

function WannierSymmetry(
        symops::AbstractVector{SymOp},
        orbital_reps::AbstractVector{<:OrbitalRep},
        centers::AbstractVector;
        spinors::Bool,
        atol::Real = 1.0e-4,
    )
    isempty(symops) && throw(ArgumentError("Wannier symmetry needs at least one operation"))
    length(symops) == length(orbital_reps) || throw(
        DimensionMismatch("symmetry-operation and orbital-representation counts differ"),
    )
    N = size(first(orbital_reps).D, 1)
    length(centers) == N || throw(
        DimensionMismatch("expected $N Wannier centers, got $(length(centers))"),
    )
    all(length(center) == 3 for center in centers) ||
        throw(ArgumentError("Wannier centers must have three fractional coordinates"))
    all(op.ig == ig for (ig, op) in enumerate(symops)) ||
        throw(ArgumentError("symmetry operations must be stored in operation order, symops[ig].ig == ig"))

    T = float(promote_type(map(eltype, centers)...))
    stored_centers = Vector{Vec3{T}}(centers)
    stored_symops = Vector{SymOp}(symops)
    stored_representations = Vector{OrbitalRep}(orbital_reps)
    translations = orbital_translations(
        stored_symops, stored_representations, stored_centers; atol
    )
    return WannierSymmetry{T}(
        stored_symops, spinors, stored_representations, stored_centers, translations
    )
end

WannierSymmetry(isym, centers::AbstractVector; atol::Real = 1.0e-4) =
    WannierSymmetry(isym.symops, isym.orbital_reps, centers; isym.spinors, atol)

"""
    WannierSymmetry(symmetry::WannierSymmetry, orbitals)

The Wannier symmetry of the subset `orbitals` (indices) of the orbitals of
`symmetry`, which must be closed under every operation: the orbital
representations restricted to them, and their centers.
"""
function WannierSymmetry(symmetry::WannierSymmetry, orbitals::AbstractVector{<:Integer})
    for (op, rep) in zip(symmetry.symops, symmetry.orbital_reps), α in orbitals
        rows = findall(!iszero, rep.D[:, α])
        all(in(orbitals), rows) ||
            throw(ArgumentError("orbitals $orbitals are not closed under $(op.comment)"))
    end
    return WannierSymmetry(
        symmetry.symops, [OrbitalRep(rep.D[orbitals, orbitals]) for rep in symmetry.orbital_reps],
        symmetry.centers[orbitals]; symmetry.spinors,
    )
end

n_wannier(symmetry::WannierSymmetry) = length(symmetry.centers)

"""
    symmetry_operations(::WannierSymmetry)
    symmetry_operations(::SymmetryConstraint)
    symmetry_operations(::SymmetricModel)

The symmetry operations ``\\hat{g} = \\{W|\\mathbf{v}\\}`` (`WannierIO.SymOp`), in
operation order, of the Wannier symmetry.
"""
symmetry_operations(symmetry::WannierSymmetry) = symmetry.symops

"""
    n_symmetry_operations(::WannierSymmetry)
    n_symmetry_operations(::SymmetryConstraint)
    n_symmetry_operations(::SymmetricModel)

The number of [`symmetry_operations`](@ref), counting the antiunitary ones.
"""
n_symmetry_operations(symmetry::WannierSymmetry) = length(symmetry_operations(symmetry))

"""
    isspinor(::WannierSymmetry)
    isspinor(::SymmetryConstraint)
    isspinor(::SymmetricModel)

Whether the Wannier functions are spinors, so that the symmetry operations
act through the double group.
"""
isspinor(symmetry::WannierSymmetry) = symmetry.spinors

# `translations[ig]` indexed by the rows of D(ĝ_ig): the cell R_m of row m,
# shared by every column n with D[m, n] ≠ 0, since ĝ maps one site onto one site.
function _row_translations(symmetry::WannierSymmetry, ig::Integer)
    D = symmetry.orbital_reps[ig].D
    Rrow = zeros(Vec3{Int}, size(D, 1))
    for n in axes(D, 2), m in axes(D, 1)
        abs(D[m, n]) > 1.0e-8 && (Rrow[m] = symmetry.translations[ig][n])
    end
    return Rrow
end

# The Wannier centers grouped into sites, in order of first appearance: one
# `(center, number of WFs)` per distinct center.
function _wannier_sites(symmetry::WannierSymmetry; atol::Real = 1.0e-6)
    sites = Tuple{eltype(symmetry.centers), Int}[]
    for center in symmetry.centers
        i = findfirst(site -> isapprox(first(site), center; atol), sites)
        if isnothing(i)
            push!(sites, (center, 1))
        else
            sites[i] = (sites[i][1], sites[i][2] + 1)
        end
    end
    return sites
end

function Base.show(io::IO, ::MIME"text/plain", symmetry::WannierSymmetry{T}) where {T}
    sites = _wannier_sites(symmetry)
    n_antiunitary = count(op -> op.time_reversal, symmetry.symops)
    print(io, "WannierSymmetry{", T, "}: ", length(symmetry.symops), " operations")
    n_antiunitary > 0 && print(io, ", ", n_antiunitary, " with time reversal")
    println(
        io, ", ", n_wannier(symmetry), symmetry.spinors ? " spinor" : "", " WFs on ",
        length(sites), length(sites) == 1 ? " site" : " sites",
    )
    table = sprint() do table_io
        show_indexed_table(
            table_io, ["center (frac)", "WFs"],
            [fmt_vec3_column(first.(sites)), string.(last.(sites))]; index_header = "site",
        )
    end
    print(io, rstrip(table))
    return nothing
end

function Base.show(io::IO, symmetry::WannierSymmetry)
    return print(
        io, "WannierSymmetry(", length(symmetry.symops), " symops, ",
        n_wannier(symmetry), " WFs)",
    )
end

"""
    symmetry_sectors(symmetry::WannierSymmetry; atol = 1e-6) -> Vector{Vector{Int}}

Partition the Wannier functions into symmetry sectors. A symmetry sector is a
minimal set of Wannier functions that no operation couples to the others: `m`
and `n` share a sector when `|D[m, n]| > atol` for the orbital representation
`D` of some operation, and sectors are the connected components of that
relation. Every `D(g)` is then block diagonal over the sectors, so each sector
spans an invariant subspace of the Wannier representation. Sectors are sorted
by their smallest member.

# The partition depends on the trial-orbital basis

The sectors are read off the sparsity pattern of `D` in the basis of the
trial orbitals (the `.win` projections, or the `.isym` representation), not
off the representation itself. Two consequences:
- A sector need not be irreducible, and two sectors may carry the same irrep.
- Another basis of the same orbitals, for example other local axes, can split
  or merge sectors.

Example: Ru on the `4a` sites (site symmetry `3`) of cubic Ge₄Ru₄ (`P2₁3`),
with `Ru: d` projected along the cubic axes. The point group `23` never mixes
the cubic ``e_g`` and ``t_{2g}`` harmonics, so the 20 Ru d functions form two
sectors, ``d(e_g)`` (8) and ``d(t_{2g})`` (12). The site irreps are
``e_g → {}^1E{}^2E`` and ``t_{2g} → A_1 ⊕ {}^1E{}^2E``
([`decompose_site_orbitals`](@ref) gives ``d = A_1 + 2\\,{}^1E{}^2E``). The
``t_{2g}`` sector is therefore reducible, yet one sector, because every
operation permutes the cubic ``t_{2g}`` harmonics. With the local ``z`` axis
along each site's threefold axis, and the local axes of the four sites related
by symmetry, the same shell splits into three sectors instead: ``A_1`` (4) and
two ``{}^1E{}^2E`` sectors (8 each).

# What a sector guarantees

In a covariant gauge, the members of a sector have equal spreads and
symmetry-related centers when every `D(g)` acts on the sector as a
permutation up to phases (a monomial action, as in the ``d(t_{2g})``
sector above). When some `D(g)` mixes members, as on the ``d(e_g)`` sector,
equal spreads also follow if the members on each site carry a single
irreducible site corep, such as one ``{}^1E{}^2E`` pair. A sector whose mixing is reducible on one site,
e.g. from local axes that are not adapted to the site symmetry, implies no
equality of individual spreads. [`center_covariance_residual`](@ref) tests the
centers only for the monomial members; [`centroid_covariance_residual`](@ref)
tests the per-site centroids of every sector. To get sectors that follow the site
irreps, take the trial orbitals from [`decompose_site_orbitals`](@ref) or
[`suggest_projections`](@ref).
"""
function symmetry_sectors(symmetry::WannierSymmetry; atol::Real = 1.0e-6)
    n = n_wannier(symmetry)
    parent = collect(1:n)
    function root(i)
        while parent[i] != i
            parent[i] = parent[parent[i]]
            i = parent[i]
        end
        return i
    end
    for rep in symmetry.orbital_reps, m in 1:n, j in 1:n
        abs(rep.D[m, j]) > atol || continue
        rm, rj = root(m), root(j)
        rm == rj || (parent[max(rm, rj)] = min(rm, rj))
    end
    groups = Dict{Int, Vector{Int}}()
    for i in 1:n
        push!(get!(groups, root(i), Int[]), i)
    end
    return sort!(collect(values(groups)); by = first)
end

"""
    center_covariance_residual(centers, symmetry::WannierSymmetry, lattice; atol = 1e-6)

Geometric test of the symmetry of Wannier centers. For every operation
`g = {W|v}` that acts on Wannier function `n` as a pure permutation up to a
phase (a single entry of `D(g)` of unit modulus in column `n`, the partner
`m`), the transformed center `g · r_n` must coincide with `r_m` up to a lattice
translation. Returns, per Wannier function, the largest such deviation in Å
over all operations, minimised over lattice images; `NaN` for functions
that some operation mixes with others (a non-monomial action, for which
individual centers are not symmetry-related). `centers` are Cartesian (Å),
`lattice` has the lattice vectors as columns.

A symmetry-adapted gauge gives residuals at the level of the representation
noise; an ordinary MLWF gauge gives residuals set by how far the optimizer
strayed from symmetry.
"""
function center_covariance_residual(
        centers::AbstractVector{<:AbstractVector},
        symmetry::WannierSymmetry, lattice::AbstractMatrix; atol::Real = 1.0e-6,
    )
    n = n_wannier(symmetry)
    length(centers) == n || throw(DimensionMismatch("expected $n centers, got $(length(centers))"))
    A = Mat3{Float64}(lattice)
    Ainv = inv(A)
    frac = [Vec3{Float64}(Ainv * Vec3{Float64}(c)) for c in centers]
    residual = zeros(Float64, n)
    for (op, rep) in zip(symmetry.symops, symmetry.orbital_reps), j in 1:n
        isnan(residual[j]) && continue
        column = view(rep.D, :, j)
        nonzero = findall(x -> abs(x) > atol, column)
        if length(nonzero) != 1 || abs(abs(column[only(nonzero)]) - 1) > atol
            residual[j] = NaN
            continue
        end
        m = only(nonzero)
        transformed = op.W * frac[j] + op.v
        residual[j] = max(residual[j], _minimum_image_distance(A, transformed - frac[m]))
    end
    return residual
end

"""
    centroid_covariance_residual(U, model::Model, symmetry::WannierSymmetry;
                                 sectors = symmetry_sectors(symmetry), atol = 1e-4)

Geometric test of the symmetry of the Wannier centroids, one value per sector
(Å), for sectors on which an operation mixes members as well. Within a sector,
the Wannier functions sharing one prescribed center `τ_a` (a site) have a
centroid ``\\bar{r}_a`` that depends only on the space they span: it comes
from the determinant of their overlap block, which a unitary mixing within the
block leaves unchanged. In a covariant gauge the displacements
``δ_a = \\bar{r}_a - τ_a`` of symmetry-related sites are related by the
rotation, ``δ_b = W δ_a`` for every operation `g = {W|v}` with `g τ_a = τ_b`;
the residual of a sector is the largest ``|δ_b - W δ_a|`` over its sites and
all operations.

For a site with one Wannier function the centroid is its center, so on a
sector whose members sit on distinct sites the residual equals the maximum of
[`center_covariance_residual`](@ref) over the sector, up to the asymmetry of
the prescribed centers themselves (which that function also counts). Individual centers are
not symmetry-related on a mixing sector (`center_covariance_residual` gives
`NaN` there), but centroids are.

`U` is a full-mesh gauge of `model` (`n_bands × n_wannier × n_kpoints`, as from
`Model(sm)` and [`reconstruct_gauges`](@ref) for a symmetric model). The
centroid of the ``h_a`` functions of site `a` is the Marzari-Vanderbilt
formula of [`center`](@ref) applied to the determinant of their overlap block
``M^{(a)}``,
``h_a \\bar{r}_a = -\\frac{1}{N_k} \\sum_{\\mathbf{k}, \\mathbf{b}} w_b \\mathbf{b}
\\operatorname{Im} \\ln \\det M^{(a)}(\\mathbf{k}, \\mathbf{b})``.
`atol` is the fractional tolerance for matching centers.
"""
function centroid_covariance_residual(
        U::AbstractArray{<:Complex, 3}, model::Model, symmetry::WannierSymmetry;
        sectors::AbstractVector = symmetry_sectors(symmetry), atol::Real = 1.0e-4,
    )
    size(U) == (n_bands(model), n_wannier(symmetry), n_kpoints(model)) || throw(
        DimensionMismatch(
            "expected a full-mesh gauge of size $((n_bands(model), n_wannier(symmetry), n_kpoints(model))), got $(size(U))",
        ),
    )
    A = Mat3{Float64}(real_lattice(model))
    Ainv = inv(A)
    centers = symmetry.centers
    return map(sectors) do sector
        # the sites of the sector: its distinct prescribed centers, with their members
        sites = Vec3{Float64}[]
        members = Vector{Int}[]
        for n in sector
            a = findfirst(τ -> isapprox(τ, centers[n]; atol), sites)
            if isnothing(a)
                push!(sites, centers[n])
                push!(members, [n])
            else
                push!(members[a], n)
            end
        end
        δ = [_centroid_displacement(U, model, A * τ, ns) for (τ, ns) in zip(sites, members)]
        residual = 0.0
        for op in symmetry.symops, (a, τ) in enumerate(sites)
            image = op.W * τ + op.v
            b = findfirst(τb -> (x = τb - image; norm(x - round.(x)) < atol), sites)
            isnothing(b) && throw(
                ArgumentError("operation $(op.ig) maps site $τ of sector $sector outside the sector"),
            )
            residual = max(residual, norm(δ[b] - A * op.W * Ainv * δ[a]))
        end
        residual
    end
end

# Displacement (Cartesian Å) of the centroid of the Wannier functions `members`
# from their site `τ` (Cartesian Å), from the Berry phase of the determinant of
# their overlap block (`centroid_covariance_residual`). The factor e^{ih b·τ}
# measures the phase from the site, which keeps the logarithm on the branch
# near it: Σ_b w_b b bᵀ = 1 turns it into the shift -hτ of the summed centers.
function _centroid_displacement(U, model::Model, τ::AbstractVector, members::AbstractVector{Int})
    (; kstencil, kpb_k) = model.kneighbors
    M = model.overlaps
    h = length(members)
    nk = size(U, 3)
    δ = zero(Vec3{Float64})
    for ik in 1:nk, ib in eachindex(kstencil.bvectors)
        b = kstencil.bvectors[ib]
        Uk = view(U, :, members, ik)
        Ukb = view(U, :, members, kpb_k[ib, ik])
        z = det(Uk' * view(M, :, :, ib, ik) * Ukb) * cis(h * dot(b, τ))
        abs(z) > 1.0e-12 || throw(
            ArgumentError("the overlap block of Wannier functions $members is singular at kpoint $ik, b-vector $ib"),
        )
        δ -= kstencil.bweights[ib] * b * angle(z)
    end
    return δ / (nk * h)
end

# shortest Cartesian length of a fractional displacement modulo the lattice;
# the 27 neighbours of the rounded image cover any cell shape
function _minimum_image_distance(lattice::Mat3, d_frac::AbstractVector)
    d0 = Vec3{Float64}(d_frac) - round.(Vec3{Float64}(d_frac))
    best = Inf
    for i in -1:1, j in -1:1, k in -1:1
        best = min(best, norm(lattice * (d0 + Vec3(i, j, k))))
    end
    return best
end

"""
Wannier-space expansion matrix for the operation `symmetry.symops[ig]` at
fractional momentum `k`. If that operation maps `k` to `k′`, covariant gauges
obey `U(k′) = K[U(k) * A]`, where `K` is complex conjugation for an
antiunitary operation.
"""
function _expansion_matrix(
        symmetry::WannierSymmetry,
        ig::Integer,
        k::AbstractVector,
    )
    operation_inverse = symmetry.symops[ig].ig_inv
    shift = stored_inverse_shift(symmetry.symops, ig)
    # matrix part of the exact inverse ĝ⁻¹; its translations are those of the
    # stored inverse element corrected by the lattice shift
    representation = _inverse_matrix(symmetry.orbital_reps[ig].D, symmetry.symops[ig].time_reversal)
    phases = [
        exp(-im * 2π * dot(k, translation - shift))
            for translation in symmetry.translations[operation_inverse]
    ]
    return Matrix{ComplexF64}(representation .* transpose(phases))
end

"""
Matrix part of the inverse of an operation whose orbital matrix is `D`: `D†`
for a unitary operation (acting as `D·c`); an antiunitary one acts as
`D·conj(c)`, so its inverse acts as `conj(D⁻¹)·conj(c) = transpose(D)·conj(c)`.
Being the exact inverse, it keeps the SU(2) sign choice of `D`, unlike the
matrix of the stored inverse element, whose SU(2) factor can differ by a sign.
"""
_inverse_matrix(D::AbstractMatrix, time_reversal::Bool) = time_reversal ? transpose(D) : D'
