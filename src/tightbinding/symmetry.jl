# -----------------------------------------------------------------------------
# Symmetry data for tight-binding models: builds, in memory, the `Isym`
# (little-group and orbital representations on the irreducible mesh) in the
# conventions of `WannierIO.read_isym`, and from it a `SymmetricModel`.
#
# Action of a (magnetic) space-group operation ĝ on the localized basis:
#   ĝ w_α = Σ_β D_{βα}(g) w_β(r − R_β(g)),   ĝ τ_α = W τ_α + v = τ_β + R_β(g),
# with `D(g)` unitary (`OrbitalAction`). Antiunitary operations act on
# coefficient vectors as `D(g) K` (K = complex conjugation). In the Wannier90
# Bloch-sum convention (no orbital-position phases) this gives
#   ĝ |χ_αk⟩ = Σ_β D_{βα}(g) e^{-i (gk)·R_β(g)} |χ_{β,gk}⟩,
# so the coefficients of ĝψ_k, expressed at the mesh point kf ≡ gk (mod G),
# are S(g,k) K_g[C(k)] with S_{βα} = D_{βα} e^{-2πi kf·R_β} (integer R_β makes
# the choice of representative irrelevant).
#
# `Isym` conventions: `littlegroup_reps` store d(ĥ,k) = ⟨ψ_mk|ĥ ψ_nk⟩ of the
# stored operation; `orbital_reps[j].D` stores the matrix part D(g_j) of the
# action on the target Wannier functions (acting as D·c, or D·conj(c) for an
# antiunitary operation), with the same SU(2) sign choice as d: the `u` field of the
# operation, which is also what `WannierIO.standardize` gives for `.isym`
# files. Consumers that need the inverse operation use `_inverse_matrix`.
# -----------------------------------------------------------------------------

using WannierIO: SymOp, OrbitalRep, LittleGroupRep, Isym

export OrbitalAction, orbital_actions, tight_binding_symmetry_data

"""
    OrbitalAction(D, shifts)

Action of one symmetry operation on the localized orbital basis:
`ĝ w_α = Σ_β D[β, α] w_β(r − shifts[β])`, with `D` unitary and `shifts[β]` the
integer lattice vector of the image cell of orbital `β` (the same for all
orbitals on one site).

# Fields
$(FIELDS)
"""
struct OrbitalAction
    """unitary matrix part `D(g)`, `ĝ w_α = Σ_β D[β, α] w_β(r − shifts[β])`;
    antiunitary operations act on coefficient vectors as `D K`"""
    D::Matrix{ComplexF64}

    """integer lattice vector of the image cell of each orbital, one per
    orbital (the same for all orbitals on one site)"""
    shifts::Vector{Vec3{Int}}

    function OrbitalAction(D::AbstractMatrix, shifts::AbstractVector)
        n = size(D, 1)
        size(D) == (n, n) || throw(DimensionMismatch("D must be square"))
        length(shifts) == n || throw(DimensionMismatch("one shift per orbital is required"))
        isapprox(D' * D, I; atol = 1.0e-8) || throw(ArgumentError("orbital action must be unitary"))
        return new(Matrix{ComplexF64}(D), [Vec3{Int}(s) for s in shifts])
    end
end

_kconj(X, time_reversal::Bool) = time_reversal ? conj.(X) : X

"""
    TargetRepresentation(centers, matrix)

Target Wannier functions that are not basis orbitals: their fractional
`centers` (one per Wannier function) and `matrix(op::SymOp)`, the unitary
matrix part of the operation acting on them, `ĝ w_n = Σ_{n′} D[n′, n]
w_{n′}(r − R_{n′})` with the lattice shifts `R_{n′}` deduced from the centers
(antiunitary operations act as `D K`).

# Fields
$(FIELDS)
"""
struct TargetRepresentation{F}
    """fractional centers of the target Wannier functions, one per Wannier
    function"""
    centers::Vector{Vec3{Float64}}

    """`matrix(op::SymOp)` returns the unitary matrix part `D` of the operation
    acting on the target Wannier functions"""
    matrix::F
end
export TargetRepresentation

"""
    orbital_actions(symops, centers, local_matrix; atol = 1e-6)

Build the [`OrbitalAction`](@ref) of every operation in `symops` for a basis
whose orbitals are grouped by site (`centers`, fractional, one entry per
orbital; orbitals on one site are consecutive). `local_matrix(op, site)`
returns the unitary matrix by which the operation transforms the orbitals of
that site (for spinor `p_z`-like orbitals the SU(2) matrix, including the
`i σ_y`-type factor for antiunitary operations), mapped onto the image site.
Sites are matched by `ĝ τ = W τ + v ≡ τ′ (mod lattice)`.
"""
function orbital_actions(symops::AbstractVector{SymOp}, centers::AbstractVector, local_matrix; atol = 1.0e-6)
    n = length(centers)
    # group orbitals by site
    sites = Vector{Vec3{Float64}}()
    site_of = zeros(Int, n)
    for (i, τ) in enumerate(centers)
        j = findfirst(s -> isapprox(s, τ; atol), sites)
        if isnothing(j)
            push!(sites, Vec3{Float64}(τ)); j = length(sites)
        end
        site_of[i] = j
    end
    orbitals_of = [findall(==(j), site_of) for j in eachindex(sites)]
    actions = OrbitalAction[]
    for op in symops
        D = zeros(ComplexF64, n, n)
        shifts = [Vec3{Int}(0, 0, 0) for _ in 1:n]
        for (α, τ) in enumerate(sites)
            gτ = op.W * τ + op.v
            β = findfirst(s -> isapprox(gτ - s, round.(gτ - s); atol), sites)
            isnothing(β) && error("operation $(op.comment) does not map site $α onto the basis")
            R = Vec3{Int}(round.(Int, gτ - sites[β]))
            u = local_matrix(op, α)
            rows, cols = orbitals_of[β], orbitals_of[α]
            size(u) == (length(rows), length(cols)) ||
                throw(DimensionMismatch("local matrix for site $α has the wrong size"))
            D[rows, cols] .= u
            for r in rows
                shifts[r] = R
            end
        end
        push!(actions, OrbitalAction(D, shifts))
    end
    return actions
end

"""Coefficient matrix `S(g, k → kf)` of the operation on Bloch sums, see the header."""
function _tb_symmetry_operator(action::OrbitalAction, kf::AbstractVector)
    phases = [exp(-2π * im * dot(kf, R)) for R in action.shifts]
    return Diagonal(phases) * action.D
end

"""Matrix part of the exact inverse of the operation with orbital action `D`."""
_tb_inverse_matrix(action::OrbitalAction, time_reversal::Bool) =
    time_reversal ? Matrix(transpose(action.D)) : Matrix(action.D')

"""
    tight_binding_symmetry_data(tb, symops, actions, kgrid; bands, target, projections)

Everything the symmetry-constrained machinery needs, computed on the
Γ-centered `kgrid` mesh of the tight-binding model `tb` under the magnetic
group given by `symops` (a `WannierIO.SymOp` list with consistent `isym_inv`)
and their orbital actions: irreducible kpoints by stars, IBZ eigenvalues,
overlaps in the symmetry-unfolded gauge, projections, little-group
representations, and the orbital representations of the target orbitals.
`target` is either a list of basis orbitals that the Wannier functions
should transform like (a set closed under all operations) or a
[`TargetRepresentation`](@ref) for Wannier functions that are not basis
orbitals; `projections` (default: the target orbitals; required for a
`TargetRepresentation`) gives the trial functions as in [`Model`](@ref). Returns a named
tuple with the `Isym`, the full-mesh `KpointNeighbors` (`kneighbors`), `kpts`, `kpts_ibz`,
`ibz2fbz`, `eig_ibz`, `M_ibz`, `A_ibz`, `centers` (of the target orbitals),
and the eigensolver coefficients `C`.
"""
function tight_binding_symmetry_data(
        tb::TightBindingModel,
        symops::AbstractVector{SymOp},
        actions::AbstractVector{OrbitalAction},
        kgrid::AbstractVector{<:Integer};
        bands::AbstractUnitRange = 1:n_wannier(tb),
        target::Union{AbstractVector{<:Integer}, TargetRepresentation} = 1:n_wannier(tb),
        projections = target isa TargetRepresentation ? nothing : target,
        position::Symbol = :centers,
        header::AbstractString = "tight-binding model",
    )
    length(symops) == length(actions) || throw(DimensionMismatch("one orbital action per symmetry operation"))
    lattice = tb.crystal.lattice
    kpts = get_kpoints(kgrid)
    kneighbors = KpointNeighbors(generate_kspace_stencil(reciprocal_lattice(lattice), kgrid, kpts), kpts)
    nk = length(kpts)
    C, E = _tb_bloch_states(tb, bands, kpts)
    nbands = length(bands)
    n = n_wannier(tb)

    isnothing(projections) && throw(ArgumentError("projections are required for a TargetRepresentation target"))
    if target isa AbstractVector
        # target orbitals must be closed under every operation
        for (op, act) in zip(symops, actions)
            for α in target
                rows = findall(!iszero, act.D[:, α])
                all(in(target), rows) || error("target orbitals are not closed under $(op.comment)")
            end
        end
    end

    # irreducible kpoints by stars of the magnetic group
    visited = falses(nk)
    kpts_ibz = Vec3{Float64}[]
    for (ik, k) in enumerate(kpts)
        visited[ik] && continue
        push!(kpts_ibz, k)
        for op in symops
            ikf = findfirst(isequivalent(rotate_kpoint(k, op)), kpts)
            isnothing(ikf) && error("mesh is not closed under $(op.comment)")
            visited[ikf] = true
        end
    end
    nk_ibz = length(kpts_ibz)
    ibz2fbz = [findfirst(isequivalent(k), kpts) for k in kpts_ibz]
    eig_ibz = E[:, ibz2fbz]

    # symmetry-unfolded states at every mesh point, ψ_kf = ĝ₀(kf) ψ_ki, as
    # `reconstruct_overlaps` assumes for the states at k + b
    fbz2ibz = map_fbz_to_ibz(kpts, kpts_ibz, symops)
    Csym = map(enumerate(kpts)) do (ikf, kf)
        iki, is = fbz2ibz[ikf]
        _tb_symmetry_operator(actions[is], kf) * _kconj(C[ibz2fbz[iki]], symops[is].time_reversal)
    end

    # little-group representations d(ĥ,k) = ⟨ψ_mk|ĥψ_nk⟩
    lg = LittleGroupRep[]
    for (iki, k) in enumerate(kpts_ibz), (isym, op) in enumerate(symops)
        isequivalent(rotate_kpoint(k, op), k) || continue
        Ck = C[ibz2fbz[iki]]
        d = Ck' * _tb_symmetry_operator(actions[isym], k) * _kconj(Ck, op.time_reversal)
        isapprox(d' * d, I; atol = 1.0e-8) ||
            error("little-group matrix not unitary at IBZ kpoint $iki, $(op.comment): the bands are not closed under the group")
        push!(lg, LittleGroupRep(iki, isym, Matrix{ComplexF64}(d)))
    end

    # orbital representations of the target Wannier functions (see header)
    target_matrix(j) = target isa AbstractVector ? actions[j].D[target, target] : target.matrix(symops[j])
    nw = target isa AbstractVector ? length(target) : length(target.centers)
    orbital_reps = [OrbitalRep(j, Matrix{ComplexF64}(target_matrix(j))) for j in eachindex(symops)]

    isym = Isym(
        String(header), length(symops), true, collect(symops),
        nk_ibz, kpts_ibz, nbands, lg, nw, collect(orbital_reps),
    )

    # IBZ overlaps in the global b ordering, using the unfolded states at k + b
    bvecs = get_bvectors(kneighbors; fractional = true)
    nb = length(bvecs)
    M_ibz = zeros(ComplexF64, nbands, nbands, nb, nk_ibz)
    for (iki, k) in enumerate(kpts_ibz), (ib, b) in enumerate(bvecs)
        ikpb = findfirst(isequivalent(k + b), kpts)
        isnothing(ikpb) && error("k + b is not on the mesh")
        M_ibz[:, :, ib, iki] .= C[ibz2fbz[iki]]' * _tb_shift_matrix(tb, position, k, b) * Csym[ikpb]
    end

    # IBZ projections
    A_ibz = zeros(ComplexF64, nbands, nw, nk_ibz)
    for (iki, k) in enumerate(kpts_ibz)
        A_ibz[:, :, iki] .= C[ibz2fbz[iki]]' * _tb_trial_matrix(projections, n, k)
    end
    centers = target isa AbstractVector ? [Vec3{Float64}(tb.basis.fractional_centers[α]) for α in target] :
        [Vec3{Float64}(c) for c in target.centers]

    return (; isym, kneighbors, kpts, kpts_ibz, ibz2fbz, fbz2ibz, eig_ibz, M_ibz, A_ibz, centers, C, Csym, E)
end

"""
    SymmetricModel(tb::TightBindingModel, symops, actions, kgrid; bands, target, projections, position)

Symmetry-constrained Wannierization input for a tight-binding model: the
irreducible-zone data of [`tight_binding_symmetry_data`](@ref) (same keywords)
with the [`SymmetryConstraint`](@ref) of the target orbitals.
"""
function SymmetricModel(
        tb::TightBindingModel, symops::AbstractVector{SymOp},
        actions::AbstractVector{OrbitalAction}, kgrid::AbstractVector{<:Integer}; kwargs...,
    )
    data = tight_binding_symmetry_data(tb, symops, actions, kgrid; kwargs...)
    return SymmetricModel(tb, data)
end

"""Assemble the [`SymmetricModel`](@ref) from precomputed `tight_binding_symmetry_data`."""
function SymmetricModel(tb::TightBindingModel, data::NamedTuple)
    sc = SymmetryConstraint(data.kneighbors, data.isym, data.centers; eig_ibz = data.eig_ibz)
    A_ibz = lowdin_orthonormalize(project_covariant(data.A_ibz, sc))
    frozen = falses(size(data.eig_ibz))
    return SymmetricModel(
        tb.crystal, data.kneighbors.kstencil, data.M_ibz, A_ibz, data.eig_ibz, frozen,
        trues(size(frozen)), sc,
    )
end
