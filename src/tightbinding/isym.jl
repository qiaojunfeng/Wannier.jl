# -----------------------------------------------------------------------------
# Symmetry data for tight-binding models: builds, in memory, the `Isym`
# (little-group and orbital representations on the irreducible mesh) in the
# conventions of `WannierIO.read_isym`, and from it a `SymmetricModel`.
#
# Action of a (magnetic) space-group operation ĝ on the localized basis, as
# stored in its `WannierSymmetry` (`D` = `orbital_reps[ig].D`, `R` =
# `_row_translations`):
#   ĝ w_α = Σ_β D_{βα}(g) w_β(r − R_β(g)),   ĝ τ_α = W τ_α + v = τ_β + R_β(g),
# with `D(g)` unitary. Antiunitary operations act on
# coefficient vectors as `D(g) K` (K = complex conjugation). In the Wannier90
# Bloch-sum convention (no orbital-position phases) this gives
#   ĝ |χ_αk⟩ = Σ_β D_{βα}(g) e^{-i (gk)·R_β(g)} |χ_{β,gk}⟩,
# so the coefficients of ĝψ_k, expressed at the mesh point kf ≡ gk (mod G),
# are S(g,k) K_g[C(k)] with S_{βα} = D_{βα} e^{-2πi kf·R_β} (integer R_β makes
# the choice of representative irrelevant).
#
# `Isym` conventions: `littlegroup_reps` store d(ĥ,k) = ⟨ψ_mk|ĥ ψ_nk⟩ of the
# stored operation; `orbital_reps[ig].D` stores the matrix part D(g_ig) of the
# action on the target Wannier functions (acting as D·c, or D·conj(c) for an
# antiunitary operation), with the same SU(2) sign choice as d: the `u` field of the
# operation, which is also what `WannierIO.standardize` gives for `.isym`
# files. Consumers that need the inverse operation use `_inverse_matrix`.
# -----------------------------------------------------------------------------

using WannierIO: SymOp, OrbitalRep, LittleGroupRep, Isym

export tight_binding_symmetry_data

_kconj(X, time_reversal::Bool) = time_reversal ? conj.(X) : X

"""Coefficient matrix `S(g, k → kf)` of operation `ig` on Bloch sums, see the header."""
function _tb_symmetry_operator(symmetry::WannierSymmetry, ig::Integer, kf::AbstractVector)
    phases = [exp(-2π * im * dot(kf, R)) for R in _row_translations(symmetry, ig)]
    return Diagonal(phases) * symmetry.orbital_reps[ig].D
end

# The Wannier symmetry of the basis orbitals `target`, a set closed under
# every operation: D restricted to them, and their centers.
function _restrict_orbitals(symmetry::WannierSymmetry, target::AbstractVector{<:Integer})
    for (op, rep) in zip(symmetry.symops, symmetry.orbital_reps), α in target
        rows = findall(!iszero, rep.D[:, α])
        all(in(target), rows) || error("target orbitals are not closed under $(op.comment)")
    end
    return WannierSymmetry(
        symmetry.symops, [OrbitalRep(rep.D[target, target]) for rep in symmetry.orbital_reps],
        symmetry.centers[target]; symmetry.spinors,
    )
end

"""
    tight_binding_symmetry_data(tb, symmetry, kgrid; bands, target, projections)

Everything the symmetry-constrained machinery needs, computed on the
Γ-centered `kgrid` mesh of the tight-binding model `tb` under the magnetic
group of `symmetry`, the [`WannierSymmetry`](@ref) of the basis orbitals of
`tb` (its `symops` a `WannierIO.SymOp` list with consistent `ig_inv`, its
centers those of `tb`): irreducible kpoints by stars, IBZ eigenvalues,
overlaps in the symmetry-unfolded gauge, projections, little-group
representations, and the orbital representations of the target orbitals.
`target` is either a list of basis orbitals that the Wannier functions
should transform like (a set closed under all operations) or the
[`WannierSymmetry`](@ref) of Wannier functions that are not basis orbitals,
under the same operations; `projections` (default: the target orbitals;
required for a `WannierSymmetry` target) gives the trial functions as in
[`Model`](@ref). Returns a named tuple with the `Isym`, the full-mesh
`KpointNeighbors` (`kneighbors`), `kpts`, `kpts_ibz`, `ibz2fbz`, `eig_ibz`,
`M_ibz`, `A_ibz`, `centers` (of the target orbitals), and the eigensolver
coefficients `C`.
"""
function tight_binding_symmetry_data(
        tb::TightBindingModel,
        symmetry::WannierSymmetry,
        kgrid::AbstractVector{<:Integer};
        bands::AbstractUnitRange = 1:n_wannier(tb),
        target::Union{AbstractVector{<:Integer}, WannierSymmetry} = 1:n_wannier(tb),
        projections = target isa WannierSymmetry ? nothing : target,
        position::Symbol = :centers,
        header::AbstractString = "tight-binding model",
    )
    n_wannier(symmetry) == n_wannier(tb) ||
        throw(DimensionMismatch("the symmetry of the basis must act on the $(n_wannier(tb)) orbitals of the model"))
    all(isapprox.(symmetry.centers, tb.centers; atol = 1.0e-6)) ||
        throw(ArgumentError("the symmetry of the basis must have the centers of the model"))
    symops = symmetry.symops
    lattice = tb.crystal.lattice
    kpts = get_kpoints(kgrid)
    kneighbors = KpointNeighbors(generate_kspace_stencil(reciprocal_lattice(lattice), kgrid, kpts), kpts)
    nk = length(kpts)
    C, E = _tb_bloch_states(tb, bands, kpts)
    nbands = length(bands)
    n = n_wannier(tb)

    isnothing(projections) && throw(ArgumentError("projections are required for a WannierSymmetry target"))
    wannier_symmetry = target isa WannierSymmetry ? target : _restrict_orbitals(symmetry, target)
    length(wannier_symmetry.symops) == length(symops) &&
        all(a.W == b.W && a.time_reversal == b.time_reversal for (a, b) in zip(wannier_symmetry.symops, symops)) ||
        throw(ArgumentError("the target must have the operations of the basis symmetry"))
    wannier_symmetry.spinors == symmetry.spinors ||
        throw(ArgumentError("the target and the basis must both be spinors or both not"))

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
        iki, ig = fbz2ibz[ikf]
        _tb_symmetry_operator(symmetry, ig, kf) * _kconj(C[ibz2fbz[iki]], symops[ig].time_reversal)
    end

    # little-group representations d(ĥ,k) = ⟨ψ_mk|ĥψ_nk⟩
    lg = LittleGroupRep[]
    for (iki, k) in enumerate(kpts_ibz), (ig, op) in enumerate(symops)
        isequivalent(rotate_kpoint(k, op), k) || continue
        Ck = C[ibz2fbz[iki]]
        d = Ck' * _tb_symmetry_operator(symmetry, ig, k) * _kconj(Ck, op.time_reversal)
        isapprox(d' * d, I; atol = 1.0e-8) ||
            error("little-group matrix not unitary at IBZ kpoint $iki, $(op.comment): the bands are not closed under the group")
        push!(lg, LittleGroupRep(iki, ig, Matrix{ComplexF64}(d)))
    end

    # orbital representations of the target Wannier functions (see header)
    nw = n_wannier(wannier_symmetry)
    isym = Isym(
        String(header), length(symops), symmetry.spinors, collect(symops),
        nk_ibz, kpts_ibz, nbands, lg, nw, collect(wannier_symmetry.orbital_reps),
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
    centers = [Vec3{Float64}(c) for c in wannier_symmetry.centers]

    return (; isym, kneighbors, kpts, kpts_ibz, ibz2fbz, fbz2ibz, eig_ibz, M_ibz, A_ibz, centers, C, Csym, E)
end

"""
    SymmetricModel(tb::TightBindingModel, symmetry::WannierSymmetry, kgrid; bands, target, projections, position)

Symmetry-constrained Wannierization input for a tight-binding model: the
irreducible-zone data of [`tight_binding_symmetry_data`](@ref) (same keywords)
with the [`SymmetryConstraint`](@ref) of the target orbitals.
"""
function SymmetricModel(
        tb::TightBindingModel, symmetry::WannierSymmetry, kgrid::AbstractVector{<:Integer}; kwargs...,
    )
    data = tight_binding_symmetry_data(tb, symmetry, kgrid; kwargs...)
    return SymmetricModel(tb, data)
end

"""Assemble the [`SymmetricModel`](@ref) from precomputed `tight_binding_symmetry_data`."""
function SymmetricModel(tb::TightBindingModel, data::NamedTuple)
    sc = SymmetryConstraint(data.kneighbors, data.isym, data.centers; eig_ibz = data.eig_ibz)
    A_ibz = lowdin_orthonormalize(project_covariant(data.A_ibz, sc))
    frozen = falses(size(data.eig_ibz))
    return SymmetricModel(
        tb.crystal, sc, data.M_ibz, A_ibz, data.eig_ibz, frozen, trues(size(frozen)),
    )
end
