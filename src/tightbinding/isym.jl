# -----------------------------------------------------------------------------
# Symmetry-reduced input for tight-binding models: builds, in memory, the
# irreducible-zone data that pw2wannier90 writes for a DFT calculation (the
# `Isym` of little-group and orbital representations, in the conventions of
# `WannierIO.read_isym`, and the IBZ overlaps, projections and eigenvalues),
# and from them a `SymmetricModel`.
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

_kconj(X, time_reversal::Bool) = time_reversal ? conj.(X) : X

"""Coefficient matrix `S(g, k → kf)` of operation `ig` on Bloch sums, see the header."""
function _tb_symmetry_operator(basis::WannierSymmetry, ig::Integer, kf::AbstractVector)
    phases = [exp(-2π * im * dot(kf, R)) for R in _row_translations(basis, ig)]
    return Diagonal(phases) * basis.orbital_reps[ig].D
end

# Kpoint stars of the magnetic group of `basis` on the mesh `kpts` and the
# Bloch states of `bands`: eigenvalues `E` and eigenvectors `C` at every mesh
# point (eigensolver gauge), and the symmetry-unfolded states
# `Csym[ikf] = ĝ₀(kf) ψ_ki`, which `reconstruct_overlaps` assumes for the
# states at k + b.
function _tb_unfolded_states(
        tb::TightBindingModel, basis::WannierSymmetry, kpts::AbstractVector, bands::AbstractUnitRange,
    )
    symops = symmetry_operations(basis)
    C, E = _tb_bloch_states(tb, bands, kpts)
    visited = falses(length(kpts))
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
    ibz2fbz = [findfirst(isequivalent(k), kpts) for k in kpts_ibz]
    fbz2ibz = map_fbz_to_ibz(kpts, kpts_ibz, symops)
    Csym = map(enumerate(kpts)) do (ikf, kf)
        iki, ig = fbz2ibz[ikf]
        _tb_symmetry_operator(basis, ig, kf) * _kconj(C[ibz2fbz[iki]], symops[ig].time_reversal)
    end
    return (; kpts, kpts_ibz, ibz2fbz, fbz2ibz, C, E, Csym)
end

# Little-group representations d(ĥ,k) = ⟨ψ_mk|ĥψ_nk⟩ at the IBZ kpoints, in
# the eigensolver gauge of `states.C`.
function _tb_littlegroup_reps(basis::WannierSymmetry, states::NamedTuple)
    (; kpts_ibz, ibz2fbz, C) = states
    reps = LittleGroupRep[]
    for (iki, k) in enumerate(kpts_ibz), (ig, op) in enumerate(symmetry_operations(basis))
        isequivalent(rotate_kpoint(k, op), k) || continue
        Ck = C[ibz2fbz[iki]]
        d = Ck' * _tb_symmetry_operator(basis, ig, k) * _kconj(Ck, op.time_reversal)
        isapprox(d' * d, I; atol = 1.0e-8) ||
            error("little-group matrix not unitary at IBZ kpoint $iki, $(op.comment): the bands are not closed under the group")
        push!(reps, LittleGroupRep(iki, ig, Matrix{ComplexF64}(d)))
    end
    return reps
end

# IBZ overlaps in the global b ordering, using the unfolded states at k + b.
function _tb_ibz_overlaps(
        tb::TightBindingModel, kneighbors::KpointNeighbors, states::NamedTuple, position::Symbol,
    )
    (; kpts, kpts_ibz, ibz2fbz, C, Csym) = states
    bvecs = bvectors(kneighbors; fractional = true)
    nbands = size(first(C), 2)
    M_ibz = zeros(ComplexF64, nbands, nbands, length(bvecs), length(kpts_ibz))
    for (iki, k) in enumerate(kpts_ibz), (ib, b) in enumerate(bvecs)
        ikpb = findfirst(isequivalent(k + b), kpts)
        isnothing(ikpb) && error("k + b is not on the mesh")
        M_ibz[:, :, ib, iki] .= C[ibz2fbz[iki]]' * _tb_shift_matrix(tb, position, k, b) * Csym[ikpb]
    end
    return M_ibz
end

# IBZ projections onto the trial functions `projections` (orbital indices or
# a function of k, as in `Model(tb, ...)`), before any symmetrization.
function _tb_ibz_projections(tb::TightBindingModel, projections, states::NamedTuple)
    (; kpts_ibz, ibz2fbz, C) = states
    return stack(
        C[ibz2fbz[iki]]' * _tb_trial_matrix(projections, n_wannier(tb), k)
            for (iki, k) in enumerate(kpts_ibz)
    )
end

"""
    SymmetricModel(tb::TightBindingModel, basis::WannierSymmetry, kgrid;
                   projections, target = basis, bands, position = :centers)

Symmetry-constrained Wannierization input for the tight-binding model `tb` on
the Γ-centered `kgrid = [n1, n2, n3]` mesh, generated in memory as
[`read_w90_ibz`](@ref) reads it from the files of a DFT calculation.

- `basis`: the [`WannierSymmetry`](@ref) of the basis orbitals of `tb` under
  the magnetic group (its operations a `WannierIO.SymOp` list with consistent
  `ig_inv`, its centers those of `tb`). It fixes how each operation acts on
  the Bloch eigenvectors, and so the irreducible kpoints, the
  symmetry-unfolded gauge of the IBZ overlaps and the little-group
  representations.
- `target`: the [`WannierSymmetry`](@ref) of the Wannier functions under the
  same operations: `WannierSymmetry(basis, orbitals)` for a subset of the
  basis orbitals, or its own for Wannier functions that are not basis
  orbitals.
- `projections`: the trial functions, as in [`Model(tb, ...)`](@ref Model):
  orbital indices or a function of `k` returning the trial coefficients.
  They are projected onto the covariant subspace and Löwdin-orthonormalized
  into the initial gauge.
- `bands`, `position`: the bands and the position operator of the overlaps,
  as in [`Model(tb, ...)`](@ref Model).
"""
function SymmetricModel(
        tb::TightBindingModel,
        basis::WannierSymmetry,
        kgrid::AbstractVector{<:Integer};
        projections,
        target::WannierSymmetry = basis,
        bands::AbstractUnitRange = 1:n_wannier(tb),
        position::Symbol = :centers,
    )
    n_wannier(basis) == n_wannier(tb) ||
        throw(DimensionMismatch("the basis symmetry must act on the $(n_wannier(tb)) orbitals of the model"))
    all(isapprox.(basis.centers, tb.centers; atol = 1.0e-6)) ||
        throw(ArgumentError("the basis symmetry must have the centers of the model"))
    symops = symmetry_operations(basis)
    length(symmetry_operations(target)) == length(symops) &&
        all(a.W == b.W && a.time_reversal == b.time_reversal for (a, b) in zip(symmetry_operations(target), symops)) ||
        throw(ArgumentError("the target must have the operations of the basis symmetry"))
    isspinor(target) == isspinor(basis) ||
        throw(ArgumentError("the target and the basis must both be spinors or both not"))

    kpts = get_kpoints(kgrid)
    kneighbors = KpointNeighbors(kspace_stencil(reciprocal_lattice(tb.crystal.lattice), kgrid, kpts), kpts)
    states = _tb_unfolded_states(tb, basis, kpts, bands)
    eig_ibz = states.E[:, states.ibz2fbz]
    isym = Isym(
        "tight-binding model", length(symops), isspinor(basis), collect(symops),
        length(states.kpts_ibz), states.kpts_ibz, length(bands),
        _tb_littlegroup_reps(basis, states), n_wannier(target), collect(target.orbital_reps),
    )
    sc = SymmetryConstraint(kneighbors, isym, target.centers; eig_ibz)
    M_ibz = _tb_ibz_overlaps(tb, kneighbors, states, position)
    A_ibz = lowdin_orthonormalize(project_covariant(_tb_ibz_projections(tb, projections, states), sc))
    frozen = falses(size(eig_ibz))
    return SymmetricModel(tb.crystal, sc, M_ibz, A_ibz, eig_ibz, frozen, trues(size(frozen)))
end
