using LinearAlgebra
using WannierIO: SymOp, OrbitalRep, LittleGroupRep

export clean_littlegroup_reps!, littlegroup_unitarity_residual, tabulate_littlegroup_reps

# All symmetry operations are in the standard (ITA) Seitz convention as
# returned by `WannierIO.read_isym` (see `WannierIO.standardize`):
# - real space (fractional): ĝ r = W r + v
# - kpoints (fractional): k′ = Wk k, with Wk = transpose(inv(W));
#   for antiunitary (time-reversal) operations k′ = -Wk k
# - `littlegroup_reps` store d(ĥ, k) = ⟨ψ_m|ĥ ψ_n⟩ (column = original state)
# - `orbital_reps[ig]` stores D(ĝ_ig): ĝ w_n = Σ_{n′} D_{n′n} w_{n′}(r - R_{n′})
#
# Operation indices: `ig` is the position of an operation ĝ in `symops`
# (`symops[ig].ig == ig`), `ih` that of a little-group element ĥ of some k, in
# the same index space; `jh` is the position of ĥ within the little group of one
# kpoint (`littlegroup_ops[iki][jh] == ih`). A suffix names the role, as in
# `ig_kf` for the operation g₀(kf) that brings the IBZ kpoint to `kf`.

# Spin part of time reversal, Θ = (−iσ_y) K: QE's `t_rev_spin`, also used by
# pw2wannier90 for the little-group and orbital representations. An
# antiunitary operation with SU(2) matrix `u` acts on spinors as
# `_TIME_REVERSAL_SPIN · conj(u) · K`.
const _TIME_REVERSAL_SPIN = SMatrix{2, 2, ComplexF64}(0, 1, -1, 0)

"""
    normalize_diagonal_littlegroup_reps!(reps)

Normalize isolated diagonal rows of little-group representations in place.

When a row is diagonal to numerical precision, preserve the phase of its
diagonal entry while rounding its magnitude to the nearest nonzero integer.
This is the legacy normalization required by some `.isym` data. It is not
energy aware; callers that have IBZ eigenvalues should normally use
[`clean_littlegroup_reps!`](@ref), which includes this stage.
"""
function normalize_diagonal_littlegroup_reps!(reps::AbstractVector{<:LittleGroupRep})
    for rep in reps, n in axes(rep.d, 1)
        a = abs(rep.d[n, n])
        s = sum(abs, @view rep.d[n, :])
        if abs(s - a) < 1.0e-8 && round(a) != 0
            rep.d[n, n] *= round(a) / a
        end
    end
    return reps
end

"""
    $(SIGNATURES)

Remove the numerical noise from little-group representation matrices.

Cleaning first applies the phase-preserving diagonal normalization of
`normalize_diagonal_littlegroup_reps!`, then uses `eig_ibz` to enforce the
energy-block structure described below. Thus callers need only this one
function; a separate normalization call is unnecessary.

For energy multiplets fully inside a symmetry-closed window, the matrices
`d(ĥ, k)` are *exactly* block-diagonal over degenerate multiplets (`ĥ`
commutes with the Hamiltonian) and *exactly* unitary within each block; the
`.isym` data carries them only to the accuracy of the generating DFT run
(~1e-5 entry noise is common), and that noise floors every downstream
symmetry tolerance. Most of it comes from loosely converged empty bands:
Quantum ESPRESSO converges unoccupied states to a looser threshold unless
`diago_full_acc = .true.`, and the highest computed bands are the least
accurate. Setting it, or computing a few more bands than the window keeps,
removes the noise at the source (Si2_hse: from 2e-5 to 3e-10). This function enforces both exact properties: the bands
at each rep's IBZ kpoint are clustered by energy gaps larger than
`atol_degeneracy` (the same rule as the energy-multiplet masking of
[`SymmetryConstraint`](@ref)), all cross-cluster entries are zeroed, and
each within-cluster block is replaced by its closest unitary (polar factor,
`lowdin_orthonormalize`).

A block is unitarized only when it is already unitary to within
`atol_unitary` (measured as `opnorm(B'B - I)`). Blocks with a larger deficit
belong to multiplets the window genuinely truncates (or that the data
genuinely breaks): their `d` entries are contractions, not noisy unitaries,
and they are left untouched after diagonal normalization so the
symmetry-broken-band masking of
[`SymmetryConstraint`](@ref) still detects them.

`eig_ibz` are the IBZ eigenvalues (`n_bands × n_kpoints_ibz`, the `.ieig`
data, ascending per kpoint). Cleaning is strictly opt-in: it moves quantities
reconstructed through the reps (e.g.
`reconstruct_overlaps`) by the size of the removed noise, so data cleaned
here no longer reproduces reference files generated with the raw reps to
better than that noise.
"""
function clean_littlegroup_reps!(
        reps::AbstractVector{<:LittleGroupRep},
        eig_ibz::AbstractMatrix{<:Real};
        atol_degeneracy::Real = 1.0e-4,
        atol_unitary::Real = 0.01,
    )
    isempty(reps) && return reps
    nbnd = size(reps[1].d, 1)
    size(eig_ibz, 1) == nbnd ||
        error("eig_ibz must have n_bands = $nbnd rows, got $(size(eig_ibz, 1))")
    normalize_diagonal_littlegroup_reps!(reps)
    return reps .= map(reps) do rep
        d0 = Matrix(rep.d)
        d = zeros(eltype(d0), nbnd, nbnd)
        for blk in _energy_multiplets(view(eig_ibz, :, rep.ik_ibz), atol_degeneracy)
            B = d0[blk, blk]
            if opnorm(B' * B - I) <= atol_unitary
                B = lowdin_orthonormalize(B)
            end
            d[blk, blk] = B
        end
        LittleGroupRep(rep.ik_ibz, rep.ig, d)
    end
end

# the energy multiplets of one kpoint: the ranges of consecutive bands of
# ascending energies `E` that no gap larger than `atol` separates
function _energy_multiplets(E::AbstractVector{<:Real}, atol::Real)
    multiplets = UnitRange{Int}[]
    lo = firstindex(E)
    for n in eachindex(E)
        if n == lastindex(E) || E[n + 1] - E[n] > atol
            push!(multiplets, lo:n)
            lo = n + 1
        end
    end
    return multiplets
end

"""
    littlegroup_unitarity_residual(reps, eig_ibz; atol_degeneracy = 1e-4, atol_unitary = 0.01) -> Real

The noise of little-group representation matrices that
[`clean_littlegroup_reps!`](@ref) removes: the largest unitarity residual
`opnorm(B'B - I)` of the energy-multiplet blocks `B` of `d(ĥ, k)`, after the
phase-preserving diagonal normalization, over all `reps`. It is 0 for exact
data and for cleaned reps (to roundoff).

The blocks and the threshold are those of `clean_littlegroup_reps!`: bands
are clustered by energy gaps larger than `atol_degeneracy`, and a block with a
residual above `atol_unitary` is a multiplet the band window cuts (a
contraction, not a noisy unitary), which cleaning leaves alone and this
function leaves out. `reps` is not modified. The residual is largest on the
highest bands when Quantum ESPRESSO converges the empty bands only loosely
(without `diago_full_acc`).
"""
function littlegroup_unitarity_residual(
        reps::AbstractVector{<:LittleGroupRep},
        eig_ibz::AbstractMatrix{<:Real};
        atol_degeneracy::Real = 1.0e-4,
        atol_unitary::Real = 0.01,
    )
    isempty(reps) && return 0.0
    size(eig_ibz, 1) == size(reps[1].d, 1) ||
        throw(DimensionMismatch("eig_ibz must have n_bands = $(size(reps[1].d, 1)) rows, got $(size(eig_ibz, 1))"))
    normalized = normalize_diagonal_littlegroup_reps!(
        [LittleGroupRep(rep.ik_ibz, rep.ig, copy(rep.d)) for rep in reps]
    )
    residual = 0.0
    for rep in normalized
        d = Matrix(rep.d)
        for blk in _energy_multiplets(view(eig_ibz, :, rep.ik_ibz), atol_degeneracy)
            B = view(d, blk, blk)
            δ = opnorm(B' * B - I)
            δ <= atol_unitary && (residual = max(residual, δ))
        end
    end
    return residual
end

"""
Factor system of the little-group matrices at the IBZ kpoint `k`:
``d(ĝ) 𝒦_g[d(ĥ)] = ω(ĝ, ĥ) d(ĝĥ)``, with `d(ĝĥ)` the matrix of the stored
operation `ig` that `compose_symops` returns for the product,
``ω = s · e^{-2πiσ k·T}``, `s` its double-group sign, `T` its lattice
translation and `σ = -1` when the product is antiunitary (it carries `k` to
`-k`), `+1` otherwise. Returns `(ig, ω)`.
"""
function _littlegroup_product(symops::AbstractVector{SymOp}, spinors::Bool, k::AbstractVector, ig_g::Integer, ig_h::Integer)
    ig, factor, T = compose_symops(spinors, symops, [ig_g, ig_h], [false, false])
    σ = symops[ig].time_reversal ? -1 : 1
    return ig, factor * cis(-2π * σ * dot(k, T))
end

"""
Restore the group law ``d(ĝ) 𝒦_g[d(ĥ)] = ω(ĝ, ĥ) d(ĝĥ)`` of the
little-group matrices cleaned by [`clean_littlegroup_reps!`](@ref), which
makes every energy-multiplet block unitary one operation at a time but leaves
the products inconsistent by the noise of the data. On each energy multiplet
whose blocks are unitary for every operation of the little group, iterate
the group average
``d(ĝ) ← \\mathrm{polar}\\big(|G_k|^{-1} \\sum_{ĥ} ω(ĝ, ĥ)\\, d(ĝĥ)\\, 𝒦_g[d(ĥ)]^†\\big)``,
whose fixed points are the exact (co)representations with the factor system
`ω` of `_littlegroup_product` and which converges quadratically from a nearby
noisy one. Blocks that a cleaning left non-unitary (multiplets the window
truncates) are skipped, and a block whose group-law defect exceeds
`atol_closure` is left as it is with a warning: its inconsistency is not
noise. `kpoints_ibz` are the exact IBZ kpoints of the reps (those of
[`BlochSymmetry`](@ref)).
"""
function _restore_group_law!(
        reps::AbstractVector{<:LittleGroupRep}, eig_ibz::AbstractMatrix{<:Real},
        symops::AbstractVector{SymOp}, kpoints_ibz::AbstractVector; spinors::Bool,
        atol_degeneracy::Real = 1.0e-4, atol_closure::Real = 0.01,
        tol::Real = 1.0e-13, maxiter::Integer = 50,
    )
    for ik in unique(rep.ik_ibz for rep in reps)
        members = findall(rep -> rep.ik_ibz == ik, reps)
        position = Dict(reps[i].ig => j for (j, i) in enumerate(members))
        trev = [symops[reps[i].ig].time_reversal for i in members]
        products = Matrix{Tuple{Int, ComplexF64}}(undef, length(members), length(members))
        for (a, ia) in enumerate(members), (b, ib) in enumerate(members)
            ig, ω = _littlegroup_product(symops, spinors, kpoints_ibz[ik], reps[ia].ig, reps[ib].ig)
            haskey(position, ig) || error("the little group at IBZ kpoint $ik is not closed under composition")
            products[a, b] = (position[ig], ω)
        end
        d = [Matrix(reps[i].d) for i in members]
        Kc(a, B) = trev[a] ? conj(B) : B
        for blk in _energy_multiplets(view(eig_ibz, :, ik), atol_degeneracy)
            B = [d[a][blk, blk] for a in eachindex(d)]
            all(opnorm(Ba' * Ba - I) <= 1.0e-8 for Ba in B) || continue
            defect(B) = maximum(
                opnorm(B[a] * Kc(a, B[b]) - products[a, b][2] * B[products[a, b][1]])
                    for a in eachindex(B), b in eachindex(B)
            )
            δ = defect(B)
            δ <= tol && continue
            if δ > atol_closure
                @warn "little-group matrices at IBZ kpoint $ik, bands $blk violate the group law by $δ; left as they are"
                continue
            end
            for _ in 1:maxiter
                B = map(eachindex(B)) do a
                    S = sum(products[a, b][2] * B[products[a, b][1]] * Kc(a, B[b])' for b in eachindex(B))
                    lowdin_orthonormalize(S / length(B))
                end
                defect(B) <= tol && break
            end
            for a in eachindex(d)
                d[a][blk, blk] = B[a]
            end
        end
        for (j, i) in enumerate(members)
            reps[i] = LittleGroupRep(reps[i].ik_ibz, reps[i].ig, d[j])
        end
    end
    return reps
end

"""
    tabulate_littlegroup_reps(isym)
    tabulate_littlegroup_reps(littlegroup_reps; n_kpts_ibz, n_symops)

Tabulate the sparse little-group representations by IBZ kpoint and operation:
entry `[ik_ibz][ig]` is the `WannierIO.LittleGroupRep` holding ``d(ĥ, k)`` of
operation `symops[ig]` at IBZ kpoint `ik_ibz`, or `nothing` when that
operation is not in the little group of the kpoint.

The first form takes the sizes from the `WannierIO.Isym` of `read_isym`. The
second takes the vector alone; `n_kpts_ibz` and `n_symops` default to the
largest indices present, which undercounts when the trailing kpoints or
operations have no entry.

# Example
```julia
isym = read_isym("si.isym")
ikig2rep = tabulate_littlegroup_reps(isym)
d = ikig2rep[1][2].d   # d(ĥ, k) of operation 2 at the first IBZ kpoint
```
"""
function tabulate_littlegroup_reps(
        littlegroup_reps::AbstractVector{<:LittleGroupRep};
        n_kpts_ibz::Integer = maximum(r -> r.ik_ibz, littlegroup_reps),
        n_symops::Integer = maximum(r -> r.ig, littlegroup_reps),
    )
    ikig2rep = [Vector{Union{Nothing, LittleGroupRep}}(nothing, n_symops) for _ in 1:n_kpts_ibz]
    for rep in littlegroup_reps
        (0 < rep.ik_ibz <= n_kpts_ibz) || throw(ArgumentError("ik_ibz = $(rep.ik_ibz) out of range 1:$n_kpts_ibz"))
        (0 < rep.ig <= n_symops) || throw(ArgumentError("ig = $(rep.ig) out of range 1:$n_symops"))
        isnothing(ikig2rep[rep.ik_ibz][rep.ig]) ||
            throw(ArgumentError("duplicate representation at ik_ibz = $(rep.ik_ibz), ig = $(rep.ig)"))
        ikig2rep[rep.ik_ibz][rep.ig] = rep
    end
    return ikig2rep
end

tabulate_littlegroup_reps(isym::WannierIO.Isym) =
    tabulate_littlegroup_reps(isym.littlegroup_reps; isym.n_kpts_ibz, isym.n_symops)

function rotate_kpoint(k::AbstractVector, symop::SymOp)
    Rk = symop.Wk * k
    if symop.time_reversal
        Rk = -Rk
    end
    return Rk
end

# The integer action of each operation on the mesh coordinates `n = k .* kgrid`:
# `n′ = A n (mod kgrid)` with `A_ij = Wk_ij N_i / N_j`, negated for an
# antiunitary operation. Throws when `A` is not integer, i.e. when the mesh is
# not invariant under the operation.
function _mesh_actions(kgrid::AbstractVector{<:Integer}, symops::AbstractVector{SymOp})
    return map(symops) do symop
        action = zeros(Int, 3, 3)
        for i in 1:3, j in 1:3
            numerator = symop.Wk[i, j] * kgrid[i]
            numerator % kgrid[j] == 0 || throw(
                ArgumentError(
                    "the mesh $(Tuple(kgrid)) is not invariant under symmetry operation " *
                        "$(symop.ig) ($(symop.comment))",
                ),
            )
            action[i, j] = numerator ÷ kgrid[j]
        end
        symop.time_reversal ? -action : action
    end
end

# The index of the identity in `symops`.
function _identity_index(symops::AbstractVector{SymOp})
    ig = findfirst(op -> op.W == I && all(iszero, op.v) && !op.time_reversal, symops)
    isnothing(ig) && throw(ArgumentError("symmetry operations do not contain the identity"))
    return ig
end

# Fill the star of the full-mesh kpoint `ikf` into `fbz2ibz` as that of IBZ
# kpoint `iki`: every image under `symops[ig]` gets `(iki, ig)` for the first
# `ig` reaching it, except `ikf` itself, which gets the identity `ig_identity`.
# `k_xyz`, `xyz_k` are the mesh coordinates of `kpoint_mappings`. Returns the
# star size; throws when the star meets that of another IBZ kpoint.
function _fill_star!(fbz2ibz, iki, ikf, ig_identity, actions, k_xyz, xyz_k)
    fbz2ibz[ikf] == (0, 0) ||
        throw(ArgumentError("IBZ kpoints $(first(fbz2ibz[ikf])) and $iki are in one star"))
    fbz2ibz[ikf] = (iki, ig_identity)
    n_members = 1
    kgrid = size(xyz_k)
    n = k_xyz[ikf] .- 1
    for (ig, action) in enumerate(actions)
        ikf_image = xyz_k[(mod.(action * n, kgrid) .+ 1)...]
        jki = first(fbz2ibz[ikf_image])
        if jki == 0
            fbz2ibz[ikf_image] = (iki, ig)
            n_members += 1
        elseif jki != iki
            throw(ArgumentError("IBZ kpoints $jki and $iki are in one star"))
        end
    end
    return n_members
end

# The stars of the given IBZ kpoints on the Γ-centered `kgrid` mesh, as
# `fbz2ibz[ikf] = (iki, ig)` (operation `symops[ig]` brings IBZ kpoint `iki`
# onto full-mesh kpoint `ikf`, modulo a reciprocal lattice vector; the
# identity at each representative) and the full-mesh index `ibz2fbz[iki]` of
# every IBZ kpoint. Matched on the integer mesh coordinates, in any order and
# coordinate range. Throws when the mesh is not invariant under `symops`, two
# IBZ kpoints share a star, or a full-mesh kpoint is in no star.
function _map_fbz_to_ibz(
        kpoints_fbz::AbstractVector, kpoints_ibz::AbstractVector, symops::AbstractVector{SymOp},
        kgrid::AbstractVector{<:Integer},
    )
    actions = _mesh_actions(kgrid, symops)
    ig_identity = _identity_index(symops)
    k_xyz, xyz_k = kpoint_mappings(kpoints_fbz, kgrid)
    fbz2ibz = fill((0, 0), length(kpoints_fbz))
    ibz2fbz = map(enumerate(kpoints_ibz)) do (iki, ki)
        n = round.(Int, ki .* kgrid)
        all(abs.(ki .- n ./ kgrid) .<= 1.0e-5) ||
            throw(ArgumentError("IBZ kpoint $iki, $ki, is not on the mesh $(Tuple(kgrid))"))
        ikf = xyz_k[(mod.(n, kgrid) .+ 1)...]
        _fill_star!(fbz2ibz, iki, ikf, ig_identity, actions, k_xyz, xyz_k)
        ikf
    end
    any(==((0, 0)), fbz2ibz) && throw(ArgumentError("some full-mesh kpoints are in no star of the IBZ kpoints"))
    return fbz2ibz, ibz2fbz
end

"""
    $(SIGNATURES)

Permutation of the b-vector stencil induced by each symmetry operation:
`b2b[ib, ig]` is the index `ib′` with
`symops[ig] * bvectors[ib′] == bvectors[ib]`, where an operation acts on
reciprocal vectors as `b ↦ Wk * b` (`-Wk * b` if antiunitary), see the
convention at the top of this file.

Vectors are compared strictly, without reduction modulo reciprocal lattice
vectors, so `bvectors` must be closed under the point group as plain vectors
(the b-vector stencil is; a k-point mesh is not).

# Arguments
- `bvectors`: vector of b-vectors in fractional coordinates.
- `symops`: vector of symmetry operations.

# Return
- `b2b`: `n_bvectors × n_symops` matrix of b-vector indices.
"""
function bvector_permutations(bvectors::AbstractVector, symops::AbstractVector{SymOp})
    b2b = zeros(Int, length(bvectors), length(symops))

    # bf: final b-vector
    for (ibf, bf) in enumerate(bvectors)
        # bi: initial b-vector
        for (ibi, bi) in enumerate(bvectors)
            for (ig, S) in enumerate(symops)
                if isapprox(rotate_kpoint(bi, S), bf)
                    b2b[ibf, ig] = ibi
                end
            end
        end
    end
    if any(iszero, b2b)
        error("Some b-vectors are not mapped onto the stencil by every symmetry operation")
    end
    return b2b
end

"""
    $(SIGNATURES)

Lattice translation ``L`` such that
``\\hat{g}_{ig\\_inv} \\circ \\hat{g}_{ig} = t_L``, i.e. the *stored*
inverse element differs from the exact inverse by a lattice translation:
``\\hat{g}_{ig}^{-1} = t_{-L} \\circ \\hat{g}_{ig\\_inv}``.

For symmorphic groups ``L = 0``; for nonsymmorphic groups it is generally
nonzero and must be accounted for whenever the *exact* inverse operator is
required (e.g. the translation vectors ``R_{n^\\prime}(g_0^{-1})`` in the
gauge reconstruction).
"""
function stored_inverse_shift(symops::AbstractVector{SymOp}, ig::Integer)
    op = symops[ig]
    opinv = symops[op.ig_inv]
    L = opinv.v + opinv.W * op.v
    Li = round.(Int, L)
    isapprox(L, Li; atol = 1.0e-6) ||
        error("stored inverse is not the inverse modulo a lattice translation for ig = $ig")
    return Vec3{Int}(Li)
end

"""
    $(SIGNATURES)

Get the equivalent symmetry operation of the merged operations.

This is used for CPC Eq. 19.
```math
\\hat{h} = \\hat{g}_0^{-1}(k_i + b_i) * \\hat{g}_0^{-1}(k_f) * \\hat{g}_0(k_f + b_f)
```
The list is composed as an operator product with the *rightmost* element
applied first, i.e. `ops = [i₁, i₂, i₃]` with `invs = [true, true, false]`
yields ``\\hat{h} = \\hat{g}_{i_1}^{-1} \\hat{g}_{i_2}^{-1} \\hat{g}_{i_3}``.

# Arguments
- `spinors`: whether spinors symmetry operations are used.
- `symops`: vector of all the symmetry operations.
- `ops`: list of operations to be merged, each element is an index `ig`
    into `symops`.
- `invs`: list of whether to take inverse of each operation, each element is a bool,
    `true` means take inverse.

# Return
- `ig`: index of the equivalent symmetry operation in `symops`.
- `factor`: ±1 sign relating the composed SU(2) matrix to the stored one
    (double-group sign; always `1` for `spinors = false`).
- `T`: integer lattice translation such that the composed operation equals
    ``\\hat{g}_{ig} \\circ t_T``, i.e. ``r \\mapsto \\hat{g}_{ig}(r + T)``.
"""
function compose_symops(
        spinors::Bool,
        symops::AbstractVector{SymOp},
        ops::AbstractVector{<:Integer},
        invs::AbstractVector{Bool},
    )
    # Accumulate the operator product h = f₁ ∘ f₂ ∘ ... (rightmost applied
    # first): appending the next factor f gives acc ∘ f, i.e.
    # {W₀|v₀} ∘ {W₁|v₁} = {W₀W₁ | v₀ + W₀v₁}.
    W0 = Mat3{Int}(I)
    v0 = zeros(3)
    u0 = Matrix{ComplexF64}(I, 2, 2)
    t_rev = false

    for (ig, inv_op) in zip(ops, invs)
        op = symops[ig]
        if inv_op
            # {W|v}⁻¹ = {W⁻¹ | -W⁻¹v}; W⁻¹ is the (exact, integer) rotation
            # of the stored inverse element.
            W1 = symops[op.ig_inv].W
            v1 = -(W1 * op.v)
            u1 = op.u'
            if op.time_reversal
                u1 = u1 * _TIME_REVERSAL_SPIN'
            end
        else
            W1 = op.W
            v1 = op.v
            u1 = op.u
            if op.time_reversal
                u1 = _TIME_REVERSAL_SPIN * conj.(u1)
            end
        end

        # Spatial composition acc ∘ f (θ̂ commutes with spatial operations)
        v0 = v0 + W0 * v1
        W0 = W0 * W1
        # SU(2) composition with the magnetic-group rule
        # u(acc ∘ f) = u_acc ⋅ K_acc(u_f)
        if t_rev
            u1 = conj.(u1)
        end
        u0 *= u1
        t_rev = xor(t_rev, op.time_reversal)
    end

    # Find the stored operation: the composite equals ĝ_ig ∘ t_T with
    # T = W_ig⁻¹ (v₀ - v_ig) an integer lattice vector.
    for (ig, op) in enumerate(symops)
        op.time_reversal == t_rev || continue
        W0 == op.W || continue
        T = symops[op.ig_inv].W * (v0 - op.v)
        isapprox(T, round.(T); atol = 1.0e-6) || continue
        T = Int.(round.(T))
        if spinors
            if t_rev
                us = _TIME_REVERSAL_SPIN * conj.(op.u)
            else
                us = op.u
            end
            if isapprox(u0, us; atol = 1.0e-5)
                return ig, 1, T
            elseif isapprox(u0, -us; atol = 1.0e-5)
                return ig, -1, T
            else
                error("u does not match")
            end
        else
            return ig, 1, T
        end
    end
    return error("No equivalent symmetry operation found")
end
