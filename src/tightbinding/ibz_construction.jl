export SymmetricConstruction, FBZConstruction, IBZConstruction, reconstruct_bloch_operator

# Construction of the Wannier operators of a `SymmetricModel` (SM Sec.
# interp_symmetry_map, "The fastest route"). `FBZConstruction` expands the
# gauge and the band-space inputs to the full mesh and runs the construction
# of an ordinary `Model`; `IBZConstruction` keeps every band-space
# product on the IBZ and Fourier transforms only onto the orbit
# representatives of `_CoefficientOrbits`:
#   1. Wannier-gauge matrices at each full-mesh kpoint kf from the IBZ data,
#        H(kf)  = 𝒦_f[ 𝓛† H̃(ki) 𝓛 ],   H̃(ki) = U(ki)† diag(ε(ki)) U(ki),
#        M̃^{(kf,bf)} = phase · 𝒦_f[ 𝓛† M̃_i 𝓡 ]          (SM Eq. overlap_reconstruction)
#      and from M̃ the Berry connection (SM Eq. posW), batch by batch;
#   2. their group average on the mesh, SM Eq. (Osym) at the input momenta,
#      which makes them exactly covariant: the R-space symmetrization moved
#      before the transform, since the transform commutes with the group
#      action. It is kept at the IBZ points, one star of sampled matrices at
#      a time, and streamed to the transform by star conjugation. It acts at roundoff on the Hamiltonian of a covariant gauge and
#      removes the stencil error of the finite-difference Berry connection
#      (SM Sec. positionSM) and the noise of full-mesh Bloch inputs;
#   3. the quotient coefficients (SM Eq. quotient_coefficient) at the classes
#      of the orbit representatives only, the stabilizer average of each
#      representative block and the expansion to every class (SM Eq.
#      hopping_orbit_map);
#   4. the R-space selection of the kgrid (`MinimumDistance` or
#      `WignerSeitz`), as for a `Model`.
# The gauge itself is checked, not averaged: `TightBindingModel(sm, U_ibz)`
# rejects a gauge whose covariance residual exceeds `atol`.
# For a covariant gauge the result equals the FBZ construction; it is
# symmetric by construction, so the projection of `symmetrize` is applied only
# where the selection does not keep the orbits closed (`WignerSeitz`), or
# where an operator is transformed outside the orbits: the translation-invariant
# Berry connection, a Fourier transform over the links at their midpoints
# whose phase depends on the selected R-vector.
#
# Bridge: `Ht` = H̃(ki); `Mt` = M̃_i, the IBZ Wannier-gauge overlaps of
# `IBZFactorizedWorkspace`; `L`, `R` = the star expansion matrices `Lmat[ikf]`
# and `Rmat[ibf, ikf]` of the `SymmetryConstraint`.

"""
Construction strategy of the Wannier operators of a [`SymmetricModel`](@ref) in
[`TightBindingModel`](@ref): how the R-space coefficients are computed from
the IBZ gauge, without changing what they are.
"""
abstract type SymmetricConstruction end

"""
    FBZConstruction()

Reference construction: expand the IBZ gauge, overlaps and eigenvalues to the full
mesh, Fourier transform every coefficient, and apply the R-space symmetry
projection once.
"""
struct FBZConstruction <: SymmetricConstruction end

"""
    IBZConstruction()

Production construction: rotate the band-space data only at the IBZ kpoints,
reach the full mesh through Wannier-space star conjugations, and Fourier
transform only onto one representative per orbit of the coefficients under
the symmetry group (and the Hermiticity pair, for Hermitian operators),
expanding the orbits afterwards. The sampled Wannier-gauge matrices are
first averaged over the group on the mesh, which is the R-space symmetry
projection of [`FBZConstruction`](@ref) moved before the Fourier transform:
the two constructions give the same coefficients.
"""
struct IBZConstruction <: SymmetricConstruction end

const _IBZ_CONSTRUCTION_BATCH = 256

"""
Quotient coefficients at the classes `classes` (linear class indices of the
kgrid `N`) of the Wannier-gauge values that `fill_values!(values, ikfs)` writes for
the full-mesh kpoints `ikfs`, `n_wann × n_wann × n_comps × length(ikfs)`.
"""
function _class_fourier_coefficients(
        fill_values!::Function, kpoints::AbstractVector, classes::AbstractVector{<:Integer}, N,
        n_wann::Integer, n_comps::Integer, ::Type{T},
    ) where {T <: Complex}
    n_kpts = length(kpoints)
    vectors = [_class_vector(ic, N) for ic in classes]
    Q = zeros(T, n_wann * n_wann * n_comps, length(classes))
    values = Array{T}(undef, n_wann, n_wann, n_comps, _IBZ_CONSTRUCTION_BATCH)
    phase = Matrix{T}(undef, _IBZ_CONSTRUCTION_BATCH, length(classes))
    for start in 1:_IBZ_CONSTRUCTION_BATCH:n_kpts
        ikfs = start:min(start + _IBZ_CONSTRUCTION_BATCH - 1, n_kpts)
        batch = view(values, :, :, :, 1:length(ikfs))
        fill_values!(batch, ikfs)
        for (iv, c) in enumerate(vectors), (ib, ikf) in enumerate(ikfs)
            phase[ib, iv] = cis(-2π * dot(kpoints[ikf], c)) / n_kpts
        end
        mul!(Q, reshape(batch, :, length(ikfs)), view(phase, 1:length(ikfs), :), true, true)
    end
    return reshape(Q, n_wann, n_wann, n_comps, length(classes))
end

"""
The coefficient block of every orbit representative of one operator, from
its exactly covariant sampled matrices, which `fill_values!(values, ikfs)`
writes: the transform onto the classes of the orbit representatives only and
the stabilizer average of each representative block.
"""
function _orbit_representative_blocks(
        fill_values!::Function, orbits::_CoefficientOrbits, component_reps, kpoints,
        n_comps::Integer, ::Type{T},
    ) where {T <: Complex}
    N = orbits.space.kgrid
    n_wann = length(orbits.blocks.block)
    classes = unique(last.(orbits.representatives))
    Q = _class_fourier_coefficients(fill_values!, kpoints, classes, N, n_wann, n_comps, T)
    position_of = Dict(ic => k for (k, ic) in enumerate(classes))
    return map(orbits.representatives, orbits.stabilizers) do (i, j, ic), stabilizer
        X = view(Q, orbits.blocks.orbitals[i], orbits.blocks.orbitals[j], :, position_of[ic])
        _stabilizer_average(X, orbits, component_reps, (i, j, ic), stabilizer)
    end
end

"""
Group average on the mesh of the sampled Wannier-gauge matrices (SM Eq.
(Osym) at the input momenta), kept at the IBZ points only:
``O(k_i) ← |G|^{-1} Σ_g Γ(g) ⊗ 𝒦_g[𝓛_g(k)† O(k) 𝓛_g(k)]`` over the star
members `k` with `g k = k_i`, followed by the Hermitian part for a
`hermitian` operator. `fill_values!(values, ikfs)` writes the sampled
matrices of the full-mesh kpoints `ikfs`; it is called one star at a time,
so no full-mesh array is formed. `Γ` = `component_reps`, which carry the
time-reversal parity. `center_shift`, when given, is subtracted from every
sampled diagonal first. Returns `n_wann × n_wann × n_comps × n_kpoints_ibz`.
"""
function _ibz_group_average(
        fill_values!::Function, symmetry::WannierSymmetry, component_reps,
        sc::SymmetryConstraint, N, n_comps::Integer, ::Type{T};
        hermitian::Bool, center_shift = nothing,
    ) where {T <: Complex}
    (; kpoints_fbz, ibz2fbz, members) = sc.kpoint_stars
    symops = symmetry.symops
    actions = _mesh_actions(N, symops)
    key(n) = Tuple(mod.(n, N))
    index = Dict(key(round.(Int, k .* N)) => ik for (ik, k) in enumerate(kpoints_fbz))
    n_wann = n_wannier(symmetry)
    O_ibz = zeros(T, n_wann, n_wann, n_comps, length(ibz2fbz))
    values = Array{T}(undef, n_wann, n_wann, n_comps, maximum(length, members))
    weight = inv(length(symops))
    for iki in eachindex(ibz2fbz)
        star = members[iki]
        sampled = view(values, :, :, :, 1:length(star))
        fill_values!(sampled, star)
        isnothing(center_shift) || foreach(s -> _shift_diagonal!(view(sampled, :, :, :, s), center_shift, -1), eachindex(star))
        target = view(O_ibz, :, :, :, iki)
        for (s, ikf) in enumerate(star)
            k = kpoints_fbz[ikf]
            n = round.(Int, k .* N)
            for (ig, op) in enumerate(symops)
                index[key(actions[ig] * n)] == ibz2fbz[iki] || continue
                L = droptol!(sparse(_expansion_matrix(symmetry, ig, k)), 1.0e-12)
                Γ = component_reps[ig]
                for α in 1:n_comps
                    M = L' * view(sampled, :, :, α, s) * L
                    op.time_reversal && (M = conj.(M))
                    for β in 1:n_comps
                        iszero(Γ[β, α]) || (view(target, :, :, β) .+= (weight * Γ[β, α]) .* M)
                    end
                end
            end
        end
        if hermitian
            for α in 1:n_comps
                Oα = view(target, :, :, α)
                Oα .= (Oα .+ Oα') ./ 2
            end
        end
    end
    return O_ibz
end

"""
Fill `values[:, :, :, b]` with the covariant matrices of the full-mesh kpoints
`ikfs` from their IBZ values `O_ibz`: ``O(g_0 k_i) = Γ(g_0) ⊗
𝒦[𝓛_{g_0}(k_i)† O(k_i) 𝓛_{g_0}(k_i)]`` with the table operation `g_0` of each
star member.
"""
function _fill_from_ibz!(values, O_ibz, symmetry::WannierSymmetry, component_reps, sc::SymmetryConstraint, ikfs)
    (; kpoints_fbz, ibz2fbz, fbz2ibz) = sc.kpoint_stars
    fill!(values, 0)
    for (b, ikf) in enumerate(ikfs)
        iki, ig = fbz2ibz[ikf]
        L = droptol!(sparse(_expansion_matrix(symmetry, ig, kpoints_fbz[ibz2fbz[iki]])), 1.0e-12)
        Γ = component_reps[ig]
        trev = symmetry.symops[ig].time_reversal
        for α in axes(O_ibz, 3)
            M = L' * view(O_ibz, :, :, α, iki) * L
            trev && (M = conj.(M))
            for β in axes(values, 3)
                iszero(Γ[β, α]) || (view(values, :, :, β, b) .+= Γ[β, α] .* M)
            end
        end
    end
    return values
end

function _shift_diagonal!(X::AbstractArray{<:Complex, 3}, shift::AbstractVector, sign::Integer)
    for n in eachindex(shift), α in axes(X, 3)
        X[n, n, α] += sign * shift[n][α]
    end
    return X
end

"""
The data of the IBZ construction shared by all operators: the IBZ
Wannier-gauge overlaps `Mt` and the Wannier centers of the gauge, from the
IBZ-factorized spread kernels.
"""
function _ibz_factorized_overlaps(sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3}; all_links::Bool = false)
    # the masks only shape the localization variables, which are not used here
    masks = size(sm.frozen_states)
    ws = IBZFactorizedWorkspace(falses(masks), sm.constraint, trues(masks))
    ws.U_ibz .= U_ibz
    # the gradient pass also forms MU_i = M_i U(ki+bi) at every IBZ link
    _factorized_diagonals!(all_links, sm.overlaps, sm.constraint, ws)
    return ws
end

"""
Fill `values[:, :, α, ib]` with the centered Hamiltonian-position matrices
``i Σ_b w_b b_α \\widetilde{(EM)}^{(kf,bf)} - H(kf) τ`` at the kpoints `ikfs`,
where ``\\widetilde{(EM)} = U† E M U`` reconstructs from its IBZ values
`HMt` like M̃ (E commutes with the little-group matrices) and the column
centers `τ` make the law a homogeneous polar vector, as in
`_center_hamiltonian_position`.
"""
function _fill_hamiltonian_position!(values, HMt, Ht, centers, sc::SymmetryConstraint, ikfs)
    (; fbz2ibz, trev) = sc.kpoint_stars
    (; ibi_of, phase) = sc.neighbor_stars
    (; Lmat) = sc.kpoint_star_reps
    (; Rmat) = sc.neighbor_star_reps
    bvecs, wb = sc.neighbor_stars.kstencil.bvectors, sc.neighbor_stars.kstencil.bweights
    for (ib, ikf) in enumerate(ikfs)
        iki = first(fbz2ibz[ikf])
        L = Lmat[ikf]
        X = view(values, :, :, :, ib)
        fill!(X, 0)
        for ibf in axes(ibi_of, 1)
            M = L' * view(HMt, :, :, ibi_of[ibf, ikf], iki) * Rmat[ibf, ikf]
            trev[ikf] && (M = conj.(M))
            M .*= phase[ibf, ikf]
            for α in 1:3
                view(X, :, :, α) .+= (im * wb[ibf] * bvecs[ibf][α]) .* M
            end
        end
        H = L' * view(Ht, :, :, iki) * L
        trev[ikf] && (H = conj.(H))
        for α in 1:3, n in axes(H, 2), m in axes(H, 1)
            X[m, n, α] -= H[m, n] * centers[n][α]
        end
    end
    return values
end

"""Fill `values[:, :, 1, ib]` with H(kf) = 𝒦_f[𝓛† H̃(ki) 𝓛] for the kpoints `ikfs`."""
function _fill_hamiltonian!(values, Ht, sc::SymmetryConstraint, ikfs)
    (; fbz2ibz, trev) = sc.kpoint_stars
    (; Lmat) = sc.kpoint_star_reps
    for (ib, ikf) in enumerate(ikfs)
        iki = first(fbz2ibz[ikf])
        L = Lmat[ikf]
        H = L' * view(Ht, :, :, iki) * L
        view(values, :, :, 1, ib) .= trev[ikf] ? conj.(H) : H
    end
    return values
end

"""
Fill `values[:, :, α, ib]` with the Berry connection of SM Eq. (posW) at the
kpoints `ikfs`, from the reconstructed M̃^{(kf,bf)} = phase · 𝒦_f[𝓛† M̃_i 𝓡]
and the options of `connection`, as `_berry_connection_kspace` does on a full
mesh.
"""
function _fill_berry_connection!(values, Mt, sc::SymmetryConstraint, connection::BerryConnection, ikfs)
    (; fbz2ibz, trev) = sc.kpoint_stars
    (; ibi_of, phase) = sc.neighbor_stars
    (; Lmat) = sc.kpoint_star_reps
    (; Rmat) = sc.neighbor_star_reps
    bvecs, wb = sc.neighbor_stars.kstencil.bvectors, sc.neighbor_stars.kstencil.bweights
    for (ib, ikf) in enumerate(ikfs)
        iki = first(fbz2ibz[ikf])
        L = Lmat[ikf]
        A = view(values, :, :, :, ib)
        fill!(A, 0)
        for ibf in axes(ibi_of, 1)
            M = L' * view(Mt, :, :, ibi_of[ibf, ikf], iki) * Rmat[ibf, ikf]
            trev[ikf] && (M = conj.(M))
            M .*= phase[ibf, ikf]
            N = im * (M - I)
            connection.imlog_diag && (N[diagind(N)] .= -imaglog.(diag(M)))
            for α in 1:3
                view(A, :, :, α) .+= (wb[ibf] * bvecs[ibf][α]) .* N
            end
        end
        if connection.force_hermiticity
            for α in 1:3
                Aα = view(A, :, :, α)
                Aα .= (Aα .+ Aα') ./ 2
            end
        end
    end
    return values
end

"""
Fill `values` with a full-mesh Bloch operator rotated by the gauge
U(kf) = 𝒦_f[U(ki) 𝓛], at the kpoints `ikfs`.
"""
function _fill_bloch_operator!(
        values, operator::BlochOperator, U_ibz::AbstractArray{<:Complex, 3}, sc::SymmetryConstraint, ikfs,
    )
    (; fbz2ibz, trev) = sc.kpoint_stars
    (; Lmat) = sc.kpoint_star_reps
    O = operator.values
    for (ib, ikf) in enumerate(ikfs)
        iki = first(fbz2ibz[ikf])
        U = view(U_ibz, :, :, iki) * Lmat[ikf]
        trev[ikf] && (U = conj.(U))
        for α in axes(values, 3)
            Ok = ndims(O) == 2 ? Diagonal(view(O, :, ikf)) :
                view(reshape(O, size(O, 1), size(O, 2), :, size(O, ndims(O))), :, :, α, ikf)
            rotated = U' * Ok * U
            view(values, :, :, α, ib) .= operator.hermitian ? Hermitian(rotated) : rotated
        end
    end
    return values
end

_unsupported_ibz_operator(name::Symbol, operator) = throw(
    ArgumentError(
        "operator :$name ($(nameof(typeof(operator)))) is not supported by " *
            "IBZConstruction; use construction = FBZConstruction()",
    ),
)

_ibz_operator_values(
    name::Symbol, operator, sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3}, ws::IBZFactorizedWorkspace,
) = _unsupported_ibz_operator(name, operator)

"""
    reconstruct_bloch_operator(operator_ibz, sm::SymmetricModel)
    reconstruct_bloch_operator(operator_ibz, sc::SymmetryConstraint, lattice)

Reconstruct a Bloch operator from the IBZ kpoints on the full mesh, in the band
gauge of the reconstructed states ``\\hat g_0 \\psi_{k_i}`` of
[`Model(sm)`](@ref) (the gauge of [`reconstruct_overlaps`](@ref)):
```math
O(g_0 k_i) = Γ(g_0) ⊗ 𝒦_f[O(k_i)],
```
with no band rotation (SM Lemma Oband in band space). ``Γ(g_0)`` is the tensor
representation of the operator law with its time-reversal parity folded in for
an antiunitary ``g_0``, and ``𝒦_f`` the complex conjugation of an antiunitary
``g_0``. For the spin, an axial vector odd under time reversal, this reads
``S_a(g_0 k_i) = \\det(R) \\sum_b R_{ab} S_b(k_i)`` and
``S_a(g_0 k_i) = -\\det(R) \\sum_b R_{ab} \\overline{S_b(k_i)}`` for
an antiunitary ``g_0``, with ``R`` the Cartesian rotation of ``g_0``.

`operator_ibz` has the layout of a [`BlochOperator`](@ref) with the IBZ
kpoints of the constraint (the order of the `.ieig`, `.iamn` and `.immn`
files) on its last axis. Its matrices must come from the same DFT run as the
IBZ files: `pw2wannier90.x` with `irr_bz = .true.` and `write_spn = .true.`
writes the spin matrices to `prefix.ispn`, in the format of `prefix.spn`:
```julia
spin = reconstruct_bloch_operator(BlochOperator(read_spn("prefix.ispn")), sm)
tb = TightBindingModel(sm, U_ibz; operators = (; spin))
```
"""
function reconstruct_bloch_operator(
        operator::BlochOperator, sc::SymmetryConstraint, lattice::AbstractMatrix,
    )
    (; fbz2ibz, trev) = sc.kpoint_stars
    O = operator.values
    n_kpts_ibz = n_kpoints(sc)
    size(O, ndims(O)) == n_kpts_ibz || throw(
        DimensionMismatch(
            "operator has $(size(O, ndims(O))) kpoints; expected the $n_kpts_ibz IBZ kpoints",
        ),
    )
    component_reps = _component_reps(operator.law, sc.wannier_symmetry, lattice)
    if ndims(O) == 2  # band-diagonal scalar: Γ is the time-reversal parity
        values = similar(O, size(O, 1), length(fbz2ibz))
        for (ikf, (iki, ig)) in enumerate(fbz2ibz)
            x = view(O, :, iki)
            view(values, :, ikf) .= only(component_reps[ig]) .* (trev[ikf] ? conj.(x) : x)
        end
        return BlochOperator(values, operator.law, operator.hermitian)
    end
    n_bands = size(O, 1)
    X = reshape(O, n_bands, n_bands, :, n_kpts_ibz)
    Y = similar(X, n_bands, n_bands, size(X, 3), length(fbz2ibz))
    for (ikf, (iki, ig)) in enumerate(fbz2ibz)
        Γ = component_reps[ig]
        for β in axes(Y, 3)
            Yβ = fill!(view(Y, :, :, β, ikf), 0)
            for α in axes(X, 3)
                iszero(Γ[β, α]) || (Yβ .+= Γ[β, α] .* view(X, :, :, α, iki))
            end
            trev[ikf] && (Yβ .= conj.(Yβ))
        end
    end
    values = reshape(Y, size(O)[1:(end - 1)]..., length(fbz2ibz))
    return BlochOperator(values, operator.law, operator.hermitian)
end

reconstruct_bloch_operator(operator::BlochOperator, sm::SymmetricModel) =
    reconstruct_bloch_operator(operator, sm.constraint, real_lattice(sm))

"""
Check that a full-mesh Bloch operator is given in the band gauge of the
reconstructed states ``\\hat g_0 \\psi_{k_i}``: every star member must equal the
[`reconstruct_bloch_operator`](@ref) of the IBZ values. Matrices from an
independent DFT run (a `.spn` file of a separate nscf calculation) carry that
run's phases and degenerate-subspace rotations and fail this at the first star
member.
"""
function _check_reconstructed_gauge(name::Symbol, operator::BlochOperator, sm::SymmetricModel; rtol::Real = 1.0e-6)
    O = operator.values
    ndims(O) == 2 && return nothing  # a diagonal scalar operator is gauge invariant
    ibz2fbz = sm.constraint.kpoint_stars.ibz2fbz
    O_ibz = BlochOperator(O[ntuple(_ -> Colon(), ndims(O) - 1)..., ibz2fbz], operator.law, operator.hermitian)
    n_bands = size(O, 1)
    Ok = reshape(O, n_bands, n_bands, :, size(O, ndims(O)))
    expected = reshape(reconstruct_bloch_operator(O_ibz, sm).values, size(Ok))
    worst = 0.0
    for ikf in axes(Ok, 4), β in axes(Ok, 3)
        E = view(expected, :, :, β, ikf)
        scale = max(norm(E), eps(real(eltype(O))))
        worst = max(worst, norm(view(Ok, :, :, β, ikf) - E) / scale)
    end
    worst <= rtol || throw(
        ArgumentError(
            "operator :$name is not in the band gauge of the states reconstructed from " *
                "the irreducible wedge (relative covariance residual $worst at the star " *
                "members). Matrices of an independent DFT run, such as a `.spn` file, " *
                "carry that run's gauge and cannot be used with IBZConstruction; " *
                "reconstruct the matrices of the IBZ run (`.ispn`) with " *
                "reconstruct_bloch_operator, or use construction = FBZConstruction() " *
                "with a full-mesh model",
        ),
    )
    return nothing
end

function _ibz_operator_values(
        name::Symbol, operator::BlochOperator,
        sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3}, ws::IBZFactorizedWorkspace,
    )
    _supports_homogeneous_operator_symmetrization(operator.law) || _unsupported_ibz_operator(name, operator)
    _check_reconstructed_gauge(name, operator, sm)
    fill_values! = (values, ikfs) -> _fill_bloch_operator!(values, operator, U_ibz, sm.constraint, ikfs)
    return (; fill_values!, law = operator.law, n_comps = n_components(operator.law), center_shift = false)
end

function _ibz_operator_values(
        ::Symbol, ::HamiltonianPosition,
        sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3}, ws::IBZFactorizedWorkspace,
        Ht::AbstractArray{<:Complex, 3}, centers::AbstractVector{<:Vec3},
    )
    HMt = similar(ws.Mt)
    for iki in axes(U_ibz, 3), ibi in axes(HMt, 3)
        U = view(U_ibz, :, :, iki)
        view(HMt, :, :, ibi, iki) .= U' * (Diagonal(view(sm.eigenvalues, :, iki)) * view(ws.MU, :, :, ibi, iki))
    end
    fill_values! = (values, ikfs) -> _fill_hamiltonian_position!(values, HMt, Ht, centers, sm.constraint, ikfs)
    return (; fill_values!, law = PolarVector(time_reversal = Even()), n_comps = 3, center_shift = false, restore_hamiltonian = true)
end
_ibz_operator_values(
    name::Symbol, operator, sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3}, ws::IBZFactorizedWorkspace,
    Ht::AbstractArray{<:Complex, 3}, centers::AbstractVector{<:Vec3},
) = _ibz_operator_values(name, operator, sm, U_ibz, ws)

"""
The b-resolved k-space input of the translation-invariant connection on the
full mesh (see `_midpoint_berry_connection_kspace`), from the IBZ overlaps
`Mt` of every link reconstructed as M̃^{(kf,bf)} = phase · 𝒦_f[𝓛† M̃_i 𝓡],
with the Cartesian centers `r`.
"""
function _ibz_midpoint_berry_connection_kspace(Mt, r, sc::SymmetryConstraint)
    (; fbz2ibz, trev) = sc.kpoint_stars
    (; ibi_of, phase) = sc.neighbor_stars
    (; Lmat) = sc.kpoint_star_reps
    (; Rmat) = sc.neighbor_star_reps
    bvecs, wb = sc.neighbor_stars.kstencil.bvectors, sc.neighbor_stars.kstencil.bweights
    n_wann, n_bvecs, n_kpts = size(Mt, 1), length(bvecs), n_kpoints_fbz(sc)
    values = zeros(eltype(Mt), n_wann, n_wann, 3, n_bvecs, n_kpts)
    for ikf in 1:n_kpts
        iki = first(fbz2ibz[ikf])
        L = Lmat[ikf]
        for ibf in 1:n_bvecs
            M = L' * view(Mt, :, :, ibi_of[ibf, ikf], iki) * Rmat[ibf, ikf]
            trev[ikf] && (M = conj.(M))
            M .*= phase[ibf, ikf]
            _midpoint_link_term!(view(values, :, :, :, ibf, ikf), M, bvecs[ibf], wb[ibf], r)
        end
    end
    return values
end

"""
The Fréchet centers of the gauge in `ws` (Cartesian, Å), those of
`evaluate(sm, Frechet(), U_ibz)`: equivariant, the members of a multiplet
sharing one ([`_symmetric_frechet_centers`](@ref)), from the reconstructed
diagonals of the IBZ sweep.
"""
function _gauge_frechet_centers(sm::SymmetricModel, ws::IBZFactorizedWorkspace)
    sc = sm.constraint
    z = _zone_average_diagonals(ws)
    return _symmetric_frechet_centers(Frechet(), sc)(z, _frechet_start(Frechet(), sc.neighbor_stars.kstencil, z))
end

function _ibz_operator_values(
        name::Symbol, connection::BerryConnection,
        sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3}, ws::IBZFactorizedWorkspace,
    )
    if connection.translation_invariant
        # a lattice Fourier transform over the links at their midpoints: the
        # phase e^{-ib·R/2} belongs to the selected R-vector, not to its class
        # of the kgrid, so the transform stays b-resolved and skips the group
        # average and the orbit expansion, as in `TightBindingModel(::Model)`
        # references: the Fréchet centers of the gauge, equivariant, one per
        # multiplet
        sc = sm.constraint
        ks = sc.neighbor_stars.kstencil
        r = _gauge_frechet_centers(sm, ws)
        coefficients = function (selection)
            values = _ibz_midpoint_berry_connection_kspace(ws.Mt, r, sc)
            phase = _quotient_fourier_phase(sc.kpoint_stars.kpoints_fbz, _quotient_vectors(selection), eltype(values))
            selected = _apply_Rspace_selection(selection, _quotient_fourier_coefficients(values, phase))
            return _midpoint_phase_sum(selected, _representative_vectors(selection), ks.bvectors, real_lattice(sm), r)
        end
        return (; coefficients, law = PolarVector(time_reversal = Even()), n_comps = 3)
    end
    fill_values! = (values, ikfs) -> _fill_berry_connection!(values, ws.Mt, sm.constraint, connection, ikfs)
    return (; fill_values!, law = PolarVector(time_reversal = Even()), n_comps = 3, center_shift = true)
end

function _ibz_factorized_tightbinding_model(
        sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3},
        Rspace_scheme::RSpaceScheme, centers::Symbol, atol::Real, operators::NamedTuple,
        Rspace_storage::RSpaceStorage = FullRspace(),
    )
    sc = sm.constraint
    haskey(operators, :hamiltonian) &&
        throw(ArgumentError(":hamiltonian is constructed from the eigenvalues"))
    n_bands, n_kpts_fbz = size(sm.eigenvalues, 1), n_kpoints_fbz(sc)
    for (name, operator) in pairs(operators)
        operator isa BlochOperator && _validate_operator_input(name, operator, n_bands, n_kpts_fbz)
    end

    lattice = real_lattice(sm)
    ws = _ibz_factorized_overlaps(sm, U_ibz; all_links = any(op -> op isa HamiltonianPosition, values(operators)))
    symmetry = sc.wannier_symmetry
    if centers === :gauge
        fractional = [inv(lattice) * r for r in _gauge_frechet_centers(sm, ws)]
        symmetry = WannierSymmetry(symmetry.symops, symmetry.orbital_reps, fractional; symmetry.spinors, atol)
    elseif centers !== :target
        throw(ArgumentError("centers must be :gauge or :target, got :$centers"))
    end
    cartesian_centers = [lattice * c for c in symmetry.centers]

    T = eltype(U_ibz)
    Ht = similar(U_ibz, size(U_ibz, 2), size(U_ibz, 2), size(U_ibz, 3))
    for iki in axes(U_ibz, 3)
        U = view(U_ibz, :, :, iki)
        view(Ht, :, :, iki) .= Hermitian(U' * Diagonal(view(sm.eigenvalues, :, iki)) * U)
    end
    hamiltonian = (;
        fill_values! = (values, ikfs) -> _fill_hamiltonian!(values, Ht, sc, ikfs),
        law = Scalar(time_reversal = Even()), n_comps = 1, center_shift = false,
    )
    operator_recipes = map(name -> _ibz_operator_values(name, operators[name], sm, U_ibz, ws, Ht, cartesian_centers), keys(operators))
    recipes = merge((; hamiltonian), NamedTuple{keys(operators)}(operator_recipes))
    descriptions = merge(
        (; hamiltonian = (; law = Scalar(time_reversal = Even()), hermitian = true)),
        map(_operator_description, operators),
    )

    N = kgrid(sm)
    kpoints_fbz = sc.kpoint_stars.kpoints_fbz
    orbits_of = Dict(
        hermitian => _coefficient_orbits(symmetry, N; hermitian)
            for hermitian in unique(d.hermitian for d in values(descriptions))
    )
    # irreducible storage of a minimum-distance realization whose blocks share
    # one center each is built from the orbit representatives directly,
    # without the class-level, selected or dense coefficients
    # operators transformed outside the orbits, made covariant by the projection
    # of `symmetrize` at the end
    projected = any(recipe -> haskey(recipe, :coefficients), operator_recipes)
    direct = Rspace_storage isa IrreducibleRspace && Rspace_scheme isa MinimumDistance && !projected &&
        !isnothing(_block_centers(symmetry, first(values(orbits_of)).blocks))
    selection = direct ? nothing : _Rspace_selection(lattice, N, symmetry.centers, Rspace_scheme)
    quotient_classes = direct ? Int[] : [_class_index(_reduce_class(R, N), N) for R in _quotient_vectors(selection)]
    # the class-level Hamiltonian, which restores the centering of the
    # Hamiltonian-position matrices; the Hamiltonian comes first in `recipes`
    hamiltonian_classes = Ref{Any}(nothing)
    selected_coefficients = map(values(recipes), values(descriptions)) do recipe, description
        haskey(recipe, :coefficients) && return recipe.coefficients(selection)
        orbits = orbits_of[description.hermitian]
        component_reps = _component_reps(recipe.law, symmetry, lattice)
        # the sampled matrices made exactly covariant, kept at the IBZ points
        # and streamed to the transform by star conjugation. The Berry
        # connection stays centered through the average, the transform and
        # the orbit expansion, which all use its homogeneous polar-vector law:
        # the centers are a constant diagonal at every kpoint, its R = 0 term,
        # and are restored on the class of R = 0 at the end
        O_ibz = _ibz_group_average(
            recipe.fill_values!, symmetry, component_reps, sc, N, recipe.n_comps, T;
            description.hermitian, center_shift = recipe.center_shift ? cartesian_centers : nothing,
        )
        representatives = _orbit_representative_blocks(
            (values, ikfs) -> _fill_from_ibz!(values, O_ibz, symmetry, component_reps, sc, ikfs),
            orbits, component_reps, kpoints_fbz, recipe.n_comps, T,
        )
        if direct
            # irreducible storage straight from the representatives
            get(recipe, :restore_hamiltonian, false) && throw(
                ArgumentError("irreducible R storage does not support the $(_law_label(description.law)) law"),
            )
            return (representatives, recipe, description, component_reps)
        end
        C = _expand_orbits(representatives, orbits, component_reps)
        origin = _class_index(Vec3{Int}(0, 0, 0), N)
        recipe.center_shift && _shift_diagonal!(view(C, :, :, :, origin), cartesian_centers, 1)
        isnothing(hamiltonian_classes[]) && (hamiltonian_classes[] = C)
        if get(recipe, :restore_hamiltonian, false)
            CH = hamiltonian_classes[]
            for ic in axes(C, 4), α in 1:3, n in axes(C, 2), m in axes(C, 1)
                C[m, n, α, ic] += CH[m, n, 1, ic] * cartesian_centers[n][α]
            end
        end
        quotient = reshape(
            C[:, :, :, quotient_classes],
            size(C, 1), size(C, 2), component_size(description.law)..., length(quotient_classes),
        )
        _apply_Rspace_selection(selection, quotient)
    end
    direct && return _direct_irreducible_tightbinding_model(
        sm.crystal, symmetry, orbits_of, selected_coefficients, descriptions, lattice,
        cartesian_centers, Rspace_scheme, Rspace_storage,
    )
    domain, operator_tuple = _pack_wannier_operators(
        lattice, _representative_vectors(selection), descriptions, selected_coefficients,
    )
    Rspace_scheme isa MinimumDistance && !projected && return _with_storage(
        TightBindingModel(sm.crystal, symmetry.centers, domain, operator_tuple, symmetry), Rspace_storage,
    )
    tb = TightBindingModel(sm.crystal, symmetry.centers, domain, operator_tuple, nothing)
    return _with_storage(symmetrize(tb, symmetry), Rspace_storage)
end
