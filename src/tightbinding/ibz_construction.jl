export SymmetricConstruction, FBZConstruction, IBZConstruction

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
#      action. It acts at roundoff on the Hamiltonian of a covariant gauge and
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
# where the selection does not keep the orbits closed (`WignerSeitz`).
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
Class-level coefficients `n_wann × n_wann × n_comps × n_classes` of one
operator from its exactly covariant sampled matrices, which
`fill_values!(values, ikfs)` writes: the transform onto the classes of the
orbit representatives only, the stabilizer average of each representative
block and the orbit expansion.
"""
function _orbit_constructed_coefficients(
        fill_values!::Function, orbits::_CoefficientOrbits, component_reps, kpoints,
        n_comps::Integer, ::Type{T},
    ) where {T <: Complex}
    N = orbits.space.kgrid
    n_wann = length(orbits.blocks.block)
    classes = unique(last.(orbits.representatives))
    Q = _class_fourier_coefficients(fill_values!, kpoints, classes, N, n_wann, n_comps, T)
    position_of = Dict(ic => k for (k, ic) in enumerate(classes))
    representatives = map(orbits.representatives, orbits.stabilizers) do (i, j, ic), stabilizer
        X = view(Q, orbits.blocks.orbitals[i], orbits.blocks.orbitals[j], :, position_of[ic])
        _stabilizer_average(X, orbits, component_reps, (i, j, ic), stabilizer)
    end
    return _expand_orbits(representatives, orbits, component_reps)
end

"""
Group average on the mesh of the sampled Wannier-gauge matrices `O`,
`n_wann × n_wann × n_comps × n_kpts` at the full-mesh `kpoints` of the kgrid
`N` (SM Eq. (Osym) at the input momenta):
``O(gk) ← |G|^{-1} Σ_g Γ(g) ⊗ 𝒦_g[𝓛_g(k)† O(k) 𝓛_g(k)]``, followed by the
Hermitian part for a `hermitian` operator. `Γ` = `component_reps`, which
carry the time-reversal parity. The Fourier transform of the result equals
the R-space symmetry projection of the transform of `O`.
"""
function _mesh_group_average(
        O::AbstractArray{<:Complex, 4}, symmetry::WannierSymmetry, component_reps,
        kpoints::AbstractVector, N; hermitian::Bool,
    )
    symops = symmetry.symops
    actions = _mesh_actions(N, symops)
    key(n) = Tuple(mod.(n, N))
    index = Dict(key(round.(Int, k .* N)) => ik for (ik, k) in enumerate(kpoints))
    Y = zero(O)
    weight = inv(length(symops))
    for (ik, k) in enumerate(kpoints)
        n = round.(Int, k .* N)
        for (ig, op) in enumerate(symops)
            jk = index[key(actions[ig] * n)]
            L = droptol!(sparse(_expansion_matrix(symmetry, ig, k)), 1.0e-12)
            Γ = component_reps[ig]
            for α in axes(O, 3)
                M = L' * view(O, :, :, α, ik) * L
                op.time_reversal && (M = conj.(M))
                for β in axes(O, 3)
                    iszero(Γ[β, α]) && continue
                    view(Y, :, :, β, jk) .+= (weight * Γ[β, α]) .* M
                end
            end
        end
    end
    if hermitian
        for ik in axes(Y, 4), α in axes(Y, 3)
            Yα = view(Y, :, :, α, ik)
            Yα .= (Yα .+ Yα') ./ 2
        end
    end
    return Y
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
function _ibz_factorized_overlaps(sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3})
    # the masks only shape the localization variables, which are not used here
    masks = size(sm.frozen_states)
    ws = IBZFactorizedWorkspace(falses(masks), sm.constraint, trues(masks))
    ws.U_ibz .= U_ibz
    _factorized_diagonals!(false, sm.overlaps, sm.constraint, ws)
    return ws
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
function _fill_bloch_operator!(values, operator::BlochOperator, U_ibz, sc::SymmetryConstraint, ikfs)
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

_ibz_operator_values(name::Symbol, operator, sm, U_ibz, ws) = _unsupported_ibz_operator(name, operator)

function _ibz_operator_values(name::Symbol, operator::BlochOperator, sm, U_ibz, ws)
    _supports_homogeneous_symmetry_closure(operator.law) || _unsupported_ibz_operator(name, operator)
    fill_values! = (values, ikfs) -> _fill_bloch_operator!(values, operator, U_ibz, sm.constraint, ikfs)
    return (; fill_values!, law = operator.law, n_comps = n_components(operator.law), center_shift = false)
end

function _ibz_operator_values(::Symbol, connection::BerryConnection, sm, U_ibz, ws)
    fill_values! = (values, ikfs) -> _fill_berry_connection!(values, ws.Mt, sm.constraint, connection, ikfs)
    return (; fill_values!, law = PolarVector(time_reversal = Even()), n_comps = 3, center_shift = true)
end

function _ibz_factorized_tightbinding_model(
        sm::SymmetricModel, U_ibz::AbstractArray{<:Complex, 3},
        Rspace_scheme::RSpaceScheme, centers::Symbol, atol::Real, operators::NamedTuple,
    )
    sc = sm.constraint
    haskey(operators, :hamiltonian) &&
        throw(ArgumentError(":hamiltonian is constructed from the eigenvalues"))
    n_bands, n_kpts_fbz = size(sm.eigenvalues, 1), n_kpoints_fbz(sc)
    for (name, operator) in pairs(operators)
        operator isa BlochOperator && _validate_operator_input(name, operator, n_bands, n_kpts_fbz)
    end

    lattice = real_lattice(sm)
    ws = _ibz_factorized_overlaps(sm, U_ibz)
    symmetry = sc.wannier_symmetry
    if centers === :gauge
        fractional = [inv(lattice) * r for r in ws.r]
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
    operator_recipes = map(name -> _ibz_operator_values(name, operators[name], sm, U_ibz, ws), keys(operators))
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
    selection = _Rspace_selection(lattice, N, symmetry.centers, Rspace_scheme)
    quotient_classes = [_class_index(_reduce_class(R, N), N) for R in _quotient_vectors(selection)]
    selected_coefficients = map(values(recipes), values(descriptions)) do recipe, description
        orbits = orbits_of[description.hermitian]
        component_reps = _component_reps(recipe.law, symmetry, lattice)
        # the sampled matrices on the full mesh, made exactly covariant. The
        # Berry connection stays centered through the average, the transform
        # and the orbit expansion, which all use its homogeneous polar-vector
        # law: the centers are a constant diagonal at every kpoint, its R = 0
        # term, and are restored on the class of R = 0 at the end
        O = Array{T}(undef, n_wannier(symmetry), n_wannier(symmetry), recipe.n_comps, length(kpoints_fbz))
        recipe.fill_values!(O, eachindex(kpoints_fbz))
        recipe.center_shift && foreach(ik -> _shift_diagonal!(view(O, :, :, :, ik), cartesian_centers, -1), axes(O, 4))
        O = _mesh_group_average(O, symmetry, component_reps, kpoints_fbz, N; description.hermitian)
        C = _orbit_constructed_coefficients(
            (values, ikfs) -> (values .= view(O, :, :, :, ikfs)), orbits, component_reps,
            kpoints_fbz, recipe.n_comps, T,
        )
        origin = _class_index(Vec3{Int}(0, 0, 0), N)
        recipe.center_shift && _shift_diagonal!(view(C, :, :, :, origin), cartesian_centers, 1)
        quotient = reshape(
            C[:, :, :, quotient_classes],
            size(C, 1), size(C, 2), component_size(description.law)..., length(quotient_classes),
        )
        _apply_Rspace_selection(selection, quotient)
    end
    domain, operator_tuple = _pack_wannier_operators(
        lattice, _representative_vectors(selection), descriptions, selected_coefficients,
    )
    Rspace_scheme isa MinimumDistance &&
        return TightBindingModel(sm.crystal, symmetry.centers, domain, operator_tuple, symmetry)
    tb = TightBindingModel(sm.crystal, symmetry.centers, domain, operator_tuple, nothing)
    return symmetrize(tb, symmetry)
end
