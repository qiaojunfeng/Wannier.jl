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
#   2. the quotient coefficients (SM Eq. quotient_coefficient) at the classes
#      of the orbit representatives only, when the sampled matrices are
#      exactly covariant (the Hamiltonian of a gauge covariant to machine
#      precision, such as a Schur gauge); at every class otherwise (a gauge
#      covariant only to an optimizer tolerance, the finite-difference Berry
#      connection, full-mesh Bloch operator inputs). Keeping only the
#      representatives of near-covariant data errs at first order in the
#      covariance residual, where the orbit average errs at second order on
#      the mesh eigenvalues;
#   3. the stabilizer average of each representative block, preceded by the
#      orbit average in the second case, and the expansion to every class
#      (SM Eq. hopping_orbit_map);
#   4. the R-space selection of the kgrid (`MinimumDistance` or
#      `WignerSeitz`), as for a `Model`.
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
expanding the orbits afterwards. Sampled matrices that are not exactly
covariant—those of a gauge covariant only to an optimizer tolerance, the
finite-difference Berry connection, full-mesh Bloch operators—are
transformed onto every coefficient and projected orbit by orbit instead,
which keeps the IBZ saving of the band-space rotations. Either way it equals
[`FBZConstruction`](@ref), and the coefficients are symmetric by
construction.
"""
struct IBZConstruction <: SymmetricConstruction end

const _IBZ_CONSTRUCTION_BATCH = 256

# covariance residual of the IBZ gauge below which its Hamiltonian is treated
# as exactly covariant and transformed onto the orbit representatives only
const _EXACT_COVARIANCE_ATOL = 1.0e-10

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
operator. For exactly `covariant` sampled matrices: the transform onto the
representative classes only, the stabilizer average and the orbit expansion.
Otherwise, such as for a gauge covariant only to an optimizer tolerance or
the finite-difference Berry connection, which need not be exactly covariant:
the transform onto every class and the orbit projection, which equals the
R-space projector.
`center_shift`, when given, is subtracted on the diagonal of the class of
R = 0 before and added back after, which makes the Berry connection a
homogeneous polar vector (SM Sec. positionSM).
"""
function _orbit_assembled_coefficients(
        fill_values!::Function, orbits::_CoefficientOrbits, component_reps, kpoints,
        n_comps::Integer, ::Type{T}; covariant::Bool, center_shift = nothing,
    ) where {T <: Complex}
    N = orbits.kgrid
    n_wann = length(orbits.blocks.block)
    classes = covariant ? unique(last.(orbits.representatives)) : collect(1:n_classes(orbits))
    Q = _class_fourier_coefficients(fill_values!, kpoints, classes, N, n_wann, n_comps, T)
    origin = _class_index(Vec3{Int}(0, 0, 0), N)
    position_of = Dict(ic => k for (k, ic) in enumerate(classes))
    if !isnothing(center_shift)
        k = get(position_of, origin, 0)
        k == 0 || _shift_diagonal!(view(Q, :, :, :, k), center_shift, -1)
    end
    representatives = if covariant
        map(orbits.representatives, orbits.stabilizers) do (i, j, ic), stabilizer
            X = view(Q, orbits.blocks.orbitals[i], orbits.blocks.orbitals[j], :, position_of[ic])
            _stabilizer_average(X, orbits, component_reps, (i, j, ic), stabilizer)
        end
    else
        _projected_representative_coefficients(Q, orbits, component_reps)
    end
    C = _expand_orbits(representatives, orbits, component_reps)
    isnothing(center_shift) || _shift_diagonal!(view(C, :, :, :, origin), center_shift, 1)
    return C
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
    return (; fill_values!, law = operator.law, n_comps = n_components(operator.law), covariant = false, center_shift = false)
end

function _ibz_operator_values(::Symbol, connection::BerryConnection, sm, U_ibz, ws)
    fill_values! = (values, ikfs) -> _fill_berry_connection!(values, ws.Mt, sm.constraint, connection, ikfs)
    return (; fill_values!, law = PolarVector(time_reversal = Even()), n_comps = 3, covariant = false, center_shift = true)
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
    exact = covariance_residual(U_ibz, sc) < _EXACT_COVARIANCE_ATOL
    Ht = similar(U_ibz, size(U_ibz, 2), size(U_ibz, 2), size(U_ibz, 3))
    for iki in axes(U_ibz, 3)
        U = view(U_ibz, :, :, iki)
        view(Ht, :, :, iki) .= Hermitian(U' * Diagonal(view(sm.eigenvalues, :, iki)) * U)
    end
    hamiltonian = (;
        fill_values! = (values, ikfs) -> _fill_hamiltonian!(values, Ht, sc, ikfs),
        law = Scalar(time_reversal = Even()), n_comps = 1, covariant = exact, center_shift = false,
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
        C = _orbit_assembled_coefficients(
            recipe.fill_values!, orbits, component_reps, kpoints_fbz, recipe.n_comps, T;
            recipe.covariant, center_shift = recipe.center_shift ? cartesian_centers : nothing,
        )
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
