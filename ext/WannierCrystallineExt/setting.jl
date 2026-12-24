# Standard setting of a crystal: spglib standardization in the BCS setting
# (origin choice 2), checked against the Crystalline operations, then made
# unique up to the Euclidean normalizer by putting the atoms on the lowest
# Wyckoff letters.

_isint(x; atol = 1.0e-6) = all(abs.(x .- round.(x)) .< atol)

_compose((W1, w1), (W2, w2)) = (W1 * W2, W1 * w2 + w1)
_inverse((W, w)) = (inv(W), -(inv(W) * w))
_seitz(g::SymOperation) = (M3(rotation(g)), V3(translation(g)))

# {W|v} of the input setting -> standard setting, and back (exact)
_to_std(P, p, (W, v)) = _compose(_compose((P, p), (W, v)), _inverse((P, p)))
_to_user(P, p, (W, w)) = _compose(_compose(_inverse((P, p)), (W, w)), (P, p))

_spacegroup(sgnum) = Crystalline.spacegroup(sgnum, Val(3))

"""
The operations of `sg` in the input setting, one per coset of the user's
(primitive) lattice, as integer rotations and translations in [0, 1).
Throws when an operation is not integral in the user basis: the user's cell
is then a supercell whose lattice that operation does not preserve.
"""
function _user_operations(sg, P, p)
    ops = Tuple{SMatrix{3, 3, Int, 9}, V3}[]
    for g in sg
        W, v = _to_user(P, p, _seitz(g))
        _isint(W; atol = 1.0e-8) || throw(
            ArgumentError(
                "operation $(Crystalline.seitz(g)) of the space group does not preserve the lattice " *
                    "of the user's cell, a supercell of the crystal; symmetry operations in the " *
                    "user's basis need a primitive cell"
            ),
        )
        Wi = SMatrix{3, 3, Int, 9}(round.(Int, W))
        vr = V3(mod.(v .+ 1.0e-10, 1) .- 1.0e-10)
        any(o -> o[1] == Wi && _isint(o[2] - vr), ops) || push!(ops, (Wi, vr))
    end
    return ops
end

"""
Check that the standard setting `x_std = P x + p` describes the crystal of
the user's atoms `xs`: the standard lattice vectors are translations of the
crystal, and every operation of `sg` maps the atoms of the conventional cell
onto atoms of the same label. Both in bases that every user cell admits,
supercells included.
"""
function _check_setting(sg, P, p, xs, labels; atol)
    identity = SMatrix{3, 3, Int, 9}(I)
    _check_atoms([(identity, P \ e) for e in eachcol(SMatrix{3, 3, Float64, 9}(I))], xs, labels; atol)
    positions, labels_std = Wannier._conventional_atoms(P, p, xs, labels; atol)
    return _check_atoms(_seitz.(sg), positions, labels_std; atol)
end

"""The number of primitive cells of the crystal in the user's cell, from the centering of `sg`."""
function _n_primitive_cells(sg, P)
    n_centering = Dict('P' => 1, 'A' => 2, 'B' => 2, 'C' => 2, 'I' => 2, 'R' => 3, 'F' => 4)[Crystalline.centering(sg)]
    return round(Int, n_centering / abs(det(P)))
end

function _check_atoms(ops, positions, labels; atol)
    for (W, v) in ops, (i, x) in enumerate(positions)
        image = W * x + v
        any(j -> labels[j] == labels[i] && _isint(image - positions[j]; atol), eachindex(positions)) ||
            error("symmetry operation (W = $W, v = $v) maps atom $i onto no atom with the same label: the standard setting does not describe the crystal")
    end
    return nothing
end

# Tolerance on fractional positions for a spglib tolerance `symprec`, a
# safety margin rather than a bound. spglib accepts each atom within
# `symprec` (Cartesian, Å) of its symmetric position, so a symmetry residual
# `W x + v − x′` sums the noise of several coordinates (integer rows of `W`,
# plus the noisy target `x′`): a few `symprec`, hence the factor 10. Reading
# that Cartesian tolerance as a fractional one is already looser than spglib
# for any cell edge above 1 Å. The floor admits five-decimal `.nnkp` centers,
# whose rounding (5e-6 per coordinate) grows to ~1.5e-5 through `P`.
_position_atol(symprec) = max(1.0e-4, 10 * symprec)

# Wyckoff position of the standard-setting point `x`: the lowest letter whose
# orbit contains it (a point on a special position also lies on the more
# general ones with free parameters).
function _wyckoff_position(sg, wps, orbits, x; atol)
    stabilizer = count(g -> _isint(M3(rotation(g)) * x + V3(translation(g)) - x; atol), sg)
    mult = length(sg) ÷ stabilizer
    for (wp, orb) in zip(Iterators.reverse(wps), Iterators.reverse(orbits))
        multiplicity(wp) == mult || continue
        any(r -> _on_orbit_member(r, x; atol), orb) && return wp
    end
    return error("no Wyckoff position of space group $(Crystalline.num(sg)) contains $x")
end

function _on_orbit_member(r, x; atol)
    c, F = V3(parent(r).cnst), M3(parent(r).free)
    δ = x - c
    iszero(F) && return _isint(δ; atol)
    # x = c + F α + n for some real α and integer n: the part of x − c − n
    # outside the span of the free directions must vanish
    Π = M3(I - F * pinv(Matrix(F)))
    return any(n -> norm(Π * (δ - V3(n))) < atol, Iterators.product(-2:2, -2:2, -2:2))
end

_wyckoff_label(wp) = string(multiplicity(wp), wp.letter)

"""
Euclidean normalizer of `sg` in the standard setting, as `(Q, q)` pairs with
`{Q|q} sg {Q|q}⁻¹ = sg`, one `Q` per coset of the point group of `sg` and `q`
on a 1/24 grid modulo the centering translations (continuous normalizers of
polar groups are sampled on that grid). `metric` is the metric tensor of the
conventional lattice; only isometries count.
"""
function _normalizer(sg, metric)
    rots = unique(M3(rotation(g)) for g in sg)
    translations = Dict(W => [V3(translation(g)) for g in sg if M3(rotation(g)) == W] for W in rots)
    centering = translations[M3(I)]
    Qs = M3[]
    candidates = vec([M3(reshape(collect(entries), 3, 3)) for entries in Iterators.product(ntuple(_ -> (-1, 0, 1), 9)...)])
    sort!(candidates; by = Q -> (Q != I, det(Q) < 0))
    for Q in candidates
        abs(det(Q)) == 1 || continue
        isapprox(Q' * metric * Q, metric; rtol = 1.0e-3) || continue
        all(W -> any(W′ -> isapprox(Q * W * inv(Q), W′; atol = 1.0e-8), rots), rots) || continue
        # one representative per coset W·Q of the point group
        any(Q′ -> any(W -> isapprox(W * Q′, Q; atol = 1.0e-8), rots), Qs) || push!(Qs, Q)
    end
    # the identity, then proper rotations, first: ties keep the simplest setting
    sort!(Qs; by = Q -> (Q != I, det(Q) < 0))
    ops = [_seitz(g) for g in sg]
    grid = (0:23) ./ 24
    elements = Tuple{M3, V3}[]
    for Q in Qs, qs in Iterators.product(grid, grid, grid)
        q = V3(qs)
        any(e -> e[1] == Q && any(c -> _isint(e[2] - q - c), centering), elements) && continue
        ok = all(ops) do (W, w)
            W′ = Q * W * inv(Q)
            key = findfirst(R -> isapprox(R, W′; atol = 1.0e-8), rots)
            t = Q * w + q - W′ * q
            any(w′ -> _isint(t - w′), translations[rots[key]])
        end
        ok && push!(elements, (Q, q))
    end
    return elements
end

# a point away from every special position, whose orbit under a group has
# exactly that group as its symmetry
const _MARKER_POINT = V3(0.1123, 0.2711, 0.3917)

function Wannier.standard_setting(
        lattice::AbstractMatrix, positions::AbstractVector, atom_labels::AbstractVector;
        symprec::Real = 1.0e-5, symops = nothing,
    )
    A = M3(lattice)
    xs = [V3(x) for x in positions]
    labels = string.(atom_labels)
    # a constraint group smaller than the crystal's (e.g. the operations of a
    # `.isym` built for a subgroup): the orbit of a generic point under it
    # breaks every other operation, so spglib standardizes that group
    marker = V3[]
    if !isnothing(symops)
        for op in symops
            op.time_reversal && continue
            x = V3(mod.(op.W * _MARKER_POINT + op.v .+ 1.0e-9, 1) .- 1.0e-9)
            any(y -> _isint(x - y), marker) || push!(marker, x)
        end
    end
    cell = Spglib.Cell(
        Matrix(A), [Vector(x) for x in vcat(xs, marker)], vcat(labels, fill("constraint group marker", length(marker))),
    )
    dataset = get_dataset(cell, symprec)
    sgnum = dataset.spacegroup_number
    # BCS/Crystalline use ITA origin choice 2; spglib defaults to choice 1
    halls = [h for h in 1:530 if get_spacegroup_type(h).number == sgnum]
    ichoice2 = findfirst(h -> get_spacegroup_type(h).choice == "2", halls)
    isnothing(ichoice2) || (dataset = get_dataset_with_hall_number(cell, halls[ichoice2], symprec))
    P = M3(dataset.transformation_matrix)
    p = V3(dataset.origin_shift)

    sg = _spacegroup(sgnum)
    atol = _position_atol(symprec)
    _check_setting(sg, P, p, xs, labels; atol)

    # canonical setting: atoms on the lowest Wyckoff letters
    wps = wyckoffs(sgnum, Val(3))
    orbits = [orbit(sg, wp) for wp in wps]
    letters(P, p) = [_wyckoff_position(sg, wps, orbits, P * x + p; atol).letter for x in xs]
    # Letters can only change between Wyckoff positions of equal multiplicity
    if length(unique(multiplicity.(wps))) < length(wps)
        Aconv = A * inv(P)
        best = (P, p)
        best_key = (sort(letters(P, p)), letters(P, p))
        for (Q, q) in _normalizer(sg, Aconv' * Aconv)
            P′, p′ = Q * P, Q * p + q
            l = letters(P′, p′)
            key = (sort(l), l)
            if key < best_key
                best, best_key = (P′, p′), key
            end
        end
        P, p = best
    end
    p = V3(mod.(p .+ 1.0e-10, 1) .- 1.0e-10)
    _check_setting(sg, P, p, xs, labels; atol)
    wyckoff = [_wyckoff_label(_wyckoff_position(sg, wps, orbits, P * x + p; atol)) for x in xs]
    return StandardSetting(
        sgnum, dataset.international_symbol, P, p, A, [Wannier.Vec3{Float64}(x) for x in xs],
        labels, wyckoff, Float64(symprec),
    )
end

Wannier.standard_setting(crystal::Crystal; kwargs...) = Wannier.standard_setting(
    crystal.lattice, crystal.atom_positions, crystal.atom_labels; kwargs...
)

function Wannier.wyckoff_position(
        setting::StandardSetting, x::AbstractVector; atol::Real = _position_atol(setting.symprec),
    )
    sgnum = setting.spacegroup_number
    sg = _spacegroup(sgnum)
    wps = wyckoffs(sgnum, Val(3))
    x_std = V3(mod.(setting.transformation * V3(x) + setting.origin_shift, 1))
    return _wyckoff_label(_wyckoff_position(sg, wps, [orbit(sg, wp) for wp in wps], x_std; atol))
end
