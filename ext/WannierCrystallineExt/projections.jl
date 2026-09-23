# Trial orbitals inducing a band representation: s, p or d real harmonics
# carrying the site irrep in symmetry-adapted local axes, rotated to every
# site of the Wyckoff orbit (ĝ w(r) = w(ĝ⁻¹ r) has its local axes rotated by
# the Cartesian R of ĝ; for improper ĝ the right-handed w90 local axes differ
# by the sign of the y-odd harmonics, which spans the same space).

const _MAX_L = 2

# candidate local axes (zaxis, xaxis): the Cartesian axes first, then the
# rotation axes of the site operations (mirror normals included)
function _candidate_local_axes(Rs)
    axes = V3[]
    push_unique!(list, v) = begin
        n = norm(v)
        n < 1.0e-8 && return list
        u = v / n
        any(w -> abs(abs(dot(w, u)) - 1) < 1.0e-6, list) || push!(list, u)
        list
    end
    for R in Rs
        proper = det(R) * R
        isapprox(proper, I; atol = 1.0e-8) && continue
        F = eigen(Matrix(proper))
        i = findmin(abs.(F.values .- 1))[2]
        push_unique!(axes, V3(real.(F.vectors[:, i])))
    end
    cartesian = [V3(0, 0, 1), V3(1, 0, 0), V3(0, 1, 0)]
    zs = V3[]
    for z in vcat([cartesian[1]], axes, cartesian[2:3])
        push_unique!(zs, z)
    end
    candidates = Tuple{V3, V3}[]
    for z in zs
        xs = V3[]
        for a in vcat(cartesian[[2, 3, 1]], axes, [cross(z, a) for a in axes])
            push_unique!(xs, a - dot(a, z) * z)
        end
        append!(candidates, [(z, x) for x in xs])
    end
    return candidates
end

# connected components of the mr indices `S` under the operations `Ds`
function _invariant_blocks(Ds, S)
    parent = Dict(i => i for i in S)
    root(i) = parent[i] == i ? i : (parent[i] = root(parent[i]))
    for D in Ds, i in S, j in S
        abs(D[i, j]) > 1.0e-6 && (parent[root(i)] = root(j))
    end
    blocks = Dict{Int, Vector{Int}}()
    for i in S
        push!(get!(blocks, root(i), Int[]), i)
    end
    return sort!(collect(values(blocks)); by = first)
end

"""
Orbital options `(l, mrs, zaxis, xaxis)` carrying the site irrep with
characters `χ` on the Cartesian site operations `Rs`, lowest `l` first; the
options are linearly independent (different `l`, or disjoint `mrs` of one
choice of local axes).
"""
function _site_orbitals(Rs, χ)
    nG = length(Rs)
    ν = sum(abs2, χ) / nG          # 1, or 2 (4) for a paired (doubled) corep
    identity = findfirst(R -> isapprox(R, I; atol = 1.0e-8), Rs)
    dα = round(Int, real(χ[identity]))
    axes_candidates = _candidate_local_axes(Rs)
    options = Tuple{Int, Vector{Int}, V3, V3}[]
    for l in 0:_MAX_L
        Δs = [Wannier._block_rotation(l, R) for R in Rs]
        m = sum(conj.(χ) .* tr.(Δs)) / (nG * ν)
        round(Int, real(m)) == 0 && continue
        for (z, x) in axes_candidates
            V = Wannier._local_axes(z, x)
            C = reduce(hcat, [Wannier._orbital_coefficients(l, mr, V)[l] for mr in 1:(2l + 1)])
            Ds = [C' * Δ * C for Δ in Δs]
            projector = (dα / (nG * ν)) * sum(conj(χ[g]) * Ds[g] for g in 1:nG)
            weights = real(diag(projector))
            norm(projector - Diagonal(weights)) < 1.0e-6 || continue
            all(w -> abs(w) < 1.0e-6 || abs(w - 1) < 1.0e-6, weights) || continue
            blocks = filter(b -> length(b) == dα, _invariant_blocks(Ds, findall(w -> abs(w - 1) < 1.0e-6, weights)))
            isempty(blocks) && continue
            append!(options, [(l, b, z, x) for b in blocks])
            break   # one choice of local axes per l
        end
    end
    return options
end

"""
Representatives, on the parametrized representative `r` of a Wyckoff
position with free parameters, of the distinct orbits of the atoms that
occupy it (standard setting), in atom order.
"""
function _atom_orbit_representatives(sg, r, setting::StandardSetting, wyckoff)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    c, F = V3(parent(r).cnst), M3(parent(r).free)
    pinvF = M3(pinv(Matrix(F)))
    representatives = V3[]
    for (x, w) in zip(setting.atom_positions, setting.atom_wyckoff)
        w == wyckoff || continue
        xs = P * V3(x) + p
        any(y -> any(g -> _isint(M3(rotation(g)) * y + V3(translation(g)) - xs), sg), representatives) && continue
        # an image of the atom on the representative: g x = c + F α + n
        for g in sg, n in Iterators.product(-2:2, -2:2, -2:2)
            δ = M3(rotation(g)) * xs + V3(translation(g)) - c - V3(n)
            α = pinvF * δ
            if norm(δ - F * α) < 1.0e-5
                push!(representatives, c + F * α)
                break
            end
        end
    end
    return representatives
end

function _term_projections(b::NewBandRep, term::BandRepresentationTerm, setting::StandardSetting)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    A = M3(setting.lattice)
    siteg = group(b.siteir)
    wp = Crystalline.position(siteg)
    # sites of the representative: the point itself, or, with free
    # parameters, the orbits of the atoms on this Wyckoff position (copies
    # of the term are distributed over them round-robin)
    representatives = if iszero(parent(wp).free)
        [V3(parent(wp).cnst)]
    else
        atoms = _atom_orbit_representatives(_space_group(setting.space_group_number), wp, setting, term.wyckoff)
        if isempty(atoms)
            @warn "Wyckoff position $(term.wyckoff) has free parameters and no atoms; they are set to zero, move the centers to the physical sites"
            [V3(parent(wp).cnst)]
        else
            atoms
        end
    end
    Rs = [Wannier._cartesian_rotation(_to_user(P, p, _seitz(g))[1], A) for g in operations(siteg)]
    χ = [tr(m) for m in b.siteir.matrices]
    options = _site_orbitals(Rs, χ)
    n_rounds = cld(term.multiplicity, length(representatives))
    length(options) >= n_rounds || throw(
        ArgumentError(
            "the site irrep $(term.site_irrep) of site symmetry $(term.site_symmetry) at " *
                "$(term.wyckoff) cannot be expressed" * (n_rounds > 1 ? " $n_rounds times on one site" : "") *
                " by s, p or d orbitals in symmetry-adapted local axes (hybrids or f orbitals would be needed)",
        ),
    )
    orbitals = HydrogenOrbital[]
    for copy in 1:term.multiplicity
        x0 = representatives[mod1(copy, length(representatives))]
        l, mrs, z, x = options[cld(copy, length(representatives))]
        x_user = P \ (x0 - p)
        sites = Tuple{V3, M3}[]
        for g in cosets(siteg)
            W, w = _to_user(P, p, _seitz(g))
            center = V3(mod.(W * x_user + w .+ 1.0e-10, 1) .- 1.0e-10)
            any(s -> _isint(s[1] - center), sites) || push!(sites, (center, Wannier._cartesian_rotation(W, A)))
        end
        n_sites = round(Int, multiplicity(wp) * abs(det(P)))
        length(sites) == n_sites || error("found $(length(sites)) sites of $(term.wyckoff), expected $n_sites")
        for (center, R) in sites, mr in mrs
            push!(orbitals, HydrogenOrbital(; center, n = 1, l, m = mr, α = 1.0, zaxis = R * z, xaxis = R * x))
        end
    end
    return orbitals
end

function Wannier.suggest_projections(combination::BandRepresentationCombination, setting::StandardSetting)
    sgnum = setting.space_group_number
    combination.space_group_number == sgnum ||
        throw(ArgumentError("the combination is for space group $(combination.space_group_number), the setting for $sgnum"))
    brs = calc_bandreps(sgnum, Val(3); timereversal = combination.time_reversal)
    projections = reduce(vcat, [_term_projections(brs[t.index], t, setting) for t in combination.terms])
    # the orbitals must induce exactly the combination at every maximal kpoint
    induced = Wannier.maximal_kpoint_irreps(projections, setting; time_reversal = combination.time_reversal)
    for (ik, lgirs) in enumerate(Crystalline.irreps(first(brs).n))
        expected = Dict{String, Int}()
        for t in combination.terms, (a, lgir) in enumerate(lgirs)
            m = t.multiplicity * multiplicities(brs[t.index].n)[ik][a]
            m > 0 && (expected[Crystalline.label(lgir)] = get(expected, Crystalline.label(lgir), 0) + m)
        end
        i = findfirst(==(klabel(first(lgirs))), induced.klabels)
        Dict(induced.irreps[i]) == expected || error(
            "the suggested orbitals induce $(Wannier._irrep_string(induced.irreps[i])) at " *
                "$(induced.klabels[i]), the combination $combination has $expected",
        )
    end
    return projections
end
