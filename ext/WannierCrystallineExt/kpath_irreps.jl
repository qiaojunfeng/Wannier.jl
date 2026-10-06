# Irrep labels of tight-binding bands along a k path (`kpath_irreps`).
#
# Bloch-sum phase convention. `TightBindingModel` evaluates
#     H(k) = Σ_R e^{ik·R} H(R),   H(R)_mn = ⟨w_m0|Ĥ|w_nR⟩
# (src/interpolation/fourier_kernel.jl; minimum-distance replicas only move
# R), i.e. the Wannier90 Bloch sums without orbital-position phases,
#     |χ_nk⟩ = Σ_R e^{ik·R} |w_nR⟩,   χ_{n,k+G} = χ_nk.
# The Wannier functions of a `WannierSymmetry` transform as
#     ĝ w_n0 = Σ_n′ D_n′n(ĝ) w_n′(r − R_n′),   ĝ τ_n = τ_n′ + R_n′(ĝ),
# (D = `orbital_reps[i].D`, R = `translations[i]`, indexed by the column n).
# With ĝ t_R = t_{WR} ĝ and k·R = (ĝk)·(WR),
#     ĝ |χ_nk⟩ = Σ_n′ D_n′n(ĝ) e^{-i(ĝk)·R_n′} |χ_n′,ĝk⟩.
# For ĥ in the little group ĥk = k + G; χ is periodic and R_n′ integer, so ĥ
# acts on the Bloch sums at k by the phase-dressed orbital representation
#     D̃(ĥ,k) = diag(e^{-ik·R_n′(ĥ)}) D(ĥ)            (SM Eq. Dtdef, `Dt`),
# and on the eigenvectors H(k) V = V E by the band representation
#     d(ĥ,k) = V(k)† D̃(ĥ,k) V(k).
# This is the physical action ĝψ(r) = ψ(ĝ⁻¹r) ({E|t} acts as e^{-ik·t}), so
# the characters are compared with conj(χ_BCS), as in irreps.jl. A model
# closed under the group commutes with D̃ at every k; ‖D̃H − HD̃‖ is the
# Hamiltonian covariance residual of `KPathIrreps`. In the convention with
# orbital phases, H̄(k) = diag(e^{-ik·τ}) H(k) diag(e^{ik·τ}), the operator
# would be diag(e^{-ik·τ}) D̃ diag(e^{ik·τ}) plus the factor e^{iG·τ} of the
# non-periodic sums at ĥk = k + G: dropping that factor is the classic source
# of wrong characters at the zone boundary, and the reason H(k) is used here.
#
# Labels. Every kpoint k (user basis) is matched to a kpoint locus of
# Crystalline (`lgirreps`, lines and planes with free parameters αβγ, the
# general position Ω): k ≡ ±Pᵀ Wk(g) kv(αβγ) with kv(αβγ) = c + F αβγ in the
# conventional reciprocal basis, the negative only through time reversal,
# and the little-group order equal to that of the locus. The irreps are
# evaluated at that αβγ (`lgir(αβγ)`) and realified with time reversal.
#
# A kpoint locus, the set of kpoints c + F αβγ sharing one little group, is
# the "k-vector type" of the BCS Brillouin-zone database (Wintgen's
# classification, the k-space analog of a Wyckoff position) and the "k
# manifold" of ISOTROPY and Crystalline; "manifold" is kept for the gauge
# manifolds of the optimization.
#
# Names (tier 2): `locus` a `_KpointLocus`; `hs` the unitary little-group
# operations of a kpoint as indices into `symmetry.symops`; `ref[α, c]` the
# physical characters of irrep α on `hs[c]`; `M` the map ±Pᵀ Wk(g) from the
# conventional reciprocal basis of the locus to the user basis.

"""
A kpoint locus of Crystalline's little-group tables: `kv(αβγ) = c + F αβγ`
(conventional reciprocal basis), its irreps (realified with time reversal),
the order of its little group and its number of free parameters.

# Fields
$(FIELDS)
"""
struct _KpointLocus
    """the BCS label of the locus"""
    klabel::String

    """its little-group irreps, realified with time reversal"""
    lgirs::Vector{LGIrrep{3}}

    """constant part `c` of `kv(αβγ) = c + F αβγ` (conventional reciprocal
    basis)"""
    c::V3

    """free-parameter matrix `F` of `kv(αβγ) = c + F αβγ`"""
    F::M3

    """the order of its little group"""
    order::Int

    """its number of free parameters, the rank of `F`"""
    nfree::Int
end

function _kpoint_loci(sgnum, time_reversal)
    loci = _KpointLocus[]
    for (klab, lgirs) in Crystalline.lgirreps(sgnum, Val(3))
        irs = Vector{LGIrrep{3}}(collect(time_reversal ? realify(lgirs) : lgirs))
        lg = group(first(lgirs))
        kv = Crystalline.position(lg)
        F = M3(kv.free)
        push!(loci, _KpointLocus(klab, irs, V3(kv.cnst), F, length(operations(lg)), rank(Matrix(F))))
    end
    # special points first: a point on a line at a special αβγ is that point
    return sort!(loci; by = m -> (m.nfree, m.klabel))
end

"""
Per-kpoint data of the labeling that the compatibility check needs again:
the unitary little group `hs`, the matched locus, the standard-setting
operation `g` of the star member, the free parameters `αβγ`, whether the
kpoint was reached through time reversal, the map `M`, and the physical
characters `ref` of the locus's irreps on `hs`.

# Fields
$(FIELDS)
"""
struct _PathPoint
    """the unitary little group, as indices into `symmetry.symops`"""
    hs::Vector{Int}

    """the matched locus"""
    locus::_KpointLocus

    """the standard-setting operation of the star member, a `(W, w)` seitz
    pair"""
    g::Tuple{M3, V3}

    """the free parameters of the locus at the kpoint"""
    αβγ::V3

    """whether the kpoint was reached through time reversal"""
    via_tr::Bool

    """the map `±Pᵀ Wk(g)` from the conventional reciprocal basis of the
    locus to the user basis"""
    M::M3

    """the physical characters `ref[α, c]` of irrep α of the locus on
    `hs[c]`"""
    ref::Matrix{ComplexF64}
end

# reciprocal lattice vectors (user basis) tried when matching a kpoint to a locus
const _RECIPROCAL_SHIFTS = vec([V3(n) for n in Iterators.product(-2:2, -2:2, -2:2)])

"""
The locus, operation `g`, free parameters and TR flag of the kpoint `k`
(user basis) with a unitary little group of order `order`; `nothing` if no
locus of that order contains the star of `k`.
"""
function _match_kpoint_locus(loci, rotations, P, k, order, time_reversal; atol = 1.0e-6)
    for m in loci
        m.order == order || continue
        for via_tr in (time_reversal ? (false, true) : (false,)), (g, Wk) in rotations
            M = (via_tr ? -1 : 1) * transpose(P) * Wk
            d = k - M * m.c
            if m.nfree == 0
                _isint(d; atol) && return m, g, zero(V3), via_tr, M
                continue
            end
            B = M * m.F
            Bp = M3(pinv(Matrix(B)))
            for n in _RECIPROCAL_SHIFTS
                r = d - n
                a = Bp * r
                norm(B * a - r) < atol && return m, g, a, via_tr, M
            end
        end
    end
    return nothing
end

"""
The labeling data of the kpoint `k` (user basis): its unitary little group
among the operations `unitary` of `symops`, its locus and the physical
characters of the irreps of the locus there; `nothing` if no locus of that
order contains the star of `k`.
"""
function _path_point(loci, rotations, symops, unitary, P, p, k, time_reversal)
    hs = [i for i in unitary if _isint(symops[i].Wk * k - k)]
    found = _match_kpoint_locus(loci, rotations, P, k, length(hs), time_reversal)
    isnothing(found) && return nothing
    locus, g, αβγ, via_tr, M = found
    ops = [(M3(symops[i].W), V3(symops[i].v)) for i in hs]
    bcs = _bcs_characters(locus.lgirs, g, P, p, ops, αβγ)
    return _PathPoint(hs, locus, g, αβγ, via_tr, M, via_tr ? bcs : conj.(bcs))
end

# one operation `g` of `sg` per rotation, with `Wk = W⁻ᵀ` acting on kpoints
# (standard setting), as `_match_kpoint_locus` takes them
function _kspace_rotations(sg)
    rotations = Tuple{Tuple{M3, V3}, M3}[]
    for op in sg
        g = _seitz(op)
        any(r -> r[1][1] == g[1], rotations) || push!(rotations, (g, M3(transpose(inv(g[1])))))
    end
    return rotations
end

# the kpoint locus of the kpoint `k` (user basis, reduced to [0, 1)) and the
# rotations it was matched with
function _kpoint_locus(setting, k; atol)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    sg = _spacegroup(setting.spacegroup_number)
    kv = V3(mod.(k, 1))
    # the order of the unitary little group, one operation per coset of the user's lattice
    order = count(((W, _),) -> _isint(transpose(inv(W)) * kv - kv; atol), _user_operations(sg, P, p))
    # without time reversal: Crystalline lists k and −k apart when no
    # operation relates them (K and KA of P3)
    loci = _kpoint_loci(setting.spacegroup_number, false)
    rotations = _kspace_rotations(sg)
    found = _match_kpoint_locus(loci, rotations, P, kv, order, false; atol)
    isnothing(found) && error(
        "kpoint $k with a little group of order $order is on no kpoint locus of " *
            "space group $(setting.spacegroup_number) in Crystalline's tables"
    )
    return first(found), kv, rotations
end

Wannier.kpoint_label(setting::StandardSetting, k::AbstractVector; atol::Real = 1.0e-6) =
    first(_kpoint_locus(setting, k; atol)).klabel

function Wannier.kpoint_locus(setting::StandardSetting, k::AbstractVector; atol::Real = 1.0e-6)
    locus, kv, rotations = _kpoint_locus(setting, k; atol)
    free = [j for j in 1:3 if !iszero(locus.F[:, j])]
    isempty(free) && return KpointLocus(locus.klabel, Float64[])
    # every αβγ with k ≡ Pᵀ Wk(g) kv(αβγ) over the star and the reciprocal
    # lattice vectors; the canonical one has the smallest norm, then the
    # largest components (positive before negative)
    P = M3(setting.transformation)
    key(a) = (round(norm(a); digits = 8), Tuple(-round.(a; digits = 8)))
    best = nothing
    for (_, Wk) in rotations
        M = transpose(P) * Wk
        B = M * locus.F
        Bp = M3(pinv(Matrix(B)))
        for n in _RECIPROCAL_SHIFTS
            r = kv - M * locus.c - n
            a = Bp * r
            norm(B * a - r) < atol || continue
            (isnothing(best) || key(a[free]) < key(best)) && (best = a[free])
        end
    end
    return KpointLocus(locus.klabel, collect(best))
end

# Labels of the Schur classes of `wannier_feasibility` at IBZ kpoint `iki`:
# each class is an irrep of the unitary little group (`ρrefs`, matrices on
# the unitary operations of `sc.projector.entries[iki]` in order), matched by
# its characters against the (non-realified) BCS irreps of the kpoint locus;
# with time reversal, each irrep is placed in its realified corep by
# decomposing the corep characters, so complex pairs and quaternionic
# doublings come out of Crystalline's tables, not of label strings.
function Wannier._feasibility_labels(setting::StandardSetting, sc::Wannier.SymmetryConstraint, iki, ρrefs)
    k = V3(sc.kpoint_stars.kpoints_ibz[iki])
    locus_label = string(Wannier.kpoint_locus(setting, k))
    symops = sc.wannier_symmetry.symops
    sc.wannier_symmetry.spinors && return locus_label, nothing
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    sg = _spacegroup(setting.spacegroup_number)
    _check_symops(sg, P, p, symops)
    time_reversal = _time_reversal(symops)
    entries = sc.projector.entries[iki]
    hs = sc.projector.littlegroup_ops[iki][findall(e -> !e[3], entries)]
    loci = _kpoint_loci(setting.spacegroup_number, false)
    found = _match_kpoint_locus(loci, _kspace_rotations(sg), P, k, length(hs), false)
    isnothing(found) && return locus_label, nothing
    locus, g, αβγ, _, _ = found
    ops = [(M3(symops[ih].W), V3(symops[ih].v)) for ih in hs]
    lgirs = locus.lgirs
    ref = conj.(_bcs_characters(lgirs, g, P, p, ops, αβγ))
    context = "Wannier feasibility at $locus_label (IBZ kpoint $iki)"
    # corep of every irrep: (corep label, copies of the irrep in it, corep dimension)
    corep_of = Dict{String, Tuple{String, Int, Int}}()
    if time_reversal
        rlgirs = realify(lgirs)
        rref = conj.(_bcs_characters(rlgirs, g, P, p, ops, αβγ))
        for (c, rlgir) in enumerate(rlgirs)
            dim = size(first(rlgir(αβγ)), 1)
            for (label, n) in _multiplicities(ref, rref[c, :], lgirs, context)
                corep_of[label] = (Crystalline.label(rlgir), n, dim)
            end
        end
    end
    labels = map(ρrefs) do ρ
        content = try
            _multiplicities(ref, [tr(m) for m in ρ], lgirs, context)
        catch err
            err isa ArgumentError || rethrow()
            Pair{String, Int}[]
        end
        length(content) == 1 && last(only(content)) == 1 || return ("?", "?", 1, size(first(ρ), 1))
        label = first(only(content))
        corep, copies, dim = get(corep_of, label, (label, 1, size(first(ρ), 1)))
        (label, corep, copies, dim)
    end
    return locus_label, labels
end

"""The orbital representation `D̃(ĥ,k)` of operation `ih` in the Bloch sums at `k` (header)."""
function _phase_dressed_rep(symmetry, ih, k)
    D = symmetry.orbital_reps[ih].D
    phases = [cispi(-2 * dot(k, R)) for R in symmetry.translations[ih]]
    # `translations` are indexed by the column; D's blocks make the row and
    # column scaling equal (see `rotate_gauge`)
    return Matrix{ComplexF64}(D .* transpose(phases))
end

"""
Multiplicities of the irreps with physical characters `ref[α, :]` in the
characters `χ`, and the largest deviation from a non-negative integer.
"""
function _kpath_multiplicities(ref, χ, lgirs)
    out = Pair{String, Int}[]
    deviation = 0.0
    for a in axes(ref, 1)
        m = dot(view(ref, a, :), χ) / sum(abs2, view(ref, a, :))
        n = max(round(Int, real(m)), 0)
        deviation = max(deviation, abs(m - n))
        n > 0 && push!(out, Crystalline.label(lgirs[a]) => n)
    end
    return out, deviation
end

function Wannier.kpath_irreps(
        tb::TightBindingModel, setting::StandardSetting, kpath::Wannier.KPath; kwargs...
    )
    starts = cumsum([Wannier.n_kpoints(sp) for sp in kpath.subpaths])[1:(end - 1)] .+ 1
    return _kpath_irreps(tb, setting, Wannier.kpoints(kpath), Set(starts); kwargs...)
end

function Wannier.kpath_irreps(
        tb::TightBindingModel, setting::StandardSetting,
        kpoints::AbstractVector{<:AbstractVector{<:Real}}; kwargs...
    )
    return _kpath_irreps(tb, setting, kpoints, Set{Int}(); kwargs...)
end

function _kpath_irreps(tb, setting, kpoints, breaks; atol_multiplicity::Real = 1.0e-3, kwargs...)
    kpts = [Wannier.Vec3{Float64}(k) for k in kpoints]
    labeled = _label_kpoints(tb, setting, kpts; atol_multiplicity, kwargs...)
    violations = _compatibility_violations(labeled, kpts, breaks; atol_multiplicity)
    irrep_dimensions = Dict(
        Crystalline.label(ir) => Crystalline.irdim(ir) for pt in labeled.points for ir in pt.locus.lgirs
    )
    return KPathIrreps(
        setting, labeled.time_reversal, labeled.bands, kpts, [pt.locus.klabel for pt in labeled.points],
        [pt.locus.nfree for pt in labeled.points], labeled.multiplets, irrep_dimensions, labeled.residuals,
        violations,
    )
end

"""
Match every kpoint of `kpts` to its kpoint locus and label its multiplets;
the named tuple also carries what `_compatibility_violations` needs.
"""
function _label_kpoints(
        tb, setting, kpts;
        symmetry = tb.symmetry, bands::AbstractUnitRange = 1:Wannier.n_wannier(tb),
        atol_degeneracy::Real = 1.0e-4, atol_multiplicity::Real = 1.0e-3,
    )
    isnothing(symmetry) && throw(
        ArgumentError(
            "the tight-binding model carries no WannierSymmetry: build it from a SymmetricModel, " *
                "TightBindingModel(sm, U), or pass `symmetry` (labels are then approximate)"
        )
    )
    symmetry isa WannierSymmetry || throw(ArgumentError("symmetry must be a WannierSymmetry"))
    n = Wannier.n_wannier(tb)
    Wannier.n_wannier(symmetry) == n ||
        throw(DimensionMismatch("the model has $n Wannier functions, the symmetry $(Wannier.n_wannier(symmetry))"))
    1 <= first(bands) <= last(bands) <= n || throw(ArgumentError("bands = $bands outside 1:$n"))
    isempty(kpts) && throw(ArgumentError("no kpoints"))
    symops = symmetry.symops
    # spinless operations carry u = 1; spinor ones an SU(2) matrix, ±1 only for E and I
    any(op -> !op.time_reversal && !isapprox(op.u, I) && !isapprox(op.u, -I), symops) && throw(
        ArgumentError("spinful models are not supported: Crystalline has no double-group little-group irreps")
    )
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    sg = _spacegroup(setting.spacegroup_number)
    time_reversal = _time_reversal(symops)
    _check_symops(sg, P, p, symops)
    loci = _kpoint_loci(setting.spacegroup_number, time_reversal)
    rotations = _kspace_rotations(sg)
    unitary = [i for (i, op) in enumerate(symops) if !op.time_reversal]

    Hk = Wannier.bloch_hamiltonians(tb, kpts)
    points = _PathPoint[]
    multiplets = Vector{IrrepMultiplet}[]
    residuals = Float64[]
    unlabeled = 0
    for (ik, k) in enumerate(kpts)
        found = _path_point(loci, rotations, symops, unitary, P, p, V3(k), time_reversal)
        isnothing(found) && error(
            "kpoint $ik ($k) is on no kpoint locus of space group $(setting.spacegroup_number) in Crystalline's tables"
        )
        push!(points, found)
        (; hs, locus, ref) = found
        H = Hk[:, :, ik]
        Dts = [_phase_dressed_rep(symmetry, i, k) for i in hs]
        push!(residuals, maximum(Dt -> norm(Dt * H - H * Dt), Dts))
        F = eigen(Hermitian(H))
        groups = filter(r -> !isempty(intersect(r, bands)), _degenerate_groups(F.values, 1:n, atol_degeneracy))
        push!(
            multiplets, map(groups) do r
                V = F.vectors[:, r]
                χ = [tr(V' * Dt * V) for Dt in Dts]
                irreps, deviation = _kpath_multiplicities(ref, χ, locus.lgirs)
                deviation > atol_multiplicity && (unlabeled += 1; irreps = Pair{String, Int}[])
                IrrepMultiplet(r, F.values[first(r)], irreps)
            end
        )
    end
    unlabeled > 0 && @warn(
        "$unlabeled multiplets have no integer irrep content within atol_multiplicity = $atol_multiplicity " *
            "and are left unlabeled: the model breaks the symmetry (max Hamiltonian covariance residual " *
            "$(maximum(residuals)) eV) or atol_degeneracy = $atol_degeneracy splits a degenerate multiplet"
    )
    if symmetry !== tb.symmetry && maximum(residuals) > atol_degeneracy
        @warn "the tight-binding model is not closed under `symmetry` (max Hamiltonian covariance residual $(maximum(residuals)) eV): the labels are approximate"
    end
    return (; points, multiplets, residuals, time_reversal, bands = UnitRange{Int}(bands), P, p, symops)
end

"""
Band windows that are unions of multiplets both in `ma` and in `mb`: the
cuts between bands common to the two multiplet partitions.
"""
function _common_windows(ma, mb)
    cuts(ms) = Set(Iterators.flatten((first(m.bands) - 1, last(m.bands)) for m in ms))
    common = sort!(collect(intersect(cuts(ma), cuts(mb))))
    windows = UnitRange{Int}[]
    for (lo, hi) in zip(common[1:(end - 1)], common[2:end])
        w = (lo + 1):hi
        covered(ms) = sum(m -> issubset(m.bands, w) ? length(m.bands) : 0, ms) == length(w)
        covered(ma) && covered(mb) && push!(windows, w)
    end
    return windows
end

function _content(ms, lgirs)
    counts = Dict{String, Int}()
    for m in ms, (label, k) in m.irreps
        counts[label] = get(counts, label, 0) + k
    end
    return [Crystalline.label(ir) => counts[Crystalline.label(ir)] for ir in lgirs if haskey(counts, Crystalline.label(ir))]
end

"""
Compatibility relations between path neighbors `a`, `b` where the little
group of `b` is a proper subgroup of that of `a` and `a` lies on the locus
of `b`: the labels of `a`, subduced onto the irreps of `b` evaluated at the
free parameters that reach `a`, must equal the labels of `b`, window by
window.
"""
function _compatibility_violations(labeled, kpts, breaks; atol_multiplicity)
    (; points, multiplets, P, p, symops) = labeled
    violations = CompatibilityViolation[]
    for i in 1:(length(kpts) - 1)
        (i + 1) in breaks && continue
        for (a, b) in ((i, i + 1), (i + 1, i))
            pa, pb = points[a], points[b]
            length(pb.hs) < length(pa.hs) && issubset(pb.hs, pa.hs) || continue
            B = pb.M * pb.locus.F
            δ = V3(kpts[a] - kpts[b])
            Δ = M3(pinv(Matrix(B))) * δ
            norm(B * Δ - δ) < 1.0e-6 || continue
            ops = [(M3(symops[j].W), V3(symops[j].v)) for j in pb.hs]
            bcs = _bcs_characters(pb.locus.lgirs, pb.g, P, p, ops, pb.αβγ + Δ)
            ref_b = pb.via_tr ? bcs : conj.(bcs)
            columns = [findfirst(==(j), pa.hs) for j in pb.hs]
            rows = Dict(Crystalline.label(ir) => r for (r, ir) in enumerate(pa.locus.lgirs))
            for w in _common_windows(multiplets[a], multiplets[b])
                ma = [m for m in multiplets[a] if issubset(m.bands, w)]
                mb = [m for m in multiplets[b] if issubset(m.bands, w)]
                any(m -> isempty(m.irreps), [ma; mb]) && continue
                χ = zeros(ComplexF64, length(columns))
                for m in ma, (label, k) in m.irreps
                    χ .+= k .* view(pa.ref, rows[label], columns)
                end
                expected, deviation = _kpath_multiplicities(ref_b, χ, pb.locus.lgirs)
                found = _content(mb, pb.locus.lgirs)
                if deviation > atol_multiplicity || Dict(expected) != Dict(found)
                    push!(violations, CompatibilityViolation((a, b), w, expected, found))
                end
            end
        end
    end
    return violations
end

# -----------------------------------------------------------------------------
# compatibility_relations

# ASCII spellings of the Greek kpoint labels: the names and the two-letter
# abbreviations of the BCS (GM, DT, LD, SM)
const _ASCII_KLABELS = Dict(
    "Gamma" => "Γ", "GM" => "Γ", "Delta" => "Δ", "DT" => "Δ", "Lambda" => "Λ", "LD" => "Λ",
    "Sigma" => "Σ", "SM" => "Σ", "Omega" => "Ω",
)

# free parameters of a generic point on a locus, and the step off a point
# onto a locus through it: small and incommensurate, so that no other
# special point is hit
const _GENERIC_αβγ = V3(0.0731, 0.0517, 0.0293)

function _locus_by_label(loci, label::AbstractString, sgnum)
    klabel = get(_ASCII_KLABELS, label, label)
    i = findfirst(m -> m.klabel == klabel, loci)
    isnothing(i) && throw(
        ArgumentError("space group $sgnum has no kpoint locus $(repr(label)); it has $(join([m.klabel for m in loci], ", "))")
    )
    return loci[i]
end

"""
A kpoint of the locus `to` next to the kpoint `pa` (user basis `ka`) whose
little group is a proper subgroup of that of `pa`, i.e. a point of a line or
plane of `to` through `ka`, labeled; `nothing` if `to` does not pass through
`ka`.
"""
function _neighbor_on_locus(to, pa, ka, loci, rotations, symops, unitary, P, p, time_reversal)
    to.order < pa.locus.order || return nothing
    for via_tr in (time_reversal ? (false, true) : (false,)), (_, Wk) in rotations
        M = (via_tr ? -1 : 1) * transpose(P) * Wk
        B = M * to.F
        Bp = M3(pinv(Matrix(B)))
        for n in _RECIPROCAL_SHIFTS
            r = ka - M * to.c - n
            α = Bp * r
            norm(B * α - r) < 1.0e-6 || continue
            kb = V3(M * (to.c + to.F * (α + _GENERIC_αβγ)) + n)
            pb = _path_point(loci, rotations, symops, unitary, P, p, kb, time_reversal)
            !isnothing(pb) && pb.locus.klabel == to.klabel && issubset(pb.hs, pa.hs) && return pb, kb
        end
    end
    return nothing
end

"""
The operations, loci and k-space rotations of `setting` that the
compatibility relations are computed from.
"""
function _compatibility_context(setting::StandardSetting, time_reversal::Bool)
    sgnum = setting.spacegroup_number
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    sg = _spacegroup(sgnum)
    symops = _symops(sg, P, p)
    return (;
        sgnum, P, p, symops, unitary = collect(eachindex(symops)), time_reversal,
        loci = _kpoint_loci(sgnum, time_reversal), rotations = _kspace_rotations(sg),
    )
end

"""The canonical kpoint of the locus `a` (a generic one if it has free parameters), labeled."""
function _canonical_point(ctx, a)
    (; loci, rotations, symops, unitary, P, p, time_reversal) = ctx
    ka = V3(transpose(P) * (a.c + a.F * _GENERIC_αβγ))
    pa = _path_point(loci, rotations, symops, unitary, P, p, ka, time_reversal)
    (isnothing(pa) || pa.locus.klabel != a.klabel) && error("the canonical kpoint of $(a.klabel) is not labeled $(a.klabel)")
    return pa, ka
end

_neighbor_on_locus(ctx, to, pa, ka) =
    _neighbor_on_locus(to, pa, ka, ctx.loci, ctx.rotations, ctx.symops, ctx.unitary, ctx.P, ctx.p, ctx.time_reversal)

"""The compatibility relations from the locus `a` to `b`; `nothing` if `b` does not pass through `a`."""
function _compatibility_relations(ctx, a, b)
    (; symops, P, p) = ctx
    pa, ka = _canonical_point(ctx, a)
    found = _neighbor_on_locus(ctx, b, pa, ka)
    isnothing(found) && return nothing
    pb, kb = found
    # the irreps of `b` evaluated at the free parameters that reach ka, on its
    # little group, which the little group of ka contains (`_compatibility_violations`)
    B = pb.M * b.F
    Δ = M3(pinv(Matrix(B))) * (ka - kb)
    ops = [(M3(symops[i].W), V3(symops[i].v)) for i in pb.hs]
    bcs = _bcs_characters(b.lgirs, pb.g, P, p, ops, pb.αβγ + Δ)
    ref_b = pb.via_tr ? bcs : conj.(bcs)
    columns = [findfirst(==(i), pa.hs) for i in pb.hs]
    dimension(lgir, αβγ) = size(first(lgir(αβγ)), 1)
    dimensions_to = [dimension(ir, pb.αβγ) for ir in b.lgirs]
    dims = Dict(zip(Crystalline.label.(b.lgirs), dimensions_to))
    subduced = map(enumerate(a.lgirs)) do (r, ir)
        content, deviation = _kpath_multiplicities(ref_b, pa.ref[r, columns], b.lgirs)
        deviation < 1.0e-6 || error("$(Crystalline.label(ir)) subduces onto $(b.klabel) with a non-integer multiplicity")
        sum(m * dims[label] for (label, m) in content) == dimension(ir, pa.αβγ) ||
            error("$(Crystalline.label(ir)) does not subduce onto $(b.klabel) dimension by dimension")
        content
    end
    return Wannier.CompatibilityRelations(
        ctx.sgnum, ctx.time_reversal, a.klabel, b.klabel, ka, collect(Crystalline.label.(a.lgirs)),
        [dimension(ir, pa.αβγ) for ir in a.lgirs], subduced, collect(Crystalline.label.(b.lgirs)), dimensions_to,
    )
end

"""The loci through `a` with one more free parameter, each with its relations."""
function _relations_one_level_up(ctx, a)
    out = Wannier.CompatibilityRelations[]
    for b in ctx.loci
        b.nfree == a.nfree + 1 || continue
        r = _compatibility_relations(ctx, a, b)
        isnothing(r) || push!(out, r)
    end
    return out
end

function Wannier.compatibility_relations(
        setting::StandardSetting, from::AbstractString, to::AbstractString; time_reversal::Bool = true,
    )
    ctx = _compatibility_context(setting, time_reversal)
    a, b = _locus_by_label(ctx.loci, from, ctx.sgnum), _locus_by_label(ctx.loci, to, ctx.sgnum)
    r = _compatibility_relations(ctx, a, b)
    if isnothing(r)
        pa, ka = _canonical_point(ctx, a)
        through = [m.klabel for m in ctx.loci if !isnothing(_neighbor_on_locus(ctx, m, pa, ka))]
        throw(
            ArgumentError(
                "the kpoint locus $(b.klabel) does not pass through $(a.klabel), or has no fewer symmetries; " *
                    "the loci through $(a.klabel) are $(join(through, ", "))",
            ),
        )
    end
    return r
end

function Wannier.compatibility_relations(setting::StandardSetting, from::AbstractString; time_reversal::Bool = true)
    ctx = _compatibility_context(setting, time_reversal)
    return _relations_one_level_up(ctx, _locus_by_label(ctx.loci, from, ctx.sgnum))
end

function Wannier.compatibility_relations(setting::StandardSetting; time_reversal::Bool = true)
    ctx = _compatibility_context(setting, time_reversal)
    return reduce(vcat, [_relations_one_level_up(ctx, a) for a in ctx.loci if a.nfree == 0]; init = Wannier.CompatibilityRelations[])
end
