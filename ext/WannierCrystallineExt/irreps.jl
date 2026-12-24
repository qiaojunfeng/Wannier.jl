# Irreps at the maximal kpoints, of Bloch bands (`.isym`) and trial orbitals.
#
# Characters are physical, ĝ ψ(r) = ψ(ĝ⁻¹ r), so a lattice translation acts
# as e^{-ik·t}; Crystalline's (BCS/ISOTROPY) irreps use e^{+ik·t}, and the
# physical irreps are their complex conjugates. At the star member
# k = Wk(g) kv of the BCS representative kv the irreps are
# D_k(h) = D_kv(g⁻¹ h g), with g⁻¹ h g reduced onto the listed little-group
# operation by a lattice translation t, D_kv({W|w + t}) = e^{2πi kv·t} D_kv({W|w}).
# A kpoint reached only as −k (time reversal) carries the conjugate irreps.

"""
BCS characters `χ[α, c]` of `lgirs` on the operations `ops[c]` of the input
setting in the little group of the star member reached by the
standard-setting operation `g`. `αβγ` are the free parameters of a kpoint on
a line or plane (`nothing` for a special kpoint).
"""
function _bcs_characters(lgirs, g, P, p, ops, αβγ = nothing)
    lg = group(first(lgirs))
    kv = V3(Crystalline.position(lg)(αβγ))
    lgops = [_seitz(o) for o in operations(lg)]
    mats = [lgir(αβγ) for lgir in lgirs]
    χ = zeros(ComplexF64, length(lgirs), length(ops))
    for (c, op) in enumerate(ops)
        Wc, wc = _compose(_compose(_inverse(g), _to_std(P, p, op)), g)
        io = findfirst(o -> isapprox(o[1], Wc; atol = 1.0e-8), lgops)
        isnothing(io) && error("operation W = $(op[1]) is not in the little group of $(klabel(lg))")
        t = wc - lgops[io][2]
        _isint(P \ t) || error("little-group operations at $(klabel(lg)) differ by a non-lattice translation $t")
        for a in eachindex(lgirs)
            χ[a, c] = tr(mats[a][io]) * cispi(2 * dot(kv, t))
        end
    end
    return χ
end

"""
Multiplicities of the irreps with physical characters `ref[α, :]` in the
representation with characters `χ`; the norm ⟨χ_α, χ_α⟩ counts the paired
irreps of a time-reversal corep.
"""
function _multiplicities(ref, χ, lgirs, context)
    out = Pair{String, Int}[]
    for a in axes(ref, 1)
        m = dot(view(ref, a, :), χ) / sum(abs2, view(ref, a, :))
        if abs(m - round(real(m))) > 1.0e-3 || real(m) < -1.0e-3
            throw(
                ArgumentError(
                    "$context: the multiplicity of $(Crystalline.label(lgirs[a])) is $(round(m; digits = 4)), " *
                        "not a non-negative integer (a band window cutting a degenerate multiplet, " *
                        "noisy representation matrices, or a standard setting of another crystal)",
                ),
            )
        end
        n = round(Int, real(m))
        n > 0 && push!(out, Crystalline.label(lgirs[a]) => n)
    end
    return out
end

function _time_reversal(symops)
    unitary = [op for op in symops if !op.time_reversal]
    antiunitary = [op for op in symops if op.time_reversal]
    isempty(antiunitary) && return false
    grey = length(antiunitary) == length(unitary) &&
        all(a -> any(u -> u.W == a.W && _isint(u.v - a.v), unitary), antiunitary)
    grey || throw(ArgumentError("magnetic space groups are not supported: the antiunitary symmetry operations are not the unitary ones times time reversal"))
    return true
end

"""The dimension of every BCS label at the maximal kpoints of the band representations `brs`."""
_irrep_dimensions(brs) = Dict(
    Crystalline.label(ir) => Crystalline.irdim(ir) for lgirs in Crystalline.irreps(first(brs).n) for ir in lgirs
)

function _check_symops(sg, P, p, symops)
    ops = _user_operations(sg, P, p)
    unitary = [op for op in symops if !op.time_reversal]
    length(unitary) == length(ops) || throw(
        ArgumentError(
            "the symmetry operations have $(length(unitary)) unitary ones, the space group " *
                "$(Crystalline.num(sg)) of the standard setting has $(length(ops)) per primitive cell" *
                (_n_primitive_cells(sg, P) > 1 ? "; the user's cell holds $(_n_primitive_cells(sg, P)) primitive cells, use a primitive cell" : ""),
        ),
    )
    for op in unitary
        any(o -> o[1] == op.W && _isint(o[2] - op.v), ops) || throw(
            ArgumentError("symmetry operation $(op.ig) is not an operation of space group $(Crystalline.num(sg)) in this standard setting")
        )
    end
    return nothing
end

"""
The standard-setting operation `g` and IBZ index of the star member
`Wk(g) kv` (or, with time reversal, its negative) in `kpoints_ibz`, and
whether only the negative matched; `nothing` when the mesh misses the star.
"""
function _star_member(sg, P, kv, kpoints_ibz, time_reversal)
    for via_tr in (time_reversal ? (false, true) : (false,)), g in sg
        kp = transpose(inv(M3(rotation(g)))) * kv
        k = (via_tr ? -1 : 1) * transpose(P) * kp
        iki = findfirst(ki -> _isint(k - ki), kpoints_ibz)
        isnothing(iki) || return _seitz(g), iki, via_tr
    end
    return nothing
end

function _degenerate_groups(E, bands, atol)
    groups = UnitRange{Int}[]
    lo = first(bands)
    for n in bands
        if n == last(bands) || E[n + 1] - E[n] > atol
            push!(groups, lo:n)
            lo = n + 1
        end
    end
    return groups
end

_bands_at(E::AbstractMatrix, iki) = view(E, :, iki)
_bands_at(E::AbstractVector, iki) = E[iki]

function Wannier.bloch_irreps(
        symmetry::Wannier.BlochSymmetry, eigenvalues_ibz, setting::StandardSetting; kwargs...,
    )
    ig2jh = Wannier._littlegroup_positions(symmetry)
    dmat(iki, ih) = (jh = ig2jh[iki][ih]; jh == 0 ? nothing : symmetry.littlegroup_d[iki][jh])
    return _bloch_irreps(
        symmetry.symops, symmetry.spinors, symmetry.kpoints_ibz, Wannier.n_bands(symmetry), dmat,
        eigenvalues_ibz, setting; kwargs...
    )
end

# the little-group matrices kept by the constraint (those of the `.isym`,
# cleaned by `read_w90_ibz`, or of an analytic model)
Wannier.bloch_irreps(sm::Wannier.SymmetricModel, setting::StandardSetting; kwargs...) =
    Wannier.bloch_irreps(sm.constraint.bloch_symmetry, sm.eigenvalues, setting; kwargs...)

# Irreps of the Bloch bands from their little-group matrices: `dmat(iki, ih)`
# is d(ĥ, k) of operation `ih` of `symops` at IBZ kpoint `iki`, or `nothing`
# when ĥ is not in its little group.
function _bloch_irreps(
        all_symops, spinors, kpoints_ibz, n_bands, dmat, eigenvalues_ibz, setting;
        bands::AbstractUnitRange = 1:n_bands, window = nothing, atol_degeneracy::Real = 1.0e-4,
    )
    1 <= first(bands) <= last(bands) <= n_bands || throw(ArgumentError("bands = $bands outside 1:$n_bands"))
    isnothing(window) || first(window) < last(window) || throw(ArgumentError("window = $window is empty"))
    all_bands = bands
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    sg = _spacegroup(setting.spacegroup_number)
    time_reversal = _time_reversal(all_symops)
    _check_symops(sg, P, p, all_symops)
    brs = calc_bandreps(setting.spacegroup_number, Val(3); timereversal = time_reversal)
    # spinful: no tabulated double-group irreps; label by the irreducible
    # characters of the numerically induced elementary band representations
    unitary = [ih for ih in eachindex(all_symops) if !all_symops[ih].time_reversal]
    symops = all_symops[unitary]
    if spinors
        # one canonical operation list per setting (find_u(R), translations in
        # [0, 1)) for bands, trial orbitals and decompositions alike; the
        # .isym operations map onto it as ĝ_isym = σ t_R ĝ_set
        symops = _setting_symops(setting)
        ops = _operations(symops, setting.lattice)
        ebrs = _elementary_representations(setting, ops, true, time_reversal)
        to_isym = _to_isym(ops, all_symops)
    end

    klabels, kpoints, indices = String[], Wannier.Vec3{Float64}[], Int[]
    irreps, multiplets, missing = Vector{Pair{String, Int}}[], Vector{IrrepMultiplet}[], String[]
    for lgirs in Crystalline.irreps(first(brs).n)
        lg = group(first(lgirs))
        found = _star_member(sg, P, V3(Crystalline.position(lg)()), kpoints_ibz, time_reversal)
        if isnothing(found)
            push!(missing, klabel(lg))
            continue
        end
        g, iki, via_tr = found
        hs = [ih for ih in eachindex(all_symops) if !all_symops[ih].time_reversal && !isnothing(dmat(iki, ih))]
        length(hs) == length(operations(lg)) || error(
            "the little group of IBZ kpoint $iki has $(length(hs)) unitary operations, $(klabel(lg)) has $(length(operations(lg)))"
        )
        context = "bands at $(klabel(lg)) (IBZ kpoint $iki)"
        trace(ih, bs) = tr(Matrix(dmat(iki, ih))[bs, bs])
        label = if spinors
            # labels are defined at the canonical star member k0 = Pᵀ kv, the
            # same for bands, trial orbitals and decompositions; the band
            # characters at the IBZ member ki are carried there
            k0 = transpose(P) * V3(Crystalline.position(lg)())
            hs0 = _littlegroup(ops, k0)
            basis, labels = _irreducible_basis(ebrs, ops, hs0, true, k0, klabel(lg); time_reversal)
            ki = kpoints_ibz[iki]
            transport = _star_transport(ops, k0, ki, hs0, time_reversal)
            # d_set(ĥ) = σ e^{2πi k·R} d_isym(ĥ) for ĝ_isym = σ t_R ĝ_set
            χset(c, bs) = (x = to_isym[c]; x[2] * cispi(2 * dot(ki, x[3])) * trace(x[1], bs))
            bs -> _basis_multiplicities(basis, labels, transport(c -> χset(c, bs)), context)
        else
            bcs = _bcs_characters(lgirs, g, P, p, [(M3(all_symops[ih].W), V3(all_symops[ih].v)) for ih in hs])
            ref = via_tr ? bcs : conj.(bcs)
            bs -> _multiplicities(ref, [trace(ih, bs) for ih in hs], lgirs, context)
        end
        E = _bands_at(eigenvalues_ibz, iki)
        bands = isnothing(window) ? all_bands : _window_bands(E, all_bands, window, atol_degeneracy, klabel(lg), iki)
        for (edge, inside) in ((first(bands) - 1, first(bands)), (last(bands) + 1, last(bands)))
            1 <= edge <= length(E) && abs(E[edge] - E[inside]) <= atol_degeneracy && throw(
                ArgumentError("bands = $bands cuts a degenerate multiplet at $(klabel(lg)) (IBZ kpoint $iki)")
            )
        end
        # a multiplet cut by the band window of the .isym file itself (its
        # partner above the last band) leaves a non-unitary block of d
        deficit = maximum(opnorm(d' * d - I) for d in (Matrix(dmat(iki, ih))[bands, bands] for ih in hs))
        deficit < 1.0e-3 || throw(
            ArgumentError(
                "the little-group matrices are not unitary on bands = $bands at $(klabel(lg)) (IBZ kpoint $iki, " *
                    "‖d†d − I‖ = $(round(deficit; sigdigits = 2))): a degenerate multiplet is cut by the band " *
                    "window of the .isym file; choose fewer bands, or mask it with `clean_littlegroup_reps!`",
            ),
        )
        push!(klabels, klabel(lg))
        push!(kpoints, kpoints_ibz[iki])
        push!(indices, iki)
        push!(irreps, label(bands))
        push!(
            multiplets, [
                IrrepMultiplet(bs, E[first(bs)], label(bs))
                    for bs in _degenerate_groups(E, bands, atol_degeneracy)
            ]
        )
    end
    # with an energy window the count varies with k: the dimension is the
    # smallest, the most Wannier functions the window holds everywhere
    counts = [sum(length(m.bands) for m in ms) for ms in multiplets]
    dimension = isnothing(window) ? length(all_bands) : (isempty(counts) ? 0 : minimum(counts))
    return MaximalKpointIrreps(
        setting, time_reversal, spinors, dimension, klabels, kpoints, indices, irreps,
        spinors ? Dict{String, Int}() : _irrep_dimensions(brs), multiplets, missing, symops,
    )
end

# The bands of `bands` whose energies lie in `window` at one kpoint, a
# contiguous range as the eigenvalues are sorted; the window must not cut a
# degenerate multiplet, and must hold at least one band.
function _window_bands(E, bands, window, atol, klabel, iki)
    inside = [n for n in bands if first(window) <= E[n] <= last(window)]
    isempty(inside) && throw(ArgumentError("no band of $bands lies in the energy window $window at $klabel (IBZ kpoint $iki)"))
    lo, hi = first(inside), last(inside)
    for (edge, kept) in ((lo - 1, lo), (hi + 1, hi))
        edge in bands && abs(E[edge] - E[kept]) <= atol && throw(
            ArgumentError("the energy window $window cuts a degenerate multiplet at $klabel (IBZ kpoint $iki); move its edge away from $(E[kept]) eV"),
        )
    end
    return lo:hi
end

# per canonical operation `o` of the setting, the `.isym` operation `ig` with
# ĝ_isym = σ t_R ĝ_set, as `(ig, σ, R)`: a representation at k carries over as
# D_set(ĝ) = σ e^{2πi k·R} D_isym(ĝ)
function _to_isym(ops, all_symops)
    unitary = [ih for ih in eachindex(all_symops) if !all_symops[ih].time_reversal]
    return map(ops) do o
        ig = unitary[findfirst(i -> all_symops[i].W == o.W && _isint(all_symops[i].v - o.v), unitary)]
        u = SMatrix{2, 2, ComplexF64, 4}(all_symops[ig].u)
        σ = real(tr(u * o.S')) / 2
        isapprox(abs(σ), 1; atol = 1.0e-6) || error("the SU(2) matrix of symmetry operation $ig is not ± find_u(R)")
        (ig, round(Int, σ), round.(all_symops[ig].v - o.v))
    end
end

"""The operations of `sg` in the input setting as `WannierIO.SymOp`s."""
function _symops(sg, P, p)
    ops = _user_operations(sg, P, p)
    return map(enumerate(ops)) do (i, (W, v))
        Winv = inv(W)
        iinv = findfirst(o -> o[1] == Winv && _isint(o[2] + Winv * v), ops)
        SymOp(
            "", W, v, SMatrix{3, 3, Int, 9}(transpose(Winv)), false,
            SMatrix{2, 2, ComplexF64}(I), i, iinv,
        )
    end
end

# physical character of the orbital representation at k:
# χ(h) = Σ_{j: h τ_j = τ_j + R_j} D_jj(h) e^{-2πi (Wk k)·R_j}
function _orbital_character(D, op, centers, k)
    χ = zero(ComplexF64)
    for (j, τ) in enumerate(centers)
        R = op.W * τ + op.v - τ
        _isint(R; atol = 1.0e-5) || continue
        χ += D[j, j] * cispi(-2 * dot(op.Wk * k, round.(R)))
    end
    return χ
end

function Wannier.induced_irreps(
        projections::AbstractVector{HydrogenOrbital}, setting::StandardSetting;
        time_reversal::Bool = true,
    )
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    sg = _spacegroup(setting.spacegroup_number)
    symops = _symops(sg, P, p)
    reps = Wannier.orbital_reps(projections, symops, setting.lattice)
    centers = [V3(o.center) for o in projections]
    brs = calc_bandreps(setting.spacegroup_number, Val(3); timereversal = time_reversal)
    klabels, kpoints, irreps = String[], Wannier.Vec3{Float64}[], Vector{Pair{String, Int}}[]
    for lgirs in Crystalline.irreps(first(brs).n)
        lg = group(first(lgirs))
        k = transpose(P) * V3(Crystalline.position(lg)())
        hs = [i for (i, op) in enumerate(symops) if _isint(op.Wk * k - k)]
        length(hs) == length(operations(lg)) || error("little group of $(klabel(lg)) has $(length(hs)) operations in the input setting, expected $(length(operations(lg)))")
        ops = [(M3(symops[i].W), V3(symops[i].v)) for i in hs]
        bcs = _bcs_characters(lgirs, (M3(I), zero(V3)), P, p, ops)
        χ = [_orbital_character(reps[i].D, symops[i], centers, k) for i in hs]
        push!(klabels, klabel(lg))
        push!(kpoints, k)
        push!(irreps, _multiplicities(conj.(bcs), χ, lgirs, "orbitals at $(klabel(lg))"))
    end
    return MaximalKpointIrreps(
        setting, time_reversal, false, length(projections), klabels, kpoints, Int[], irreps,
        _irrep_dimensions(brs), Vector{IrrepMultiplet}[], String[], symops,
    )
end

# spinor trial orbitals: induced characters against the numerically induced
# elementary band representations, with the SU(2) sign choice pw2wannier90 makes
function Wannier.induced_irreps(
        projections::AbstractVector{<:Union{SpinorHydrogenOrbital, RelativisticHydrogenOrbital}}, setting::StandardSetting;
        time_reversal::Bool = true,
    )
    symops = _setting_symops(setting)
    ops = _operations(symops, setting.lattice)
    ebrs = _elementary_representations(setting, ops, true, time_reversal)
    return _spinful_induced_irreps(setting, symops, ops, ebrs, time_reversal, length(projections)) do hs, k
        [_orbital_list_character(projections, ops[h], k) for h in hs]
    end
end

# irreps at the maximal kpoints of a spinful representation of `dimension`
# bands with characters `χ(hs, k)` on `ops[hs]`, in the provisional labels of
# the irreducible basis that `ebrs` induce
function _spinful_induced_irreps(χ, setting, symops, ops, ebrs, time_reversal, dimension)
    P = M3(setting.transformation)
    brs = calc_bandreps(setting.spacegroup_number, Val(3); timereversal = time_reversal)
    klabels, kpoints, irreps = String[], Wannier.Vec3{Float64}[], Vector{Pair{String, Int}}[]
    for lgirs in Crystalline.irreps(first(brs).n)
        lg = group(first(lgirs))
        k = transpose(P) * V3(Crystalline.position(lg)())
        hs = _littlegroup(ops, k)
        basis, labels = _irreducible_basis(ebrs, ops, hs, true, k, klabel(lg); time_reversal)
        push!(klabels, klabel(lg))
        push!(kpoints, k)
        push!(irreps, _basis_multiplicities(basis, labels, χ(hs, k), "orbitals at $(klabel(lg))"))
    end
    return MaximalKpointIrreps(
        setting, time_reversal, true, dimension, klabels, kpoints, Int[], irreps,
        Dict{String, Int}(), Vector{IrrepMultiplet}[], String[], symops,
    )
end

# the target of a constraint: its orbital representation D̃ and centers, in
# the operations of its `.isym` (time reversal from them), carried to the
# canonical operations of the setting for spinors as in `_bloch_irreps`
function Wannier.induced_irreps(symmetry::Wannier.WannierSymmetry, setting::StandardSetting)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    sg = _spacegroup(setting.spacegroup_number)
    all_symops = symmetry.symops
    time_reversal = _time_reversal(all_symops)
    _check_symops(sg, P, p, all_symops)
    unitary = [ih for ih in eachindex(all_symops) if !all_symops[ih].time_reversal]
    centers = [V3(c) for c in symmetry.centers]
    χisym(ih, k) = _orbital_character(symmetry.orbital_reps[ih].D, all_symops[ih], centers, k)
    brs = calc_bandreps(setting.spacegroup_number, Val(3); timereversal = time_reversal)
    if symmetry.spinors
        symops = _setting_symops(setting)
        ops = _operations(symops, setting.lattice)
        ebrs = _elementary_representations(setting, ops, true, time_reversal)
        to_isym = _to_isym(ops, all_symops)
    else
        symops = all_symops[unitary]
    end
    klabels, kpoints, irreps = String[], Wannier.Vec3{Float64}[], Vector{Pair{String, Int}}[]
    for lgirs in Crystalline.irreps(first(brs).n)
        lg = group(first(lgirs))
        k = transpose(P) * V3(Crystalline.position(lg)())
        context = "orbitals at $(klabel(lg))"
        content = if symmetry.spinors
            hs = _littlegroup(ops, k)
            basis, labels = _irreducible_basis(ebrs, ops, hs, true, k, klabel(lg); time_reversal)
            χ = [(x = to_isym[c]; x[2] * cispi(2 * dot(k, x[3])) * χisym(x[1], k)) for c in hs]
            _basis_multiplicities(basis, labels, χ, context)
        else
            hs = [ih for ih in unitary if _isint(all_symops[ih].Wk * k - k)]
            length(hs) == length(operations(lg)) || error(
                "little group of $(klabel(lg)) has $(length(hs)) operations in the input setting, expected $(length(operations(lg)))"
            )
            ops = [(M3(all_symops[ih].W), V3(all_symops[ih].v)) for ih in hs]
            bcs = _bcs_characters(lgirs, (M3(I), zero(V3)), P, p, ops)
            _multiplicities(conj.(bcs), [χisym(ih, k) for ih in hs], lgirs, context)
        end
        push!(klabels, klabel(lg))
        push!(kpoints, k)
        push!(irreps, content)
    end
    return MaximalKpointIrreps(
        setting, time_reversal, symmetry.spinors, Wannier.n_wannier(symmetry), klabels, kpoints, Int[], irreps,
        symmetry.spinors ? Dict{String, Int}() : _irrep_dimensions(brs), Vector{IrrepMultiplet}[], String[], symops,
    )
end

Wannier.induced_irreps(sm::Wannier.SymmetricModel, setting::StandardSetting) =
    Wannier.induced_irreps(sm.constraint.wannier_symmetry, setting)

# -----------------------------------------------------------------------------
# induction from site irreps: the columns of Crystalline's band representations

const _ASCII_LABEL_CHARACTERS = Dict(
    [c => string(i % 10) for (i, c) in enumerate("₁₂₃₄₅₆₇₈₉₀¹²³⁴⁵⁶⁷⁸⁹⁰")]..., 'ᵤ' => "u", '′' => "'",
)

"""
A site-irrep label in ASCII, to match labels as typed: subscript and
superscript digits as digits, `ᵤ` as `u`, the prime `′` as `'` (`A₁g` →
`A1g`, `A′′` → `A''`, `¹E²E` → `1E2E`).
"""
_ascii_label(label::AbstractString) = join(get(_ASCII_LABEL_CHARACTERS, c, string(c)) for c in label)

"""
The irrep content at the maximal kpoints of the sum of the band
representations `brs[j]`, each `m` times, over `(j, m)` in `columns`; the
kpoints and operations are those of the input setting, as for trial orbitals.
"""
function _band_representation_irreps(setting::StandardSetting, brs, columns, time_reversal::Bool)
    P, p = M3(setting.transformation), V3(setting.origin_shift)
    klabels, kpoints, irreps = String[], Wannier.Vec3{Float64}[], Vector{Pair{String, Int}}[]
    for (ik, lgirs) in enumerate(Crystalline.irreps(first(brs).n))
        content = Pair{String, Int}[]
        for (a, lgir) in enumerate(lgirs)
            n = sum(m * multiplicities(brs[j].n)[ik][a] for (j, m) in columns)
            n > 0 && push!(content, Crystalline.label(lgir) => n)
        end
        push!(klabels, klabel(first(lgirs)))
        push!(kpoints, transpose(P) * V3(Crystalline.position(group(first(lgirs)))()))
        push!(irreps, content)
    end
    dimension = sum(m * occupation(brs[j].n) for (j, m) in columns)
    symops = _symops(_spacegroup(setting.spacegroup_number), P, p)
    return MaximalKpointIrreps(
        setting, time_reversal, false, dimension, klabels, kpoints, Int[], irreps,
        _irrep_dimensions(brs), Vector{IrrepMultiplet}[], String[], symops,
    )
end

function Wannier.induced_irreps(sites::AbstractVector{<:Pair}, setting::StandardSetting)
    isempty(sites) && throw(ArgumentError("no site irreps to induce from"))
    sgnum = setting.spacegroup_number
    wps = wyckoffs(sgnum, Val(3))
    brs = calc_bandreps(sgnum, Val(3); timereversal = true, include_nonmaximal = true)
    labels = _site_irrep_labels(sgnum, brs, true)
    wyckoffs_of = [_wyckoff_label(Crystalline.position(group(b.siteir))) for b in brs]
    counts = Dict{Int, Int}()
    for (site, irrep) in sites
        irrep isa AbstractString || throw(
            ArgumentError("expected `site => site irrep` with a label string, got $(repr(site => irrep))")
        )
        wp, _, _ = _find_site(setting, site, wps)
        wyckoff = _wyckoff_label(wp)
        at = findall(==(wyckoff), wyckoffs_of)
        j = findfirst(i -> _ascii_label(labels[i]) == _ascii_label(irrep), at)
        isnothing(j) && throw(
            ArgumentError(
                "the site symmetry $(brs[first(at)].siteir.pglabel) of $wyckoff has no irrep $(repr(irrep)); " *
                    "it has $(join(labels[at], ", ")), typed $(join(_ascii_label.(labels[at]), ", "))",
            ),
        )
        counts[at[j]] = get(counts, at[j], 0) + 1
    end
    return _band_representation_irreps(setting, brs, sort!(collect(counts)), true)
end

function Wannier.induced_irreps(irreps::Wannier.SiteIrreps, setting::StandardSetting)
    irreps.spacegroup_number == setting.spacegroup_number || throw(
        ArgumentError("the site irreps are of space group $(irreps.spacegroup_number), the setting of $(setting.spacegroup_number)")
    )
    irreps.spinful || return [Wannier.induced_irreps([irreps.wyckoff => label], setting) for label in irreps.labels]
    symops = _setting_symops(setting)
    ops = _operations(symops, setting.lattice)
    ebrs = _elementary_representations(setting, ops, true, true)
    reps = _site_representations(ops, irreps.wyckoff, V3(irreps.center), true, true)
    return map(reps) do e
        _spinful_induced_irreps(setting, symops, ops, ebrs, true, size(e.V, 2)) do hs, k
            _induced_characters(e, ops, hs, true, k)
        end
    end
end

function Wannier.induced_irreps(combination::BandRepresentationCombination, setting::StandardSetting)
    sgnum = setting.spacegroup_number
    combination.spacegroup_number == sgnum ||
        throw(ArgumentError("the combination is for space group $(combination.spacegroup_number), the setting for $sgnum"))
    combination.spinful && throw(
        ArgumentError(
            "inducing a spinful combination needs its site coreps; use `induced_irreps(suggest_projections(combination, setting), setting)` " *
                "for a combination of the :projections basis",
        ),
    )
    brs = calc_bandreps(sgnum, Val(3); timereversal = combination.time_reversal)
    columns = [(t.index, t.multiplicity) for t in combination.terms]
    return _band_representation_irreps(setting, brs, columns, combination.time_reversal)
end
