export StandardSetting, IrrepMultiplet, MaximalKpointIrreps, IrrepsMismatch
export BandRepresentationTerm, BandRepresentationCombination, BandTopology
export SiteIrreps, SiteIrrepTerm, SiteOrbitalDecomposition
export standard_setting, wyckoff_position, bloch_irreps, induced_irreps, decompose_band_representation, classify_band_topology
export site_irreps, decompose_site_orbitals, suggest_projections, projection_options, irreps_mismatch

# -----------------------------------------------------------------------------
# Topological-quantum-chemistry (TQC) band representations of Bloch bands and
# of trial orbitals, in the language of the Bilbao Crystallographic Server
# (BCS) tables.
#
# This file holds the plain result types and the documented entry points; the
# methods live in the `WannierCrystallineExt` package extension (ext/), which
# is compiled once `Crystalline` (irreps, band representations) and `Spglib`
# (standardization) are loaded. Nothing here depends on either package.
#
# Setting convention, shared by every function below and by the extension:
# the *standard setting* is the ITA conventional setting used by BCS and
# Crystalline (origin choice 2 where two exist), reached from the *input
# setting* (the `.win` lattice, fractional coordinates `x`) by
#     x_std = P x + p,   (a_s b_s c_s) = (a b c) P⁻¹,   k_user = Pᵀ k_std,
# with `P = transformation` and `p = origin_shift` of [`StandardSetting`](@ref).
# Wyckoff letters and irrep labels are only meaningful relative to this
# setting: the Euclidean normalizer of the space group relabels both (e.g.
# Fd-3m: x → x + (½,½,½) swaps 8a↔8b, 16c↔16d and the L parities), so
# `standard_setting` fixes the setting by putting the atoms on the lowest
# Wyckoff letters. "Frame" is reserved for Bloch frames; the orientation
# of a trial orbital is its local axes (`zaxis`, `xaxis`).
# -----------------------------------------------------------------------------

"""
    StandardSetting

The transformation from the user's cell (the input setting) to the
standard (BCS/ITA conventional) setting of its space group, returned by
[`standard_setting`](@ref). Fractional coordinates transform as
`x_std = transformation * x + origin_shift`, kpoints as
`k_user = transpose(transformation) * k_std`. This is spglib's convention
(`transformation_matrix`, `origin_shift`); the International Tables
(Vol. A, Chap. 1.5) describe the same change of setting by the inverse pair,
`transformation = inv(P_ITA)` and `origin_shift = -inv(P_ITA) * p_ITA`.
`Crystal(setting)` builds the conventional cell of the standard setting.

# Fields
$(FIELDS)
"""
struct StandardSetting
    """the space-group number"""
    spacegroup_number::Int

    """the international symbol of the space group"""
    international_symbol::String

    """`P` of the map `x_std = P x + p` above"""
    transformation::Mat3{Float64}

    """`p` of the map `x_std = P x + p` above"""
    origin_shift::Vec3{Float64}

    """the user's lattice vectors as columns (Å)"""
    lattice::Mat3{Float64}

    """the user's atom positions (fractional)"""
    atom_positions::Vector{Vec3{Float64}}

    """the user's atom labels, one per atom, as in `Crystal`"""
    atom_labels::Vector{String}

    """the Wyckoff position of every atom in the standard setting, e.g.
    `"8a"`"""
    atom_wyckoff::Vector{String}

    """the spglib tolerance used"""
    symprec::Float64
end

"""The lattice vectors of the standard setting as columns (Å), `(a b c) P⁻¹`, in the user's Cartesian frame."""
_standard_lattice(s::StandardSetting) = s.lattice / s.transformation

"""
The atoms of the conventional cell of the standard setting `x_std = P x + p`
as `(positions, labels)`, standard fractional coordinates in `[0, 1)`: the
images of the user's atoms under the lattice translations of the user's
cell, the centering copies included, in atom order. A user's supercell maps
several atoms onto one standard position, kept once. `atol` is fractional.
"""
function _conventional_atoms(P, p, atom_positions, atom_labels; atol)
    wrap(x) = Vec3(mod.(x .+ 1.0e-10, 1) .- 1.0e-10)
    same(x, y) = all(d -> abs(d - round(d)) < atol, x - y)
    # the user's lattice translations modulo the standard cell: the centering
    translations = Vec3{Float64}[]
    for n in Iterators.product(-3:3, -3:3, -3:3)
        t = wrap(P * Vec3{Float64}(n...))
        any(u -> same(u, t), translations) || push!(translations, t)
    end
    sort!(translations; by = t -> (norm(t), t))
    positions, labels = Vec3{Float64}[], String[]
    for (x, label) in zip(atom_positions, atom_labels), t in translations
        y = wrap(P * x + p + t)
        any(z -> same(z, y), positions) && continue
        push!(positions, y)
        push!(labels, label)
    end
    n = length(atom_positions) / abs(det(P))
    isapprox(length(positions), n; atol = 1.0e-6) || error(
        "the conventional cell has $(length(positions)) atoms, its volume implies $n"
    )
    return positions, labels
end

function _conventional_atoms(s::StandardSetting)
    atol = s.symprec / minimum(norm, eachcol(_standard_lattice(s)))
    return _conventional_atoms(s.transformation, s.origin_shift, s.atom_positions, s.atom_labels; atol)
end

"""
    Crystal(setting::StandardSetting) -> Crystal

The crystal in the standard setting of [`standard_setting`](@ref): the
conventional cell `(a b c) P⁻¹` of the space group, in the user's Cartesian
frame (not rotated to the ITA orientation), with every atom of it, the
centering copies included, in standard fractional coordinates. Its Wyckoff
positions and coordinates are those of the BCS tables, e.g. the 8 atoms of
diamond Si on 8a at (⅛, ⅛, ⅛) and its partners from a 2-atom primitive cell.
The atom labels are those of the user's atoms, so they must be valid element
labels, as in `Crystal`.
"""
function CrystalBase.Crystal(s::StandardSetting)
    positions, labels = _conventional_atoms(s)
    return Crystal(_standard_lattice(s), positions, labels)
end

function Base.show(io::IO, ::MIME"text/plain", s::StandardSetting)
    println(io, "StandardSetting: space group ", s.spacegroup_number, " (", s.international_symbol, ")")
    CrystalBase.show_lattice(io, s.lattice; indent = "  ")
    print(io, "  atoms (fractional):")
    for (label, x) in zip(s.atom_labels, s.atom_positions)
        @printf(io, "\n    %-4s %8.5f %8.5f %8.5f", label, x...)
    end
    println(io, "\n  standard setting, x_std = P x + p:")
    for i in 1:3
        @printf(io, "    P[%d,:] = %8.4f %8.4f %8.4f    p[%d] = %8.4f\n", i, s.transformation[i, :]..., i, s.origin_shift[i])
    end
    CrystalBase.show_lattice(io, _standard_lattice(s); indent = "    ")
    n_atoms = length(s.atom_positions)
    n_conventional = round(Int, n_atoms / abs(det(s.transformation)))
    print(io, "    atoms (fractional)")
    n_conventional == n_atoms || print(io, ", one image per atom; Crystal(setting) has ", n_conventional)
    print(io, ":")
    for (label, x, w) in zip(s.atom_labels, s.atom_positions, s.atom_wyckoff)
        x_std = mod.(s.transformation * x + s.origin_shift .+ 1.0e-10, 1) .- 1.0e-10
        @printf(io, "\n      %-4s %8.5f %8.5f %8.5f  %s", label, x_std..., w)
    end
    return nothing
end

"""
    IrrepMultiplet

One degenerate multiplet of Bloch bands at a maximal kpoint: its band
indices, energy, and irrep content as `label => multiplicity` pairs.

# Fields
$(FIELDS)
"""
struct IrrepMultiplet
    """the band indices of the multiplet"""
    bands::UnitRange{Int}

    """the energy of the multiplet (eV), the eigenvalue of its first band"""
    energy::Float64

    """the irrep content as `label => multiplicity` pairs"""
    irreps::Vector{Pair{String, Int}}
end

"""
    MaximalKpointIrreps

Irrep content of a set of Bloch bands or of trial orbitals at the maximal
kpoints of the space group, in the BCS labels of the standard setting
`setting` (spinless), or in provisional labels `"Γ[2a]"` (spinful: kpoint,
irrep dimension, and a letter in order of first appearance in the
elementary band representations; not BCS labels). Returned by
[`bloch_irreps`](@ref) and [`induced_irreps`](@ref) and decomposed by
[`decompose_band_representation`](@ref).

# Fields
$(FIELDS)
"""
struct MaximalKpointIrreps
    """the [`StandardSetting`](@ref) that fixes the labels"""
    setting::StandardSetting

    """whether the labels are time-reversal coreps"""
    time_reversal::Bool

    """whether the irreps are double-valued (spinor bands or orbitals)"""
    spinful::Bool

    """number of bands or orbitals"""
    dimension::Int

    """the maximal kpoints found, e.g. `["Γ", "X", "W", "L"]`"""
    klabels::Vector{String}

    """those kpoints in the user's fractional coordinates"""
    kpoints::Vector{Vec3{Float64}}

    """their IBZ indices in the `.isym` file for Bloch bands; empty for trial
    orbitals, which need no mesh"""
    kpoint_indices::Vector{Int}

    """irrep content per kpoint as `label => multiplicity` pairs"""
    irreps::Vector{Vector{Pair{String, Int}}}

    """the dimension of every BCS label at the maximal kpoints, which the
    labels themselves do not show (`L₃⁻` is two-dimensional in Fd-3m);
    empty for the spinful provisional labels, which carry it (`Γ[2a]`)"""
    irrep_dimensions::Dict{String, Int}

    """per kpoint, the band multiplets with their energies and irreps; empty
    for trial orbitals"""
    multiplets::Vector{Vector{IrrepMultiplet}}

    """maximal kpoints of the space group absent from the mesh"""
    missing_klabels::Vector{String}

    """the unitary operations of the constraint group in the input setting,
    with the SU(2) sign choice of the characters in their `u` field; the
    spinful labels are defined relative to them"""
    symops::Vector{WannierIO.SymOp}
end

# an irrep label with its dimension when `dimensions` knows it: `L₃⁻(2)`
function _irrep_label(label, dimensions)
    d = isnothing(dimensions) ? nothing : get(dimensions, label, nothing)
    return isnothing(d) ? label : "$label($d)"
end

_irrep_string(irreps, dimensions = nothing) = isempty(irreps) ? "0" :
    join([(m == 1 ? "" : string(m)) * _irrep_label(label, dimensions) for (label, m) in irreps], "+")

function Base.show(io::IO, r::MaximalKpointIrreps)
    return print(
        io, "MaximalKpointIrreps(", r.dimension, isempty(r.multiplets) ? " orbitals: " : " bands: ",
        join(["$k: $(_irrep_string(irreps, r.irrep_dimensions))" for (k, irreps) in zip(r.klabels, r.irreps)], ", "), ")"
    )
end

function Base.show(io::IO, ::MIME"text/plain", r::MaximalKpointIrreps)
    kind = isempty(r.multiplets) ? "orbitals" : "bands"
    println(
        io, "MaximalKpointIrreps: ", r.dimension, " ", kind, ", space group ",
        r.setting.spacegroup_number, " (", r.setting.international_symbol, ")",
        r.spinful ? ", double-valued (provisional labels)" : "",
        r.time_reversal ? ", time-reversal coreps" : ""
    )
    for (i, klabel) in enumerate(r.klabels)
        @printf(io, "  %-3s (%7.4f %7.4f %7.4f)", klabel, r.kpoints[i]...)
        isempty(r.kpoint_indices) || @printf(io, " k%-4d", r.kpoint_indices[i])
        print(io, " : ", _irrep_string(r.irreps[i], r.irrep_dimensions))
        if !isempty(r.multiplets)
            for m in r.multiplets[i]
                @printf(io, "\n      bands %-9s %10.4f eV  %s", string(m.bands), m.energy, _irrep_string(m.irreps, r.irrep_dimensions))
            end
        end
        i == length(r.klabels) || println(io)
    end
    isempty(r.missing_klabels) || print(io, "\n  not on the mesh: ", join(r.missing_klabels, ", "))
    return nothing
end

"""
    IrrepsMismatch

A maximal kpoint where two [`MaximalKpointIrreps`](@ref) differ, returned by
[`irreps_mismatch`](@ref).

# Fields
$(FIELDS)
"""
struct IrrepsMismatch
    """the BCS label of the kpoint"""
    klabel::String

    """the irrep content of the first argument, `label => multiplicity`"""
    irreps_a::Vector{Pair{String, Int}}

    """the irrep content of the second argument"""
    irreps_b::Vector{Pair{String, Int}}

    """the dimension of every label, as in [`MaximalKpointIrreps`](@ref)"""
    irrep_dimensions::Dict{String, Int}
end

Base.show(io::IO, m::IrrepsMismatch) = print(
    io, m.klabel, ": ", _irrep_string(m.irreps_a, m.irrep_dimensions), " ≠ ",
    _irrep_string(m.irreps_b, m.irrep_dimensions)
)

"""
    irreps_mismatch(a::MaximalKpointIrreps, b::MaximalKpointIrreps) -> Vector{IrrepsMismatch}

The maximal kpoints where `a` and `b` carry different irreps, e.g. the
Bloch bands ([`bloch_irreps`](@ref)) against the band representation
induced by the target orbitals ([`induced_irreps`](@ref)). Empty when they agree at
every maximal kpoint both contain; a kpoint missing from either (see
`missing_klabels`) is not compared.

This compares labels at the maximal kpoints only, the view of topological
quantum chemistry. Whether a constraint can be satisfied is decided by the
pointwise test at every kpoint of the mesh, [`wannier_feasibility`](@ref),
which also accounts for the frozen states.

Throws when `a` and `b` were labeled in different standard settings, or
when one is spinful and the other not: their labels would not mean the same
irreps.
"""
function irreps_mismatch(a::MaximalKpointIrreps, b::MaximalKpointIrreps)
    sa, sb = a.setting, b.setting
    same_setting = sa.spacegroup_number == sb.spacegroup_number &&
        isapprox(sa.transformation, sb.transformation; atol = 1.0e-8) &&
        isapprox(sa.origin_shift, sb.origin_shift; atol = 1.0e-8)
    same_setting || throw(ArgumentError("the two irrep tables are labeled in different standard settings"))
    a.spinful == b.spinful || throw(ArgumentError("cannot compare spinful with spinless irreps"))
    a.time_reversal == b.time_reversal ||
        throw(ArgumentError("cannot compare time-reversal coreps with irreps without time reversal"))
    mismatches = IrrepsMismatch[]
    for (klabel, irreps) in zip(a.klabels, a.irreps)
        j = findfirst(==(klabel), b.klabels)
        isnothing(j) && continue
        Dict(irreps) == Dict(b.irreps[j]) || push!(mismatches, IrrepsMismatch(klabel, irreps, b.irreps[j], a.irrep_dimensions))
    end
    return mismatches
end

"""
    BandRepresentationTerm

One band representation induced from a site irrep at a Wyckoff position,
with its multiplicity in a [`BandRepresentationCombination`](@ref).

# Fields
$(FIELDS)
"""
struct BandRepresentationTerm
    """the Wyckoff position in the standard setting, e.g. `"8a"`"""
    wyckoff::String

    """the site-symmetry point group of the Wyckoff position"""
    site_symmetry::String

    """the label of the site irrep the band representation is induced from"""
    site_irrep::String

    """the multiplicity of the band representation in the
    [`BandRepresentationCombination`](@ref)"""
    multiplicity::Int

    """the number of bands of one copy"""
    dimension::Int

    """the position of the band representation in Crystalline's
    `calc_bandreps` list for the space group (spinless site irreps, also for
    the spinful `:projections` basis, whose site representation is that irrep
    ⊗ spin ½), or in the list of numerically induced elementary band
    representations (spinful `:elementary` basis)"""
    index::Int
end

"""
    BandRepresentationCombination

A non-negative integer combination of band representations whose irrep
content at the maximal kpoints equals that of a set of bands; one solution
of [`decompose_band_representation`](@ref).

# Fields
$(FIELDS)
"""
struct BandRepresentationCombination
    """the space-group number"""
    spacegroup_number::Int

    """whether the irreps are time-reversal coreps, as in the decomposed
    [`MaximalKpointIrreps`](@ref)"""
    time_reversal::Bool

    """whether the irreps are double-valued, as in the decomposed
    [`MaximalKpointIrreps`](@ref)"""
    spinful::Bool

    """the set of band representations the combination was drawn from
    (`:elementary` or `:projections`)"""
    basis::Symbol

    """the number of bands of the combination"""
    dimension::Int

    """the band representations of the combination, each with its
    multiplicity"""
    terms::Vector{BandRepresentationTerm}
end

function Base.show(io::IO, t::BandRepresentationTerm)
    return print(io, t.multiplicity == 1 ? "" : "$(t.multiplicity)×", "(", t.wyckoff, "|", t.site_irrep, ")")
end

function Base.show(io::IO, c::BandRepresentationCombination)
    return print(io, join(sprint.(show, c.terms), " + "), " [", c.dimension, " bands]")
end

function Base.show(io::IO, ::MIME"text/plain", c::BandRepresentationCombination)
    println(io, "BandRepresentationCombination: ", c.dimension, " bands, space group ", c.spacegroup_number)
    print(io, "  ", c)
    return nothing
end

"""
    SiteIrreps

The irreps of the site-symmetry group at one site, each with the lowest
angular momentum that carries it, returned by [`site_irreps`](@ref).

# Fields
$(FIELDS)
"""
struct SiteIrreps
    """the space-group number"""
    spacegroup_number::Int

    """the Wyckoff position of the site in the standard setting, e.g.
    `"8a"`"""
    wyckoff::String

    """its site-symmetry point group, e.g. `"-43m"`"""
    site_symmetry::String

    """the site in the user's fractional coordinates"""
    center::Vec3{Float64}

    """the labels of the site irreps, as in [`SiteIrrepTerm`](@ref)"""
    labels::Vector{String}

    """the dimension of each site irrep"""
    dimensions::Vector{Int}

    """for each site irrep, the lowest angular momentum `l` whose `2l + 1`
    real harmonics contain it. Above 3 no s, p, d or f orbital spans it, nor
    a w90 hybrid (a combination of s, p and d), so no projection carries it,
    e.g. A₂ of -43m at `l = 6`"""
    lowest_l::Vector{Int}
end

"""
    SiteIrrepTerm

One site irrep in the harmonics of a [`SiteOrbitalDecomposition`](@ref):
its label, dimension, and multiplicity in the shell, and the copies that are
a set of w90 real harmonics in one choice of local axes. The content
(`site_irrep`, `dimension`, `multiplicity`) is always complete; `orbitals`
may list fewer copies than `multiplicity`.

# Fields
$(FIELDS)
"""
struct SiteIrrepTerm
    """the label of the site irrep"""
    site_irrep::String

    """the dimension of the site irrep"""
    dimension::Int

    """the multiplicity of the site irrep in the shell"""
    multiplicity::Int

    """the copies that are a set of w90 real harmonics in one choice of local
    axes, as one vector of `dimension` `HydrogenOrbital`s per copy (all
    copies in the same local axes). It lists exactly the copies that can be
    isolated this way, so `length(orbitals) == multiplicity` when all of them
    can, and fewer, down to none, when the remaining copies mix harmonics in
    every candidate local axes (a linear combination of `(l, mr)` would be
    needed, e.g. the T₁ᵤ f orbitals at a cubic site)"""
    orbitals::Vector{Vector{WannierIO.HydrogenOrbital}}
end

"""
    SiteOrbitalDecomposition

The site irreps carried by the `2l + 1` real harmonics of angular momentum
`l` at one site (the crystal-field splitting), returned by
[`decompose_site_orbitals`](@ref).

# Fields
$(FIELDS)
"""
struct SiteOrbitalDecomposition
    """the space-group number"""
    spacegroup_number::Int

    """the Wyckoff position of the site in the standard setting, e.g.
    `"1a"`"""
    wyckoff::String

    """its site-symmetry point group, e.g. `"m-3m"`"""
    site_symmetry::String

    """the site in the user's fractional coordinates"""
    center::Vec3{Float64}

    """the angular momentum"""
    l::Int

    """one [`SiteIrrepTerm`](@ref) per site irrep present"""
    terms::Vector{SiteIrrepTerm}
end

# w90 names of the real harmonics (l, mr), Table 3.1 of the Wannier90 user guide
const _REAL_HARMONIC_NAMES = (
    ("s",), ("pz", "px", "py"), ("dz2", "dxz", "dyz", "dx2-y2", "dxy"),
    ("fz3", "fxz2", "fyz2", "fz(x2-y2)", "fxyz", "fx(x2-3y2)", "fy(3x2-y2)"),
)

_harmonic_name(o::WannierIO.HydrogenOrbital) = _REAL_HARMONIC_NAMES[o.l + 1][o.m]

const _SHELL_NAMES = ("s", "p", "d", "f")

function Base.show(io::IO, s::SiteIrreps)
    return print(io, "SiteIrreps(", s.wyckoff, " (", s.site_symmetry, "): ", join(s.labels, ", "), ")")
end

function Base.show(io::IO, ::MIME"text/plain", s::SiteIrreps)
    @printf(
        io, "SiteIrreps: %s (%s), space group %d, center (%.5f %.5f %.5f)",
        s.wyckoff, s.site_symmetry, s.spacegroup_number, s.center...
    )
    width = maximum(length, s.labels)
    for (label, dimension, l) in zip(s.labels, s.dimensions, s.lowest_l)
        shell = l < length(_SHELL_NAMES) ? " ($(_SHELL_NAMES[l + 1]))" : ""
        print(io, "\n  ", rpad(label, width), "  dimension ", dimension, ", lowest l = ", l, shell)
    end
    return nothing
end

function Base.show(io::IO, t::SiteIrrepTerm)
    return print(io, t.multiplicity == 1 ? "" : string(t.multiplicity), t.site_irrep)
end

function Base.show(io::IO, d::SiteOrbitalDecomposition)
    return print(
        io, "SiteOrbitalDecomposition(", _SHELL_NAMES[d.l + 1], " at ", d.wyckoff, " (", d.site_symmetry, "): ",
        join(sprint.(show, d.terms), " + "), ")"
    )
end

function Base.show(io::IO, ::MIME"text/plain", d::SiteOrbitalDecomposition)
    @printf(
        io, "SiteOrbitalDecomposition: l = %d at %s (%s), space group %d, center (%.5f %.5f %.5f)\n",
        d.l, d.wyckoff, d.site_symmetry, d.spacegroup_number, d.center...
    )
    print(io, "  ", _SHELL_NAMES[d.l + 1], " = ", join(sprint.(show, d.terms), " + "))
    names = map(d.terms) do t
        isempty(t.orbitals) && return "no set of real harmonics in any candidate local axes"
        s = join([join(_harmonic_name.(orbitals), ", ") for orbitals in t.orbitals], " | ")
        missing_copies = t.multiplicity - length(t.orbitals)
        return missing_copies == 0 ? s : "$s (+$missing_copies mixing harmonics)"
    end
    width = maximum(t -> length(sprint(show, t)), d.terms)
    name_width = maximum(length, names)
    for (t, name) in zip(d.terms, names)
        print(io, "\n  ", rpad(sprint(show, t), width), "  ")
        if isempty(t.orbitals) || d.l == 0
            print(io, name)
            continue
        end
        o = first(first(t.orbitals))
        print(io, rpad(name, name_width))
        @printf(io, "  z = (%7.4f %7.4f %7.4f), x = (%7.4f %7.4f %7.4f)", o.zaxis..., o.xaxis...)
    end
    return nothing
end

"""
    standard_setting(lattice, positions, atom_labels; symprec = 1e-5, symops = nothing) -> StandardSetting
    standard_setting(crystal::Crystal; symprec = 1e-5, symops = nothing)

Find the space group of the crystal and the transformation of the user's
cell to the standard setting of the Bilbao Crystallographic Server (the ITA
conventional setting, origin choice 2), in which Wyckoff letters and irrep
labels are defined. `lattice` has the lattice vectors as columns, `positions`
are fractional, and atoms are told apart by `atom_labels` (so `Fe1`/`Fe2`
count as distinct; any strings work, e.g. `"X"` for every site of a model).
A `crystal` passes its own `atom_labels`; from a `.win` file, pass
`Crystal(win["unit_cell_cart"], win["atoms_frac"])`.

`symops` restricts the group to a subgroup of the crystal's, e.g. the
operations of a `.isym` file built for a constraint group smaller than the
crystal's: the standard setting is then that of the group of `symops`.

Two settings related by an element of the Euclidean normalizer of the space
group are equally standard but label Wyckoff positions and irreps
differently; among them the setting putting the atoms on the lowest Wyckoff
letters is returned (ties keep spglib's setting). Every operation of the space
group is checked to map every atom onto an atom with the same label.

Requires `using Crystalline, Spglib` (package extension).
"""
function standard_setting end

"""
    wyckoff_position(setting, x; atol = max(1e-4, 10 * setting.symprec)) -> String

The Wyckoff position, e.g. `"16c"`, of the point `x` in the standard setting
of the crystal ([`standard_setting`](@ref)). `x` is fractional in the input
setting, as `setting.atom_positions`; a Cartesian position `r` (Å) enters as
`inv(setting.lattice) * r`. A point on a special position is assigned that
position, not the more general ones with free parameters that also contain
it; `wyckoff_position(setting, setting.atom_positions[i]) ==
setting.atom_wyckoff[i]`.

`atol` is the tolerance on fractional coordinates, both for the operations
that fix `x` and for its distance to a Wyckoff position. The default, the one
[`standard_setting`](@ref) uses for the atoms, admits the rounding of
five-decimal `.nnkp` centers; loosen it for noisier points, such as the
centers of converged Wannier functions.

Requires `using Crystalline, Spglib` (package extension).
"""
function wyckoff_position end

"""
    bloch_irreps(isym, eigenvalues_ibz, setting; bands = 1:isym.n_bands,
                 atol_degeneracy = 1e-4) -> MaximalKpointIrreps
    bloch_irreps(sm::SymmetricModel, setting; bands = 1:n_bands(sm),
                 atol_degeneracy = 1e-4) -> MaximalKpointIrreps

Irrep content of the Bloch bands `bands` at the maximal kpoints of the space
group of `setting` ([`standard_setting`](@ref)), multiplet by multiplet: BCS
labels for spinless data, provisional labels for spinful data (see
[`induced_irreps`](@ref) for the other side of the comparison, and below).

The first form reads the little-group representation matrices of a `.isym`
file (`read_isym`) and the IBZ eigenvalues (`read_eig` of the `.ieig`). The
second form takes the same data from a [`SymmetricModel`](@ref), as kept by
its constraint: the little-group matrices of its `.isym`, cleaned by
[`read_w90_ibz`](@ref) with the eigenvalues (no
[`clean_littlegroup_reps!`](@ref) call is needed), and its IBZ eigenvalues.
These are the bands of the model, not its Wannier representation, whose
irreps [`induced_irreps`](@ref) gives. Time reversal is taken from the
operations. The mesh must contain the maximal kpoints to label them; those
it misses are listed in `missing_klabels`.

Spinless characters are compared in the convention of the `.isym` file (the
physical action ``ĝ ψ(r) = ψ(ĝ^{-1} r)``) with the BCS irreps of
Crystalline, which use ``D(\\{E|t\\}) = e^{+ik·t}`` and are complex
conjugated for the comparison.

Spinful (double-valued) irreps are not tabulated by Crystalline. They are
identified numerically instead, as the irreducible characters of the
elementary band representations induced from the site coreps of the s to f
spinor shells at the maximal Wyckoff positions, with the SU(2) sign choice
of the `u` field of the `.isym` operations (that of the little-group
matrices; pw2wannier90 writes find_u(R)). Labels such as `"Γ[2a]"` give the
kpoint, the dimension and a letter in order of first appearance; a pair of
complex-conjugate irreps at a time-reversal-invariant kpoint is one corep,
labeled `"Γ[1a]Γ[1b]"`. The labels are provisional (not BCS names) but
consistent among Bloch bands, induced representations and
[`decompose_band_representation`](@ref) of one `setting`: all are evaluated
at one canonical member of each star, with the operations of the setting.

Throws when a multiplicity is not a non-negative integer, e.g. when `bands`
cuts a degenerate multiplet, including one cut by the band window of the
`.isym` file (a non-unitary block of the little-group matrices). Magnetic
groups are not supported.

Requires `using Crystalline, Spglib` (package extension).
"""
function bloch_irreps end

"""
    induced_irreps(projections, setting; time_reversal = true) -> MaximalKpointIrreps
    induced_irreps(symmetry::WannierSymmetry, setting) -> MaximalKpointIrreps
    induced_irreps(sm::SymmetricModel, setting) -> MaximalKpointIrreps
    induced_irreps(sites::AbstractVector{<:Pair}, setting) -> MaximalKpointIrreps
    induced_irreps(irreps::SiteIrreps, setting) -> Vector{MaximalKpointIrreps}
    induced_irreps(combination::BandRepresentationCombination, setting) -> MaximalKpointIrreps

Irrep content at the maximal kpoints of the space group of `setting`
([`standard_setting`](@ref)) of the band representation induced by a set of
orbitals or site irreps; it needs no mesh. Labels as in
[`bloch_irreps`](@ref), against which [`irreps_mismatch`](@ref) compares it.

The first form takes trial orbitals: `HydrogenOrbital`s (spinless, e.g. the
`.nnkp` `projections`) or `SpinorHydrogenOrbital`s (spinful, e.g. the
`spinor_projections`). The second form takes the orbital representation
and the centers of a [`WannierSymmetry`](@ref), with time reversal from its
operations; the third, the target of a [`SymmetricModel`](@ref), the
representation its constraint enforces on the Wannier functions,
`sm.constraint.wannier_symmetry` (for its bands, see
[`bloch_irreps`](@ref)).

The last three induce from site irreps directly, so also from those no
orbital carries (A₂ of -43m, see [`site_irreps`](@ref)); they are spinless,
with time reversal. `sites` lists `site => site irrep` pairs, the `site` an
atom index or a Wyckoff label as in [`site_irreps`](@ref), at any Wyckoff
position, and the label as it prints or typed in ASCII (`"A2"`, `"A1g"`,
`"T2u"`, `"A''"`); repeat a pair for a multiplicity, e.g.
`induced_irreps(["8a" => "A1", "8a" => "A2"], setting)`. `SiteIrreps` gives
one result per site irrep of its position, the table of what each induces.
A spinless `combination` ([`decompose_band_representation`](@ref)) gives its
content at every maximal kpoint, also at those its mesh misses.

Requires `using Crystalline, Spglib` (package extension).
"""
function induced_irreps end

"""
    decompose_band_representation(irreps::MaximalKpointIrreps; basis = :elementary,
                                  max_solutions = 1000, allow_missing_kpoints = false)
        -> Vector{BandRepresentationCombination}

All non-negative integer combinations of the band representations induced
from the maximal Wyckoff positions whose irrep content at the maximal
kpoints equals `irreps`, sorted by the number of terms. An empty result
means the bands are not a band representation at the level of maximal-kpoint
irreps (stable or fragile topology, or a connected group that does not
close). A non-empty result is necessary, not sufficient, for Wannier
functions of that symmetry: check candidates on the full mesh with
[`wannier_feasibility`](@ref) and with mesh refinement.

Spinless: the band representations of Crystalline's `calc_bandreps`.
Spinful, two bases:
- `basis = :elementary`: every elementary band representation (the site
  coreps of the s to f spinor shells). This is the statement of topological
  quantum chemistry: an empty result is evidence of topology.
- `basis = :projections`: spinless site irrep ⊗ spin ½, the targets w90
  spinor projections can express (see [`suggest_projections`](@ref)), with
  each multiplicity bounded by the independent s, p, d orbitals available.
  An empty result only says that no such projections exist.

When the mesh misses maximal kpoints the decomposition is under-determined;
this throws unless `allow_missing_kpoints = true`. The candidates then agree
at the kpoints present and may differ at the missing ones:
[`induced_irreps`](@ref) of each gives its content there, which says which
kpoints tell them apart and which to compute (e.g. 16c and 16d of diamond Si
differ only at L).

Requires `using Crystalline, Spglib` (package extension).
"""
function decompose_band_representation end

"""
    BandTopology

Result of [`classify_band_topology`](@ref): the topology class of a set of
bands at the level of their irreps at the maximal kpoints, and their symmetry
indicators.

# Fields
$(FIELDS)
"""
struct BandTopology
    """the topology class, one of
    - `:band_representation`: a non-negative integer combination of band
      representations (the necessary condition for symmetric Wannier
      functions, see [`decompose_band_representation`](@ref));
    - `:fragile`: an integer combination exists, but only with some negative
      coefficients;
    - `:stable`: only a rational combination exists; the symmetry indicators
      are nonzero;
    - `:incompatible`: not even a rational combination; the irreps violate
      the compatibility relations, i.e. the bands are not an isolated group
      (or the band window cuts one)."""
    kind::Symbol

    """the orders `λ_i > 1` of the indicator group `ℤ_{λ_1} × ℤ_{λ_2} × …`
    (the nontrivial invariant factors of the Smith normal form of the
    band-representation matrix); empty when there are no symmetry
    indicators"""
    indicator_group::Vector{Int}

    """the indicators `ν_i ∈ 0:(λ_i - 1)`, all zero unless `kind == :stable`;
    empty for `:incompatible`. They are coordinates in the basis of the Smith
    normal form: the group is canonical, the individual values are not the
    conventionally named indices of the literature (e.g. the `z₄` of
    inversion-symmetric insulators), only zero versus nonzero is."""
    indicators::Vector{Int}

    """maximal kpoints absent from the mesh (the classification is then only
    as strong as the kpoints present)"""
    missing_klabels::Vector{String}
end

function Base.show(io::IO, t::BandTopology)
    print(io, "BandTopology(", t.kind)
    if !isempty(t.indicator_group) && !isempty(t.indicators)
        print(io, ", indicators (", join(t.indicators, ", "), ") in ", join(["ℤ$(λ)" for λ in t.indicator_group], "×"))
    end
    isempty(t.missing_klabels) || print(io, ", without ", join(t.missing_klabels, ", "))
    return print(io, ")")
end

"""
    classify_band_topology(irreps::MaximalKpointIrreps; allow_missing_kpoints = false)
        -> BandTopology

Topology class of the bands (or orbitals) `irreps` from their irrep content
`n` at the maximal kpoints, relative to the lattice spanned by the band
representations `n_j` of the maximal Wyckoff positions (the elementary basis
of [`decompose_band_representation`](@ref)):

1. `n = Σ c_j n_j` has no rational solution: `:incompatible`;
2. a rational but no integer solution: `:stable`, with nonzero symmetry
   indicators;
3. an integer solution, but none with all `c_j ≥ 0`: `:fragile`;
4. a non-negative integer solution: `:band_representation`.

Steps 1 and 2 use the Smith normal form `B = S Λ T` of the matrix `B` of the
`n_j`: with `y = S⁻¹ n`, `n` is a rational combination iff `y_i = 0` beyond
the rank of `B`, and an integer one iff `y_i ≡ 0 (mod λ_i)` for the invariant
factors `λ_i`; the indicators are `y_i mod λ_i` (Po, Vishwanath, Watanabe,
Nat. Commun. 8, 50 (2017)). Step 3 is the search of
[`decompose_band_representation`](@ref), stopped at the first solution.

The classification sees only the maximal kpoints: `:band_representation` is
necessary, not sufficient, for symmetric Wannier functions (obstructions
invisible to the irreps pass), and a stable phase without indicators
(e.g. a Chern insulator in a group without them) is not detected.

When the mesh misses maximal kpoints this throws unless
`allow_missing_kpoints = true`.

Requires `using Crystalline, Spglib` (package extension).
"""
function classify_band_topology end

"""
    site_irreps(setting, site) -> SiteIrreps

The irreps of the site-symmetry group at a site of the crystal of `setting`
([`standard_setting`](@ref)), each with the lowest angular momentum `l` whose
real harmonics carry it, e.g. at the -43m atoms of diamond Si (`8a`): A₁
(s), A₂ (`l = 6`), E (d), T₂ (p), T₁ (f). These are the site irreps that the
band representations of [`decompose_band_representation`](@ref) are induced
from; those with `lowest_l ≤ 3` are the ones [`decompose_site_orbitals`](@ref)
can return, and the others can be carried by no w90 projection.

`site` and the labels are as in [`decompose_site_orbitals`](@ref): an atom
index into `setting.atom_positions` or a Wyckoff label of the standard
setting, and the time-reversal coreps (physically real irreps) of the site
symmetry, with BCS names at the maximal Wyckoff positions.

Requires `using Crystalline, Spglib` (package extension).
"""
function site_irreps end

"""
    decompose_site_orbitals(setting, site, l) -> SiteOrbitalDecomposition

The site irreps carried by the `2l + 1` real harmonics of angular momentum
`l` (`0 ≤ l ≤ 3`) at a site of the crystal of `setting`
([`standard_setting`](@ref)), i.e. the crystal-field splitting of the
shell, e.g. V d at the m-3m site of cubic SrVO₃ (`1b` when Sr is on `1a`)
→ Eg + T₂g, d at a -3m site → A₁g + 2Eg. The irreps are the time-reversal coreps (physically
real irreps) of the site-symmetry group, as appropriate for real orbitals.

`site` is an atom index into `setting.atom_positions`, or a Wyckoff label of
the standard setting such as `"16c"`: the first atom on that position, or,
when no atom occupies it, its representative with free parameters set to
zero (the site symmetry is the same along the whole position).

For every site irrep, the copies that are a set of w90 real harmonics
`(l, mr)` in one choice of local axes are returned as `HydrogenOrbital`s at
the site, with `zaxis`, `xaxis` Cartesian in the input setting. The local
axes are adapted to the site (the Cartesian axes first, then the rotation
axes and mirror normals of the site operations); one choice serves all
irreps when it isolates every copy. A copy that mixes harmonics in every
candidate local axes is left out of `orbitals` (see
[`SiteIrrepTerm`](@ref)), while its content is still reported.

Labels: at the maximal Wyckoff positions, the BCS names of the site irreps,
as in [`decompose_band_representation`](@ref); at the other positions,
Crystalline's Mulliken labels (`siteirreps(...; mulliken = true)`, realified),
which may differ from the BCS tables for some orientations of the site
symmetry (e.g. `E` for the `¹E²E` pair of a threefold axis).

A site irrep that no `l ≤ 3` shell contains never appears here, e.g. A₂ of
-43m; [`site_irreps`](@ref) lists them all.

Requires `using Crystalline, Spglib` (package extension).
"""
function decompose_site_orbitals end

"""
    suggest_projections(combination, setting; orbitals = Dict()) -> Vector{HydrogenOrbital}

Trial orbitals (w90 projections) that induce the band representation
`combination` ([`decompose_band_representation`](@ref)) in the user's cell
of `setting`: centers on the Wyckoff orbits, and for every site irrep the
real harmonics that carry it in a symmetry-adapted local axes (`zaxis`,
`xaxis`, Cartesian), rotated to every site of the orbit. Among the orbital
sets of [`projection_options`](@ref) this is the first: the lowest angular
momenta, with the copies of a term spread over the atom orbits of its
Wyckoff position before `l` is raised. The induced irreps are checked
against `combination` at every maximal kpoint.

`orbitals` restricts the angular momenta per species or empty Wyckoff
position, e.g. `Dict("Ru" => [2], "Ge" => [0, 1])`; see
[`projection_options`](@ref).

Throws an `ArgumentError` when a site irrep cannot be expressed by the
allowed orbitals, by default s, p or d (hybrids or f orbitals would be
needed). Free Wyckoff parameters are set to zero with a warning when no atom
occupies the position. [`format_projections`](@ref) writes the result as a
`.win` projection block.

For a spinful combination of the `:projections` basis (site irrep ⊗ spin ½)
the result is a `Vector{SpinorHydrogenOrbital}`: the orbitals of the spinless
site irreps, each as a spin-up and a spin-down spinor quantized along z,
checked by numerical induction at every maximal kpoint. A spinful
combination of the `:elementary` basis throws: its site coreps need not be
(site irrep) ⊗ spin ½ and cannot in general be written as w90 projections.

Requires `using Crystalline, Spglib` (package extension).
"""
function suggest_projections end


"""
    projection_options(combination, setting; orbitals = Dict(), max_options = 100)
        -> Vector{Vector{HydrogenOrbital}}

The distinct sets of trial orbitals that induce the band representation
`combination` in the user's cell of `setting`, to be ranked by the user (by
chemistry, or on the full mesh with [`wannier_feasibility`](@ref)).

Every copy of a term `(wyckoff|site irrep)` of `combination` is carried by
one orbital option on one orbit of its Wyckoff position (the atom orbits of
a position with free parameters, else its single orbit). The options of a
site irrep are its linearly independent real-harmonic blocks, e.g. at the
site symmetry 3 of P2₁3: A → s, pz or dz2 along the threefold axis,
¹E²E → (px, py), (dxz, dyz) or (dx2-y2, dxy). The copies of a term use
distinct (option, orbit) pairs. The sets are sorted by the sum of `l` over
their orbitals, then by the choices of the earlier terms; the first is
[`suggest_projections`](@ref). Each is checked by induction at the maximal
kpoints.

`orbitals` maps an atom species (a label in `setting.atom_labels`), or the
Wyckoff label of a position that no atom occupies, to its allowed angular momenta (`0 ≤ l ≤ 3`, so f orbitals
must be asked for), e.g. `Dict("Ru" => [2], "Ge" => [0, 1])`; sites without
an entry allow s, p and d. Throws an `ArgumentError` for an unknown key, or
when the allowed orbitals cannot realize a term. At most `max_options` sets
are returned, with a warning when more exist. Spinful `:projections`
combinations give sets of `SpinorHydrogenOrbital`s, as in
[`suggest_projections`](@ref).

Requires `using Crystalline, Spglib` (package extension).
"""
function projection_options end

"""
    wannier_feasibility(kneighbors, isym, projections, lattice; frozen_ibz = nothing, rtol = 1e-3)

Pointwise feasibility of trial orbitals `projections` for the bands of a
`.isym` file, before any `.amn` is computed with them: the orbital
representation is built analytically ([`orbital_reps`](@ref)) and paired
with the little-group representations of `isym` (cleaned with
[`clean_littlegroup_reps!`](@ref) beforehand). `kneighbors` is the full-mesh
[`KpointNeighbors`](@ref) of the `.nnkp`, `lattice` has the lattice vectors as
columns, and `frozen_ibz` defaults to no frozen bands. Useful to rank the
candidates of [`decompose_band_representation`](@ref); with a
[`SymmetricModel`](@ref) already built from these bands,
`wannier_feasibility(sm, projections)` takes them and the frozen window
from it.
"""
function wannier_feasibility(
        kneighbors::KpointNeighbors, isym::WannierIO.Isym,
        projections::AbstractVector{<:Union{WannierIO.HydrogenOrbital, WannierIO.SpinorHydrogenOrbital}},
        lattice::AbstractMatrix; frozen_ibz = nothing, kwargs...,
    )
    reps = orbital_reps(projections, isym.symops, lattice)
    candidate = WannierIO.Isym(
        isym.header, isym.n_symops, isym.spinors, isym.symops, isym.nkpts_ibz,
        isym.kpoints_ibz, isym.n_bands, isym.littlegroup_reps, length(projections),
        Vector(reps),
    )
    sc = SymmetryConstraint(kneighbors, candidate, [p.center for p in projections])
    frozen = isnothing(frozen_ibz) ? falses(n_bands(sc), n_kpoints(sc)) : frozen_ibz
    return wannier_feasibility(sc, frozen; kpoints_ibz = isym.kpoints_ibz, kwargs...)
end
