export StandardSetting, IrrepMultiplet, MaximalKpointIrreps
export BandRepresentationTerm, BandRepresentationCombination
export standard_setting, maximal_kpoint_irreps, decompose_band_representation
export suggest_projections, format_projections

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
`k_user = transpose(transformation) * k_std`.

# Fields
- `space_group_number`, `international_symbol`: the space group.
- `transformation`, `origin_shift`: `P` and `p` of the map above.
- `lattice`: the user's lattice vectors as columns (Å).
- `atom_positions`, `atom_species`: the user's atoms (fractional).
- `atom_wyckoff`: the Wyckoff position of every atom in the standard setting,
  e.g. `"8a"`.
- `symprec`: the spglib tolerance used.
"""
struct StandardSetting
    space_group_number::Int
    international_symbol::String
    transformation::Mat3{Float64}
    origin_shift::Vec3{Float64}
    lattice::Mat3{Float64}
    atom_positions::Vector{Vec3{Float64}}
    atom_species::Vector{String}
    atom_wyckoff::Vector{String}
    symprec::Float64
end

function Base.show(io::IO, ::MIME"text/plain", s::StandardSetting)
    println(io, "StandardSetting: space group ", s.space_group_number, " (", s.international_symbol, ")")
    println(io, "  x_std = P x + p with")
    for i in 1:3
        @printf(io, "    P[%d,:] = %8.4f %8.4f %8.4f    p[%d] = %8.4f\n", i, s.transformation[i, :]..., i, s.origin_shift[i])
    end
    print(io, "  atoms:")
    for (species, x, w) in zip(s.atom_species, s.atom_positions, s.atom_wyckoff)
        @printf(io, "\n    %-4s %8.5f %8.5f %8.5f  %s", species, x..., w)
    end
    return nothing
end

"""
    IrrepMultiplet

One degenerate multiplet of Bloch bands at a maximal kpoint: its band
indices, energy, and irrep content as `label => multiplicity` pairs.
"""
struct IrrepMultiplet
    bands::UnitRange{Int}
    energy::Float64
    irreps::Vector{Pair{String, Int}}
end

"""
    MaximalKpointIrreps

Irrep content of a set of Bloch bands or of trial orbitals at the maximal
kpoints of the space group, in the BCS labels of the standard setting `setting`.
Returned by [`maximal_kpoint_irreps`](@ref) and decomposed by
[`decompose_band_representation`](@ref).

# Fields
- `setting`: the [`StandardSetting`](@ref) that fixes the labels.
- `time_reversal`: whether the labels are time-reversal coreps.
- `dimension`: number of bands or orbitals.
- `klabels`: the maximal kpoints found, e.g. `["Γ", "X", "W", "L"]`.
- `kpoints`: those kpoints in the user's fractional coordinates.
- `kpoint_indices`: their IBZ indices in the `.isym` file for Bloch bands;
  empty for trial orbitals, which need no mesh.
- `irreps`: irrep content per kpoint as `label => multiplicity` pairs.
- `multiplets`: per kpoint, the band multiplets with their energies and
  irreps; empty for trial orbitals.
- `missing_klabels`: maximal kpoints of the space group absent from the mesh.
"""
struct MaximalKpointIrreps
    setting::StandardSetting
    time_reversal::Bool
    dimension::Int
    klabels::Vector{String}
    kpoints::Vector{Vec3{Float64}}
    kpoint_indices::Vector{Int}
    irreps::Vector{Vector{Pair{String, Int}}}
    multiplets::Vector{Vector{IrrepMultiplet}}
    missing_klabels::Vector{String}
end

_irrep_string(irreps) = isempty(irreps) ? "0" :
    join([(m == 1 ? "" : string(m)) * label for (label, m) in irreps], "+")

function Base.show(io::IO, r::MaximalKpointIrreps)
    return print(
        io, "MaximalKpointIrreps(", r.dimension, isempty(r.multiplets) ? " orbitals: " : " bands: ",
        join(["$k: $(_irrep_string(irreps))" for (k, irreps) in zip(r.klabels, r.irreps)], ", "), ")"
    )
end

function Base.show(io::IO, ::MIME"text/plain", r::MaximalKpointIrreps)
    kind = isempty(r.multiplets) ? "orbitals" : "bands"
    println(
        io, "MaximalKpointIrreps: ", r.dimension, " ", kind, ", space group ",
        r.setting.space_group_number, " (", r.setting.international_symbol, ")",
        r.time_reversal ? ", time-reversal coreps" : ""
    )
    for (i, klabel) in enumerate(r.klabels)
        @printf(io, "  %-3s (%7.4f %7.4f %7.4f)", klabel, r.kpoints[i]...)
        isempty(r.kpoint_indices) || @printf(io, " k%-4d", r.kpoint_indices[i])
        print(io, " : ", _irrep_string(r.irreps[i]))
        if !isempty(r.multiplets)
            for m in r.multiplets[i]
                @printf(io, "\n      bands %-9s %10.4f eV  %s", string(m.bands), m.energy, _irrep_string(m.irreps))
            end
        end
        i == length(r.klabels) || println(io)
    end
    isempty(r.missing_klabels) || print(io, "\n  not on the mesh: ", join(r.missing_klabels, ", "))
    return nothing
end

"""
    BandRepresentationTerm

One band representation induced from a site irrep at a Wyckoff position,
with its multiplicity in a [`BandRepresentationCombination`](@ref).
`dimension` is the number of bands of one copy; `index` is its position in
Crystalline's `calc_bandreps` list for the space group.
"""
struct BandRepresentationTerm
    wyckoff::String
    site_symmetry::String
    site_irrep::String
    multiplicity::Int
    dimension::Int
    index::Int
end

"""
    BandRepresentationCombination

A non-negative integer combination of band representations whose irrep
content at the maximal kpoints equals that of a set of bands; one solution
of [`decompose_band_representation`](@ref).
"""
struct BandRepresentationCombination
    space_group_number::Int
    time_reversal::Bool
    dimension::Int
    terms::Vector{BandRepresentationTerm}
end

function Base.show(io::IO, t::BandRepresentationTerm)
    return print(io, t.multiplicity == 1 ? "" : "$(t.multiplicity)×", "(", t.wyckoff, "|", t.site_irrep, ")")
end

function Base.show(io::IO, c::BandRepresentationCombination)
    return print(io, join(sprint.(show, c.terms), " + "), " [", c.dimension, " bands]")
end

function Base.show(io::IO, ::MIME"text/plain", c::BandRepresentationCombination)
    println(io, "BandRepresentationCombination: ", c.dimension, " bands, space group ", c.space_group_number)
    print(io, "  ", c)
    return nothing
end

"""
    standard_setting(lattice, positions, species; symprec = 1e-5) -> StandardSetting
    standard_setting(win; symprec = 1e-5)

Find the space group of the crystal and the transformation of the user's
cell to the standard setting of the Bilbao Crystallographic Server (the ITA
conventional setting, origin choice 2), in which Wyckoff letters and irrep
labels are defined. `lattice` has the lattice vectors as columns, `positions`
are fractional; `win` is the dictionary of `read_win`.

Two settings related by an element of the Euclidean normalizer of the space
group are equally standard but label Wyckoff positions and irreps
differently; among them the setting putting the atoms on the lowest Wyckoff
letters is returned (ties keep spglib's setting). Every operation of the space
group is checked to map the atoms onto atoms of the same species.

Requires `using Crystalline, Spglib` (package extension).
"""
function standard_setting end

"""
    maximal_kpoint_irreps(isym, eigenvalues_ibz, setting; bands = 1:isym.n_bands,
                          atol_degeneracy = 1e-4) -> MaximalKpointIrreps
    maximal_kpoint_irreps(projections, setting; time_reversal = true) -> MaximalKpointIrreps

Irrep content, in BCS labels, at the maximal kpoints of the space group of
`setting` ([`standard_setting`](@ref)).

The first form labels the Bloch bands `bands` from the little-group
representation matrices of a `.isym` file (`read_isym`) and the IBZ
eigenvalues (`read_eig` of the `.ieig`), multiplet by multiplet. Time
reversal is taken from the `.isym` operations. The mesh must contain the
maximal kpoints to label them; those it misses are listed in
`missing_klabels`.

The second form gives the band representation induced by the trial orbitals
`projections` (`HydrogenOrbital`s, e.g. the `.nnkp` projections), which
needs no mesh.

Characters are compared in the convention of the `.isym` file (the physical
action ``ĝ ψ(r) = ψ(ĝ^{-1} r)``); BCS irreps use
``D(\\{E|t\\}) = e^{+ik·t}`` and are complex conjugated for the comparison.
Throws when a multiplicity is not a non-negative integer, e.g. when `bands`
cuts a degenerate multiplet. Spinful (double-group) data and magnetic groups
are not supported.

Requires `using Crystalline, Spglib` (package extension).
"""
function maximal_kpoint_irreps end

"""
    decompose_band_representation(irreps::MaximalKpointIrreps; max_solutions = 1000,
                                  allow_missing_kpoints = false)
        -> Vector{BandRepresentationCombination}

All non-negative integer combinations of the band representations induced
from the maximal Wyckoff positions whose irrep content at the maximal
kpoints equals `irreps` (Crystalline's `calc_bandreps`), sorted by the number
of terms. An empty result means the bands are not a band representation at
the level of maximal-kpoint irreps (stable or fragile topology, or a
connected group that does not close). A non-empty result is necessary, not
sufficient, for Wannier functions of that symmetry: check candidates on the
full mesh with [`feasibility_report`](@ref) and with mesh refinement.

When the mesh misses maximal kpoints the decomposition is under-determined;
this throws unless `allow_missing_kpoints = true`.

Requires `using Crystalline, Spglib` (package extension).
"""
function decompose_band_representation end

"""
    suggest_projections(combination, setting) -> Vector{HydrogenOrbital}

Trial orbitals (w90 projections) that induce the band representation
`combination` ([`decompose_band_representation`](@ref)) in the user's cell
of `setting`: centers on the Wyckoff orbits, and for every site irrep the
s, p or d real harmonics (lowest `l` first) that carry it in a
symmetry-adapted local axes (`zaxis`, `xaxis`, Cartesian), rotated to every
site of the orbit. The induced irreps are checked against `combination` at
every maximal kpoint.

Throws an `ArgumentError` when a site irrep cannot be expressed by s, p or d
orbitals (hybrids or f orbitals would be needed). Free Wyckoff parameters
are set to zero with a warning. [`format_projections`](@ref) writes the
result as a `.win` projection block.

Requires `using Crystalline, Spglib` (package extension).
"""
function suggest_projections end

"""
    format_projections(projections) -> String

The `begin projections ... end projections` block of a `.win` file for the
`HydrogenOrbital`s `projections`, one `f=…:l=…,mr=…:z=…:x=…` line per
orbital (fractional centers, Cartesian axes).
"""
function format_projections(projections::AbstractVector{WannierIO.HydrogenOrbital})
    fmt(v) = join([@sprintf("%.10f", abs(x) < 1.0e-12 ? 0.0 : x) for x in v], ",")
    lines = [
        "f=$(fmt(o.center)):l=$(o.l),mr=$(o.m):z=$(fmt(o.zaxis)):x=$(fmt(o.xaxis))"
            for o in projections
    ]
    return join(["begin projections"; lines; "end projections"], "\n") * "\n"
end

"""
    feasibility_report(stencil, isym, projections, lattice; frozen_ibz = nothing, rtol = 1e-3)

Pointwise feasibility of trial orbitals `projections` for the bands of a
`.isym` file, before any `.amn` is computed with them: the orbital
representation is built analytically ([`orbital_reps`](@ref)) and paired
with the little-group representations of `isym` (cleaned with
[`clean_littlegroup_reps!`](@ref) beforehand). `stencil` is the full-mesh
[`KSpaceStencil`](@ref) of the `.nnkp`, `lattice` has the lattice vectors as
columns, and `frozen_ibz` defaults to no frozen bands. Useful to rank the
candidates of [`decompose_band_representation`](@ref).
"""
function feasibility_report(
        stencil::KSpaceStencil, isym::WannierIO.Isym,
        projections::AbstractVector{WannierIO.HydrogenOrbital}, lattice::AbstractMatrix;
        frozen_ibz = nothing, kwargs...,
    )
    reps = orbital_reps(projections, isym.symops, lattice)
    candidate = WannierIO.Isym(
        isym.header, isym.n_symops, isym.spinors, isym.symops, isym.nkpts_ibz,
        isym.kpoints_ibz, isym.n_bands, isym.littlegroup_reps, length(projections),
        Vector(reps),
    )
    sc = SymmetryConstraint(stencil, candidate, [p.center for p in projections])
    frozen = isnothing(frozen_ibz) ? falses(sc.nbands, sc.nk_ibz) : frozen_ibz
    return feasibility_report(sc, frozen; kpoints_ibz = isym.kpoints_ibz, kwargs...)
end
