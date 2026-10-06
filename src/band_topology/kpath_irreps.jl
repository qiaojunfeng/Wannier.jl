export KPathIrreps, CompatibilityViolation, CompatibilityRelations, KpointLocus
export kpath_irreps, compatibility_relations, kpoint_label, kpoint_locus

# -----------------------------------------------------------------------------
# Irrep labels of interpolated bands along a k path, in BCS labels.
#
# Result types and the documented entry point; the method lives in the
# `WannierCrystallineExt` package extension (ext/WannierCrystallineExt/
# kpath_irreps.jl, whose header derives the Bloch-sum phase convention). The
# setting convention is that of src/band_topology/band_representations.jl:
# x_std = P x + p, k_user = Pᵀ k_std. Multiplets reuse [`IrrepMultiplet`](@ref).
# -----------------------------------------------------------------------------

"""
    CompatibilityViolation

A pair of neighboring kpoints of a [`KPathIrreps`](@ref) whose labels break a
compatibility relation: the irreps `expected` by subducing the labels of the
higher-symmetry kpoint `kpoint_indices[1]` onto the little group of its path
neighbor `kpoint_indices[2]` differ from the labels `found` there, summed over
the band window `bands` (the smallest window that is a union of multiplets at
both kpoints). Both are `label => multiplicity` pairs in the labels of the
neighbor.

# Fields
$(FIELDS)
"""
struct CompatibilityViolation
    """the path indices of the higher-symmetry kpoint and of its path
    neighbor, in that order"""
    kpoint_indices::Tuple{Int, Int}

    """the band window the irreps are summed over: the smallest window that
    is a union of multiplets at both kpoints"""
    bands::UnitRange{Int}

    """the irreps obtained by subducing the labels of the higher-symmetry
    kpoint onto the little group of its neighbor, as `label => multiplicity`
    pairs in the labels of the neighbor"""
    expected::Vector{Pair{String, Int}}

    """the irreps found at the neighbor, as `label => multiplicity` pairs"""
    found::Vector{Pair{String, Int}}
end

"""
    KPathIrreps

Irrep labels of the bands of a tight-binding model along a k path, in the
BCS labels of the standard setting `setting`, returned by
[`kpath_irreps`](@ref).

# Fields
$(FIELDS)
"""
struct KPathIrreps
    """the [`StandardSetting`](@ref) that fixes the labels"""
    setting::StandardSetting

    """whether the labels are time-reversal coreps"""
    time_reversal::Bool

    """the band window that was labeled"""
    bands::UnitRange{Int}

    """the kpoints of the path, fractional in the user's reciprocal basis"""
    kpoints::Vector{Vec3{Float64}}

    """the BCS label of the kpoint locus of every kpoint: a special point
    (`"Γ"`, `"X"`), a line (`"Δ"`, `"Λ"`), a plane, or the general position
    (`"Ω"`, whose only irrep is the trivial `Ω₁`)"""
    klabels::Vector{String}

    """the number of free parameters of that locus, 0 for a special point,
    1 for a line, 2 for a plane, 3 for the general position"""
    n_free_parameters::Vector{Int}

    """per kpoint, the degenerate multiplets overlapping `bands` with their
    energies and irreps as `label => multiplicity` pairs. A multiplet whose
    multiplicities are not integers within `atol_multiplicity` keeps empty
    `irreps` (unlabeled); its characters are those of a model that breaks
    the symmetry."""
    multiplets::Vector{Vector{IrrepMultiplet}}

    """the dimension of every label of the loci on the path, which the
    labels themselves do not show"""
    irrep_dimensions::Dict{String, Int}

    """per kpoint, the Hamiltonian covariance residual
    ``\\max_ĥ \\lVert D̃(ĥ,k) H(k) - H(k) D̃(ĥ,k) \\rVert_F`` (eV) over the
    unitary little group: zero to rounding for a model closed under its
    symmetry"""
    residuals::Vector{Float64}

    """the [`CompatibilityViolation`](@ref)s found along the path"""
    violations::Vector{CompatibilityViolation}
end

_multiplet_string(m::IrrepMultiplet, dimensions) = isempty(m.irreps) ? "?" : _irrep_string(m.irreps, dimensions)

function Base.show(io::IO, r::KPathIrreps)
    special = unique(r.klabels[i] for i in eachindex(r.klabels) if r.n_free_parameters[i] == 0)
    return print(
        io, "KPathIrreps(", length(r.kpoints), " kpoints, ", length(r.bands), " bands, special: ",
        join(special, ", "), ", ", length(r.violations), " compatibility violations)"
    )
end

function Base.show(io::IO, ::MIME"text/plain", r::KPathIrreps)
    println(
        io, "KPathIrreps: bands ", r.bands, " on ", length(r.kpoints), " kpoints, space group ",
        r.setting.spacegroup_number, " (", r.setting.international_symbol, ")",
        r.time_reversal ? ", time-reversal coreps" : ""
    )
    # runs of consecutive kpoints with the same locus and label sequence
    i = 1
    while i <= length(r.kpoints)
        # multiplets by commas: one multiplet may hold a sum (an accidental degeneracy)
        row = join(_multiplet_string.(r.multiplets[i], Ref(r.irrep_dimensions)), ", ")
        j = i
        while j < length(r.kpoints) && r.n_free_parameters[i] > 0 && r.klabels[j + 1] == r.klabels[i] &&
                join(_multiplet_string.(r.multiplets[j + 1], Ref(r.irrep_dimensions)), ", ") == row
            j += 1
        end
        span = i == j ? string(i) : "$(i)–$(j)"
        @printf(io, "  %-3s k %-9s (%7.4f %7.4f %7.4f) : %s\n", r.klabels[i], span, r.kpoints[i]..., row)
        i = j + 1
    end
    @printf(io, "  max Hamiltonian covariance residual %.1e eV\n", maximum(r.residuals; init = 0.0))
    if isempty(r.violations)
        print(io, "  compatibility relations: satisfied")
    else
        print(io, "  compatibility violations: ", length(r.violations))
        for v in first(r.violations, 10)
            a, b = v.kpoint_indices
            print(
                io, "\n    ", r.klabels[a], " k", a, " → ", r.klabels[b], " k", b, ", bands ", v.bands,
                ": expected ", _irrep_string(v.expected, r.irrep_dimensions), ", found ",
                _irrep_string(v.found, r.irrep_dimensions)
            )
        end
        length(r.violations) > 10 && print(io, "\n    ⋮")
    end
    return nothing
end

"""
    kpath_irreps(tb, setting, kpath::KPath; symmetry = tb.symmetry, bands = 1:n_wannier(tb),
                 atol_degeneracy = 1e-4, atol_multiplicity = 1e-3) -> KPathIrreps
    kpath_irreps(tb, setting, kpoints; kwargs...)

Irrep labels, in the BCS labels of the standard setting `setting`
([`standard_setting`](@ref)), of the bands of the tight-binding model `tb`
along a k path: a `KPath`, or a vector of fractional kpoints (user's
reciprocal basis) whose consecutive entries are path neighbors.

At every kpoint the Bloch Hamiltonian is diagonalized, the bands are grouped
into multiplets degenerate within `atol_degeneracy` (eV), and each multiplet
is labeled from the characters of its band representation
``d(ĥ,k) = V(k)^† D̃(ĥ,k) V(k)`` over the unitary little group; time reversal
enters through the corep labels. Maximal kpoints, lines (Δ, Λ, Σ, … with
their free parameters), planes and the general position (`Ω₁`) are all
labeled, with the little-group irreps of Crystalline (`lgirreps`).
Multiplets overlapping `bands` are labeled in full, also when they reach
outside it.

The orbital representation comes from `symmetry`, a
[`WannierSymmetry`](@ref); `tb` carries it when built from a symmetric model,
`TightBindingModel(sm::SymmetricModel, U)`. The labels are exact for such a
symmetry-adapted (SAWF) model, whose Wannier operators are closed under
the group, so that ``D̃ H D̃^† = H`` at every k (see `residuals`). For another
model, e.g. of maximally localized Wannier functions, pass
`symmetry = sm.constraint.wannier_symmetry` explicitly: the characters are
then only approximate. They are not rounded: a multiplet whose
multiplicities miss integers by more than `atol_multiplicity` is left
unlabeled, a warning reports how many, and the Hamiltonian covariance
residual of every kpoint is kept in the result.

# Compatibility relations
Between every kpoint and a path neighbor of lower symmetry on the same line
or plane (a subgroup of its little group), the labels are checked against the
compatibility relations: subducing the labels of the higher-symmetry kpoint
onto the neighbor's little group, band window by band window, must give the
neighbor's labels. A [`CompatibilityViolation`](@ref) means that
- the interpolation broke the symmetry (large `residuals`; not for a SAWF
  model), or
- `atol_degeneracy` merged or split multiplets inconsistently (raise it for
  a noisy model, lower it for nearly degenerate bands), or
- bands cross between the two kpoints, which a coarse path cannot resolve
  (sample the path more densely).
Neighbors across a discontinuity of a `KPath` are not compared.

Throws when `tb` has no symmetry, for spinful models, or when the unitary
operations of `symmetry` are not the space group of `setting`.

Requires `using Crystalline, Spglib` (package extension).
"""
function kpath_irreps end

"""
    CompatibilityRelations

The compatibility relations from the irreps of one kpoint locus to those of
a line or plane through it, in the BCS labels of a standard setting,
returned by [`compatibility_relations`](@ref).

# Fields
$(FIELDS)
"""
struct CompatibilityRelations
    """the space-group number"""
    spacegroup_number::Int

    """whether the irreps are time-reversal coreps"""
    time_reversal::Bool

    """the label of the higher-symmetry locus, e.g. `"Γ"`"""
    from::String

    """the label of the line or plane through it, e.g. `"Σ"`"""
    to::String

    """the kpoint of `from` the relations are evaluated at, fractional in
    the user's reciprocal basis (a generic point when `from` is itself a
    line or plane)"""
    kpoint::Vec3{Float64}

    """the irreps of `from`"""
    irreps::Vector{String}

    """their dimensions"""
    dimensions::Vector{Int}

    """per irrep of `from`, the irreps of `to` it subduces onto, as
    `label => multiplicity` pairs"""
    subduced::Vector{Vector{Pair{String, Int}}}

    """the irreps of `to`"""
    irreps_to::Vector{String}

    """their dimensions"""
    dimensions_to::Vector{Int}
end

# the relations as `Γ₅⁺(3) → Δ₃(1) + Δ₅(2)`, one per irrep of `from`
function _relation_strings(r::CompatibilityRelations)
    dims_from, dims_to = Dict(zip(r.irreps, r.dimensions)), Dict(zip(r.irreps_to, r.dimensions_to))
    return [_irrep_label(a, dims_from) => _irrep_string(c, dims_to) for (a, c) in zip(r.irreps, r.subduced)]
end

function Base.show(io::IO, r::CompatibilityRelations)
    return print(
        io, "CompatibilityRelations(", r.from, " → ", r.to, ": ",
        join([string(a, " → ", c) for (a, c) in _relation_strings(r)], ", "), ")"
    )
end

function Base.show(io::IO, ::MIME"text/plain", r::CompatibilityRelations)
    print(
        io, "CompatibilityRelations: ", r.from, " → ", r.to, ", space group ", r.spacegroup_number,
        r.time_reversal ? ", time-reversal coreps" : ""
    )
    relations = _relation_strings(r)
    width = maximum(((a, _),) -> length(a), relations)
    for (a, c) in relations
        print(io, "\n  ", rpad(a, width), " → ", c)
    end
    return nothing
end

"""
    compatibility_relations(setting, from, to; time_reversal = true) -> CompatibilityRelations
    compatibility_relations(setting, from; time_reversal = true) -> Vector{CompatibilityRelations}
    compatibility_relations(setting; time_reversal = true) -> Vector{CompatibilityRelations}

The compatibility relations from the irreps of the kpoint locus `from` (a
special point such as `"Γ"`, or a line) to those of the line or plane `to`
through it, in the BCS labels of the standard setting `setting`
([`standard_setting`](@ref)): which irreps of `to` each irrep of `from`
subduces onto, e.g. Γ₅⁺ → Δ₃ + Δ₅ along Γ–X of diamond Si. These are the
relations that [`kpath_irreps`](@ref) checks between path neighbors, and
the labels are those of [`bloch_irreps`](@ref) and [`kpoint_locus`](@ref).

The irreps of `to` are evaluated at the free parameters that reach the
kpoint of `from`, so the relations hold also where the translation parts of
non-symmorphic operations give the irreps of a line k-dependent phases.
Without `to`, the relations from `from` to every locus through it with one
more free parameter: the lines through a special point, the planes through a
line. Without `from` either, those of every special point, the table of
compatibility relations between the special points and the lines that
band connectivity is read from. Any pair, e.g. a special point and the
general position `"Ω"`, can still be asked for explicitly.

Greek labels can be typed as their names or BCS abbreviations (`"Gamma"` or
`"GM"`, `"DT"`, `"LD"`, `"SM"`). Spinless: `time_reversal = true` gives the
corep labels.

Throws an `ArgumentError` for an unknown label, or when `to` does not pass
through `from`; the message lists the loci that do.

Requires `using Crystalline, Spglib` (package extension).
"""
function compatibility_relations end

"""
    KpointLocus

The kpoint locus of a kpoint, returned by [`kpoint_locus`](@ref): the set
of kpoints `kv(αβγ) = c + F αβγ` (conventional reciprocal basis of the
standard setting) that share one little group. This is the "k-vector type"
of the BCS Brillouin-zone database (Wintgen's classification, the k-space
analog of a Wyckoff position) and the "k manifold" of ISOTROPY and
Crystalline (`lgirreps`).

# Fields
$(FIELDS)
"""
struct KpointLocus
    """the BCS label, e.g. `"Γ"`, `"Σ"`, `"Ω"`"""
    label::String

    """the values of the free parameters of the locus at the kpoint, those
    of α, β, γ that enter `kv(αβγ)` in that order: empty for a special
    point, one for a line, two for a plane, three for the general position"""
    free_parameters::Vector{Float64}
end

# compact form for tables and CSV fields: `Γ` for a special point, `Σ(0.75)`
# with the free parameters rounded to 4 digits otherwise
function Base.show(io::IO, l::KpointLocus)
    print(io, l.label)
    isempty(l.free_parameters) && return nothing
    return print(io, "(", join((round(x; digits = 4) + 0.0 for x in l.free_parameters), ","), ")")
end

"""
    kpoint_locus(setting, k; atol = 1e-6) -> KpointLocus
    kpoint_label(setting, k; atol = 1e-6) -> String

The kpoint locus ([`KpointLocus`](@ref)) that contains the kpoint `k`, in
the standard setting of the crystal ([`standard_setting`](@ref)), and its
BCS label alone, e.g. `"Γ"`, `"X"`, `"Δ"`. `k` is fractional in the user's
reciprocal basis, as the kpoints of a `.win` or `.isym` file and of
[`kpath_irreps`](@ref). Maximal kpoints, lines, planes and the general
position (`"Ω"`) are all labeled. A kpoint with the same little group as a
line lies on that line: K of an fcc lattice is the end point of Σ, so
`kpoint_locus` returns `"Σ"` with `α = 3/4`.
A `KpointLocus` prints compactly, `Σ(0.75)`, or the label alone for a
special point, so `string(kpoint_locus(setting, k))` labels a kpoint in a
table.

The free parameters are not unique: every member of the star of `k`, shifted
by any reciprocal lattice vector, gives a solution of
`k ≡ Pᵀ W⁻ᵀ kv(αβγ)`. The one returned has the smallest norm, then the
largest components, so it is the same for every member of the star. It
plays the role of the representation domain of the BCS tables, but its
parameter ranges are not guaranteed to match them.

The locus is that of the space group alone, without time reversal: `k` and
`-k` lie on different loci when no operation relates them (`"K"` and `"KA"`
in P3). `atol` is the tolerance on fractional coordinates.

Requires `using Crystalline, Spglib` (package extension).
"""
function kpoint_locus end

function kpoint_label end
@doc (@doc kpoint_locus) kpoint_label
