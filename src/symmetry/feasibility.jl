export wannier_feasibility, WannierFeasibility, isfeasible, infeasible_kpoints

# Pointwise feasibility of a Wannier representation: the per-irrep
# multiplicities m_f ≤ m_w ≤ m_b of the frozen subspace, the Wannier
# representation and the band space at every IBZ kpoint, from the irrep classes of `schur_basis.jl`.

const FeasibilityEntry = @NamedTuple{irrep::String, dim::Int, mf::Int, mw::Int, mb::Int, feasible::Bool}

"""
    WannierFeasibility

Result of [`wannier_feasibility`](@ref): one vector of per-irrep entries
`(irrep, dim, mf, mw, mb, feasible)` per IBZ kpoint, indexable and iterable
like a `Vector` over IBZ kpoints, plus the IBZ kpoint coordinates when the
caller knows them (`nothing` otherwise), their kpoint-locus labels when a
standard setting was given, and the number of little-group operations at
each kpoint. [`isfeasible`](@ref) gives the single verdict; `show` prints a
table.

# Fields
$(FIELDS)
"""
struct WannierFeasibility{T <: Real}
    """per IBZ kpoint, one `(irrep, dim, mf, mw, mb, feasible)` entry per
    irrep: its BCS label (`""` when unlabeled), its dimension and its
    multiplicities in the frozen subspace, the Wannier representation and the
    band space (see [`wannier_feasibility`](@ref))"""
    entries::Vector{Vector{FeasibilityEntry}}

    """the IBZ kpoints in fractional coordinates, when the caller knows them;
    `nothing` otherwise. Only labels the printed table."""
    kpoints_ibz::Union{Nothing, Vector{Vec3{T}}}

    """the kpoint-locus label of every IBZ kpoint, `string(kpoint_locus(setting,
    k))` (`"Γ"`, `"Δ(0.25)"`), when a standard setting was given; `nothing`
    otherwise"""
    klabels::Union{Nothing, Vector{String}}

    """number of little-group operations at each IBZ kpoint"""
    n_littlegroup::Vector{Int}
end

Base.length(r::WannierFeasibility) = length(r.entries)
Base.size(r::WannierFeasibility) = size(r.entries)
Base.getindex(r::WannierFeasibility, i) = r.entries[i]
Base.firstindex(r::WannierFeasibility) = firstindex(r.entries)
Base.lastindex(r::WannierFeasibility) = lastindex(r.entries)
Base.iterate(r::WannierFeasibility, state...) = iterate(r.entries, state...)
Base.eltype(::Type{<:WannierFeasibility}) = Vector{FeasibilityEntry}
Base.keys(r::WannierFeasibility) = keys(r.entries)

"""
    isfeasible(report::WannierFeasibility)
    isfeasible(report, iki)

Whether `m_f ≤ m_w ≤ m_b` holds for every irrep at every IBZ kpoint (or at
kpoint `iki`).
"""
isfeasible(r::WannierFeasibility) = all(isfeasible(r, iki) for iki in eachindex(r.entries))
isfeasible(r::WannierFeasibility, iki::Integer) = all(c.feasible for c in r.entries[iki])

"""IBZ kpoint indices at which the constraint is infeasible."""
infeasible_kpoints(r::WannierFeasibility) = [iki for iki in eachindex(r.entries) if !isfeasible(r, iki)]

function Base.show(io::IO, ::MIME"text/plain", r::WannierFeasibility)
    bad = infeasible_kpoints(r)
    println(
        io, "WannierFeasibility: ", length(r), " IBZ kpoints, ",
        isempty(bad) ? "feasible everywhere" : "infeasible at $(length(bad)) kpoint(s) $(bad)"
    )
    println(io, "  per kpoint: irrep(dimension) (m_f, m_w, m_b), unlabeled ones as d=dimension; ✗ marks m_f ≤ m_w ≤ m_b violated")
    for (iki, rows) in enumerate(r.entries)
        if isnothing(r.kpoints_ibz)
            @printf(io, "  k%-3d", iki)
        else
            @printf(io, "  k%-3d (%7.4f %7.4f %7.4f)", iki, r.kpoints_ibz[iki]...)
        end
        isnothing(r.klabels) || print(io, " ", rpad(r.klabels[iki], 12))
        @printf(io, " |G_k|=%2d :", r.n_littlegroup[iki])
        for c in rows
            name = isempty(c.irrep) ? "d=$(c.dim)" : "$(c.irrep)($(c.dim))"
            @printf(io, "  %s (%d,%d,%d)%s", name, c.mf, c.mw, c.mb, c.feasible ? "" : " ✗")
        end
        iki == length(r.entries) || println(io)
    end
    return nothing
end

"""
    wannier_feasibility(sc, frozen_ibz; included_ibz = trues(size(frozen_ibz)),
                        setting::Union{Nothing, StandardSetting} = nothing,
                        rtol = 1e-3, kpoints_ibz = nothing) -> WannierFeasibility

The pointwise feasibility of the Wannier representation of `sc` (its
orbital representation ``D̃`` and centers) in its band space, given the
frozen states: the per-irrep multiplicity counts of the condition
`m_f ≤ m_w ≤ m_b` at every IBZ kpoint, without throwing. `frozen_ibz` is the
frozen-band mask at the IBZ kpoints, and `included_ibz` that of the states
the band space is made of (all of them by default), as the
`included_states` of a [`SymmetricModel`](@ref). The [`WannierFeasibility`](@ref) holds,
per IBZ kpoint, a vector of named tuples `(dim, mf, mw, mb, feasible)` with
the irrep dimension `dim`, the multiplicities of that irrep in the frozen
subspace (`mf`), the Wannier representation (`mw`), and the band space
(`mb`). Irreps present in the band space but absent from the Wannier
representation are listed with `mw = 0`. The little-group irreps are
identified numerically from the representation matrices in `sc`; the same
`rtol` as [`schur_basis`](@ref) controls the matching. [`isfeasible`](@ref)
gives the single verdict. `kpoints_ibz` only labels the printed table.

With a standard `setting` ([`standard_setting`](@ref), which needs `using
Crystalline, Spglib`), every kpoint carries its kpoint-locus label
([`kpoint_locus`](@ref)) in `klabels`, and every entry the BCS label of its
irrep, at maximal kpoints, lines and planes alike. The irreps are those of
the unitary little group; with time reversal, the ones it pairs (complex
irreps, `Γ₂` with `Γ₃`) or doubles (quaternionic ones) are merged into one
entry per BCS corepresentation (`Γ₂Γ₃`), with the corep's dimension and
multiplicities, as labeled by [`bloch_irreps`](@ref) and
[`induced_irreps`](@ref). Spinful entries stay unlabeled (Crystalline has no
double-group irreps), but their kpoints are labeled.
"""
function wannier_feasibility(
        sc::SymmetryConstraint{T}, frozen_ibz::AbstractMatrix{Bool};
        included_ibz::AbstractMatrix{Bool} = trues(size(frozen_ibz)),
        setting::Union{Nothing, StandardSetting} = nothing, rtol::Real = 1.0e-3, kpoints_ibz = nothing,
    ) where {T}
    rng = MersenneTwister(20260819)
    entries = Vector{Vector{FeasibilityEntry}}(undef, n_kpoints(sc))
    klabels = isnothing(setting) ? nothing : Vector{String}(undef, n_kpoints(sc))
    for iki in 1:n_kpoints(sc)
        classes = vcat(_schur_classes(sc, frozen_ibz, iki, rng; rtol, included_ibz)...)
        rows = FeasibilityEntry[]
        for (ρref, Qos, Qbs, nf) in classes
            mw, mb, mf = length(Qos), length(Qbs), nf
            push!(rows, (irrep = "", dim = size(ρref[1], 1), mf = mf, mw = mw, mb = mb, feasible = mf <= mw <= mb))
        end
        if !isnothing(setting)
            klabels[iki], labels = _feasibility_labels(setting, sc, iki, [first(cl) for cl in classes])
            rows = _merge_coreps(rows, labels)
        end
        entries[iki] = rows
    end
    kpts = isnothing(kpoints_ibz) ? nothing : Vector{Vec3{T}}(collect(kpoints_ibz))
    return WannierFeasibility{T}(entries, kpts, klabels, [length(sc.projector.entries[iki]) for iki in 1:n_kpoints(sc)])
end

# kpoint-locus label of IBZ kpoint `iki` and, per Schur class (its reference
# irrep matrices on the unitary little group), `(irrep, corep, copies,
# corep_dim)` with `copies` the multiplicity of the irrep in its corep, or
# `nothing` when the classes stay unlabeled (band-representation extension)
function _feasibility_labels end

# One entry per BCS corep: the classes of a corep (a complex pair, or a
# quaternionic irrep counted twice) carry m/copies copies of it each, equal
# by time reversal; unlabeled or inconsistent classes keep their own entries.
function _merge_coreps(rows, labels)
    isnothing(labels) && return rows
    merged = FeasibilityEntry[]
    done = falses(length(rows))
    for i in eachindex(rows)
        done[i] && continue
        irrep, corep, _, corep_dim = labels[i]
        members = irrep == "?" ? [i] : [j for j in eachindex(rows) if !done[j] && labels[j][2] == corep]
        ms = [(rows[j].mf, rows[j].mw, rows[j].mb) .÷ labels[j][3] for j in members]
        exact = all(j -> all(iszero, (rows[j].mf, rows[j].mw, rows[j].mb) .% labels[j][3]), members)
        if irrep != "?" && exact && allequal(ms)
            mf, mw, mb = first(ms)
            push!(merged, (irrep = corep, dim = corep_dim, mf = mf, mw = mw, mb = mb, feasible = mf <= mw <= mb))
            done[members] .= true
        else
            push!(merged, merge(rows[i], (irrep = irrep == "?" ? "" : irrep,)))
            done[i] = true
        end
    end
    return merged
end
