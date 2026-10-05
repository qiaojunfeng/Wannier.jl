export wannier_feasibility, WannierFeasibility, isfeasible, infeasible_kpoints

# Pointwise feasibility of a Wannier representation: the per-irrep
# multiplicities m_f ≤ m_w ≤ m_b of the frozen subspace, the Wannier
# representation and the band space at every IBZ kpoint, from the irrep classes of `schur_basis.jl`.

const FeasibilityEntry = @NamedTuple{dim::Int, mf::Int, mw::Int, mb::Int, feasible::Bool}

"""
    WannierFeasibility

Result of [`wannier_feasibility`](@ref): one vector of per-irrep entries
`(dim, mf, mw, mb, feasible)` per IBZ kpoint, indexable and iterable like a
`Vector` over IBZ kpoints, plus the IBZ kpoint coordinates when the caller
knows them (`nothing` otherwise) and the number of little-group operations at
each kpoint. [`isfeasible`](@ref) gives the single verdict; `show` prints a
table.

# Fields
$(FIELDS)
"""
struct WannierFeasibility{T <: Real}
    """per IBZ kpoint, one `(dim, mf, mw, mb, feasible)` entry per irrep: the
    irrep dimension and its multiplicities in the frozen subspace, the target
    Wannier representation and the band space (see
    [`wannier_feasibility`](@ref))"""
    entries::Vector{Vector{FeasibilityEntry}}

    """the IBZ kpoints in fractional coordinates, when the caller knows them;
    `nothing` otherwise. Only labels the printed table."""
    kpoints_ibz::Union{Nothing, Vector{Vec3{T}}}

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
    println(io, "  per kpoint: irrep (m_f, m_w, m_b) with dimension d; ✗ marks m_f ≤ m_w ≤ m_b violated")
    for (iki, rows) in enumerate(r.entries)
        if isnothing(r.kpoints_ibz)
            @printf(io, "  k%-3d", iki)
        else
            @printf(io, "  k%-3d (%7.4f %7.4f %7.4f)", iki, r.kpoints_ibz[iki]...)
        end
        @printf(io, " |G_k|=%2d :", r.n_littlegroup[iki])
        for c in rows
            @printf(io, "  d=%d (%d,%d,%d)%s", c.dim, c.mf, c.mw, c.mb, c.feasible ? "" : " ✗")
        end
        iki == length(r.entries) || println(io)
    end
    return nothing
end

"""
    wannier_feasibility(sc, frozen_ibz; rtol = 1e-3, kpoints_ibz = nothing) -> WannierFeasibility

The pointwise feasibility of the Wannier representation of `sc` (its
orbital representation ``D̃`` and centers) in its band space, given the
frozen states: the per-irrep multiplicity counts of the condition
`m_f ≤ m_w ≤ m_b` at every IBZ kpoint, without throwing. `frozen_ibz` is the
frozen-band mask at the IBZ kpoints. The [`WannierFeasibility`](@ref) holds,
per IBZ kpoint, a vector of named tuples `(dim, mf, mw, mb, feasible)` with
the irrep dimension `dim`, the multiplicities of that irrep in the frozen
subspace (`mf`), the Wannier representation (`mw`), and the band space
(`mb`). Irreps present in the band space but absent from the Wannier
representation are listed with `mw = 0`. The little-group irreps are
identified numerically from the representation matrices in `sc`; the same
`rtol` as [`schur_basis`](@ref) controls the matching. [`isfeasible`](@ref)
gives the single verdict. `kpoints_ibz` only labels the printed table.
"""
function wannier_feasibility(
        sc::SymmetryConstraint{T}, frozen_ibz::AbstractMatrix{Bool};
        rtol::Real = 1.0e-3, kpoints_ibz = nothing,
    ) where {T}
    rng = MersenneTwister(20260819)
    entries = Vector{Vector{FeasibilityEntry}}(undef, n_kpoints(sc))
    for iki in 1:n_kpoints(sc)
        classes, band_only = _schur_classes(sc, frozen_ibz, iki, rng; rtol)
        rows = FeasibilityEntry[]
        for (ρref, Qos, Qbs, nf) in vcat(classes, band_only)
            mw, mb, mf = length(Qos), length(Qbs), nf
            push!(rows, (dim = size(ρref[1], 1), mf = mf, mw = mw, mb = mb, feasible = mf <= mw <= mb))
        end
        entries[iki] = rows
    end
    kpts = isnothing(kpoints_ibz) ? nothing : Vector{Vec3{T}}(collect(kpoints_ibz))
    return WannierFeasibility{T}(entries, kpts, [length(sc.projector.entries[iki]) for iki in 1:n_kpoints(sc)])
end
