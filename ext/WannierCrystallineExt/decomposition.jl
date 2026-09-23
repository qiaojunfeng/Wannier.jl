# Non-negative integer decomposition of a maximal-kpoint irrep content into
# the band representations of the maximal Wyckoff positions.

"""
All non-negative integer `c` with `B c = target` and `dims ⋅ c = total`, by
depth-first search over the columns with the multiplicity of each column
bounded by the remaining content; at most `max_solutions`.
"""
function _nonnegative_solutions(B, target, dims, total, max_solutions)
    nrow, ncol = size(B)
    # last column that can still supply row i
    last_supply = [something(findlast(>(0), view(B, i, :)), 0) for i in 1:nrow]
    solutions = Vector{Int}[]
    c = zeros(Int, ncol)
    function search(j, remaining, remaining_dim)
        length(solutions) >= max_solutions && return
        if all(iszero, remaining)
            remaining_dim == 0 && push!(solutions, copy(c))
            return
        end
        j > ncol && return
        any(i -> remaining[i] > 0 && last_supply[i] < j, 1:nrow) && return
        column = view(B, :, j)
        cmax = remaining_dim ÷ dims[j]
        for i in 1:nrow
            column[i] > 0 && (cmax = min(cmax, remaining[i] ÷ column[i]))
        end
        for cj in cmax:-1:0
            c[j] = cj
            search(j + 1, remaining .- cj .* column, remaining_dim - cj * dims[j])
        end
        c[j] = 0
        return
    end
    search(1, collect(target), total)
    return solutions
end

# Site-irrep labels of `calc_bandreps` in the BCS convention: Crystalline
# names some site irreps differently from the BCS tables (B₂g ↔ B₃g at the
# 3f/3g sites of P6/mmm, `E` for the `¹E²E` pair of C₃, ...). A band
# representation whose irrep content equals exactly one BCS elementary band
# representation at the same Wyckoff position takes its label; the others
# (composite ones, absent from the BCS tables) keep Crystalline's.
function _site_irrep_labels(sgnum, brs, time_reversal)
    table = Crystalline.bandreps(sgnum, 3; timereversal = time_reversal, spinful = false, allpaths = false)
    labels = vcat([Crystalline.label.(lgirs) for lgirs in Crystalline.irreps(first(brs).n)]...)
    content(pairs) = Dict(p for p in pairs if p[2] != 0)
    return map(brs) do b
        wyckoff = _wyckoff_label(Crystalline.position(group(b.siteir)))
        mine = content(zip(labels, vcat(multiplicities(b.n)...)))
        hits = [r.label for r in table if r.wyckpos == wyckoff && content(zip(table.irlabs, r.irvec)) == mine]
        length(hits) == 1 ? replace(only(hits), "↑G" => "") : Crystalline.label(b.siteir)
    end
end

function _band_representation_term(b::NewBandRep, site_irrep, multiplicity, index)
    wp = Crystalline.position(group(b.siteir))
    return BandRepresentationTerm(
        _wyckoff_label(wp), b.siteir.pglabel, site_irrep, multiplicity, occupation(b.n), index,
    )
end

function Wannier.decompose_band_representation(
        irreps::MaximalKpointIrreps; max_solutions::Integer = 1000,
        allow_missing_kpoints::Bool = false,
    )
    if !isempty(irreps.missing_klabels)
        allow_missing_kpoints || throw(
            ArgumentError(
                "the mesh misses the maximal kpoints $(join(irreps.missing_klabels, ", ")); the " *
                    "decomposition is under-determined. Use a mesh that contains them, or pass " *
                    "`allow_missing_kpoints = true`",
            ),
        )
        @warn "decomposing without the maximal kpoints $(join(irreps.missing_klabels, ", "))"
    end
    sgnum = irreps.setting.space_group_number
    brs = calc_bandreps(sgnum, Val(3); timereversal = irreps.time_reversal)
    rows, target = Tuple{Int, Int}[], Int[]
    for (ik, lgirs) in enumerate(Crystalline.irreps(first(brs).n))
        i = findfirst(==(klabel(first(lgirs))), irreps.klabels)
        isnothing(i) && continue
        content = Dict(irreps.irreps[i])
        labels = Crystalline.label.(lgirs)
        issubset(keys(content), labels) || throw(ArgumentError("irrep labels $(collect(keys(content))) at $(irreps.klabels[i]) are not those of space group $sgnum"))
        for (a, l) in enumerate(labels)
            push!(rows, (ik, a))
            push!(target, get(content, l, 0))
        end
    end
    B = [multiplicities(b.n)[ik][a] for (ik, a) in rows, b in brs]
    dims = [occupation(b.n) for b in brs]
    solutions = _nonnegative_solutions(B, target, dims, irreps.dimension, max_solutions)
    length(solutions) >= max_solutions && @warn "stopped at max_solutions = $max_solutions decompositions"
    sort!(solutions; by = c -> (count(>(0), c), sum(c), findall(>(0), c)))
    site_irreps = _site_irrep_labels(sgnum, brs, irreps.time_reversal)
    return map(solutions) do c
        terms = [_band_representation_term(brs[j], site_irreps[j], c[j], j) for j in eachindex(c) if c[j] > 0]
        BandRepresentationCombination(sgnum, irreps.time_reversal, irreps.dimension, terms)
    end
end
