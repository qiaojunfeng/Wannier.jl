using NearestNeighbors: KDTree, knn

export WignerSeitz, MinimumDistance

# R-space schemes of a `TightBindingModel`: an `RSpaceScheme` (WS or MDRS)
# chooses the R-vector representatives of each quotient vector of the kpoint
# grid, and its internal selection adapter owns the quotient-cell weights. Both
# adapters expose the same three operations to construction.jl:
# `_quotient_vectors`, `_representative_vectors`, and `_apply_Rspace_selection`.

abstract type RSpaceScheme end

"""
Select R-vector representatives in the Wigner--Seitz cell.

# Fields
$(FIELDS)
"""
struct WignerSeitz{T <: Real} <: RSpaceScheme
    """distance tolerance for equidistant representatives, in Å (wannier90
    `ws_distance_tol`)"""
    atol::T

    """search size: supercell translations up to `max_cell` in each direction
    are searched, nonnegative (wannier90 `ws_search_size`)"""
    max_cell::Int

    function WignerSeitz(atol::T, max_cell::Integer) where {T <: Real}
        max_cell >= 0 || throw(ArgumentError("max_cell must be nonnegative"))
        return new{T}(atol, Int(max_cell))
    end
end

function WignerSeitz(
        ;
        atol::Real = default_w90_ws_distance_tol(),
        max_cell::Integer = default_w90_ws_search_size(),
    )
    return WignerSeitz(float(atol), Int(max_cell))
end

"""
Select the nearest R-vector representatives for each Wannier-orbital pair.

# Fields
$(FIELDS)
"""
struct MinimumDistance{T <: Real} <: RSpaceScheme
    """distance tolerance for equidistant representatives, in Å (wannier90
    `ws_distance_tol`)"""
    atol::T

    """search size: supercell translations up to `max_cell` in each direction
    are searched, nonnegative (wannier90 `ws_search_size`)"""
    max_cell::Int

    function MinimumDistance(atol::T, max_cell::Integer) where {T <: Real}
        max_cell >= 0 || throw(ArgumentError("max_cell must be nonnegative"))
        return new{T}(atol, Int(max_cell))
    end
end

function MinimumDistance(
        ;
        atol::Real = default_w90_ws_distance_tol(),
        max_cell::Integer = default_w90_ws_search_size(),
    )
    return MinimumDistance(float(atol), Int(max_cell))
end

"""
Wigner--Seitz selection of the R-vectors of a kpoint grid (the
[`WignerSeitz`](@ref) scheme): each quotient vector carries one coefficient,
divided by its degeneracy.

# Fields
$(FIELDS)
"""
struct _WignerSeitzSelection
    """R-vectors inside the Wigner--Seitz cell of the kpoint-grid supercell,
    including its boundary, in integer fractional coordinates"""
    quotient_vectors::Vector{Vec3{Int}}

    """number of supercell translations equidistant with each quotient vector
    (positive); the coefficient of each quotient vector is divided by it"""
    degeneracies::Vector{Int}

    function _WignerSeitzSelection(
            quotient_vectors::AbstractVector,
            degeneracies::AbstractVector{<:Integer},
        )
        length(quotient_vectors) == length(degeneracies) ||
            throw(DimensionMismatch("R-vector and degeneracy counts differ"))
        all(>(0), degeneracies) ||
            throw(ArgumentError("R-vector degeneracies must be positive"))
        return new(Vector{Vec3{Int}}(quotient_vectors), Vector{Int}(degeneracies))
    end
end

"""
One contribution to a representative vector of a `_MinimumDistanceSelection`:
the `(row, column)` element of the coefficient at quotient vector
`quotient_index`, divided by `denominator`.

# Fields
$(FIELDS)
"""
struct _MinimumDistanceContribution
    """index into the quotient vectors of the source coefficient"""
    quotient_index::Int

    """Wannier-function row index `m` of the element"""
    row::Int

    """Wannier-function column index `n` of the element"""
    column::Int

    """weight denominator: the Wigner--Seitz degeneracy of the quotient vector
    times the number of tied minimum-distance translations of the pair"""
    denominator::Int
end

"""
Minimum-distance replica selection (the [`MinimumDistance`](@ref) scheme,
Wannier90 `use_ws_distance`): for each quotient vector R and orbital pair
(m, n), the supercell translations T that minimize |R + T + τ_n − τ_m| share
its coefficient.

# Fields
$(FIELDS)
"""
struct _MinimumDistanceSelection
    """the Wigner--Seitz quotient vectors, in integer fractional coordinates"""
    quotient_vectors::Vector{Vec3{Int}}

    """the distinct `R + T` over all quotient vectors, pairs and selected
    translations, in integer fractional coordinates; the R-vectors of the
    selected coefficients"""
    representative_vectors::Vector{Vec3{Int}}

    """for each representative vector, the list of its contributions"""
    contributions::Vector{Vector{_MinimumDistanceContribution}}
end

_quotient_vectors(selection::_WignerSeitzSelection) = selection.quotient_vectors
_quotient_vectors(selection::_MinimumDistanceSelection) = selection.quotient_vectors
_representative_vectors(selection::_WignerSeitzSelection) = selection.quotient_vectors
_representative_vectors(selection::_MinimumDistanceSelection) =
    selection.representative_vectors

function _validate_Rspace_inputs(lattice, grid_size)
    size(lattice) == (3, 3) || throw(ArgumentError("lattice must be a 3 × 3 matrix"))
    length(grid_size) == 3 || throw(ArgumentError("k-point grid size must have length three"))
    all(>(0), grid_size) || throw(ArgumentError("k-point grid sizes must be positive"))
    return nothing
end

function _wigner_seitz_selection(
        lattice::AbstractMatrix,
        grid_size;
        atol::Real,
        max_cell::Integer,
    )
    _validate_Rspace_inputs(lattice, grid_size)

    origin = Vec3(0, 0, 0)
    quotient_cell, _ = make_supercell(
        [origin], [0:(size - 1) for size in grid_size]
    )
    candidates, translations = make_supercell(
        quotient_cell, [((-max_cell):max_cell) * size for size in grid_size]
    )
    candidates = sort_points(candidates)
    candidate_cartesian = map(vector -> lattice * vector, candidates)
    translations = unique(translations)
    translation_cartesian = map(vector -> lattice * vector, translations)

    tree = KDTree(translation_cartesian)
    number_neighbors = min(8, length(translation_cartesian))
    nearest_indices, nearest_distances = knn(
        tree, candidate_cartesian, number_neighbors, true
    )
    origin_index = findfirst(==(origin), translations)
    isnothing(origin_index) && error("R-space search does not contain the origin")

    quotient_vectors = Vec3{Int}[]
    degeneracies = Int[]
    for (candidate_index, vector) in enumerate(candidate_cartesian)
        nearest_index = nearest_indices[candidate_index][1]
        nearest_distance = nearest_distances[candidate_index][1]
        if nearest_index != origin_index &&
                abs(nearest_distance - norm(vector)) >= atol
            continue
        end

        push!(quotient_vectors, candidates[candidate_index])
        degeneracy = count(
            distance -> abs(distance - nearest_distance) < atol,
            nearest_distances[candidate_index],
        )
        push!(degeneracies, degeneracy)
    end
    return _WignerSeitzSelection(quotient_vectors, degeneracies)
end

function _minimum_distance_translations(
        lattice::AbstractMatrix,
        grid_size,
        fractional_centers::AbstractVector,
        quotient_vectors::AbstractVector;
        atol::Real,
        max_cell::Integer,
    )
    isempty(fractional_centers) &&
        throw(ArgumentError("minimum-distance selection needs Wannier centers"))
    n_wann = length(fractional_centers)
    number_quotient_vectors = length(quotient_vectors)
    grid = Vec3{Int}(grid_size)

    # Minimum-distance replica selection (Wannier90 `use_ws_distance`): for each
    # quotient vector R and orbital pair (m, n), keep the supercell translations T
    # that minimize |R + T + τ_n − τ_m|, sharing the weight among ties.
    #
    # Two observations make this cheap. First, the answer depends on the pair
    # only through the center difference τ_n − τ_m, so orbitals on one site (and
    # spinor partners) are searched once: ZrSiS has 56 WFs on 6 sites, hence 36
    # distinct differences instead of 3136 pairs. Second, the nearest supercell
    # point is found by rounding the supercell-fractional coordinates and
    # checking a small neighbor box, instead of a k-nearest-neighbor query over
    # a (2 max_cell + 3)^3 candidate cloud per pair. Together this replaced a
    # ~10 min single-thread search for a 56-WF, 7x7x5 model by a fraction of a
    # second, with identical replica sets and weights.
    difference_indices = Dict{Vec3{Float64}, Int}()
    differences = Vec3{Float64}[]
    pair_difference = Matrix{Int}(undef, n_wann, n_wann)
    for column in 1:n_wann, row in 1:n_wann
        difference = Vec3{Float64}(fractional_centers[column] - fractional_centers[row])
        pair_difference[row, column] = get!(difference_indices, difference) do
            push!(differences, difference)
            return length(differences)
        end
    end

    supercell = Mat3{Float64}(lattice * Diagonal(grid))
    supercell_inverse = inv(supercell)
    translations_by_difference = Matrix{Vector{Vec3{Int}}}(
        undef, length(differences), number_quotient_vectors
    )
    Threads.@threads for quotient_index in 1:number_quotient_vectors
        quotient_vector = quotient_vectors[quotient_index]
        for (difference_index, difference) in enumerate(differences)
            displacement = lattice * (quotient_vector + difference)
            translations_by_difference[difference_index, quotient_index] =
                _nearest_supercell_translations(
                displacement, supercell, supercell_inverse, grid;
                atol, max_radius = max_cell + 1,
            )
        end
    end

    selected_translations = Array{Vector{Vec3{Int}}, 3}(
        undef, n_wann, n_wann, number_quotient_vectors
    )
    for quotient_index in 1:number_quotient_vectors,
            column in 1:n_wann, row in 1:n_wann

        selected_translations[row, column, quotient_index] =
            translations_by_difference[pair_difference[row, column], quotient_index]
    end
    return selected_translations
end

"""
Supercell translations `T = N k` that bring `displacement` closest to the origin,
including every tie within `atol`, returned in lattice units.

The nearest supercell point is guessed by rounding the fractional supercell
coordinates and refined over the offsets `(-r:r)^3`; `r` grows while a minimizer
sits on the box boundary, so skewed supercells stay exact without a full
neighbor search.
"""
function _nearest_supercell_translations(
        displacement::AbstractVector,
        supercell::AbstractMatrix,
        supercell_inverse::AbstractMatrix,
        grid::Vec3{Int};
        atol::Real,
        max_radius::Integer,
    )
    # Rounding gives the nearest supercell point for an orthogonal supercell; for
    # skewed cells the true minimizer (or a tie) may sit a few cells away, so the
    # box grows while a minimizer touches its boundary. `max_radius` mirrors the
    # search size of the former brute-force candidate cloud.
    guess = Vec3{Int}(-round.(Int, supercell_inverse * displacement))
    distance(offset) = norm(displacement + supercell * (guess + offset))
    radius = 1
    while true
        # two passes over the box, without temporaries: the minimum, then the ties
        minimum_distance = Inf
        for k3 in (-radius):radius, k2 in (-radius):radius, k1 in (-radius):radius
            minimum_distance = min(minimum_distance, distance(Vec3{Int}(k1, k2, k3)))
        end
        on_boundary = false
        for k3 in (-radius):radius, k2 in (-radius):radius, k1 in (-radius):radius
            offset = Vec3{Int}(k1, k2, k3)
            distance(offset) - minimum_distance < atol || continue
            on_boundary |= maximum(abs, offset) == radius
        end
        if !on_boundary || radius >= max_radius
            ties = Vec3{Int}[]
            for k3 in (-radius):radius, k2 in (-radius):radius, k1 in (-radius):radius
                offset = Vec3{Int}(k1, k2, k3)
                distance(offset) - minimum_distance < atol && push!(ties, (guess + offset) .* grid)
            end
            return ties
        end
        radius += 1
    end
    return
end

function _minimum_distance_selection(
        wigner_seitz::_WignerSeitzSelection,
        selected_translations::AbstractArray{<:AbstractVector, 3},
        translation_degeneracies::AbstractArray{<:Integer, 3},
    )
    quotient_vectors = wigner_seitz.quotient_vectors
    number_quotient_vectors = length(quotient_vectors)
    size(selected_translations, 3) == number_quotient_vectors ||
        throw(DimensionMismatch("translation and quotient-vector counts differ"))
    n_wann = size(selected_translations, 1)
    size(selected_translations, 2) == n_wann ||
        throw(DimensionMismatch("minimum-distance translation matrices must be square"))
    size(translation_degeneracies) == size(selected_translations) ||
        throw(DimensionMismatch("translation and degeneracy shapes differ"))

    representative_vectors = Vec3{Int}[]
    representative_indices = Dict{Vec3{Int}, Int}()
    contributions = Vector{Vector{_MinimumDistanceContribution}}()
    for (quotient_index, quotient_vector) in enumerate(quotient_vectors)
        quotient_degeneracy = wigner_seitz.degeneracies[quotient_index]
        for column in 1:n_wann, row in 1:n_wann
            translations = selected_translations[row, column, quotient_index]
            translation_degeneracy =
                translation_degeneracies[row, column, quotient_index]
            translation_degeneracy > 0 ||
                throw(ArgumentError("minimum-distance translation sets cannot be empty"))
            length(translations) == translation_degeneracy || throw(
                ArgumentError(
                    "the number of minimum-distance translations must match its degeneracy",
                ),
            )
            denominator = quotient_degeneracy * translation_degeneracy
            for translation in translations
                vector = Vec3{Int}(quotient_vector + translation)
                representative_index = get!(representative_indices, vector) do
                    push!(representative_vectors, vector)
                    push!(contributions, _MinimumDistanceContribution[])
                    return length(representative_vectors)
                end
                push!(
                    contributions[representative_index],
                    _MinimumDistanceContribution(
                        quotient_index, row, column, denominator
                    ),
                )
            end
        end
    end
    return _MinimumDistanceSelection(
        copy(quotient_vectors), representative_vectors, contributions
    )
end

function _Rspace_selection(
        lattice,
        grid_size,
        fractional_centers,
        scheme::WignerSeitz;
        atol = scheme.atol,
        max_cell = scheme.max_cell,
    )
    return _wigner_seitz_selection(lattice, grid_size; atol, max_cell)
end

function _Rspace_selection(
        lattice,
        grid_size,
        fractional_centers,
        scheme::MinimumDistance;
        atol = scheme.atol,
        max_cell = scheme.max_cell,
    )
    wigner_seitz = _wigner_seitz_selection(lattice, grid_size; atol, max_cell)
    translations = _minimum_distance_translations(
        lattice,
        grid_size,
        fractional_centers,
        wigner_seitz.quotient_vectors;
        atol,
        max_cell,
    )
    translation_degeneracies = map(length, translations)
    return _minimum_distance_selection(
        wigner_seitz, translations, translation_degeneracies
    )
end

function _apply_Rspace_selection(
        selection::_WignerSeitzSelection,
        quotient_coefficients::AbstractArray,
    )
    number_dimensions = ndims(quotient_coefficients)
    size(quotient_coefficients, number_dimensions) == length(selection.quotient_vectors) ||
        throw(DimensionMismatch("coefficient and quotient-vector counts differ"))
    selected = similar(quotient_coefficients)
    for quotient_index in eachindex(selection.quotient_vectors)
        source = selectdim(quotient_coefficients, number_dimensions, quotient_index)
        destination = selectdim(selected, number_dimensions, quotient_index)
        destination .= source ./ selection.degeneracies[quotient_index]
    end
    return selected
end

function _apply_Rspace_selection(
        selection::_MinimumDistanceSelection,
        quotient_coefficients::AbstractArray,
    )
    number_dimensions = ndims(quotient_coefficients)
    n_wann = size(quotient_coefficients, 1)
    size(quotient_coefficients, 2) == n_wann ||
        throw(DimensionMismatch("the two Wannier matrix dimensions must be equal"))
    size(quotient_coefficients, number_dimensions) == length(selection.quotient_vectors) ||
        throw(DimensionMismatch("coefficient and quotient-vector counts differ"))

    components = Tuple(size(quotient_coefficients)[3:(end - 1)])
    n_comps = prod(components; init = 1)
    packed_source = reshape(
        quotient_coefficients,
        n_wann,
        n_wann,
        n_comps,
        length(selection.quotient_vectors),
    )
    packed_selected = zeros(
        eltype(quotient_coefficients),
        n_wann,
        n_wann,
        n_comps,
        length(selection.representative_vectors),
    )
    for (representative_index, entries) in enumerate(selection.contributions)
        for entry in entries
            source = view(
                packed_source,
                entry.row,
                entry.column,
                :,
                entry.quotient_index,
            )
            destination = view(
                packed_selected,
                entry.row,
                entry.column,
                :,
                representative_index,
            )
            destination .+= source ./ entry.denominator
        end
    end
    return reshape(
        packed_selected,
        n_wann,
        n_wann,
        components...,
        length(selection.representative_vectors),
    )
end
