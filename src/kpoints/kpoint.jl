export get_kpoint_mappings, match_kpoints

"""
    match_kpoints(kpoints_a, kpoints_b; atol = 1e-6) -> Vector{Int}

Index `mapping` with `kpoints_b[mapping[i]]` equivalent to `kpoints_a[i]`
modulo a reciprocal lattice vector (fractional coordinates, see
[`isequivalent`](@ref)). Errors when some kpoint of `kpoints_a` has no image in
`kpoints_b`. Use it to compare quantities computed on two orderings of the
same mesh, for example a directly computed full mesh against one reconstructed
from the IBZ.
"""
function match_kpoints(kpoints_a::AbstractVector, kpoints_b::AbstractVector; atol::Real = 1.0e-6)
    mapping = Vector{Int}(undef, length(kpoints_a))
    for (ia, ka) in enumerate(kpoints_a)
        ib = findfirst(isequivalent(ka; atol = float(atol)), kpoints_b)
        isnothing(ib) && error("kpoint $ia = $ka of the first mesh has no equivalent in the second mesh")
        mapping[ia] = ib
    end
    return mapping
end

"""
    $(SIGNATURES)

Get the mappings between kpoint indices and kpoint coordinates.

# Arguments
- `kpoints`: length-`n_kpts` vector of fractional coordinates, e.g. `Vec3`.
    The kpoint fractional coordinates should be
    `[(ikx - 1)/n_kx, (iky - 1)/n_ky, (ikz - 1)/n_kz]` where `n_kx, n_ky, n_kz = kgrid`
    are the number of kpoints along each reciprocal lattice vector, and
    `ikx`, `iky`, `ikz` are integers in `1:n_kx`, `1:n_ky`, `1:n_kz`, respectively.
- `kgrid`: length-`3` vector, number of kpoints along each reciprocal lattice vector

# Return
- `k_xyz`: mapping from linear index to Cartesian index, such that
    `ix, iy, iz = k_xyz[ik]` maps kpoint `kpoints[ik]` to kpoint fractional coordinate
    `[ix, iy, iz] ./ kgrid`
- `xyz_k`: `xyz_k[ikx, iky, ikz]` maps kpoint coordinates `[ikx, iky, ikz]` to kpoint index `ik`
"""
function get_kpoint_mappings(kpoints::AbstractVector, kgrid::AbstractVector)
    n_kpts = prod(kgrid)
    n_kx, n_ky, n_kz = kgrid
    dk = Vec3(1 / n_kx, 1 / n_ky, 1 / n_kz)

    kpoints_int = map(kpoints) do k
        t = round.(Int, k ./ dk)
        # I assume the fractional kpoints are in [0, 1), so plus 1 to make sure
        # the integer indices are in 1:n_k
        t = mod.(t, kgrid) .+ 1
        return t
    end

    k_xyz = zeros(Vec3{Int}, n_kpts)
    xyz_k = zeros(Int, n_kx, n_ky, n_kz)

    for ik in 1:n_kpts
        k_xyz[ik] = Vec3(kpoints_int[ik]...)
        xyz_k[k_xyz[ik]...] = ik
    end

    return k_xyz, xyz_k
end

"""
    $(SIGNATURES)

Make a supercell of points by translating it along 3 directions.

# Arguments
- `points`: length-`n_pts` vector, each element is a length-`3` vector of
    coordinates, e.g. `Vec3`
- `replica`: length-`3` vector of range, or an integer; number of repetitions
    along ±x, ±y, ±z directions

# Return
- `supercell`: a length-`n_cells * n_pts` vector of `Vec3` for each point in the
    supercell, where `n_cells` is the number of replica and `n_pts` is the number
    of points in `points`. e.g., if `replica` is a number, then there are
    `(2*replica + 1)^3` cells.
- `translations`: the translation vectors (w.r.t. the original point in `points`)
    for each point in the `supercell`
"""
function make_supercell(
        points::AbstractVector, replica::AbstractVector{R}
    ) where {R <: AbstractRange}
    n_pts = length(points)
    @assert n_pts > 0 "points is empty"
    @assert length(replica) == 3 "replica must be length-3 vector"

    rep_x, rep_y, rep_z = replica
    n_cells = length(rep_x) * length(rep_y) * length(rep_z)

    T = eltype(points[1])
    supercell = zeros(Vec3{T}, n_cells * n_pts)
    translations = zeros(Vec3{Int}, n_cells * n_pts)

    counter = 1
    for ix in rep_x
        for iy in rep_y
            for iz in rep_z
                for i in 1:n_pts
                    supercell[counter] = Vec3(points[i]) + Vec3(ix, iy, iz)
                    translations[counter] = Vec3(ix, iy, iz)
                    counter += 1
                end
            end
        end
    end

    return supercell, translations
end

function make_supercell(points::AbstractVector, replica::Integer = 5)
    return make_supercell(
        points, [(-replica):replica, (-replica):replica, (-replica):replica]
    )
end

"""
    $(SIGNATURES)

Get the kpoint integer indices from a kpoint grid.

# Arguments
- `kgrid`: length-`3` vector, number of kpoints along each reciprocal lattice vector
- `contain_zero`: whether to include 0 or 1 in the returned indices

# Return
- `kpoint_indices`: length-`n_kpts` vector of `Vec3{Int}` for each kpoint index
    in the kpoint grid. ``k_z`` increases the fastest, then ``k_y``, then ``k_x``.

See also [`get_kpoints`](@ref).
"""
function get_kpoint_indices(kgrid::AbstractVector; contain_zero::Bool = false)
    n_kx, n_ky, n_kz = kgrid
    n_kpts = prod(kgrid)

    kpoint_indices = zeros(Vec3{Int}, n_kpts)
    counter = 1
    if contain_zero
        x_range = 0:(n_kx - 1)
        y_range = 0:(n_ky - 1)
        z_range = 0:(n_kz - 1)
    else
        x_range = 1:n_kx
        y_range = 1:n_ky
        z_range = 1:n_kz
    end
    for ikx in x_range
        for iky in y_range
            for ikz in z_range
                kpoint_indices[counter] = Vec3(ikx, iky, ikz)
                counter += 1
            end
        end
    end

    return kpoint_indices
end

"""
    $(SIGNATURES)

Generate list of kpoint coordinates from kpoint grid.

# Arguments
- `kgrid`: length-`3` vector, number of kpoints along each reciprocal lattice vector

# Keyword arguments
- `endpoint`: whether the last point is 1.0 or not, e.g. `[0.0, 1.0]` instead of
    `[0.0, 0.5]`
- `negative`: whether to limit the coordinates in the range of `[-0.5, 0.5)`,
    e.g. `[0.0, 0.25, -0.5, -0.25]` instead of `[0.0, 0.25, 0.5, 0.75]`

See also [`get_kpoint_indices`](@ref).

!!! note

    If the default keyword arguments are used, this function works just like `kmesh.pl` of wannier90.
"""
function get_kpoints(kgrid::AbstractVector{<:Integer}; endpoint::Bool = false, negative::Bool = false)
    any(isone, kgrid) &&
        endpoint &&
        error("cannot have endpoint when kgrid contains 1")

    kpoint_indices = get_kpoint_indices(kgrid; contain_zero = true)
    denom = Vec3(kgrid)
    if endpoint
        denom = Vec3(kgrid) .- 1
    end

    kpts = map(kpoint_indices) do k
        k ./ denom
    end
    if negative
        kpts = map(kpts) do k
            Vec3((k .+ 0.5) .% 1 .- 0.5)
        end
    end
    return kpts
end

"""
    $(SIGNATURES)

Sort points such that z increases the fastest, then y, then x.

# Arguments
- `points`: (often kpoints) length-`n_kpts` vector of fractional coordinates,
    e.g. `Vec3`
"""
function sort_points(points::AbstractVector)
    return sort(points)
end

"""
    $(SIGNATURES)

Rationalize the coordinates of points.

This is useful in cases where the input kpoints coordinates are inexact due to
floating point representation, e.g.
`[0.5000000001, 0.0, 0.0]` instead of `[0.5, 0, 0]`.

# Arguments
- `points`: usually kpoints in fractional coordinates
"""
function rationalize_points(points::AbstractVector; atol::Real = 1.0e-5)
    return map(points) do p
        rationalize.(p; tol = atol)
    end
end

"""
    $(SIGNATURES)

Guess kgrid from list of kpoint coordinates.

Input `kpoints` has size `3 * n_kpts`, where `n_kpts = nkx * nky *  nkz`,
output `[nkx, nky, nkz]`.

# Arguments
- `kpoints`: length-`n_kpts`, fractional coordiantes

# Keyword arguments
- `atol`: absolute tolerance for comparing kpoint coordinates
"""
function guess_kgrid(kpoints::AbstractVector; atol = 1.0e-5)
    @assert length(kpoints) > 0 "kpoints is empty"

    # Move negative kpoints to [0, 1) range
    kpoints = map(kpoints) do k
        Vec3(mod.(k, 1))
    end

    kpoints_rationalized = rationalize_points(kpoints; atol)
    kgrid = map(1:3) do i
        maximum(denominator.(k[i] for k in kpoints_rationalized))
    end
    if prod(kgrid) != length(kpoints)
        error("kgrid and kpoints do not match")
    end

    # do some sanity check to be very safe
    if eltype(kpoints[1]) <: Integer
        kpoints_recovered = get_kpoint_indices(kgrid; contain_zero = true)
    else
        kpoints_recovered = get_kpoints(kgrid; endpoint = false)
    end
    # Note that I need to sort the `kpoints_rationalized`, otherwise if
    # there exists e.g. 1e-10 floating point inexactness, the sort would
    # take this into account and return different ordering than the
    # `kpoints_recovered` which is exact.
    kpoints_rationalized_sorted = sort_points(kpoints_rationalized)
    kpoints_recovered_sorted = sort_points(kpoints_recovered)

    # if they are shifted by a constant, then our guess is fine
    diff = kpoints_rationalized_sorted .- kpoints_recovered_sorted
    diff .-= Ref(diff[1])
    if !all(isapprox.(diff, Ref([0, 0, 0]); atol))
        error("cannot guess kgrid from kpoint coordinates")
    end

    return kgrid
end
