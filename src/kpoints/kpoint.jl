export kpoint_mappings, match_kpoints, snap_kpoints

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
- `kpoints`: length-`n_kpts` vector of fractional coordinates, e.g. `Vec3`,
    each point of the uniform Γ-centered mesh `kgrid` exactly once, in any
    order and any coordinate range (e.g. `[0, 1)` or `[-0.5, 0.5)`)
- `kgrid`: length-`3` vector, number of kpoints along each reciprocal lattice vector

# Keyword arguments
- `atol`: tolerance on the fractional coordinates for a kpoint to lie on the mesh

# Return
- `k_xyz`: mapping from linear index to Cartesian index, such that
    `ix, iy, iz = k_xyz[ik]` maps kpoint `kpoints[ik]` to the mesh point
    `[ix - 1, iy - 1, iz - 1] ./ kgrid`, modulo a reciprocal lattice vector
- `xyz_k`: `xyz_k[ikx, iky, ikz]` maps kpoint coordinates `[ikx, iky, ikz]` to kpoint index `ik`
"""
function kpoint_mappings(kpoints::AbstractVector, kgrid::AbstractVector; atol::Real = 1.0e-5)
    n_kpts = prod(kgrid)
    length(kpoints) == n_kpts || throw(
        DimensionMismatch("expected $(n_kpts) kpoints for the mesh $(kgrid), got $(length(kpoints))"),
    )
    n_kx, n_ky, n_kz = kgrid

    k_xyz = zeros(Vec3{Int}, n_kpts)
    xyz_k = zeros(Int, n_kx, n_ky, n_kz)

    for (ik, k) in enumerate(kpoints)
        n = round.(Int, k .* kgrid)
        all(abs.(k .- n ./ kgrid) .<= atol) ||
            throw(ArgumentError("kpoint $ik, $(k), is not on the mesh $(kgrid)"))
        k_xyz[ik] = Vec3(mod.(n, kgrid) .+ 1)
        xyz_k[k_xyz[ik]...] == 0 ||
            throw(ArgumentError("kpoints $(xyz_k[k_xyz[ik]...]) and $ik are the same mesh point"))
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

# Zero-based integer coordinates `n` of the points of the uniform mesh `kgrid`,
# the kpoint being `n ./ kgrid`, in the order of `uniform_kpoints`: ``k_z``
# increases the fastest, then ``k_y``, then ``k_x``.
function _uniform_indices(kgrid::AbstractVector)
    n_kx, n_ky, n_kz = kgrid
    return [Vec3(ikx, iky, ikz) for ikx in 0:(n_kx - 1) for iky in 0:(n_ky - 1) for ikz in 0:(n_kz - 1)]
end

"""
    $(SIGNATURES)

Kpoints of the uniform Γ-centered mesh `kgrid`, in fractional coordinates.
``k_z`` increases the fastest, then ``k_y``, then ``k_x``.

# Arguments
- `kgrid`: length-`3` vector, number of kpoints along each reciprocal lattice vector

# Keyword arguments
- `endpoint`: whether the last point is 1.0 or not, e.g. `[0.0, 1.0]` instead of
    `[0.0, 0.5]`
- `negative`: whether to limit the coordinates in the range of `[-0.5, 0.5)`,
    e.g. `[0.0, 0.25, -0.5, -0.25]` instead of `[0.0, 0.25, 0.5, 0.75]`

!!! note

    If the default keyword arguments are used, this function works just like `kmesh.pl` of wannier90.
"""
function uniform_kpoints(kgrid::AbstractVector{<:Integer}; endpoint::Bool = false, negative::Bool = false)
    any(isone, kgrid) &&
        endpoint &&
        error("cannot have endpoint when kgrid contains 1")

    kpoint_indices = _uniform_indices(kgrid)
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
    snap_kpoints(kpoints, kgrid; atol = 1e-5)
    snap_kpoints(kpoints; atol = 1e-5)

Restore the full precision of the kpoints of a uniform mesh printed with a
few decimals in a file (`0.14285714` for 1/7 in a `.nnkp`, ten decimals in a
`.isym`). With the mesh size `kgrid`, each fractional coordinate is replaced
by the nearest `i / N` of its grid direction, keeping the point's own cell
image; a mesh shifted off ``Γ`` keeps the shift of its first point, so only
the common offset keeps the file's precision. Throws an `ArgumentError` when
a point is farther than `atol` from the mesh. Without `kgrid`, as for the
irreducible points of a `.isym`, which do not reveal the mesh, each
coordinate is replaced by the simplest fraction within `atol`
(`rationalize`), which is the mesh fraction for any mesh of fewer than
about ``1/\\sqrt{2\\,\\mathrm{atol}}`` points per direction.

`read_w90`, `read_w90_ibz`, `KpointNeighbors(nnkp)` and
`BlochSymmetry(isym)` apply this to the `.win`, `.nnkp` and `.isym`
kpoints: a rounding of ``10^{-8}`` in a kpoint enters the phases
``e^{-2πi\\,\\mathbf{k}·\\mathbf{R}}`` of every Fourier sum and symmetry
operation and leaves symmetry defects of order ``10^{-7}`` eV in the
interpolated bands, visible as splittings of protected degeneracies off the
mesh.
"""
function snap_kpoints(kpoints::AbstractVector, kgrid::AbstractVector{<:Integer}; atol::Real = 1.0e-5)
    isempty(kpoints) && throw(ArgumentError("kpoints is empty"))
    length(kgrid) == 3 || throw(DimensionMismatch("kgrid must have 3 entries"))
    N = Vec3{Float64}(kgrid)
    k1 = Vec3{Float64}(first(kpoints))
    shift = k1 - round.(k1 .* N) ./ N
    maximum(abs, shift) <= atol && (shift = zero(Vec3{Float64}))
    return map(kpoints) do k
        k = Vec3{Float64}(k)
        snapped = round.((k - shift) .* N) ./ N + shift
        maximum(abs, k - snapped) <= atol || throw(
            ArgumentError("kpoint $k is not on the $(Tuple(kgrid)) mesh within atol = $atol"),
        )
        snapped
    end
end

function snap_kpoints(kpoints::AbstractVector; atol::Real = 1.0e-5)
    isempty(kpoints) && throw(ArgumentError("kpoints is empty"))
    return map(kpoints) do k
        Vec3{Float64}(rationalize.(Vec3{Float64}(k); tol = atol))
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
        kpoints_recovered = _uniform_indices(kgrid)
    else
        kpoints_recovered = uniform_kpoints(kgrid; endpoint = false)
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
