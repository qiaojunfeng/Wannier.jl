export IrreducibleKpoints

# The symmetry reduction of a uniform Γ-centered k mesh: the orbit
# representatives (the IBZ of the mesh), their weights, and the table that
# reconstructs a quantity on the full mesh from the representatives. Index
# conventions: `fbz2ibz[ikf] = (iki, ig)` means that
# `symops[ig]` applied to `kpoints[iki]` is `kpoints_fbz[ikf]`, modulo a
# reciprocal lattice vector. The full-mesh list is the caller's, in any order
# and coordinate range: the orbits are found on the integer mesh coordinates
# `n = k .* kgrid (mod kgrid)` of `kpoint_mappings`, which depend on neither.

"""
Symmetry reduction of a uniform Γ-centered k mesh under a set of symmetry
operations: the irreducible kpoints, their weights, and the reconstruction
table of the full mesh, in the order of the full-mesh kpoint list it was
built from.

Constructed with `IrreducibleKpoints(kgrid, symops)`, optionally with that
list as a third argument and given representatives as a fourth, or, for a
symmetrized [`TightBindingModel`](@ref),
`IrreducibleKpoints(tb, kgrid)`. [`interpolate`](@ref) accepts it in place of
a kpoint list and evaluates the observables on the irreducible points only,
then reconstructs the full mesh.

# Fields
$(FIELDS)
"""
struct IrreducibleKpoints{T <: Real}
    """size of the uniform mesh along the three reciprocal lattice vectors"""
    kgrid::Vec3{Int}

    """the symmetry operations the mesh was reduced with, each acting on
    fractional kpoints as `rotate_kpoint`, `k ↦ Wk k`, negated when antiunitary"""
    symops::Vector{SymOp}

    """the full-mesh kpoints in fractional coordinates, in the order and the
    coordinate range they were given in, the index space of `fbz2ibz`"""
    kpoints_fbz::Vector{Vec3{T}}

    """the irreducible kpoints, `kpoints_fbz[ibz2fbz]`: one representative of
    each orbit, the full-mesh kpoint of lowest index unless given"""
    kpoints::Vector{Vec3{T}}

    """weight of each irreducible kpoint, the size of its orbit divided by
    the number of mesh points; the weights sum to one"""
    weights::Vector{T}

    """for every full-mesh kpoint `ikf`, the pair `(iki, ig)` such that
    `symops[ig]` maps `kpoints[iki]` onto `kpoints_fbz[ikf]`; every
    representative is reached from itself by the identity"""
    fbz2ibz::Vector{Tuple{Int, Int}}

    """for every irreducible kpoint `iki`, its index in `kpoints_fbz`"""
    ibz2fbz::Vector{Int}
end

n_kpoints(ibz::IrreducibleKpoints) = length(ibz.kpoints)
n_kpoints_fbz(ibz::IrreducibleKpoints) = length(ibz.kpoints_fbz)
kpoints(ibz::IrreducibleKpoints) = ibz.kpoints

"""
    IrreducibleKpoints(kgrid, symops, kpoints_fbz = uniform_kpoints(kgrid))
    IrreducibleKpoints(kgrid, symops, kpoints_fbz, kpoints_ibz)
    IrreducibleKpoints(tb::TightBindingModel, kgrid)

Reduce the uniform Γ-centered mesh `kgrid` under `symops`. The mesh must be
invariant under every operation, which holds when the mesh divisions respect
the point-group symmetry of the lattice, and `symops` must contain the
identity, which maps every representative to itself. `kpoints_fbz` lists the
mesh points, once each, in any order and coordinate range (`[0, 1)`,
`[-0.5, 0.5)`, ...); every full-mesh index of the result refers to it. The
kpoints are matched on their integer mesh coordinates.

The first form picks the representatives, the full-mesh kpoint of lowest
index in each orbit. The second takes them as given, e.g. the IBZ kpoints of
a `.isym` file, one per orbit: it throws an `ArgumentError` when two share an
orbit or the orbits of all of them miss a mesh point. `kpoints` then lists
their copies in `kpoints_fbz`, which may differ from `kpoints_ibz` by a
reciprocal lattice vector. The third form takes the operations of
`tb.symmetry`, so `tb` must be a symmetrized model.
"""
function IrreducibleKpoints(
        kgrid::AbstractVector{<:Integer},
        symops::AbstractVector{SymOp},
        kpoints_fbz::AbstractVector = uniform_kpoints(kgrid),
    )
    grid = _checked_kgrid(kgrid, symops)
    actions = _mesh_actions(grid, symops)
    ig_identity = _identity_index(symops)
    k_xyz, xyz_k = kpoint_mappings(kpoints_fbz, grid)

    # every full-mesh kpoint not yet in a star is the representative of a new one
    fbz2ibz = fill((0, 0), prod(grid))
    ibz2fbz = Int[]
    for ikf in eachindex(fbz2ibz)
        fbz2ibz[ikf] == (0, 0) || continue
        push!(ibz2fbz, ikf)
        _fill_star!(fbz2ibz, length(ibz2fbz), ikf, ig_identity, actions, k_xyz, xyz_k)
    end
    return _irreducible_kpoints(grid, symops, kpoints_fbz, fbz2ibz, ibz2fbz)
end

function IrreducibleKpoints(
        kgrid::AbstractVector{<:Integer},
        symops::AbstractVector{SymOp},
        kpoints_fbz::AbstractVector,
        kpoints_ibz::AbstractVector,
    )
    grid = _checked_kgrid(kgrid, symops)
    fbz2ibz, ibz2fbz = _map_fbz_to_ibz(kpoints_fbz, kpoints_ibz, symops, grid)
    return _irreducible_kpoints(grid, symops, kpoints_fbz, fbz2ibz, ibz2fbz)
end

function _checked_kgrid(kgrid::AbstractVector{<:Integer}, symops::AbstractVector{SymOp})
    length(kgrid) == 3 || throw(ArgumentError("kgrid must have length three"))
    all(>(0), kgrid) || throw(ArgumentError("kgrid sizes must be positive"))
    isempty(symops) && throw(ArgumentError("at least one symmetry operation is required"))
    return Vec3{Int}(kgrid)
end

# The weights are the orbit sizes over the number of mesh points.
function _irreducible_kpoints(grid, symops, kpoints_fbz, fbz2ibz, ibz2fbz)
    orbit_sizes = zeros(Int, length(ibz2fbz))
    for (iki, _) in fbz2ibz
        orbit_sizes[iki] += 1
    end
    T = float(eltype(eltype(kpoints_fbz)))
    kpoints = Vector{Vec3{T}}(kpoints_fbz)
    weights = T.(orbit_sizes ./ length(fbz2ibz))
    return IrreducibleKpoints(grid, collect(symops), kpoints, kpoints[ibz2fbz], weights, fbz2ibz, ibz2fbz)
end

function Base.show(io::IO, ::MIME"text/plain", ibz::IrreducibleKpoints)
    grid = ibz.kgrid
    print(
        io, "IrreducibleKpoints: ", n_kpoints(ibz), " of ", prod(grid),
        " kpoints (", grid[1], " × ", grid[2], " × ", grid[3], ") under ",
        length(ibz.symops), " symmetry operations",
    )
    return nothing
end
