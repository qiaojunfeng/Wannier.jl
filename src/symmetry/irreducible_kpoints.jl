export IrreducibleKpoints

# The symmetry reduction of a uniform Γ-centered k mesh: the orbit
# representatives (the IBZ of the mesh), their weights, and the table that
# reconstructs a quantity on the full mesh from the representatives. Index
# conventions follow `map_fbz_to_ibz`: `fbz2ibz[ikf] = (iki, ig)` means that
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
list as a third argument, or, for a symmetrized [`TightBindingModel`](@ref),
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

    """the irreducible kpoints, `kpoints_fbz[ibz2fbz]`: the full-mesh kpoint
    of lowest index in each orbit"""
    kpoints::Vector{Vec3{T}}

    """weight of each irreducible kpoint, the size of its orbit divided by
    the number of mesh points; the weights sum to one"""
    weights::Vector{T}

    """for every full-mesh kpoint `ikf`, the pair `(iki, ig)` such that
    `symops[ig]` maps `kpoints[iki]` onto `kpoints_fbz[ikf]`"""
    fbz2ibz::Vector{Tuple{Int, Int}}

    """for every irreducible kpoint `iki`, its index in `kpoints_fbz`"""
    ibz2fbz::Vector{Int}
end

n_kpoints(ibz::IrreducibleKpoints) = length(ibz.kpoints)
n_kpoints_fbz(ibz::IrreducibleKpoints) = length(ibz.kpoints_fbz)
kpoints(ibz::IrreducibleKpoints) = ibz.kpoints

"""
    IrreducibleKpoints(kgrid, symops, kpoints_fbz = uniform_kpoints(kgrid))
    IrreducibleKpoints(tb::TightBindingModel, kgrid)

Reduce the uniform Γ-centered mesh `kgrid` under `symops`. The mesh must be
invariant under every operation, which holds when the mesh divisions respect
the point-group symmetry of the lattice. `kpoints_fbz` lists the mesh points,
once each, in any order and coordinate range (`[0, 1)`, `[-0.5, 0.5)`, ...);
every full-mesh index of the result refers to it. The second form takes the
operations of `tb.symmetry`, so `tb` must be a symmetrized model.
"""
function IrreducibleKpoints(
        kgrid::AbstractVector{<:Integer},
        symops::AbstractVector{SymOp},
        kpoints_fbz::AbstractVector = uniform_kpoints(kgrid),
    )
    length(kgrid) == 3 || throw(ArgumentError("kgrid must have length three"))
    all(>(0), kgrid) || throw(ArgumentError("kgrid sizes must be positive"))
    isempty(symops) && throw(ArgumentError("at least one symmetry operation is required"))
    grid = Vec3{Int}(kgrid)
    number_kpoints = prod(grid)

    # integer action of each operation on mesh indices: n′ = A n mod grid,
    # where A_ij = Wk_ij * N_i / N_j must be integer for the mesh to be
    # invariant under the operation
    actions = map(symops) do symop
        action = zeros(Int, 3, 3)
        for i in 1:3, j in 1:3
            numerator = symop.Wk[i, j] * grid[i]
            numerator % grid[j] == 0 || throw(
                ArgumentError(
                    "the mesh $(grid) is not invariant under symmetry operation " *
                        "$(symop.ig) ($(symop.comment))",
                ),
            )
            action[i, j] = numerator ÷ grid[j]
        end
        symop.time_reversal ? -action : action
    end

    # one-based mesh coordinates of every listed kpoint and their inverse table
    k_xyz, xyz_k = kpoint_mappings(kpoints_fbz, grid)

    fbz2ibz = fill((0, 0), number_kpoints)
    ibz2fbz = Int[]
    orbit_sizes = Int[]
    for ikf in 1:number_kpoints
        fbz2ibz[ikf] == (0, 0) || continue
        push!(ibz2fbz, ikf)
        iki = length(ibz2fbz)
        index = k_xyz[ikf] .- 1
        orbit_size = 0
        for (ig, action) in enumerate(actions)
            image = mod.(action * index, grid) .+ 1
            ikf_image = xyz_k[image...]
            fbz2ibz[ikf_image] == (0, 0) || continue
            fbz2ibz[ikf_image] = (iki, ig)
            orbit_size += 1
        end
        push!(orbit_sizes, orbit_size)
    end

    T = float(eltype(eltype(kpoints_fbz)))
    kpoints = Vector{Vec3{T}}(kpoints_fbz)
    weights = T.(orbit_sizes ./ number_kpoints)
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
