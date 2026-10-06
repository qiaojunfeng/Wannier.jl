export IrreducibleKpoints

# The symmetry reduction of a uniform Γ-centered k mesh: the orbit
# representatives (the IBZ of the mesh), their weights, and the table that
# reconstructs a quantity on the full mesh from the representatives. Index
# conventions follow `map_fbz_to_ibz`: `fbz2ibz[ikf] = (iki, ig)` means that
# `symops[ig]` applied to `kpoints[iki]` is the `ikf`-th mesh point, modulo a
# reciprocal lattice vector.

"""
Symmetry reduction of a uniform Γ-centered k mesh under a set of symmetry
operations: the irreducible kpoints, their weights, and the reconstruction
table of the full mesh in [`get_kpoints`](@ref) order.

Constructed with `IrreducibleKpoints(kgrid, symops)` or, for a symmetrized
[`TightBindingModel`](@ref), `IrreducibleKpoints(tb, kgrid)`.
[`interpolate`](@ref) accepts it in place of a kpoint list and evaluates the
observables on the irreducible points only, then reconstructs the full mesh.

# Fields
$(FIELDS)
"""
struct IrreducibleKpoints{T <: Real}
    """size of the uniform mesh along the three reciprocal lattice vectors"""
    kgrid::Vec3{Int}

    """the symmetry operations the mesh was reduced with, each acting on
    fractional kpoints as `rotate_kpoint`, `k ↦ Wk k`, negated when antiunitary"""
    symops::Vector{SymOp}

    """the irreducible kpoints, in fractional coordinates within `[0, 1)`:
    the mesh point of lowest index in each orbit"""
    kpoints::Vector{Vec3{T}}

    """weight of each irreducible kpoint, the size of its orbit divided by
    the number of mesh points; the weights sum to one"""
    weights::Vector{T}

    """for every mesh point `ikf`, in [`get_kpoints`](@ref) order, the pair
    `(iki, ig)` such that `symops[ig]` maps `kpoints[iki]` onto it"""
    fbz2ibz::Vector{Tuple{Int, Int}}
end

n_kpoints(ibz::IrreducibleKpoints) = length(ibz.kpoints)

"""
    IrreducibleKpoints(kgrid, symops)
    IrreducibleKpoints(tb::TightBindingModel, kgrid)

Reduce the uniform Γ-centered mesh `kgrid` under `symops`. The mesh must be
invariant under every operation, which holds when the mesh divisions respect
the point-group symmetry of the lattice. The second form takes the operations
of `tb.symmetry`, so `tb` must be a symmetrized model.
"""
function IrreducibleKpoints(
        kgrid::AbstractVector{<:Integer},
        symops::AbstractVector{SymOp},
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

    indices = get_kpoint_indices(grid; contain_zero = true)
    linear(index) = (index[1] * grid[2] + index[2]) * grid[3] + index[3] + 1

    fbz2ibz = fill((0, 0), number_kpoints)
    representatives = Int[]
    orbit_sizes = Int[]
    for (ikf, index) in enumerate(indices)
        fbz2ibz[ikf] == (0, 0) || continue
        push!(representatives, ikf)
        iki = length(representatives)
        orbit_size = 0
        for (ig, action) in enumerate(actions)
            image = mod.(action * index, grid)
            ikf_image = linear(image)
            fbz2ibz[ikf_image] == (0, 0) || continue
            fbz2ibz[ikf_image] = (iki, ig)
            orbit_size += 1
        end
        push!(orbit_sizes, orbit_size)
    end

    kpoints = [Vec3{Float64}(indices[ikf] ./ grid) for ikf in representatives]
    weights = orbit_sizes ./ number_kpoints
    return IrreducibleKpoints(grid, collect(symops), kpoints, weights, fbz2ibz)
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
