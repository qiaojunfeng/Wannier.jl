# `Workspace`: the preallocated scratch of one localization run, and the
# `FullMeshWorkspace` of the standard full-mesh spread kernels.

"""
    Workspace

Preallocated scratch of one localization run: what `allocate_workspace`
returns and a [`Problem`](@ref) carries. Each subtype owns the buffers of one
`(model, objective, layout, evaluation)` combination, sized once at
construction and reused across optimizer iterations. Its first type parameter
is the floating-point type of those buffers.
"""
abstract type Workspace end

# One line: the concrete type, its real float type, and the memory it holds.
# Every workspace owns its buffers (none points back into the model), so
# `summarysize` counts exactly the scratch of the run.
function Base.show(io::IO, ws::Workspace)
    T = real(typeof(ws).parameters[1])
    return print(io, nameof(typeof(ws)), "{", T, "} (", Base.format_bytes(Base.summarysize(ws)), ")")
end

"""
The [`Workspace`](@ref) of a plain `Model`: dense spread/gradient buffers over
every kpoint of the mesh.

`GU` holds the gradient in canonical gauge coordinates, `dΩ/dU*`. It is sized
`(n_bands, n_wannier, n_kpoints)` at construction and never reassigned;
sub-functions that need their own gradient accumulator allocate a separate
buffer and pass it explicitly.

# Fields
$(FIELDS)
"""
struct FullMeshWorkspace{T} <: Workspace
    """dense `X` factor of the [`XYLayout`](@ref) gauge assembly,
    `n_wannier × n_wannier × n_kpoints`"""
    X::Array{Complex{T}, 3}

    """dense `Y` factor of the [`XYLayout`](@ref) gauge assembly,
    `n_bands × n_wannier × n_kpoints`. Gauge-assembly scratch only;
    `XYLayout` stores just Y's active blocks in `x`."""
    Y::Array{Complex{T}, 3}

    """compact `(X, Y)` storage of the `XYLayout` variables at every kpoint,
    built from the frozen and included masks"""
    xy::_XYStructure

    """canonical gauge assembled from the optimizer variables,
    `n_bands × n_wannier × n_kpoints`"""
    U::Array{Complex{T}, 3}

    """gradient in canonical coordinates, `dΩ/dU*`,
    `n_bands × n_wannier × n_kpoints`"""
    GU::Array{Complex{T}, 3}

    """WF centers of the last evaluated gauge, Cartesian coordinates in Å,
    length-`n_wannier` vector"""
    r::Vector{Vec3{T}}

    """fixed guiding centers for the Im-log branch choice (see
    `imaglog_guided`); zeros = principal branch (the default). `Problem`
    fills them from the objective's [`guiding_centers`](@ref), e.g.
    `MarzariVanderbilt(; guiding_centers)`, when WFs sit far from the origin — like
    wannier90's `guiding_centres`, they are constants of the run, NOT
    updated from the current iterate (a self-updating guide would make the
    objective history-dependent)."""
    guiding_centers::Vector{Vec3{T}}

    """`Mt` = M̃ = U(k)†·M·U(k+b), the Wannier-gauge overlaps,
    `n_wannier × n_wannier × n_bvectors × n_kpoints`"""
    Mt::Array{Complex{T}, 4}

    """`MU` = M·U(k+b), the product shared by the spread kernels and `Mt`,
    `n_bands × n_wannier × n_bvectors × n_kpoints`"""
    MU::Array{Complex{T}, 4}
end

"""
Smallest modulus of the diagonal overlaps `⟨u_n(k)|u_n(k+b)⟩` of the gauge last
evaluated in the workspace, read from the kernels' own bookkeeping; used by the
vanishing-overlap stop of [`OptimLBFGS`](@ref). Workspaces without that
bookkeeping report `Inf` (no vanishing overlap known).
"""
_smallest_diagonal_overlap(ws) = Inf
function _smallest_diagonal_overlap(ws::FullMeshWorkspace)
    Mt = ws.Mt
    # a minimum is exact in any order: one partial per chunk
    chunks = _kpoint_chunks(size(Mt, 4))
    smallest = fill(Inf, length(chunks))
    _foreach_chunk(chunks) do ic, ks
        s = Inf
        @inbounds for ik in ks, ib in axes(Mt, 3), n in 1:min(size(Mt, 1), size(Mt, 2))
            s = min(s, abs(Mt[n, n, ib, ik]))
        end
        smallest[ic] = s
    end
    return minimum(smallest; init = Inf)
end

function FullMeshWorkspace(
        kneighbors::KpointNeighbors{FT}, M::AbstractArray{<:Complex, 4},
        U::AbstractArray{<:Complex, 3},
        frozen::AbstractMatrix{Bool} = falses(size(U, 1), size(U, 3)),
        included::AbstractMatrix{Bool} = trues(size(frozen)),
    ) where {FT}
    n_kpts = size(M, 4)
    n_bands = size(M, 1)
    n_wann = size(U, 2)
    n_bvecs = size(M, 3)

    X = _spread_zeros(Complex{FT}, n_wann, n_wann, n_kpts)
    Y = _spread_zeros(Complex{FT}, n_bands, n_wann, n_kpts)
    xy = _xy_structure(frozen, n_wann, included)
    _initialize_compact_y!(Y, xy)
    Ucopy = _spread_zeros(Complex{FT}, n_bands, n_wann, n_kpts)
    GU = _spread_zeros(Complex{FT}, n_bands, n_wann, n_kpts)
    r = zeros(Vec3{FT}, n_wann)

    MU = _spread_zeros(Complex{FT}, n_bands, n_wann, n_bvecs, n_kpts)
    Mt = _spread_zeros(Complex{FT}, n_wann, n_wann, n_bvecs, n_kpts)

    return FullMeshWorkspace(X, Y, xy, Ucopy, GU, r, zeros(Vec3{FT}, n_wann), Mt, MU)
end

FullMeshWorkspace(model::Model) = FullMeshWorkspace(
    model.kneighbors, model.overlaps, model.gauges, model.frozen_states, model.included_states
)

n_bands(w::FullMeshWorkspace) = size(w.GU, 1)
n_wannier(w::FullMeshWorkspace) = size(w.GU, 2)
n_kpoints(w::FullMeshWorkspace) = size(w.GU, 3)

function _alloc_mu_mt_packed(::Type{FT}, n_kpts, n_bvecs, n_bands, n_wann) where {FT}
    MU = _spread_zeros(Complex{FT}, n_bands, n_wann, n_bvecs, n_kpts)
    Mt = _spread_zeros(Complex{FT}, n_wann, n_wann, n_bvecs, n_kpts)
    return MU, Mt
end
