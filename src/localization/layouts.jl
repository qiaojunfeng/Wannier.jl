using Optim: Optim

export ULayout, XYLayout, WLayout, ProductLayout, n_real_variables, initial_variables

"""
Layout is an abstract interface for parameterizing the canonical gauge array
`U` of a [`Model`](@ref) by the optimizer variables `x`.

Four concrete types are used by the rewrite:

- [`ULayout`](@ref) — `x ≡ U` directly, `(n_bands, n_wannier, n_kpoints)`.
- [`XYLayout`](@ref) — disentangled form as one contiguous vector containing
  each full `X` and only the active, nonfrozen part of each `Y`.
- [`ProductLayout`](@ref) — bundle two layouts for [`SpinModel`](@ref).
- [`WLayout`](@ref) — single rotation matrix `W` in `opt_rotate`.

Every concrete `Layout` implements the small core interface
[`initial_variables`](@ref), [`assemble_gauge!`](@ref),
[`pullback_gradient!`](@ref), [`finalize_result`](@ref), and
[`manifold`](@ref).
"""
abstract type Layout end

"""Identity layout: `x` is the gauge array `U` itself."""
struct ULayout <: Layout end

"""Disentangled layout: `x` compactly packs the active `X`/`Y` blocks."""
struct XYLayout <: Layout end

"""
    ProductLayout(first, second)

Product of two vector-valued layouts, one per channel of a [`SpinModel`](@ref):
`x = vcat(x_up, x_dn)`, and every interface method forwards each half to the
channel layout acting on the channel model and the channel workspace
(`ws.up`, `ws.dn`). The split point is `ws.nvariables_up`, fixed when the
workspace is allocated. Factors must pack their variables as vectors
(`XYLayout`, `SymmetricXYLayout`, `SchurLayout`); `ULayout` does not qualify.

# Fields
$(FIELDS)
"""
struct ProductLayout{L1 <: Layout, L2 <: Layout} <: Layout
    """layout of the first (spin-up) channel, acting on `x_up`"""
    first::L1

    """layout of the second (spin-down) channel, acting on `x_dn`"""
    second::L2
end

"""Single `W` matrix layout for `opt_rotate`. `x ≡ W`."""
struct WLayout <: Layout end

"""
    initial_variables(model, layout) -> x

Build the starting variable container for `layout` out of `model.gauges`.
"""
function initial_variables end

"""
    assemble_gauge!(model, layout, x, ws) -> U

Convert the layout-native variables `x` into the canonical gauge that
objectives consume: an `(n_bands, n_wannier, n_kpoints)` array, or the
`(up, dn)` pair for a [`ProductLayout`](@ref). Intermediates that the gradient
pullback needs again---the `X`/`Y` blocks and assembled `U`---are stashed in
`ws`, so `pullback_gradient!` does not recompute them.
"""
function assemble_gauge! end

"""
    pullback_gradient!(g, model, layout, ws) -> g

Apply the adjoint derivative of gauge assembly to the canonical gradient
`dΩ/dU*`, which the objective left in `ws.GU`, and write the result into the
layout-native gradient buffer `g`. A compact layout omits coordinates fixed by
the frozen subspace, so only active derivatives are stored.
"""
function pullback_gradient! end

"""
    n_real_variables(model, layout) -> Int

Number of real optimizer coordinates of `layout` on `model`: the length of
the variable container, doubled when it is complex. This counts the ambient
coordinates the optimizer moves, not the dimension of the constrained
manifold; it is the variable count that compares layouts (`XYLayout` versus
`SchurLayout`, say) on equal footing.
"""
function n_real_variables(model, layout::Layout)
    x = initial_variables(model, layout)
    return length(x) * (eltype(x) <: Complex ? 2 : 1)
end

# ---- ULayout --------------------------------------------------------------

initial_variables(model, ::ULayout) = copy(model.gauges)

# x ≡ U, so assembly is the identity — no copy, the objective reads `x` directly.
assemble_gauge!(model, ::ULayout, x::AbstractArray{<:Complex, 3}, ws) = x

pullback_gradient!(g::AbstractArray{<:Complex, 3}, model, ::ULayout, ws) =
    copyto!(g, ws.GU)

# ---- XYLayout -------------------------------------------------------------

"""
Row maps of one kpoint, and the ranges of its blocks in the flat variable
vector of an `XYLayout`. Excluded states belong to neither `frozen` nor
`nonfrozen` and keep zero rows in U.

# Fields
$(FIELDS)
"""
struct _XYBlock
    """row indices of the frozen states"""
    frozen::Vector{Int}

    """row indices of the included but not frozen states (the active rows of
    Y)"""
    nonfrozen::Vector{Int}

    """range of the `nwann × nwann` block X in the flat variable vector"""
    x_range::UnitRange{Int}

    """range of the active part of Y, `length(nonfrozen) × (nwann - nfrozen)`,
    in the flat variable vector"""
    y_range::UnitRange{Int}

    """marks the common layout `frozen == 1:nfrozen`,
    `nonfrozen == nfrozen+1:nbands` (nothing excluded), which takes the
    contiguous fast paths"""
    frozen_first::Bool
end

"""
Static ranges and row maps for compact `(X,Y)` storage at every kpoint.

# Fields
$(FIELDS)
"""
struct _XYStructure
    """number of bands"""
    nbands::Int

    """number of Wannier functions"""
    nwann::Int

    """row maps and variable ranges, length-`n_kpoints` vector"""
    blocks::Vector{_XYBlock}

    """length of the flat variable vector"""
    nvariables::Int
end

function _xy_structure(
        frozen::AbstractMatrix{Bool}, nwann::Int,
        included::AbstractMatrix{Bool} = trues(size(frozen)),
    )
    nbands, nkpts = size(frozen)
    # the masks may have been edited in place since the model was built
    check_frozen_states(frozen, nwann)
    check_included_states(included, frozen, nwann)
    blocks = _XYBlock[]
    offset = 0
    for ik in 1:nkpts
        frozen_rows = findall(view(frozen, :, ik))
        nonfrozen_rows = findall(view(included, :, ik) .& .!view(frozen, :, ik))
        nfrozen = length(frozen_rows)
        x_range = (offset + 1):(offset + nwann^2)
        offset += nwann^2
        ny = length(nonfrozen_rows) * (nwann - nfrozen)
        y_range = (offset + 1):(offset + ny)
        offset += ny
        frozen_first = frozen_rows == 1:nfrozen && nonfrozen_rows == (nfrozen + 1):nbands
        push!(blocks, _XYBlock(frozen_rows, nonfrozen_rows, x_range, y_range, frozen_first))
    end
    return _XYStructure(nbands, nwann, blocks, offset)
end

function _initialize_compact_y!(Y::AbstractArray, xy::_XYStructure)
    fill!(Y, zero(eltype(Y)))
    for (ik, block) in enumerate(xy.blocks)
        for (column, row) in enumerate(block.frozen)
            Y[row, column, ik] = one(eltype(Y))
        end
    end
    return Y
end

# Factor a canonical gauge directly into the compact optimizer coordinates.
# Frozen rows supply the fixed columns of Y; only the complementary Stiefel
# block is stored, so no full Y array is materialized during initialization.
# Excluded states are projected out first (their rows zeroed), as the
# `dis_project` of Wannier90 restricts the initial projections to the states
# inside the outer window.
function _initial_xy_variables(
        U::AbstractArray{T, 3}, frozen::AbstractMatrix{Bool}, xy::_XYStructure
    ) where {T <: Complex}
    nkpts = length(xy.blocks)
    size(U) == (xy.nbands, xy.nwann, nkpts) || throw(
        DimensionMismatch(
            "gauge has size $(size(U)); expected $((xy.nbands, xy.nwann, nkpts))"
        )
    )
    size(frozen) == (xy.nbands, nkpts) || throw(
        DimensionMismatch(
            "frozen mask has size $(size(frozen)); expected $((xy.nbands, nkpts))"
        )
    )

    x = zeros(T, xy.nvariables)
    nwann = xy.nwann
    Uk = zeros(T, xy.nbands, nwann)
    @inbounds for (ik, block) in enumerate(xy.blocks)
        nfrozen = length(block.frozen)
        nactive = nwann - nfrozen
        fill!(Uk, zero(T))
        for rows in (block.frozen, block.nonfrozen), row in rows
            Uk[row, :] .= view(U, row, :, ik)
        end
        Af = orthonormalize_frozen(Uk, view(frozen, :, ik))
        X = reshape(view(x, block.x_range), nwann, nwann)

        nfrozen > 0 && copyto!(view(X, 1:nfrozen, :), view(Af, block.frozen, :))
        if nactive > 0
            Ar = view(Af, block.nonfrozen, :)
            P = Ar * Ar'
            vectors = eigen(Hermitian((P + P') / 2)).vectors
            Yactive = reshape(
                view(x, block.y_range), length(block.nonfrozen), nactive
            )
            copyto!(Yactive, view(vectors, :, (size(vectors, 2) - nactive + 1):size(vectors, 2)))
            mul!(view(X, (nfrozen + 1):nwann, :), Yactive', Ar)
        end
        X .= lowdin_orthonormalize(X)
    end
    return x
end

function _unpack_xy!(X::AbstractArray, Y::AbstractArray, xy::_XYStructure, x::AbstractVector)
    length(x) == xy.nvariables || throw(
        DimensionMismatch(
            "compact XY vector has length $(length(x)); expected $(xy.nvariables)"
        )
    )
    nwann = xy.nwann
    _foreach_chunk(_kpoint_chunks(length(xy.blocks))) do _, ks
        for ik in ks
            block = xy.blocks[ik]
            copyto!(view(X, :, :, ik), reshape(view(x, block.x_range), nwann, nwann))
            nfrozen = length(block.frozen)
            Yactive = reshape(
                view(x, block.y_range), length(block.nonfrozen), nwann - nfrozen
            )
            if block.frozen_first
                copyto!(
                    view(Y, (nfrozen + 1):xy.nbands, (nfrozen + 1):nwann, ik),
                    Yactive,
                )
            else
                for column in axes(Yactive, 2), (row_index, row) in enumerate(block.nonfrozen)
                    Y[row, nfrozen + column, ik] = Yactive[row_index, column]
                end
            end
        end
    end
    return X, Y
end

function _form_u_compact!(U::AbstractArray, xy::_XYStructure, X::AbstractArray, Y::AbstractArray)
    _foreach_chunk(_kpoint_chunks(length(xy.blocks))) do _, ks
        for ik in ks
            _form_u_compact!(U, xy, X, Y, ik)
        end
    end
    return U
end

function _form_u_compact!(U::AbstractArray, xy::_XYStructure, X::AbstractArray, Y::AbstractArray, ik::Integer)
    nwann = xy.nwann
    block = xy.blocks[ik]
    nfrozen = length(block.frozen)
    nactive = nwann - nfrozen
    if block.frozen_first
        nfrozen > 0 && copyto!(
            view(U, 1:nfrozen, :, ik), view(X, 1:nfrozen, :, ik)
        )
        if nactive > 0
            _blocked_mul!(
                view(U, (nfrozen + 1):xy.nbands, :, ik),
                view(Y, (nfrozen + 1):xy.nbands, (nfrozen + 1):nwann, ik),
                view(X, (nfrozen + 1):nwann, :, ik),
            )
        elseif xy.nbands > nfrozen
            fill!(view(U, (nfrozen + 1):xy.nbands, :, ik), zero(eltype(U)))
        end
        return U
    end

    # excluded states keep zero rows
    fill!(view(U, :, :, ik), zero(eltype(U)))
    for (column, row) in enumerate(block.frozen), n in 1:nwann
        U[row, n, ik] = X[column, n, ik]
    end
    for row in block.nonfrozen, n in 1:nwann
        value = zero(eltype(U))
        for column in 1:nactive
            value += Y[row, nfrozen + column, ik] * X[nfrozen + column, n, ik]
        end
        U[row, n, ik] = value
    end
    return U
end

function assemble_gauge!(U, X, Y, xy::_XYStructure, x::AbstractVector)
    _unpack_xy!(X, Y, xy, x)
    return _form_u_compact!(U, xy, X, Y)
end

function pullback_gradient!(
        g::AbstractVector, xy::_XYStructure, X::AbstractArray, Y::AbstractArray,
        GU::AbstractArray,
    )
    length(g) == xy.nvariables || throw(
        DimensionMismatch(
            "compact XY gradient has length $(length(g)); expected $(xy.nvariables)"
        )
    )
    _foreach_chunk(_kpoint_chunks(length(xy.blocks))) do _, ks
        for ik in ks
            _pullback_xy_block!(g, xy, X, Y, GU, ik)
        end
    end
    return g
end

function _pullback_xy_block!(
        g::AbstractVector, xy::_XYStructure, X::AbstractArray, Y::AbstractArray,
        GU::AbstractArray, ik::Integer,
    )
    nwann = xy.nwann
    block = xy.blocks[ik]
    nfrozen = length(block.frozen)
    nactive = nwann - nfrozen
    GX = reshape(view(g, block.x_range), nwann, nwann)
    GY = reshape(view(g, block.y_range), length(block.nonfrozen), nactive)

    if block.frozen_first
        nfrozen > 0 && copyto!(view(GX, 1:nfrozen, :), view(GU, 1:nfrozen, :, ik))
        if nactive > 0
            _blocked_mul!(
                view(GX, (nfrozen + 1):nwann, :),
                view(Y, (nfrozen + 1):xy.nbands, (nfrozen + 1):nwann, ik)',
                view(GU, (nfrozen + 1):xy.nbands, :, ik),
            )
            _blocked_mul!(
                GY,
                view(GU, (nfrozen + 1):xy.nbands, :, ik),
                view(X, (nfrozen + 1):nwann, :, ik)',
            )
        end
        return g
    end

    for row in 1:nfrozen, n in 1:nwann
        GX[row, n] = GU[block.frozen[row], n, ik]
    end
    for row in 1:nactive, n in 1:nwann
        value = zero(eltype(g))
        for band in block.nonfrozen
            value += conj(Y[band, nfrozen + row, ik]) * GU[band, n, ik]
        end
        GX[nfrozen + row, n] = value
    end
    for column in 1:nactive, (row_index, band) in enumerate(block.nonfrozen)
        value = zero(eltype(g))
        for n in 1:nwann
            value += GU[band, n, ik] * conj(X[nfrozen + column, n, ik])
        end
        GY[row_index, column] = value
    end
    return g
end

function initial_variables(model, ::XYLayout)
    xy = _xy_structure(model.frozen_states, n_wannier(model), model.included_states)
    return _initial_xy_variables(model.gauges, model.frozen_states, xy)
end

function assemble_gauge!(model, ::XYLayout, x::AbstractVector, ws)
    return assemble_gauge!(ws.U, ws.X, ws.Y, ws.xy, x)
end

pullback_gradient!(g::AbstractVector, model, ::XYLayout, ws) =
    pullback_gradient!(g, ws.xy, ws.X, ws.Y, ws.GU)

# ---- ProductLayout -------------------------------------------------------

_split_halves(x::AbstractVector, nfirst::Int) =
    (view(x, 1:nfirst), view(x, (nfirst + 1):length(x)))

function initial_variables(model, layout::ProductLayout)
    return vcat(
        initial_variables(model.up, layout.first),
        initial_variables(model.dn, layout.second),
    )
end

function assemble_gauge!(model, layout::ProductLayout, x::AbstractVector, ws)
    xu, xd = _split_halves(x, ws.nvariables_up)
    return (
        assemble_gauge!(model.up, layout.first, xu, ws.up),
        assemble_gauge!(model.dn, layout.second, xd, ws.dn),
    )
end

function pullback_gradient!(g::AbstractVector, model, layout::ProductLayout, ws)
    gu, gd = _split_halves(g, ws.nvariables_up)
    pullback_gradient!(gu, model.up, layout.first, ws.up)
    pullback_gradient!(gd, model.dn, layout.second, ws.dn)
    return g
end

# ---- WLayout -------------------------------------------------------------

# A single rotation shared by all kpoints; the starting point is the identity.
initial_variables(model, ::WLayout) =
    Matrix{eltype(model.gauges)}(I, n_wannier(model), n_wannier(model))

# The canonical gauge is the same rotation applied at every kpoint: UW_k = U_k W.
function assemble_gauge!(model, ::WLayout, W::AbstractMatrix, ws)
    _foreach_chunk(_kpoint_chunks(size(ws.U, 3))) do _, ks
        @inbounds for ik in ks
            mul!(view(ws.U, :, :, ik), view(model.gauges, :, :, ik), W)
        end
    end
    return ws.U
end

# Columns of dΩ/dW* per task of the `WLayout` pullback: a split fixed
# independently of the thread count, so the result does not depend on it.
const WLAYOUT_COLUMN_BLOCK = 8

# Chain rule for UW_k = U_k W collapses the k index: dΩ/dW* = Σ_k U_k† dΩ/dUW_k*.
# Threaded over fixed blocks of columns of g, each summing over the kpoints in
# order, rather than over kpoints, which would need an n_wann × n_wann partial
# per kpoint.
function pullback_gradient!(g::AbstractMatrix, model, ::WLayout, ws)
    fill!(g, 0)
    n = size(g, 2)
    columns = [j:min(j + WLAYOUT_COLUMN_BLOCK - 1, n) for j in 1:WLAYOUT_COLUMN_BLOCK:n]
    _foreach_chunk(_kpoint_chunks(length(columns))) do _, blocks
        @inbounds for jb in blocks, ik in axes(ws.GU, 3)
            js = columns[jb]
            mul!(view(g, :, js), view(model.gauges, :, :, ik)', view(ws.GU, :, js, ik), true, true)
        end
    end
    return g
end

"""
    finalize_result(model, layout, x)

Convert the final optimizer variables `x` into the caller-facing result. Gauge
layouts return canonical gauges with no aliasing of workspace buffers;
[`WLayout`](@ref) returns its optimized rotation matrix directly.
"""
function finalize_result end

finalize_result(model, ::ULayout, x) = x
finalize_result(model, ::WLayout, x) = x

function finalize_result(model, ::XYLayout, x)
    xy = _xy_structure(model.frozen_states, n_wannier(model), model.included_states)
    T = eltype(x)
    X = zeros(T, xy.nwann, xy.nwann, length(xy.blocks))
    Y = zeros(T, xy.nbands, xy.nwann, length(xy.blocks))
    U = similar(Y)
    _initialize_compact_y!(Y, xy)
    return assemble_gauge!(U, X, Y, xy, x)
end

# Map a trial gauge onto the admissible gauges of `xy` (orthonormal, frozen
# states inside the range, excluded states outside) by the frozen-subspace
# repair of `initial_variables(model, XYLayout())`. Admissible gauges are fixed
# points, and the map agrees with the identity to first order along tangent
# directions, so it serves as a retraction.
function _xy_retract(U::AbstractArray{T, 3}, frozen::AbstractMatrix{Bool}, xy::_XYStructure) where {T <: Complex}
    x = _initial_xy_variables(U, frozen, xy)
    nk = length(xy.blocks)
    X = zeros(T, xy.nwann, xy.nwann, nk)
    Y = zeros(T, xy.nbands, xy.nwann, nk)
    _initialize_compact_y!(Y, xy)
    return assemble_gauge!(similar(Y), X, Y, xy, x)
end

function finalize_result(model, layout::ProductLayout, x)
    nup = length(initial_variables(model.up, layout.first))
    xu, xd = _split_halves(x, nup)
    return finalize_result(model.up, layout.first, xu),
        finalize_result(model.dn, layout.second, xd)
end

# ---- Manifold construction ----------------------------------------------

"""
    manifold(model, layout)

Build the Optim manifold appropriate for `(layout, model)`. Solver
parameterization (e.g. `ManoptLBFGS`) is added later via a third argument;
until then the single-argument form returns an Optim.jl manifold.
"""
function manifold end

"""
Product over kpoints of the Stiefel manifolds of the gauges `U(k)`
(`n_bands × n_wannier` with orthonormal columns), the manifold of a
[`ULayout`](@ref). It retracts each `U(k)` to its polar factor and projects
onto the tangent space kpoint by kpoint, threaded over kpoints; the same
manifold as Optim's `PowerManifold` of `Stiefel_SVD`, whose retraction runs
an SVD per kpoint serially.

# Fields
$(FIELDS)
"""
struct UManifold{T} <: Optim.Manifold
    """the kpoint split of the threaded loops, `_kpoint_chunks(n_kpoints)`"""
    chunks::_EvenChunks

    """scratch of each chunk"""
    scratch::Vector{_StiefelScratch{T}}
end

function UManifold{T}(n_bands::Integer, n_wann::Integer, n_kpts::Integer) where {T}
    chunks = _kpoint_chunks(n_kpts)
    return UManifold{T}(chunks, [_StiefelScratch{T}(n_bands, n_wann) for _ in chunks])
end

function Optim.retract!(M::UManifold, x)
    _foreach_chunk(M.chunks) do ic, ks
        for ik in ks
            _polar!(view(x, :, :, ik), M.scratch[ic])
        end
    end
    return x
end

function Optim.project_tangent!(M::UManifold, g, x)
    _foreach_chunk(M.chunks) do ic, ks
        for ik in ks
            _project_stiefel_tangent!(view(g, :, :, ik), view(x, :, :, ik), M.scratch[ic])
        end
    end
    return g
end

function manifold(model, ::ULayout)
    n_bands, n_wann, n_kpts = size(model.gauges)
    return UManifold{eltype(model.gauges)}(n_bands, n_wann, n_kpts)
end

"""
The two Stiefel factors X and Y of one kpoint of an `XYManifold`, as ranges
of the flat variable vector.

# Fields
$(FIELDS)
"""
struct _XYManifoldBlock
    """range of the `nwann × nwann` block X in the flat variable vector"""
    x_range::UnitRange{Int}

    """range of the `ynrows × yncols` block Y in the flat variable vector"""
    y_range::UnitRange{Int}

    """number of Wannier functions, the size of X"""
    nwann::Int

    """number of rows of Y: the included but not frozen states"""
    ynrows::Int

    """number of columns of Y: `nwann` minus the number of frozen states"""
    yncols::Int
end

"""
Product of the variably sized Stiefel factors in a compact `XYLayout`.

# Fields
$(FIELDS)
"""
struct XYManifold{T} <: Optim.Manifold
    """one block per kpoint; blocks of several `_XYStructure`s have their
    ranges shifted onto one flat vector"""
    blocks::Vector{_XYManifoldBlock}

    """the split of `blocks` over threads, `_kpoint_chunks(length(blocks))`"""
    chunks::_EvenChunks

    """scratch of each chunk, sized for the largest X or Y factor"""
    scratch::Vector{_StiefelScratch{T}}
end

_shift_range(range::UnitRange, offset::Int) =
    (first(range) + offset):(last(range) + offset)

XYManifold(structures::_XYStructure...) = XYManifold{ComplexF64}(structures...)

function XYManifold{T}(structures::_XYStructure...) where {T}
    blocks = _XYManifoldBlock[]
    offset = 0
    for xy in structures
        for block in xy.blocks
            nfrozen = length(block.frozen)
            push!(
                blocks,
                _XYManifoldBlock(
                    _shift_range(block.x_range, offset),
                    _shift_range(block.y_range, offset),
                    xy.nwann,
                    length(block.nonfrozen),
                    xy.nwann - nfrozen,
                ),
            )
        end
        offset += xy.nvariables
    end
    chunks = _kpoint_chunks(length(blocks))
    rows = maximum(block -> max(block.nwann, block.ynrows), blocks; init = 0)
    columns = maximum(block -> block.nwann, blocks; init = 0)
    return XYManifold{T}(blocks, chunks, [_StiefelScratch{T}(rows, columns) for _ in chunks])
end

function Optim.retract!(M::XYManifold, x)
    _foreach_chunk(M.chunks) do ic, ks
        scratch = M.scratch[ic]
        for ik in ks
            block = M.blocks[ik]
            _polar!(reshape(view(x, block.x_range), block.nwann, block.nwann), scratch)
            if !isempty(block.y_range)
                _polar!(reshape(view(x, block.y_range), block.ynrows, block.yncols), scratch)
            end
        end
    end
    return x
end

function Optim.project_tangent!(M::XYManifold, g, x)
    _foreach_chunk(M.chunks) do ic, ks
        scratch = M.scratch[ic]
        for ik in ks
            block = M.blocks[ik]
            X = reshape(view(x, block.x_range), block.nwann, block.nwann)
            GX = reshape(view(g, block.x_range), block.nwann, block.nwann)
            _project_stiefel_tangent!(GX, X, scratch)
            if !isempty(block.y_range)
                Y = reshape(view(x, block.y_range), block.ynrows, block.yncols)
                GY = reshape(view(g, block.y_range), block.ynrows, block.yncols)
                _project_stiefel_tangent!(GY, Y, scratch)
            end
        end
    end
    return g
end

function manifold(model, ::XYLayout)
    xy = _xy_structure(model.frozen_states, n_wannier(model), model.included_states)
    return XYManifold{eltype(model.gauges)}(xy)
end

manifold(_model, ::WLayout) = Optim.Stiefel_SVD()

"""
Product of two Optim manifolds acting on the two halves of one flat vector;
the manifold of a [`ProductLayout`](@ref).

# Fields
$(FIELDS)
"""
struct ProductManifold{M1 <: Optim.Manifold, M2 <: Optim.Manifold} <: Optim.Manifold
    """manifold of the first half, `x[1:nfirst]`"""
    first::M1

    """manifold of the second half, `x[(nfirst + 1):end]`"""
    second::M2

    """length of the first half"""
    nfirst::Int
end

function Optim.retract!(M::ProductManifold, x)
    xu, xd = _split_halves(x, M.nfirst)
    Optim.retract!(M.first, xu)
    Optim.retract!(M.second, xd)
    return x
end

function Optim.project_tangent!(M::ProductManifold, g, x)
    gu, gd = _split_halves(g, M.nfirst)
    xu, xd = _split_halves(x, M.nfirst)
    Optim.project_tangent!(M.first, gu, xu)
    Optim.project_tangent!(M.second, gd, xd)
    return g
end

function manifold(model, layout::ProductLayout)
    nup = length(initial_variables(model.up, layout.first))
    return ProductManifold(
        manifold(model.up, layout.first), manifold(model.dn, layout.second), nup
    )
end
