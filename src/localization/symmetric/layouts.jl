export SymmetricXYLayout, SchurLayout

# Layouts of the covariant IBZ gauges of a `SymmetricModel`: `SymmetricXYLayout`
# optimizes the (X, Y) blocks through the covariance projector, `SchurLayout`
# the flat REAL variables of the blocks of a `SchurBasis`
# (`symmetry/schur_basis.jl`).

# -----------------------------------------------------------------------------
# SymmetricXYLayout — (X, Y) blocks at the IBZ kpoints
# -----------------------------------------------------------------------------

"""
    SymmetricXYLayout()

[`Layout`](@ref) for [`SymmetricModel`](@ref): `x` packs the `(X, Y)`
disentanglement blocks at the IBZ kpoints as one contiguous vector. Every
`X` is stored in full; each `Y` stores only its active
`(n_bands-n_frozen) × (n_wannier-n_frozen)` block. Gauge assembly applies
the covariance projector [`project_covariant!`](@ref); gradient pullback
applies the (self-adjoint) projector before the compact `XY` chain rule.
"""
struct SymmetricXYLayout <: Layout end

function SymmetricXYLayout(path::Symbol)
    throw(
        ArgumentError(
            "SymmetricXYLayout no longer selects the evaluation strategy; " *
                "use SymmetricXYLayout() with evaluation=FBZEvaluation() or " *
                "evaluation=IBZEvaluation() (received :$path)",
        )
    )
end

function initial_variables(sm::SymmetricModel, ::SymmetricXYLayout)
    frozen = sm.frozen_states
    xy = _xy_structure(frozen, n_wannier(sm), sm.included_states)
    return _initial_xy_variables(_initial_U_ibz(sm), frozen, xy)
end

# Both symmetric workspaces expose the same `U_ibz`/`G_ibz`/`X_ibz`/`Y_ibz`/
# `frozen_ibz` fields, so one assembly/pullback pair serves both evaluation paths.
function assemble_gauge!(sm::SymmetricModel, ::SymmetricXYLayout, x::AbstractVector, ws)
    assemble_gauge!(ws.U_ibz, ws.X_ibz, ws.Y_ibz, ws.xy, x)
    return project_covariant!(ws.U_ibz, sm.constraint)
end

function pullback_gradient!(
        g::AbstractVector, sm::SymmetricModel, ::SymmetricXYLayout, ws
    )
    project_covariant!(ws.G_ibz, sm.constraint)
    return pullback_gradient!(g, ws.xy, ws.X_ibz, ws.Y_ibz, ws.G_ibz)
end

function finalize_result(sm::SymmetricModel, ::SymmetricXYLayout, x)
    sc = sm.constraint
    xy = _xy_structure(sm.frozen_states, n_wannier(sc), sm.included_states)
    T = eltype(x)
    X = zeros(T, n_wannier(sc), n_wannier(sc), n_kpoints(sc))
    Y = zeros(T, n_bands(sc), n_wannier(sc), n_kpoints(sc))
    U_ibz = similar(Y)
    _initialize_compact_y!(Y, xy)
    assemble_gauge!(U_ibz, X, Y, xy, x)
    return project_covariant!(U_ibz, sc)
end

function manifold(sm::SymmetricModel, ::SymmetricXYLayout)
    return XYManifold(_xy_structure(sm.frozen_states, n_wannier(sm), sm.included_states))
end

# -----------------------------------------------------------------------------
# SchurLayout — flat real Schur-block variable vector
# -----------------------------------------------------------------------------

"""
    SchurLayout(sm::SymmetricModel; rtol = 1e-3)

[`Layout`](@ref) for [`SymmetricModel`](@ref), and its default: `x` is the
flat REAL vector of per-(IBZ kpoint, irrep class) Schur block variables. The
layout owns the [`SchurBasis`](@ref) of `sm`, built once by
[`schur_basis`](@ref) from the constraint and the IBZ frozen mask. Fewer
variables than [`SymmetricXYLayout`](@ref), no projector calls, and exact
little-group covariance (including anti-unitary elements) by construction;
optimized on the [`SchurManifold`](@ref). Irrep matching is deterministic.
An infeasible constraint, inconsistent representation data or a failed
magnetic-corepresentation classification raise an error at construction; no
linear-averaging fallback is used to bypass the gauge constraints. Pass
[`SymmetricXYLayout`](@ref) explicitly to optimize through the covariance
projector instead.

# Fields
$(FIELDS)
"""
struct SchurLayout{T <: Real} <: Layout
    """the [`SchurBasis`](@ref) of `sm`, built once by
    [`schur_basis`](@ref) from the constraint and the IBZ frozen mask"""
    basis::SchurBasis{T}
end

SchurLayout(sm::SymmetricModel; rtol::Real = 1.0e-3) =
    SchurLayout(
    schur_basis(
        sm.constraint, sm.frozen_states; rtol, included_ibz = sm.included_states
    )
)

Base.show(io::IO, layout::SchurLayout) =
    print(io, "SchurLayout(", layout.basis.nx, " variables)")

"""
Scratch of one parameterized block of the Schur maps (`assemble_gauge!`,
`pullback_gradient!` of a [`SchurBasis`](@ref)), so that neither allocates.
`X`, `Y` and `C` hold the variable field of the block: real for
`ANTIUNITARY_WIGNER_REAL`, complex otherwise.

# Fields
$(FIELDS)
"""
struct SchurBlockWorkspace{S, T}
    """IBZ kpoint index of the block"""
    iki::Int

    """the [`SchurBlock`](@ref)"""
    blk::SchurBlock{T}

    """range of its `X` variables in the flat REAL variable vector"""
    rX::UnitRange{Int}

    """range of its `Y` variables in the flat REAL variable vector"""
    rY::UnitRange{Int}

    """the `mo × mo` block `X`"""
    X::Matrix{S}

    """the `(mb - mf) × (mo - mf)` block `Y`"""
    Y::Matrix{S}

    """the `mb × mo` block coefficient `C = J(Y) X`"""
    C::Matrix{S}

    """`n_bands × mo`: `Bb[j] C` in the assembly, `G Bo[j]` in the pullback"""
    BC::Matrix{Complex{T}}

    """the `mb × mo` gradient of `C`"""
    GC::Matrix{Complex{T}}

    """the `mb × mo` gradient of the conjugated `C` of the pairing partner"""
    GCp::Matrix{Complex{T}}

    """the `mo × mo` gradient of `X`"""
    GX::Matrix{Complex{T}}

    """the `(mb - mf) × (mo - mf)` gradient of `Y`"""
    GY::Matrix{Complex{T}}
end

const SchurBlockWorkspaces{T} =
    Vector{Union{SchurBlockWorkspace{T, T}, SchurBlockWorkspace{Complex{T}, T}}}

function _schur_block_workspaces(sb::SchurBasis{T}) where {T}
    CT = Complex{T}
    out = SchurBlockWorkspaces{T}()
    for (iki, blk, rX, rY) in _schur_ranges(sb)
        S = blk.akind == ANTIUNITARY_WIGNER_REAL ? T : CT
        nb, mb, mo, mf = size(blk.Bb[1], 1), blk.mb, blk.mo, blk.mf
        push!(
            out, SchurBlockWorkspace{S, T}(
                iki, blk, rX, rY,
                zeros(S, mo, mo), zeros(S, mb - mf, mo - mf), zeros(S, mb, mo),
                zeros(CT, nb, mo), zeros(CT, mb, mo), zeros(CT, mb, mo),
                zeros(CT, mo, mo), zeros(CT, mb - mf, mo - mf),
            )
        )
    end
    return out
end

"""
Workspace for the [`SchurLayout`](@ref): the scratch space selected by the
independent [`SymmetricEvaluation`](@ref), a copy of the current variable
vector, and the per-block scratch of the Schur maps. The variable copy is
stashed by `assemble_gauge!` because the Schur-gradient pullback needs the
variables again.

# Fields
$(FIELDS)
"""
struct SchurWorkspace{T, W} <: Workspace
    """the scratch space selected by the [`SymmetricEvaluation`](@ref)
    (the workspace of [`SymmetricXYLayout`](@ref) for that evaluation)"""
    inner::W

    """copy of the current flat real Schur variable vector, stashed by
    `assemble_gauge!` for the Schur-gradient pullback"""
    x::Vector{T}

    """one [`SchurBlockWorkspace`](@ref) per parameterized block"""
    blocks::SchurBlockWorkspaces{T}
end

SchurWorkspace(inner, sb::SchurBasis{T}) where {T} =
    SchurWorkspace(inner, zeros(T, sb.nx), _schur_block_workspaces(sb))

_smallest_diagonal_overlap(ws::SchurWorkspace) = _smallest_diagonal_overlap(ws.inner)

initial_variables(sm::SymmetricModel, layout::SchurLayout) =
    initial_variables(_initial_U_ibz(sm), layout.basis)

function assemble_gauge!(
        sm::SymmetricModel, layout::SchurLayout, x::AbstractVector, ws::SchurWorkspace
    )
    copyto!(ws.x, x)
    return assemble_gauge!(ws.inner.U_ibz, layout.basis, x, ws.blocks)
end

pullback_gradient!(
    g::AbstractVector, sm::SymmetricModel, layout::SchurLayout, ws::SchurWorkspace
) = pullback_gradient!(g, layout.basis, ws.x, ws.inner.G_ibz, ws.blocks)

function finalize_result(sm::SymmetricModel{T}, layout::SchurLayout, x) where {T}
    sc = sm.constraint
    U_ibz = zeros(Complex{T}, n_bands(sc), n_wannier(sc), n_kpoints(sc))
    return assemble_gauge!(U_ibz, layout.basis, x)
end

manifold(sm::SymmetricModel, layout::SchurLayout) = SchurManifold(layout.basis)

# iterate the flat REAL variable vector over the variable-bearing blocks:
# yields (iki, blk, Xrange, Yrange)
function _schur_ranges(sb::SchurBasis{T}) where {T}
    out = Tuple{Int, SchurBlock{T}, UnitRange{Int}, UnitRange{Int}}[]
    off = 0
    for (iki, blks) in enumerate(sb.blocks), blk in blks
        blk.akind == ANTIUNITARY_PAIRING_DERIVED && continue
        nX, nY = _block_nvariables(blk)
        push!(out, (iki, blk, (off + 1):(off + nX), (off + nX + 1):(off + nX + nY)))
        off += nX + nY
    end
    return out
end

# C = J(Y) X: the frozen rows of X, then Y times its remaining rows
function _blockC!(C, blk, X, Y)
    mf = blk.mf
    C[1:mf, :] .= view(X, 1:mf, :)
    mul!(view(C, (mf + 1):blk.mb, :), Y, view(X, (mf + 1):blk.mo, :))
    return C
end

# materialize / store the (X, Y) block matrices from / into the flat REAL
# variable vector, per `AntiunitaryKind` storage layout. `grad = true` applies the
# gradient convention: real-type gradients are Re-projected, quaternionic
# component gradients carry the factor 2 from the two copies of each
# component in the structured matrix.
function _schur_getM!(M::AbstractMatrix, x::AbstractVector{T}, blk, r) where {T}
    if blk.akind == ANTIUNITARY_WIGNER_REAL
        copyto!(M, view(x, r))
    elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
        A, B = _quat_components(x, r, size(M))
        _quat_assemble!(M, A, B)
    else
        copyto!(M, reinterpret(Complex{T}, view(x, r)))
    end
    return M
end

function _schur_getM(x::AbstractVector{T}, blk, r, m1::Int, m2::Int) where {T}
    S = blk.akind == ANTIUNITARY_WIGNER_REAL ? T : Complex{T}
    return _schur_getM!(Matrix{S}(undef, m1, m2), x, blk, r)
end

function _schur_setM!(x::AbstractVector{T}, blk, r, M; grad::Bool = false) where {T}
    if blk.akind == ANTIUNITARY_WIGNER_REAL
        reshape(view(x, r), size(M)) .= real.(M)
    elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
        A, B = _quat_components(x, r, size(M))
        _quat_extract!(A, B, M, grad ? 2 : 1)
    else
        reshape(reinterpret(Complex{T}, view(x, r)), size(M)) .= M
    end
    return x
end

# the two (m1/2)×(m2/2) quaternion components stored in `x[r]`, as views
function _quat_components(x::AbstractVector{T}, r, (m1, m2)) where {T}
    v = reinterpret(Complex{T}, view(x, r))
    p, q = m1 ÷ 2, m2 ÷ 2
    h = p * q
    return reshape(view(v, 1:h), p, q), reshape(view(v, (h + 1):(2h)), p, q)
end

_schur_getX(x, blk, rX) = _schur_getM(x, blk, rX, blk.mo, blk.mo)
_schur_getY(x, blk, rY) = _schur_getM(x, blk, rY, blk.mb - blk.mf, blk.mo - blk.mf)

"""
    $(SIGNATURES)

Assemble the covariant IBZ gauge `U_ibz` from the real Schur variables `x`,
in the per-block scratch `ws` (allocated when omitted).
"""
function assemble_gauge!(
        U_ibz::AbstractArray{<:Complex, 3}, sb::SchurBasis, x::AbstractVector{<:Real},
        ws::AbstractVector{<:SchurBlockWorkspace} = _schur_block_workspaces(sb),
    )
    fill!(U_ibz, 0)
    # the blocks of one IBZ kpoint add into the same U(ki), so the chunks are
    # of kpoints, each running the blocks of its kpoints
    issorted(ws; by = bw -> bw.iki) ||
        throw(ArgumentError("the block workspaces must be ordered by IBZ kpoint"))
    _foreach_chunk(_kpoint_chunks(size(U_ibz, 3))) do _, kis
        for ib in _first_block(ws, first(kis)):(_first_block(ws, last(kis) + 1) - 1)
            _assemble_block!(U_ibz, sb, x, ws[ib])
        end
    end
    return U_ibz
end

# the index of the first block of `ws` (ordered by kpoint) at a kpoint ≥ `iki`
function _first_block(ws::AbstractVector{<:SchurBlockWorkspace}, iki::Integer)
    lo, hi = firstindex(ws), lastindex(ws) + 1
    while lo < hi
        mid = (lo + hi) >>> 1
        if ws[mid].iki < iki
            lo = mid + 1
        else
            hi = mid
        end
    end
    return lo
end

# one chunk of Schur blocks per thread; each block owns its variable ranges
_block_chunks(n_blocks::Integer) = _even_chunks(n_blocks, Threads.nthreads(:default))

# U(ki) += Σⱼ Bb[j] C Bo[j]†, plus the conjugate copy on the pairing partner
function _assemble_block!(U_ibz, sb::SchurBasis, x, bw::SchurBlockWorkspace)
    (; iki, blk, rX, rY, X, Y, C, BC) = bw
    _schur_getM!(X, x, blk, rX)
    _schur_getM!(Y, x, blk, rY)
    _blockC!(C, blk, X, Y)
    Uk = view(U_ibz, :, :, iki)
    _add_block_copies!(Uk, blk, C, BC)
    if blk.akind == ANTIUNITARY_PAIRING_SOURCE
        C .= conj.(C)
        _add_block_copies!(Uk, sb.blocks[iki][blk.partner], C, BC)
    end
    return U_ibz
end

function _add_block_copies!(Uk, blk, C, BC)
    for j in 1:blk.dim
        mul!(BC, blk.Bb[j], C)
        mul!(Uk, BC, blk.Bo[j]', true, true)
    end
    return Uk
end

"""
    $(SIGNATURES)

Pull the canonical IBZ gradient `G_ibz = dΩ/dU*` back to the Schur variable
gradient `g` (the layout of `x`), in the per-block scratch `ws` (allocated
when omitted).
"""
function pullback_gradient!(
        g::AbstractVector{<:Real}, sb::SchurBasis,
        x::AbstractVector{<:Real}, G_ibz::AbstractArray{<:Complex, 3},
        ws::AbstractVector{<:SchurBlockWorkspace} = _schur_block_workspaces(sb),
    )
    _foreach_chunk(_block_chunks(length(ws))) do _, ibs
        for ib in ibs
            _pullback_block!(g, sb, x, G_ibz, ws[ib])
        end
    end
    return g
end

function _pullback_block!(g, sb::SchurBasis, x, G_ibz, bw::SchurBlockWorkspace)
    (; iki, blk, rX, rY, X, Y, BC, GC, GCp, GX, GY) = bw
    mf, mb, mo = blk.mf, blk.mb, blk.mo
    _schur_getM!(X, x, blk, rX)
    _schur_getM!(Y, x, blk, rY)
    Gk = view(G_ibz, :, :, iki)
    _pullback_block_copies!(GC, blk, Gk, BC)
    if blk.akind == ANTIUNITARY_PAIRING_SOURCE
        _pullback_block_copies!(GCp, sb.blocks[iki][blk.partner], Gk, BC)
        GC .+= conj.(GCp)
    end
    # C = J(Y) X: GX = J† GC ; GY = (GC X†) bottom-right block
    GX[1:mf, :] .= view(GC, 1:mf, :)
    mul!(view(GX, (mf + 1):mo, :), Y', view(GC, (mf + 1):mb, :))
    mul!(GY, view(GC, (mf + 1):mb, :), view(X, (mf + 1):mo, :)')
    _schur_setM!(g, blk, rX, GX; grad = true)
    _schur_setM!(g, blk, rY, GY; grad = true)
    return g
end

# GC = Σⱼ Bb[j]† G Bo[j], the adjoint of `_add_block_copies!`
function _pullback_block_copies!(GC, blk, Gk, GB)
    fill!(GC, 0)
    for j in 1:blk.dim
        mul!(GB, Gk, blk.Bo[j])
        mul!(GC, blk.Bb[j]', GB, true, true)
    end
    return GC
end

"""
    $(SIGNATURES)

Construct initial Schur variables from an IBZ gauge (its covariant block content).
"""
function initial_variables(
        U_ibz::AbstractArray{CT, 3}, sb::SchurBasis{T}
    ) where {CT <: Complex, T}
    x = zeros(T, sb.nx)
    for (iki, blk, rX, rY) in _schur_ranges(sb)
        C = zeros(CT, blk.mb, blk.mo)
        for j in 1:blk.dim
            mul!(C, blk.Bb[j]', view(U_ibz, :, :, iki) * blk.Bo[j], true, true)
        end
        C ./= blk.dim
        # direct (empty-shape-safe) construction of the per-block (X, Y):
        # Y spans the dominant non-frozen row space of C, X aligns J(Y)† C;
        # for constrained blocks C is first projected onto the structure and
        # Y is built structure-preserving (real / Kramers-paired columns)
        mf, mo, mb = blk.mf, blk.mo, blk.mb
        if blk.akind == ANTIUNITARY_WIGNER_REAL
            Cs = real.(C)
            Y = zeros(T, mb - mf, mo - mf)
            if mo > mf && mb > mf
                Cr = Cs[(mf + 1):end, :]
                E, V = eigen(Symmetric(Cr * transpose(Cr)))
                Y .= V[:, (end - (mo - mf) + 1):end]
            end
        elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
            Jb = cat(_jmat(CT, mf), _jmat(CT, mb - mf); dims = (1, 2))
            Cs = (C .+ Jb * conj.(C) * transpose(_jmat(CT, mo))) ./ 2
            Y = zeros(CT, mb - mf, mo - mf)
            if mo > mf && mb > mf
                Y .= _quat_range(Cs[(mf + 1):end, :], mo - mf)
            end
        else
            Cs = C
            Y = zeros(CT, mb - mf, mo - mf)
            if mo > mf && mb > mf
                Cr = Cs[(mf + 1):end, :]
                E, V = eigen(Hermitian(Cr * Cr'))
                Y .= V[:, (end - (mo - mf) + 1):end]
            end
        end
        JtC = vcat(Cs[1:mf, :], Y' * Cs[(mf + 1):end, :])
        X = lowdin_orthonormalize(JtC)
        _schur_setM!(x, blk, rX, X)
        _schur_setM!(x, blk, rY, Y)
    end
    return x
end

"""
Scratch of one chunk of a [`SchurManifold`](@ref): a block matrix and its
gradient, flat and sized for the largest block, with the Stiefel scratch, for
the blocks stored as matrices of type `S` (real, or complex).

# Fields
$(FIELDS)
"""
struct _SchurManifoldScratch{S}
    """the entries of a block matrix"""
    values::Vector{S}

    """the entries of its gradient"""
    gradient::Vector{S}

    """scratch of `_polar!` and `_project_stiefel_tangent!`"""
    stiefel::_StiefelScratch{S}
end

function _SchurManifoldScratch{S}(rows::Integer, columns::Integer) where {S}
    return _SchurManifoldScratch{S}(
        zeros(S, rows * columns), zeros(S, rows * columns), _StiefelScratch{S}(rows, columns)
    )
end

"""
Product-of-Stiefel manifold over the per-(kpoint, irrep) Schur blocks.

# Fields
$(FIELDS)
"""
struct SchurManifold{T} <: Optim.Manifold
    """per parameterized block, `(iki, blk, rX, rY)`: the IBZ kpoint index,
    the [`SchurBlock`](@ref), and the ranges of its `X` and `Y` variables in
    the flat REAL variable vector (from `_schur_ranges`, which skips
    pairing-derived blocks)"""
    ranges::Vector{Tuple{Int, SchurBlock{T}, UnitRange{Int}, UnitRange{Int}}}

    """the split of `ranges` over threads, `_block_chunks(length(ranges))`"""
    chunks::_EvenChunks

    """per chunk, the scratch of the blocks stored as real matrices"""
    real_scratch::Vector{_SchurManifoldScratch{T}}

    """per chunk, the scratch of the blocks stored as complex matrices"""
    complex_scratch::Vector{_SchurManifoldScratch{Complex{T}}}
end

function SchurManifold(sb::SchurBasis{T}) where {T}
    ranges = _schur_ranges(sb)
    chunks = _block_chunks(length(ranges))
    # X is mo × mo, Y is (mb - mf) × (mo - mf)
    rows = maximum(r -> max(r[2].mo, r[2].mb - r[2].mf), ranges; init = 0)
    columns = maximum(r -> r[2].mo, ranges; init = 0)
    return SchurManifold{T}(
        ranges, chunks,
        [_SchurManifoldScratch{T}(rows, columns) for _ in chunks],
        [_SchurManifoldScratch{Complex{T}}(rows, columns) for _ in chunks],
    )
end

_block_matrix(buffer, m1, m2) = reshape(view(buffer, 1:(m1 * m2)), m1, m2)

# the polar factor of `_polar!` (Newton–Schulz, SVD far from the manifold),
# which preserves the real and quaternionic structure of a block
function _retract_block!(x, blk, r, m1, m2, scratch::_SchurManifoldScratch)
    X = _schur_getM!(_block_matrix(scratch.values, m1, m2), x, blk, r)
    _polar!(X, scratch.stiefel)
    _schur_setM!(x, blk, r, X)
    return x
end

function _project_block!(g, x, blk, r, m1, m2, scratch::_SchurManifoldScratch)
    X = _schur_getM!(_block_matrix(scratch.values, m1, m2), x, blk, r)
    G = _schur_getM!(_block_matrix(scratch.gradient, m1, m2), g, blk, r)
    _project_stiefel_tangent!(G, X, scratch.stiefel)
    _schur_setM!(g, blk, r, G)
    return g
end

# the scratch of chunk `ic` in the storage type of `blk`, chosen by a branch
# rather than returned, which would box it
function _retract_block!(x, blk, r, m1, m2, M::SchurManifold, ic)
    return blk.akind == ANTIUNITARY_WIGNER_REAL ?
        _retract_block!(x, blk, r, m1, m2, M.real_scratch[ic]) :
        _retract_block!(x, blk, r, m1, m2, M.complex_scratch[ic])
end

function _project_block!(g, x, blk, r, m1, m2, M::SchurManifold, ic)
    return blk.akind == ANTIUNITARY_WIGNER_REAL ?
        _project_block!(g, x, blk, r, m1, m2, M.real_scratch[ic]) :
        _project_block!(g, x, blk, r, m1, m2, M.complex_scratch[ic])
end

function Optim.retract!(M::SchurManifold, x)
    _foreach_chunk(M.chunks) do ic, ibs
        for ib in ibs
            (_, blk, rX, rY) = M.ranges[ib]
            _retract_block!(x, blk, rX, blk.mo, blk.mo, M, ic)
            isempty(rY) || _retract_block!(x, blk, rY, blk.mb - blk.mf, blk.mo - blk.mf, M, ic)
        end
    end
    return x
end

function Optim.project_tangent!(M::SchurManifold, g, x)
    _foreach_chunk(M.chunks) do ic, ibs
        for ib in ibs
            (_, blk, rX, rY) = M.ranges[ib]
            _project_block!(g, x, blk, rX, blk.mo, blk.mo, M, ic)
            isempty(rY) || _project_block!(g, x, blk, rY, blk.mb - blk.mf, blk.mo - blk.mf, M, ic)
        end
    end
    return g
end
