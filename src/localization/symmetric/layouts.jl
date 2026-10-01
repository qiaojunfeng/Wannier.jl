export SymmetricXYLayout, SchurLayout

# Layouts of the covariant IBZ gauges of a `SymmetricModel`: `SymmetricXYLayout`
# optimizes the (X, Y) blocks through the covariance projector, `SchurLayout`
# the flat REAL parameters of the blocks of a `SchurBasis`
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
                "use SymmetricXYLayout() with evaluation=FullMeshEvaluation() or " *
                "evaluation=IBZFactorizedEvaluation() (received :$path)",
        )
    )
end

function initial_parameters(sm::SymmetricModel, ::SymmetricXYLayout)
    frozen = sm.frozen_states
    xy = _xy_structure(frozen, n_wannier(sm), sm.included_states)
    return _initial_xy_parameters(_initial_U_ibz(sm), frozen, xy)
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
# SchurLayout — flat real Schur-block parameter vector
# -----------------------------------------------------------------------------

"""
    SchurLayout(sm::SymmetricModel; rtol = 1e-3)

[`Layout`](@ref) for [`SymmetricModel`](@ref), and its default: `x` is the
flat REAL vector of per-(IBZ kpoint, irrep class) Schur block parameters. The
layout owns the [`SchurBasis`](@ref) of `sm`, built once by
[`schur_basis`](@ref) from the constraint and the IBZ frozen mask. Fewer
parameters than [`SymmetricXYLayout`](@ref), no projector calls, and exact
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
    print(io, "SchurLayout(", layout.basis.nx, " parameters)")

"""
Workspace for the [`SchurLayout`](@ref): the scratch space selected by the
independent [`SymmetricEvaluation`](@ref), plus a copy of the current parameter
vector. The latter is stashed by `assemble_gauge!` because the Schur-gradient
pullback needs the parameters again.

# Fields
$(FIELDS)
"""
struct SchurWorkspace{T, W} <: Workspace
    """the scratch space selected by the [`SymmetricEvaluation`](@ref)
    (the workspace of [`SymmetricXYLayout`](@ref) for that evaluation)"""
    inner::W

    """copy of the current flat real Schur parameter vector, stashed by
    `assemble_gauge!` for the Schur-gradient pullback"""
    x::Vector{T}
end

_smallest_diagonal_overlap(ws::SchurWorkspace) = _smallest_diagonal_overlap(ws.inner)

initial_parameters(sm::SymmetricModel, layout::SchurLayout) =
    initial_parameters(_initial_U_ibz(sm), layout.basis)

function assemble_gauge!(
        sm::SymmetricModel, layout::SchurLayout, x::AbstractVector, ws::SchurWorkspace
    )
    copyto!(ws.x, x)
    return assemble_gauge!(ws.inner.U_ibz, layout.basis, x)
end

pullback_gradient!(
    g::AbstractVector, sm::SymmetricModel, layout::SchurLayout, ws::SchurWorkspace
) = pullback_gradient!(g, layout.basis, ws.x, ws.inner.G_ibz)

function finalize_result(sm::SymmetricModel{T}, layout::SchurLayout, x) where {T}
    sc = sm.constraint
    U_ibz = zeros(Complex{T}, n_bands(sc), n_wannier(sc), n_kpoints(sc))
    return assemble_gauge!(U_ibz, layout.basis, x)
end

manifold(sm::SymmetricModel, layout::SchurLayout) = SchurManifold(layout.basis)

# iterate the flat REAL parameter vector over the parameter-bearing blocks:
# yields (iki, blk, Xrange, Yrange)
function _schur_ranges(sb::SchurBasis)
    out = Tuple{Int, SchurBlock, UnitRange{Int}, UnitRange{Int}}[]
    off = 0
    for (iki, blks) in enumerate(sb.blocks), blk in blks
        blk.akind == ANTIUNITARY_PAIRING_DERIVED && continue
        nX, nY = _block_nparams(blk)
        push!(out, (iki, blk, (off + 1):(off + nX), (off + nX + 1):(off + nX + nY)))
        off += nX + nY
    end
    return out
end

_blockC(blk, X, Y) = vcat(X[1:blk.mf, :], Y * X[(blk.mf + 1):end, :])

# materialize / store the (X, Y) block matrices from / into the flat REAL
# parameter vector, per `AntiunitaryKind` storage layout. `grad = true` applies the
# gradient convention: real-type gradients are Re-projected, quaternionic
# component gradients carry the factor 2 from the two copies of each
# component in the structured matrix.
function _schur_getM(x::AbstractVector{T}, blk, r, m1::Int, m2::Int) where {T}
    if blk.akind == ANTIUNITARY_WIGNER_REAL
        return Matrix(reshape(view(x, r), m1, m2))
    elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
        v = reinterpret(Complex{T}, view(x, r))
        h = (m1 ÷ 2) * (m2 ÷ 2)
        return _quat_assemble(
            reshape(v[1:h], m1 ÷ 2, m2 ÷ 2), reshape(v[(h + 1):end], m1 ÷ 2, m2 ÷ 2)
        )
    else
        return Matrix(reshape(reinterpret(Complex{T}, view(x, r)), m1, m2))
    end
end

function _schur_setM!(x::AbstractVector{T}, blk, r, M; grad::Bool = false) where {T}
    if blk.akind == ANTIUNITARY_WIGNER_REAL
        reshape(view(x, r), size(M)) .= real.(M)
    elseif blk.akind == ANTIUNITARY_WIGNER_QUATERNIONIC
        A, B = _quat_extract(M)
        grad && (A .*= 2; B .*= 2)
        v = reinterpret(Complex{T}, view(x, r))
        h = length(A)
        v[1:h] .= vec(A)
        v[(h + 1):end] .= vec(B)
    else
        reshape(reinterpret(Complex{T}, view(x, r)), size(M)) .= M
    end
    return x
end

_schur_getX(x, blk, rX) = _schur_getM(x, blk, rX, blk.mo, blk.mo)
_schur_getY(x, blk, rY) = _schur_getM(x, blk, rY, blk.mb - blk.mf, blk.mo - blk.mf)

"""
    $(SIGNATURES)

Assemble the covariant IBZ gauge `U_ibz` from the real Schur parameters `x`.
"""
function assemble_gauge!(
        U_ibz::AbstractArray{<:Complex, 3}, sb::SchurBasis, x::AbstractVector{<:Real}
    )
    fill!(U_ibz, 0)
    for (iki, blk, rX, rY) in _schur_ranges(sb)
        X = _schur_getX(x, blk, rX)
        Y = _schur_getY(x, blk, rY)
        C = _blockC(blk, X, Y)
        for j in 1:blk.dim
            mul!(view(U_ibz, :, :, iki), blk.Bb[j] * C, blk.Bo[j]', true, true)
        end
        if blk.akind == ANTIUNITARY_PAIRING_SOURCE
            pb = sb.blocks[iki][blk.partner]
            Cc = conj.(C)
            for j in 1:pb.dim
                mul!(view(U_ibz, :, :, iki), pb.Bb[j] * Cc, pb.Bo[j]', true, true)
            end
        end
    end
    return U_ibz
end

"""
    $(SIGNATURES)

Pull the canonical IBZ gradient `G_ibz = dΩ/dU*` back to the Schur parameter
gradient `g` (the layout of `x`).
"""
function pullback_gradient!(
        g::AbstractVector{<:Real}, sb::SchurBasis,
        x::AbstractVector{<:Real}, G_ibz::AbstractArray{<:Complex, 3},
    )
    for (iki, blk, rX, rY) in _schur_ranges(sb)
        X = _schur_getX(x, blk, rX)
        Y = _schur_getY(x, blk, rY)
        GC = zeros(eltype(G_ibz), blk.mb, blk.mo)
        for j in 1:blk.dim
            mul!(GC, blk.Bb[j]', view(G_ibz, :, :, iki) * blk.Bo[j], true, true)
        end
        if blk.akind == ANTIUNITARY_PAIRING_SOURCE
            pb = sb.blocks[iki][blk.partner]
            GCp = zeros(eltype(G_ibz), blk.mb, blk.mo)
            for j in 1:pb.dim
                mul!(GCp, pb.Bb[j]', view(G_ibz, :, :, iki) * pb.Bo[j], true, true)
            end
            GC .+= conj.(GCp)
        end
        # C = J(Y) X: GX = J† GC ; GY = (GC X†) bottom-right block
        GX = vcat(GC[1:blk.mf, :], Y' * GC[(blk.mf + 1):end, :])
        GCXt = GC * X'
        GY = GCXt[(blk.mf + 1):end, (blk.mf + 1):end]
        _schur_setM!(g, blk, rX, GX; grad = true)
        _schur_setM!(g, blk, rY, GY; grad = true)
    end
    return g
end

"""
    $(SIGNATURES)

Construct initial Schur parameters from an IBZ gauge (its covariant block content).
"""
function initial_parameters(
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
Product-of-Stiefel manifold over the per-(kpoint, irrep) Schur blocks.

# Fields
$(FIELDS)
"""
struct SchurManifold <: Optim.Manifold
    """per parameterized block, `(iki, blk, rX, rY)`: the IBZ kpoint index,
    the [`SchurBlock`](@ref), and the ranges of its `X` and `Y` parameters in
    the flat REAL parameter vector (from `_schur_ranges`, which skips
    pairing-derived blocks)"""
    ranges::Vector{Tuple{Int, SchurBlock, UnitRange{Int}, UnitRange{Int}}}
end
SchurManifold(sb::SchurBasis) = SchurManifold(_schur_ranges(sb))

function Optim.retract!(M::SchurManifold, x)
    for (_, blk, rX, rY) in M.ranges
        _schur_setM!(x, blk, rX, lowdin_orthonormalize(_schur_getX(x, blk, rX)))
        if !isempty(rY)
            _schur_setM!(x, blk, rY, lowdin_orthonormalize(_schur_getY(x, blk, rY)))
        end
    end
    return x
end

function Optim.project_tangent!(M::SchurManifold, g, x)
    for (_, blk, rX, rY) in M.ranges
        X = _schur_getX(x, blk, rX)
        GX = _schur_getX(g, blk, rX)
        GX .-= X * ((X' * GX .+ GX' * X) ./ 2)
        _schur_setM!(g, blk, rX, GX)
        if !isempty(rY)
            Y = _schur_getY(x, blk, rY)
            GY = _schur_getY(g, blk, rY)
            GY .-= Y * ((Y' * GY .+ GY' * Y) ./ 2)
            _schur_setM!(g, blk, rY, GY)
        end
    end
    return g
end
