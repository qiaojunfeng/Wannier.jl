# Spin co-optimization: the ↑↓ coupling term of the spread and the
# `SpinCoupledVariance` kernels. The `SpinModel` data type lives in
# src/models/spin_model.jl.

"""
    $(TYPEDEF)

Spread of the two spin channels of a [`SpinModel`](@ref) together with their
↑↓ coupling term, `Ωtotal = Ω↑ + Ω↓ + λ * Ω↑↓` (see [`SpinCoupledVariance`](@ref)).

# Fields
$(FIELDS)
"""
struct SpinCoupledSpread{T <: Real, S <: AbstractSpread} <: AbstractSpread
    """spread of the spin-up channel"""
    up::S

    """spread of the spin-down channel"""
    dn::S

    """the ↑↓ overlap penalty Ω↑↓, see [`omega_updn`](@ref); dimensionless"""
    Ωupdn::T

    """total spread `Ωtotal = up.Ω + dn.Ω + λ * Ω↑↓`"""
    Ωtotal::T

    """squared overlaps between up and down WFs, see [`overlap_updn`](@ref);
    dimensionless, `n_wann × n_wann` matrix"""
    M::Matrix{T}

    """weight of the ↑↓ overlap penalty Ω↑↓ in `Ωtotal`, unit Å²"""
    λ::T
end

function Base.show(io::IO, M::MIME"text/plain", Ω::SpinCoupledSpread)
    println(io, "spin up:")
    show(io, M, Ω.up)
    println(io, "\n")

    println(io, "spin down:")
    show(io, M, Ω.dn)
    println(io, "\n")

    println(io, "overlap between up and down WFs:")
    show_indexed_table(io, ["<↑|↓> (Å²)"], [CrystalBase._fmt_aligned(diag(Ω.M))]; index_header = "WF")
    println(io, "")

    println(io, "Sum spread: Ωtotal = Ω↑ + Ω↓ + λ * Ω↑↓")
    labels = ["Ω↑", "Ω↓", "Ω↑↓", "Ωtotal"]
    return show_labelled_values(io, labels, [Ω.up.Ω, Ω.dn.Ω, Ω.Ωupdn, Ω.Ωtotal])
end

"""
    overlap_updn(M, Uup, Udn)

Compute the overlap between up and down WFs.

Actually N - Ω↑↓, according to QPPM Eq. 8, where N = n_wann.

# Arguments
- `M`: the `SpinModel.overlaps_updn` matrices, `(n_bands, n_bands, n_kpts)`
- `Uup`: the up gauge matrices, `(n_bands, n_wann, n_kpts)`
- `Udn`: the down gauge matrices, `(n_bands, n_wann, n_kpts)`
"""
function overlap_updn(
        M::AbstractArray{<:Complex, 3},
        Uup::AbstractArray{<:Complex, 3},
        Udn::AbstractArray{<:Complex, 3},
    )
    n_bands, n_wann, n_kpts = size(Uup)
    Mᵂ = zeros(eltype(M), n_wann, n_wann)

    for ik in 1:n_kpts
        Mᵂ .+= view(Uup, :, :, ik)' * view(M, :, :, ik) * view(Udn, :, :, ik)
    end

    return abs2.(Mᵂ) ./ n_kpts^2
end

function overlap_updn(model::SpinModel, Uup, Udn)
    return overlap_updn(model.overlaps_updn, Uup, Udn)
end

function overlap_updn(model::SpinModel)
    return overlap_updn(model, model.up.gauges, model.dn.gauges)
end

"""
    omega_updn(M)

Compute QPPM Eq. 8.

# Arguments
- `M`: the overlap matrix between up and down WFs, size: (n_wann, n_wann),
    should be the matrix returned from [`overlap_updn`](@ref).
"""
function omega_updn(M::AbstractMatrix)
    n_wann = size(M, 1)
    # I am using minus sign here because the optimizer is minimizing total spread,
    # thus maximizing the ↑↓ overlap.
    return n_wann - sum(diag(M))
end

function omega_updn(model::SpinModel, Uup, Udn)
    return omega_updn(overlap_updn(model, Uup, Udn))
end

function omega_updn(model::SpinModel)
    return omega_updn(overlap_updn(model))
end

# Overload accepting M directly (for solver workspace use)
function omega_updn(M::AbstractArray{<:Complex, 3}, Uup::AbstractArray{<:Complex, 3}, Udn::AbstractArray{<:Complex, 3})
    return omega_updn(overlap_updn(M, Uup, Udn))
end

@doc raw"""
    overlap_updn_grad(model::SpinModel, Uup, Udn)

Compute gradients of [`overlap_updn`](@ref overlap_updn).

``\frac{d \Omega}{d U^{\uparrow}}`` and ``\frac{d \Omega}{d U^{\downarrow}}``.

TODO: this is actually the gradient of Tr[overlap_updn]

# Arguments
- `M`: the `SpinModel.overlaps_updn` matrices, `(n_bands, n_bands, n_kpts)`
- `Uup`: the up gauge matrices, `(n_bands, n_wann, n_kpts)`
- `Udn`: the down gauge matrices, `(n_bands, n_wann, n_kpts)`
"""
function overlap_updn_grad(
        M::AbstractArray{<:Complex, 3},
        Uup::AbstractArray{<:Complex, 3},
        Udn::AbstractArray{<:Complex, 3},
    )
    n_bands, n_wann, n_kpts = size(Uup)

    T = eltype(Uup)
    Mᵂ = zeros(T, n_wann, n_wann)
    GUup = zeros(T, n_bands, n_wann, n_kpts)
    GUdn = zeros(T, n_bands, n_wann, n_kpts)

    for ik in 1:n_kpts
        Uupk = view(Uup, :, :, ik)
        Udnk = view(Udn, :, :, ik)
        Mk = view(M, :, :, ik)
        MUdn = Mk * Udnk
        Mᵂ += Uupk' * MUdn

        GUup[:, :, ik] .= MUdn
        GUdn[:, :, ik] .= Mk' * Uupk
    end

    diagM = diagm(diag(Mᵂ))
    for ik in 1:n_kpts
        view(GUup, :, :, ik) .= view(GUup, :, :, ik) * diagM'
        view(GUdn, :, :, ik) .= view(GUdn, :, :, ik) * diagM
    end
    return GUup ./ n_kpts^2, GUdn ./ n_kpts^2
end

function overlap_updn_grad(model::SpinModel, Uup, Udn)
    return overlap_updn_grad(model.overlaps_updn, Uup, Udn)
end

function omega_updn_grad(model::SpinModel, Uup, Udn)
    # Internal gradient convention is df = 2 Re⟨∇f, dx⟩ (see module docstring
    # on gradient conventions). The minus sign is baked in because
    # `omega_updn` is defined as `n_wann - sum(diag(M))`.
    GUup, GUdn = overlap_updn_grad(model, Uup, Udn)
    return -2 .* GUup, -2 .* GUdn
end

# Canonical-coordinate coupling gradient, taking the ↑↓ overlap directly.
function omega_updn_grad(
        M::AbstractArray{<:Complex, 3},
        Uup::AbstractArray{<:Complex, 3},
        Udn::AbstractArray{<:Complex, 3},
    )
    GUup, GUdn = overlap_updn_grad(M, Uup, Udn)
    return -2 .* GUup, -2 .* GUdn
end
