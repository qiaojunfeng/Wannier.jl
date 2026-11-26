# Spin co-optimization: the ↑↓ coupling term of the spread and the
# `CoupledSpins` kernels. The `SpinModel` data type lives in
# src/models/spin_model.jl.

"""
    $(TYPEDEF)

Spread of the two spin channels of a [`SpinModel`](@ref) together with their
↑↓ coupling term, `Ωtotal = Ω↑ + Ω↓ + λ * Ω↑↓` (see [`CoupledSpins`](@ref)).

# Fields
$(FIELDS)
"""
struct CoupledSpinsSpread{T <: Real, S <: AbstractSpread} <: AbstractSpread
    """spread of the spin-up channel"""
    up::S

    """spread of the spin-down channel"""
    dn::S

    """the ↑↓ overlap penalty Ω↑↓, QPPM Eq. 8; dimensionless"""
    Ωupdn::T

    """total spread `Ωtotal = up.Ω + dn.Ω + λ * Ω↑↓`"""
    Ωtotal::T

    """squared overlaps between up and down WFs, see [`overlap_updn`](@ref);
    dimensionless, `n_wann × n_wann` matrix"""
    M::Matrix{T}

    """weight of the ↑↓ overlap penalty Ω↑↓ in `Ωtotal`, unit Å²"""
    λ::T
end

function Base.show(io::IO, M::MIME"text/plain", Ω::CoupledSpinsSpread)
    println(io, "spin up:")
    show(io, M, Ω.up)
    println(io, "\n")

    println(io, "spin down:")
    show(io, M, Ω.dn)
    println(io, "\n")

    println(io, "overlap between up and down WFs:")
    show_indexed_table(io, ["<↑|↓> (Å²)"], [CrystalBase._fmt_aligned(diag(Ω.M))]; index_header = "WF")
    println(io, "")

    # Ω↑ and Ω↓ are the objective values of the channels, which include the
    # center penalty of a constrained objective
    println(io, "Sum spread: Ωtotal = Ω↑ + Ω↓ + λ * Ω↑↓")
    labels = ["Ω↑", "Ω↓", "Ω↑↓", "Ωtotal"]
    return show_labelled_values(io, labels, [_objective_value(Ω.up), _objective_value(Ω.dn), Ω.Ωupdn, Ω.Ωtotal])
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
    T = promote_type(eltype(M), eltype(Uup), eltype(Udn))
    # one partial per kpoint, summed in kpoint order
    partials = zeros(T, n_wann, n_wann, n_kpts)
    _foreach_chunk(_kpoint_chunks(n_kpts)) do _, ks
        MUdn = zeros(T, n_bands, n_wann)
        for ik in ks
            mul!(MUdn, view(M, :, :, ik), view(Udn, :, :, ik))
            mul!(view(partials, :, :, ik), view(Uup, :, :, ik)', MUdn)
        end
    end
    Mᵂ = zeros(T, n_wann, n_wann)
    for ik in 1:n_kpts
        Mᵂ .+= view(partials, :, :, ik)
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
    _omega_updn(M)

Compute QPPM Eq. 8.

# Arguments
- `M`: the overlap matrix between up and down WFs, size: (n_wann, n_wann),
    should be the matrix returned from [`overlap_updn`](@ref).
"""
function _omega_updn(M::AbstractMatrix)
    n_wann = size(M, 1)
    # I am using minus sign here because the optimizer is minimizing total spread,
    # thus maximizing the ↑↓ overlap.
    return n_wann - sum(diag(M))
end

function _omega_updn(M::AbstractArray{<:Complex, 3}, Uup::AbstractArray{<:Complex, 3}, Udn::AbstractArray{<:Complex, 3})
    return _omega_updn(overlap_updn(M, Uup, Udn))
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
    GUup = zeros(T, n_bands, n_wann, n_kpts)
    GUdn = zeros(T, n_bands, n_wann, n_kpts)
    # only the diagonal of Mᵂ = Σ_k Uup' M Udn enters: one partial per kpoint,
    # summed in kpoint order
    partials = zeros(T, n_wann, n_kpts)
    chunks = _kpoint_chunks(n_kpts)
    _foreach_chunk(chunks) do _, ks
        for ik in ks
            Mk = view(M, :, :, ik)
            MUdn = view(GUup, :, :, ik)
            mul!(MUdn, Mk, view(Udn, :, :, ik))
            mul!(view(GUdn, :, :, ik), Mk', view(Uup, :, :, ik))
            for n in 1:n_wann
                partials[n, ik] = dot(view(Uup, :, n, ik), view(MUdn, :, n))
            end
        end
    end
    diagM = zeros(T, n_wann)
    for ik in 1:n_kpts
        diagM .+= view(partials, :, ik)
    end

    # GUup = M Udn diagM', GUdn = M' Uup diagM, over n_kpts²
    _foreach_chunk(chunks) do _, ks
        for ik in ks, n in 1:n_wann
            view(GUup, :, n, ik) .*= conj(diagM[n]) / n_kpts^2
            view(GUdn, :, n, ik) .*= diagM[n] / n_kpts^2
        end
    end
    return GUup, GUdn
end

function overlap_updn_grad(model::SpinModel, Uup, Udn)
    return overlap_updn_grad(model.overlaps_updn, Uup, Udn)
end

# Canonical-coordinate coupling gradient, taking the ↑↓ overlap directly.
# Internal gradient convention is df = 2 Re⟨∇f, dx⟩ (see module docstring on
# gradient conventions). The minus sign is baked in because `_omega_updn` is
# defined as `n_wann - sum(diag(M))`.
function _omega_updn_grad(
        M::AbstractArray{<:Complex, 3},
        Uup::AbstractArray{<:Complex, 3},
        Udn::AbstractArray{<:Complex, 3},
    )
    GUup, GUdn = overlap_updn_grad(M, Uup, Udn)
    return -2 .* GUup, -2 .* GUdn
end
