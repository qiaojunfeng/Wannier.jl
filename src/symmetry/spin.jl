# -----------------------------------------------------------------------------
# SpinModel{SymmetricModel}: spin co-optimization with symmetry-constrained
# channels.
#
# The canonical gauge is the pair of IBZ gauges `(U↑_ibz, U↓_ibz)`; each channel
# spread is evaluated by that channel's own `Variance` kernel (transport or
# full-mesh, chosen by its evaluation), with its own `SymmetryConstraint`. The
# ↑↓ coupling Ω↑↓ (QPPM Eq. 8, `omega_updn`) is a plain k sum without
# b-vectors, so it is evaluated on the reconstructed full-mesh gauges
# `U(kf) = 𝒦_f[U(ki) Lmat(kf)]` and its gradient pulled back to the IBZ with
# the adjoint `pullback_gauges!`. This costs O(N_k n_b n_w²), small next to
# the spread kernels, and stays exact for any pair of constraints — the two
# channels need not share orbital transports.
#
# Physics caveat (see src/spin_model.jl): per-channel constraints are valid
# only when no antiunitary operation couples the channels.
# -----------------------------------------------------------------------------

"""
Scratch of the ↑↓ coupling term for symmetry-constrained channels: the
reconstructed full-mesh gauges `Uup`/`Udn` and the IBZ-sized pullback of the
coupling gradient `Gup`/`Gdn` of each channel.
"""
struct SymmetricCouplingWorkspace{CT <: Complex}
    Uup::Array{CT, 3}
    Udn::Array{CT, 3}
    Gup::Array{CT, 3}
    Gdn::Array{CT, 3}
end

function _coupling_workspace(model::SpinModel{<:SymmetricModel})
    nb, nw, nk = n_bands(model), n_wannier(model), n_kpoints(model)
    CT = eltype(model.overlaps_updn)
    return SymmetricCouplingWorkspace(
        zeros(CT, nb, nw, nk), zeros(CT, nb, nw, nk),
        zeros(CT, nb, nw, n_kpoints_ibz(model.up)), zeros(CT, nb, nw, n_kpoints_ibz(model.dn)),
    )
end

# one method per objective (a `Union` here would be ambiguous against the
# concrete full-mesh methods of src/localization/objective.jl)
default_layout(::SpinCoupledVariance, model::SpinModel{<:SymmetricModel}) =
    ProductLayout(SchurLayout(model.up), SchurLayout(model.dn))
default_layout(::CenteredSpinCoupledVariance, model::SpinModel{<:SymmetricModel}) =
    ProductLayout(SchurLayout(model.up), SchurLayout(model.dn))

# Ω↑↓ and its gradient on the full mesh, pulled back onto the IBZ gradients
# `Gup`/`Gdn` (unprojected, like the channel gradients; the layout projects).
function _fg_symmetric_coupling!(
        F, Gup, Gdn, λ::Real, U_ibz::Tuple,
        model::SpinModel{<:SymmetricModel}, ws::SpinWorkspace,
    )
    cw = ws.coupling
    sc_up, sc_dn = model.up.constraint, model.dn.constraint
    reconstruct_gauges!(cw.Uup, U_ibz[1], sc_up)
    reconstruct_gauges!(cw.Udn, U_ibz[2], sc_dn)
    if Gup !== nothing
        Cup, Cdn = omega_updn_grad(ws.overlaps_updn, cw.Uup, cw.Udn)
        pullback_gauges!(cw.Gup, Cup, sc_up)
        pullback_gauges!(cw.Gdn, Cdn, sc_dn)
        Gup .+= λ .* cw.Gup
        Gdn .+= λ .* cw.Gdn
    end
    F === nothing && return nothing
    return λ * omega_updn(ws.overlaps_updn, cw.Uup, cw.Udn)
end

function _fg_symmetric_spin!(
        F, GU, channel_objective::Objective, λ::Real, U::Tuple,
        model::SpinModel{<:SymmetricModel}, ws::SpinWorkspace,
    )
    Gup, Gdn = GU === nothing ? (nothing, nothing) : GU
    Ωup = fg!(F, Gup, channel_objective, U[1], model.up, ws.up)
    Ωdn = fg!(F, Gdn, channel_objective, U[2], model.dn, ws.dn)
    Ωupdn = λ == 0 ? 0.0 : _fg_symmetric_coupling!(F, Gup, Gdn, λ, U, model, ws)
    F === nothing && return nothing
    return Ωup + Ωdn + Ωupdn
end

fg!(
    F, GU, obj::SpinCoupledVariance, U::Tuple,
    model::SpinModel{<:SymmetricModel}, ws::SpinWorkspace,
) = _fg_symmetric_spin!(F, GU, Variance(), obj.λ_spin, U, model, ws)

fg!(
    F, GU, obj::CenteredSpinCoupledVariance, U::Tuple,
    model::SpinModel{<:SymmetricModel}, ws::SpinWorkspace,
) = _fg_symmetric_spin!(F, GU, CenteredVariance(obj.r0, obj.λ), obj.λ_spin, U, model, ws)
