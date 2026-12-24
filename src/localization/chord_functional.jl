# The chord functionals: the spreads of the zone-averaged diagonal overlaps
# z_nb = ⟨t_n^{(k,b)}⟩_k measured against reference angles α_nb,
#
#   Ω_ch(U; α) = 2 Σ_b w_b Σ_n [1 − Re(e^{i α_nb} z_nb)],
#
# each member fixing the angles by a minimization: `Frechet` locks them to one
# center per Wannier function, α_nb = b·r̄_n (stationary r̄_n), and
# `StengelSpaldin` leaves one free angle per b, e^{iα} = conj(z)/|z|. Their
# kernels (stengel_spaldin.jl, frechet.jl) share the zone averages and a
# gradient seed ∂Ω/∂conj(t) that is the same at every kpoint.

export Chord

"""
    Chord

The chord functionals, the [`Objective`](@ref)s
``\\Omega_{\\rm ch}(U; \\alpha) = 2 \\sum_{\\mathbf{b}} w_{\\mathbf{b}} \\sum_n
[1 - \\mathrm{Re}(e^{i\\alpha_{n\\mathbf{b}}} z_{n\\mathbf{b}})]`` of the
zone-averaged diagonal overlaps ``z_{n\\mathbf{b}}`` with reference angles
``\\alpha_{n\\mathbf{b}}``, each summand the squared chord distance between
``e^{i\\alpha}`` and the phases of the overlaps averaged over the zone. The
members differ in how they fix the angles: [`Frechet`](@ref) locks them to
one center per Wannier function, ``\\alpha_{n\\mathbf{b}} = \\mathbf{b}\\cdot
\\bar{\\mathbf{r}}_n``; [`StengelSpaldin`](@ref) leaves one free angle per
``\\mathbf{b}``. No logarithm enters, so they stay smooth where an overlap
vanishes.
"""
abstract type Chord <: Objective end

default_layout(model::Model, ::Chord) = isentangled(model) ? XYLayout() : ULayout()

# no logarithm of an overlap: smooth where one vanishes
_stops_on_vanishing_overlap(::Chord) = false
