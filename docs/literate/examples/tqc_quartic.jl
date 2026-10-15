# # Quartic gradient energy: lattice Dirac model

#=
```@meta
CurrentModule = Wannier
```
=#

#=
An obstruction to symmetric Wannier functions that no symmetry eigenvalue
detects passes the pointwise feasibility test at every k-point and shows
only under mesh refinement. In two dimensions the constrained spread grows
without bound, as for the time-reversal-only targets of the
[Kane–Mele model](@ref "Band representations: constructive test, the Kane–Mele model").
In three dimensions it need not, and this page shows the test that replaces
it, the quartic gradient energy, on the lattice Dirac model of a strong
``\mathbb Z_2`` topological insulator.

The spread is the Brillouin-zone mean ``\Omega = \langle\rho_{\mathbf k}\rangle``
of the spread density
``\rho_{\mathbf k} = \sum_n \lVert(\nabla_{\mathbf k} + i\bar{\mathbf r}_n)\tilde u_{n\mathbf k}\rVert^2``
of the Wannier-gauge frame ``\tilde u_{n\mathbf k}``. A frame singular at one
point has ``\rho_{\mathbf k} \sim |\mathbf k|^{-2}`` there, which is
integrable in three dimensions: the spread converges on an obstructed
target, because a frame with square-integrable gradient need not be
continuous beyond one dimension. The mean of ``\rho_{\mathbf k}^2 \sim
|\mathbf k|^{-4}`` does not converge. This is the quartic gradient energy
([`Quartic`](@ref), [`quartic_energy`](@ref)),

```math
Q_4 = \langle \rho_{\mathbf k}^2 \rangle = \Omega^2 + \mathrm{Var}(\rho),
```

which reuses the overlaps and the optimizer of the spread at the same cost
per iteration. A frame with ``p``-integrable gradient is continuous for
``p > d`` (Morrey's inequality), so a finite ``Q_4`` makes the frame
continuous in three dimensions; for isolated bands a finite constrained
``Q_4`` exists exactly when the symmetric atomic limit of the prescribed
Wannier representation does. On a finite mesh ``Q_4`` is always finite: an
obstruction shows as a constrained minimum that grows at least like the
inverse mesh spacing ``h^{-1}``, linearly in ``N`` on an ``N^3`` mesh, the
rate ``h^{d-p}`` of a point defect for ``p = 4`` in ``d = 3`` (``N^2`` for
``Q_4`` and ``\ln N`` for ``\Omega`` in two dimensions). The derivation and
the rate are in the supplemental material of the SAWF paper, section
"Quartic gradient energy".

The model ([`QiHughesZhang`](@ref Wannier.AnalyticModels.QiHughesZhang)) is the 3D analogue of the BHZ model of
Qi, Hughes and Zhang, the relativistic ``s_{1/2}`` and ``p_{1/2}`` doublets of
a simple cubic site with
``H(\mathbf k) = \tau_y \otimes \mathbf s(\mathbf k)\cdot\boldsymbol\sigma + M(\mathbf k)\,\tau_z``,
``M = m_0 + \cos k_x + \cos k_y + \cos k_z``: a strong ``\mathbb Z_2`` phase
for ``m_0 = -2`` and a trivial one for ``m_0 = -4``. Its two occupied bands
are Wannierized against a Kramers pair of the even (``s_{1/2}``) doublet.
Everything is generated analytically in memory, with no dataset; lengths are
in units of the lattice constant ``a``.
=#

# ## Preparation
using Wannier
using Wannier.AnalyticModels
using LinearAlgebra
using Printf
using Random

#=
## Time reversal alone: a feasible target

With the full ``O_h \times \Theta`` of the cubic site the even target is
rejected at Γ, where the occupied pair of the ``\mathbb Z_2`` phase is odd:
the parity obstruction of Fu and Kane, eigenvalue-detectable.
[`SymmetricModel(sm, operations)`](@ref) restricts the same data to a
subgroup of the operations, here ``\{E, \Theta\}``, the two with the identity
rotation and no translation. Under time reversal alone the only constraint
is Kramers pairing, and the target passes the pointwise test at every
k-point: the obstruction has become eigenvalue-invisible.
=#
sm_full = SymmetricModel(QiHughesZhang(; mass = -2.0), 4; group = Symbol("Pm-3m"))
theta = findall(op -> op.W == I && all(iszero, op.v), symmetry_operations(sm_full))
sm_theta = SymmetricModel(sm_full, theta)
report = wannier_feasibility(sm_full)
@printf(
    "O_h × Θ: %d operations, feasible = %s (infeasible at %s)\n", n_symmetry_operations(sm_full),
    isfeasible(report), join(string.(report.kpoints_ibz[infeasible_kpoints(report)]), " ")
)
@printf("{E, Θ}:  %d operations, feasible = %s, %d irreducible kpoints\n", n_symmetry_operations(sm_theta), isfeasible(wannier_feasibility(sm_theta)), n_kpoints(sm_theta))

#=
[`SymmetricModel(::QiHughesZhang, ::Integer)`](@ref Wannier.SymmetricModel(::Wannier.AnalyticModels.QiHughesZhang, ::Integer))
imposes time reversal alone by default (`group = :P1`), with a starting
gauge that is an exactly Kramers-paired frame, the projection of the even
doublet completed at Γ; it is used below.

## Constrained and unconstrained minima

For every mesh: the minimum of ``Q_4`` under ``\Theta`` alone, started from
the Kramers-paired projection (what `localize(sm, Quartic())` does); the
Kramers-paired spread minimum; the unconstrained MLWF from a
parallel-transport gauge, which breaks time reversal; and the unconstrained
minimum of ``Q_4`` warm-started from that MLWF, the spread minimizer of the
same (absent) constraint, as the tip of [`Quartic`](@ref) recommends.

The ``16^3`` mesh adds the constrained runs only (half a minute); its
unconstrained minimum, 0.691 ``a^4``, takes over a minute and is not rerun
here. The values in the last columns are those of the reference run behind
the paper.
=#
lbfgs() = OptimLBFGS(; max_iter = 5000, g_tol = 1.0e-8, f_tol = 0.0, perturbation = 1.0e-8, seed = 1)
function quartic_minima(mass, N; free = true)
    sm = SymmetricModel(QiHughesZhang(; mass), N)
    r_Q4 = solve(Problem(sm, Quartic()), lbfgs())
    Q = quartic_energy(sm, r_Q4.solution)
    r_Ω = solve(Problem(sm, Variance()), lbfgs())
    result = (; N, Q4_theta = Q.Q4, Ω_of_Q4_theta = spread(sm, r_Q4.solution).Ω, ρ_max = maximum(Q.ρ), Ω_theta = spread(sm, r_Ω.solution).Ω)
    free || return (; result..., Q4_free = NaN, Ω_mlwf = NaN, mlwf_stop = :none)
    model = Wannier.Model(sm)
    Random.seed!(20260916)
    U0 = localize(model, ParallelTransport())
    r_mlwf = solve(Problem(Wannier.Model(model; gauges = U0), Variance()), lbfgs())
    r_free = solve(Problem(Wannier.Model(model; gauges = r_mlwf.solution), Quartic()), lbfgs())
    return (; result..., Q4_free = quartic_energy(model, r_free.solution).Q4, Ω_mlwf = spread(model, r_mlwf.solution).Ω, mlwf_stop = r_mlwf.termination_reason)
end

## the reference run (QiHughesZhang_model of the paper archive), a⁴ and a²
reference = (
    N = [4, 6, 8, 10, 12, 16],
    Q4_theta = [0.52986664, 0.88296491, 1.30208486, 1.74602651, 2.19830689, 3.11079306],
    Q4_free = [0.41343762, 0.52586516, 0.60167344, 0.64298714, 0.6669672, 0.69138041],
    Ω_theta = [0.43384587, 0.46023134, 0.48211432, 0.49652258, 0.50604806, 0.51945193],
)

function print_row(r)
    i = findfirst(==(r.N), reference.N)
    return @printf(
        "%3d %10.6f %10.6f %10.6f %8.2f %10.6f %10.6f %-18s   %.6f / %.6f / %.6f\n", r.N, r.Q4_theta, r.Q4_free, r.Ω_theta,
        r.ρ_max, r.Ω_of_Q4_theta, r.Ω_mlwf, r.mlwf_stop, reference.Q4_theta[i], reference.Q4_free[i], reference.Ω_theta[i]
    )
end
@printf(
    "%3s %10s %10s %10s %8s %10s %10s %-18s   %s\n", "N", "Q4 Θ", "Q4 free", "Ω Θ", "max ρ Θ", "Ω(Q4 Θ)", "Ω MLWF", "MLWF stop",
    "reference Q4 Θ / Q4 free / Ω Θ"
)
z2 = [quartic_minima(-2.0, N; free = N <= 12) for N in (4, 6, 8, 10, 12, 16)]
foreach(print_row, z2)

#=
Read the columns:

- The constrained ``Q_4`` grows steadily with ``N``, its density peaking at
  Γ (`max ρ Θ`), the point where the Kramers-paired frame of the strong phase
  must be singular. The unconstrained ``Q_4``, whose minimizer breaks time
  reversal, levels off.
- The Kramers-paired spread minimum ``\Omega^\Theta`` converges, and so does
  the spread of the ``Q_4`` minimizer, a few percent above it: the spread
  does not expose the obstruction. The Kramers-paired spread minimum keeps
  converging on finer meshes, to 0.531 ``a^2`` at ``N = 24`` (the table in
  the docstring of
  [`SymmetricModel(::QiHughesZhang, ::Integer)`](@ref Wannier.SymmetricModel(::Wannier.AnalyticModels.QiHughesZhang, ::Integer))).
- On the ``4^3`` to ``8^3`` meshes the unconstrained spread minimization
  stops on a vanishing diagonal overlap (the warnings printed above, with
  those of the parallel transport on the coarsest meshes), so its values
  there are spreads of valid gauges, not minima; from ``10^3`` on it
  converges. The quartic minimization started from those gauges does
  converge on every mesh.

A linear fit ``Q_4^\Theta = s\,N + c_0`` over all six meshes:
=#
n, Q4 = Float64.(getfield.(z2, :N)), getfield.(z2, :Q4_theta)
s, c₀ = [n ones(length(n))] \ Q4
@printf("slope %.4f a⁴, intercept %.4f a⁴, largest residual %.4f a⁴\n", s, c₀, maximum(abs.(Q4 .- (s .* n .+ c₀))))

#=
The slope is about 0.217 ``a^4`` per mesh division, the linear growth of a
point defect. A fit over a finite range of meshes is evidence of the
divergence, not a proof of it.

## The trivial phase

With ``m_0 = -4`` the occupied pair is even at every time-reversal-invariant
momentum and the target is the atomic limit of the bands. The constrained
and unconstrained minima of ``Q_4`` coincide and converge:
=#
@printf("%3s %10s %10s %10s\n", "N", "Q4 Θ", "Q4 free", "difference")
trivial = [quartic_minima(-4.0, N) for N in (4, 8, 12)]
for r in trivial
    @printf("%3d %10.6f %10.6f %10.1e\n", r.N, r.Q4_theta, r.Q4_free, r.Q4_theta - r.Q4_free)
end

#=
## Figure

``Q_4`` against the mesh size: the constrained minimum of the strong phase
with its linear fit (dashed), and the converging unconstrained minimum of the
same phase and constrained minimum of the trivial phase.
=#
using CairoMakie

fig = Figure(; size = (650, 420))
ax = Axis(fig[1, 1]; xlabel = "mesh size N (N³ k-points)", ylabel = "Q₄ (a⁴)", xticks = [4, 6, 8, 10, 12, 16])
scatter!(ax, n, Q4; color = :white, strokecolor = :firebrick, strokewidth = 1.5, markersize = 10, label = "ℤ₂, Θ only")
lines!(ax, [first(n), last(n)], s .* [first(n), last(n)] .+ c₀; color = :firebrick, linestyle = :dash)
free_rows = filter(r -> !isnan(r.Q4_free), z2)
scatterlines!(ax, Float64.(getfield.(free_rows, :N)), getfield.(free_rows, :Q4_free); color = :gray35, marker = :xcross, markersize = 10, linestyle = :dot, label = "ℤ₂, unconstrained")
scatterlines!(
    ax, Float64.(getfield.(trivial, :N)), getfield.(trivial, :Q4_theta); color = :steelblue, marker = :diamond,
    markercolor = :white, strokecolor = :steelblue, strokewidth = 1.5, markersize = 10, linestyle = :dot, label = "trivial, Θ only"
)
axislegend(ax; position = :lt, framevisible = false)
fig

#=
## What to take away

- In three dimensions a Kramers-paired frame of a strong ``\mathbb Z_2``
  phase can have a finite, converging spread: the singularity at one point
  costs a finite second moment. A converging spread is therefore no
  evidence of an obstruction-free target.
- The quartic gradient energy weights that singularity enough to diverge:
  its constrained minimum grows linearly with ``N`` while the unconstrained
  minimum and the trivial phase converge. It is the mesh-refinement test of
  an eigenvalue-invisible obstruction in three dimensions, used for
  [Bi₂Se₃](@ref "Band representations: constructive test, Bi₂Se₃") on DFT
  data, through the gap between the constrained and unconstrained minima.
=#
