# # Symmetry-adapted Wannier functions: transferring a gauge between meshes

#=
```@meta
CurrentModule = Wannier
```
=#

#=
A constrained localization needs a covariant initial gauge. Projections give
one when every target orbital has a projection; a symmetrized unconstrained
gauge gives one when that gauge already carries the target's representation.
When neither holds, a run on a fine mesh can stop on a vanishing diagonal
overlap before it leaves a poor start, while the same target converged
without trouble on a coarse mesh. [`transfer_gauges`](@ref) carries the
coarse-mesh solution to the fine mesh.

The band bases of two meshes, and of two DFT runs, have unrelated Bloch
phases, so a gauge matrix ``U(\mathbf k)`` cannot be interpolated. The overlap
of two Wannier-gauge frames at one kpoint of one mesh,

```math
W(\mathbf k) = U_{\rm ref}(\mathbf k)^\dagger U(\mathbf k)
= \sum_{\mathbf R} e^{i\mathbf k\cdot\mathbf R}\, W(\mathbf R),
\qquad
W_{mn}(\mathbf R) = \langle w^{\rm ref}_m(\mathbf 0)\,|\,w_n(\mathbf R)\rangle,
```

is free of those phases: it is the Bloch sum of the real-space overlaps
between the two Wannier sets ``w^{\rm ref}_m`` of ``U_{\rm ref}`` and
``w_n`` of ``U``, short ranged when both are localized. A *reference gauge*
``U_{\rm ref}`` that is converged on both meshes, here the Kramers pair on
the other sublattice, therefore transports ``U``: compute ``W(\mathbf R)``
on the source mesh, interpolate ``W(\mathbf k)`` on the destination mesh,
and set ``U(\mathbf k) = U_{\rm ref}(\mathbf k) W(\mathbf k)`` with the
destination's own ``U_{\rm ref}``. The Kane–Mele model keeps everything analytic.
=#

# ## Preparation
using Wannier
using Wannier.AnalyticModels
using LinearAlgebra
using Printf

#=
Trivial phase (``\lambda_v = 0.5``), time reversal only, two targets of the
same two occupied bands: a Kramers pair of ``p_z`` orbitals on sublattice A
(the gauge to transfer) and on sublattice B (the reference).
=#
km = KaneMele(; sublattice_potential = 0.5)
settings = (; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)
model(N, target) = SymmetricModel(km, N; target, group = :p1)

smA6, smB6 = model(6, :A), model(6, :B)
UA6, UB6 = localize(smA6; settings...), localize(smB6; settings...)
@printf("6×6: Ω_A = %.4f  Ω_B = %.4f\n", spread(smA6, UA6).Ω, spread(smB6, UB6).Ω)

#=
## The real-space map

The full-mesh gauges enter the plain form of the function, which returns
the transferred gauge and ``W(\mathbf R)`` over the minimum-image cell of
the source supercell. Transferring the A gauge to its own mesh through the
reference gauge of B is exact: the map is sampled, not interpolated, and the
reference gauge spans the two bands.
=#
kpts6 = smA6.constraint.kpoint_stars.kpoints_fbz
UA6_fbz, Uref6 = reconstruct_gauges(UA6, smA6.constraint), reconstruct_gauges(UB6, smB6.constraint)
U, W = transfer_gauges(UA6_fbz, Uref6, kpts6, Uref6, kpts6)
norm(U - UA6_fbz)

# ``\sum_{\mathbf R}\|W(\mathbf R)\|_F^2`` equals the number of transferred
# functions; the home-cell share is below one because the two pairs sit on
# different sublattices, and the rest decays with ``|\mathbf R|``:
R0 = zero(Wannier.Vec3{Int})
shells = sort([(norm(R), sum(abs2, W[R])) for R in keys(W)]; by = first)
@printf("total %.4f, home cell %.4f\n", sum(last, shells), sum(abs2, W[R0]))
for (r, w) in shells[1:7]
    @printf("   |R| = %.2f   ‖W(R)‖² = %.4f\n", r, w)
end

#=
## Fine to coarse: exact

When the destination mesh is a subset of the source mesh, ``W(\mathbf k)`` is
sampled where it is needed and the transferred frame is exactly orthonormal
and covariant. The [`SymmetricModel`](@ref) form restricts to the included
states, pulls back to the IBZ, projects onto the covariant subspace and
reports three diagnostics: the home-cell fraction of the map, the range of
singular values of the transferred frame (one means orthonormal), and the
relative change the covariant projection made (zero means the transferred
frame already carried the target's representation).
=#
smA12, smB12 = model(12, :A), model(12, :B)
UA12, UB12 = localize(smA12; settings...), localize(smB12; settings...)
Uref12 = reconstruct_gauges(UB12, smB12.constraint)
Uc, info = transfer_gauges(smA6, UA12, smA12, Uref12, Uref6)
info

#
@printf("transferred Ω = %.4f, converged on 6×6 directly: %.4f\n", spread(smA6, Uc).Ω, spread(smA6, UA6).Ω)

#=
## Coarse to fine: an initial gauge

Coarse to fine, ``W(\mathbf k)`` is interpolated between the source kpoints,
and the singular values measure how far the transferred frame is from
orthonormal; the Löwdin step restores it. The result is an initial gauge,
not a solution: it is close to the minimum, and the constrained localization
from it converges. The Θ-only Kane–Mele landscape has several nearby minima,
so the value it reaches need not coincide with the one found from the
projection start.
=#
U0, info = transfer_gauges(smA12, UA6, smA6, Uref6, Uref12)
info

#
Ωdirect = spread(smA12, UA12).Ω
res = solve(
    Problem(SymmetricModel(smA12; gauges = U0), MarzariVanderbilt(), SchurLayout(smA12)),
    OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0)
)
@printf(
    "initial gauge Ω = %.4f → converged %.4f (direct %.4f), %d iterations, |g| = %.1e, covariance residual %.1e\n",
    spread(smA12, U0).Ω, spread(smA12, res.solution).Ω, Ωdirect, res.iterations, res.gradient_norm,
    covariance_residual(res.solution, smA12)
)

#=
## What to take away

- ``W(\mathbf k) = U_{\rm ref}^\dagger U`` is a physical overlap between two Wannier
  sets and transfers between meshes like a Wannier Hamiltonian; the band
  basis of the destination enters only through its own reference gauge.
- Fine to coarse is exact; coarse to fine is an initial gauge whose quality
  the three diagnostics report.
- The provenance of an initial gauge does not enter the result: the
  converged gauge is validated on its own mesh by its gradient, its
  intertwining residual ([`covariance_residual`](@ref)) and its spread.
=#
