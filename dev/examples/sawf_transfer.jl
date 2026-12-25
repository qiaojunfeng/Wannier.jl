using Wannier
using Wannier.AnalyticModels
using LinearAlgebra
using Printf

km = KaneMele(; sublattice_potential = 0.5)
settings = (; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)
model(N, target) = SymmetricModel(km, N; target, group = :p1)

smA6, smB6 = model(6, :A), model(6, :B)
UA6, UB6 = localize(smA6; settings...), localize(smB6; settings...)
@printf("6×6: Ω_A = %.4f  Ω_B = %.4f\n", spread(smA6, UA6).Ω, spread(smB6, UB6).Ω)

kpts6 = smA6.constraint.kpoint_stars.kpoints_fbz
UA6_fbz, Uref6 = reconstruct_gauges(UA6, smA6.constraint), reconstruct_gauges(UB6, smB6.constraint)
U, W = transfer_gauges(UA6_fbz, Uref6, kpts6, Uref6, kpts6)
norm(U - UA6_fbz)

R0 = zero(Wannier.Vec3{Int})
shells = sort([(norm(R), sum(abs2, W[R])) for R in keys(W)]; by = first)
@printf("total %.4f, home cell %.4f\n", sum(last, shells), sum(abs2, W[R0]))
for (r, w) in shells[1:7]
    @printf("   |R| = %.2f   ‖W(R)‖² = %.4f\n", r, w)
end

smA12, smB12 = model(12, :A), model(12, :B)
UA12, UB12 = localize(smA12; settings...), localize(smB12; settings...)
Uref12 = reconstruct_gauges(UB12, smB12.constraint)
Uc, info = transfer_gauges(smA6, UA12, smA12, Uref12, Uref6)
info

@printf("transferred Ω = %.4f, converged on 6×6 directly: %.4f\n", spread(smA6, Uc).Ω, spread(smA6, UA6).Ω)

U0, info = transfer_gauges(smA12, UA6, smA6, Uref6, Uref12)
info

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

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
