# Benchmark of one objective evaluation of symmetry-constrained (SAWF)
# localization on Ge4Ru4: the unconstrained full mesh versus the full-mesh
# reference evaluation, the IBZ-factorized evaluation, and the Schur layout.
#
# Every timing goes through `_optimizer_callback`, the fused
# assemble → fg! → pullback closure the solver iterates, so it covers the whole
# per-iteration chain. The spreads and parameter counts of these problems are
# tested in test/datasets/ge4ru4.jl.
#
#   julia --project=test dev/benchmark_symmetric.jl

using Wannier, Wannier.Datasets, LinearAlgebra, Printf

tsm = @elapsed sm = read_w90_ibz(dataset"Ge4Ru4/Ge4Ru4")
sc = sm.constraint
model = Wannier.Model(sm)

@printf(
    "Ge4Ru4: %d bands, %d WFs, %d FBZ / %d IBZ kpoints, %d b-vectors, %d symops\n",
    n_bands(sm), n_wannier(sm), n_kpoints_fbz(sm), n_kpoints(sm), n_bvectors(sm),
    length(sc.wannier_symmetry.symops),
)
@printf("setup: read_w90_ibz (constraint tables included) %.2f s\n\n", tsm)

problems = (
    "full mesh (unconstrained)" => Problem(model, Variance()),
    "full-mesh evaluation" => Problem(
        sm, Variance(), SymmetricXYLayout(); evaluation = FullMeshEvaluation()
    ),
    "IBZ-factorized evaluation" => Problem(
        sm, Variance(), SymmetricXYLayout(); evaluation = IBZFactorizedEvaluation()
    ),
    "IBZ-factorized + Schur" => Problem(sm, Variance(), SchurLayout(sm)),
)

mintime(f, n = 20) = minimum((f(); @elapsed f()) for _ in 1:n)

println("per-evaluation wall time (min of 20):")
times = map(problems) do (name, prob)
    fg = Wannier._optimizer_callback(prob)
    x = Wannier.initial_parameters(prob.model, prob.layout)
    G = zero(x)
    t_fg = mintime(() -> fg(1.0, G, x))
    t_f = mintime(() -> fg(1.0, nothing, x))
    @printf(
        "  %-28s %8.1f ms   value-only %8.1f ms   %7d real parameters\n",
        name, 1.0e3 * t_fg, 1.0e3 * t_f, n_real_parameters(prob),
    )
    t_fg
end
@printf(
    "  IBZ-factorized speedup: %.2fx vs full mesh, %.2fx vs full-mesh evaluation\n",
    times[1] / times[3], times[2] / times[3],
)
@printf("  Schur speedup: %.2fx vs full mesh\n\n", times[1] / times[4])

# the two evaluations of the same XY problem agree at the starting point
fg_full = Wannier._optimizer_callback(last(problems[2]))
fg_fact = Wannier._optimizer_callback(last(problems[3]))
x = Wannier.initial_parameters(sm, last(problems[3]).layout)
G_full, G_fact = zero(x), zero(x)
Ω_full = fg_full(1.0, G_full, x)
Ω_fact = fg_fact(1.0, G_fact, x)
@printf(
    "full-mesh vs IBZ-factorized: |ΔΩ| = %.2e, relative gradient difference = %.2e\n",
    abs(Ω_full - Ω_fact), norm(G_full - G_fact) / norm(G_full),
)

# Hermiticity-pair halving of the IBZ-factorized pass 0: only the 2-cycle pairs
# of the partner map are derived (see `_fg_factorized_core!`)
(; ibi_of, minus_b, ikpb_fbz) = sc.neighbor_stars
(; fbz2ibz) = sc.kpoint_stars
nbv = n_bvectors(sc)
pair_key(iki, ibi) = (iki - 1) * nbv + ibi
partner(iki, ibi) = (first(fbz2ibz[ikpb_fbz[ibi, iki]]), ibi_of[minus_b[ibi], ikpb_fbz[ibi, iki]])
n_derived = count(
    p -> pair_key(partner(p...)...) < pair_key(p...) && partner(partner(p...)...) == p,
    ((iki, ibi) for iki in 1:n_kpoints(sc), ibi in 1:nbv),
)
@printf(
    "IBZ-factorized pass 0: %d of %d IBZ pairs derived via Hermiticity pairs\n",
    n_derived, nbv * n_kpoints(sc),
)
