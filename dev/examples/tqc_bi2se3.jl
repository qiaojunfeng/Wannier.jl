using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles

root = dataset"Bi2Se3_soc"
reference_dir = joinpath(root, "reference")
readdir(root)

build(mesh) = read_w90_ibz(joinpath(root, "k$mesh", "Bi2Se3"))
sm = build(6)
symops = symmetry_operations(sm)
(n_bands(sm), n_wannier(sm), n_kpoints(sm), n_kpoints(sm), length(symops), count(op -> op.time_reversal, symops))

report = wannier_feasibility(sm)

# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
for mesh in (4, 6, 8)
    i = findfirst(==(mesh), feasibility.mesh)
    r = wannier_feasibility(build(mesh))
    bad = infeasible_kpoints(r)
    entries = ["d=$(c.dim) ($(c.mf),$(c.mw),$(c.mb))" for iki in bad for c in r[iki] if !c.feasible]
    @printf(
        "mesh %d^3: infeasible at %d of %d kpoints, k = %s, %s   (reference: %s)\n", mesh, length(bad), length(r),
        join(string.(r.kpoints_ibz[bad]), " "), join(entries, ", "), feasibility.infeasible_irreps[i]
    )
end

import Crystalline, Spglib
prefix6 = joinpath(root, "k6", "Bi2Se3")
win = read_win(prefix6 * ".win")
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
bands = bloch_irreps(sm, setting)

target = induced_irreps(read_nnkp(prefix6 * ".nnkp").spinor_projections, setting)
irreps_mismatch(bands, target)

decompose_band_representation(bands)

classify_band_topology(bands)

spreads = read_table(joinpath(reference_dir, "spreads.csv"))
# a long run returns its stored result, unless the environment sets
# WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
function transport_mlwf(model)
    U0 = localize(model, ParallelTransport(; tree = :flux_adapted_3d))
    start = Wannier.Model(model; gauges = U0)
    return localize(start; max_iter = 5000, g_tol = 1.0e-6, f_tol = 0.0, perturbation = 1.0e-8, seed = 1, show_every = 0)
end
@printf("%-5s %8s %14s %14s %14s\n", "mesh", "N_k IBZ", "Ω start", "Ω MLWF", "reference")
for mesh in (4, 6, 8)
    i = findfirst(==(mesh), spreads.mesh)
    s = build(mesh)
    model = Wannier.Model(s)
    U = stored(() -> transport_mlwf(model), read_u_mat(joinpath(root, "gauges", "k$(mesh)_mlwf_u.mat")).U)
    @printf("%-5d %8d %14.4f %14.6f %14.6f\n", mesh, n_kpoints(s), spreads.omega_start_A2[i], spread(model, U).Ω, spreads.omega_mlwf_A2[i])
end

quartic_reference = read_table(joinpath(reference_dir, "quartic.csv"))
theta_operations(sm) = findall(op -> op.W == I && all(iszero, op.v), symmetry_operations(sm))
quartic_lbfgs() = OptimLBFGS(; max_iter = 10000, g_tol = 1.0e-6, f_tol = 0.0, perturbation = 1.0e-8, seed = 1)
function quartic_minima(mesh)
    sm = build(mesh)
    sm_theta = SymmetricModel(sm, theta_operations(sm))
    model = Wannier.Model(sm)
    # the Θ-constrained minimum from the Kramers-paired projection start
    U_theta = stored(read_u_mat(joinpath(root, "gauges", "k$(mesh)_quartic_theta_u_ibz.mat")).U) do
        solve(Problem(sm_theta, Quartic()), quartic_lbfgs()).solution
    end
    # the unconstrained one, warm-started from the MLWF gauge
    U_free = stored(read_u_mat(joinpath(root, "gauges", "k$(mesh)_quartic_free_u.mat")).U) do
        U_mlwf = read_u_mat(joinpath(root, "gauges", "k$(mesh)_mlwf_u.mat")).U
        solve(Problem(Wannier.Model(model; gauges = U_mlwf), Quartic()), quartic_lbfgs()).solution
    end
    return sm_theta, model, U_theta, U_free
end

@printf(
    "%-5s %7s %8s %11s %11s %8s   %-17s %10s %10s\n", "mesh", "N_k IBZ", "feasible", "Q4 Θ", "Q4 free", "ΔQ4",
    "reference ΔQ4", "Ω(Q4 Θ)", "residual"
)
for mesh in (4, 6, 8)
    sm_theta, model, U_theta, U_free = quartic_minima(mesh)
    i = findfirst(==(mesh), quartic_reference.mesh)
    Q4_theta, Q4_free = quartic_energy(sm_theta, U_theta).Q4, quartic_energy(model, U_free).Q4
    @printf(
        "%-5d %7d %8s %11.3f %11.3f %8.3f   %-17.3f %10.4f %10.1e\n", mesh, n_kpoints(sm_theta), isfeasible(wannier_feasibility(sm_theta)),
        Q4_theta, Q4_free, Q4_theta - Q4_free, quartic_reference.delta_A4[i], spread(sm_theta, U_theta).Ω, covariance_residual(U_theta, sm_theta)
    )
end

@printf("%-5s %18s %12s %12s   %s\n", "mesh", "Ω Kramers-paired", "Ω MLWF", "difference", "Q4 free from the kicked Θ minimizer")
for mesh in (4, 6, 8)
    i, j = findfirst(==(mesh), quartic_reference.mesh), findfirst(==(mesh), spreads.mesh)
    Ω_theta, Ω_mlwf = quartic_reference.omega_theta_from_quartic_A2[i], spreads.omega_mlwf_A2[j]
    @printf("%-5d %18.4f %12.4f %12.4f   %.3f (Q4 Θ %.3f)\n", mesh, Ω_theta, Ω_mlwf, Ω_theta - Ω_mlwf, quartic_reference.quartic_free_from_theta_A4[i], quartic_reference.quartic_theta_A4[i])
end

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
