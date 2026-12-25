using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles

root = dataset"CsAu3S2_soc"
reference_dir = joinpath(root, "reference")
readdir(root)

build(mesh, target) = read_w90_ibz(joinpath(root, "k$mesh", target, "CsAu3S2"))

import Crystalline, Spglib
path(target) = joinpath(root, "k6", target, "CsAu3S2")
win = read_win(path("frag_S_pz") * ".win")
setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
# BCS label of the kpoint locus, with its free parameters off the special points
klabel(k) = string(kpoint_locus(setting, k))
# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
@printf("%-5s %-12s %-3s %-9s %-48s %s\n", "mesh", "target", "WFs", "feasible", "infeasible at", "reference")
for mesh in (4, 6, 8), target in ("frag_S_pz", "frag_Cs_spz", "comp_Au_d_S_p")
    sm = build(mesh, target)
    report = wannier_feasibility(sm)
    bad = join(unique(klabel.(report.kpoints_ibz[infeasible_kpoints(report)])), ",")
    row = findfirst(i -> feasibility.mesh[i] == mesh && feasibility.target[i] == target, eachindex(feasibility.mesh))
    @printf("%-5d %-12s %-3d %-9s %-48s %s / %s\n", mesh, target, n_wannier(sm), isfeasible(report), bad, feasibility.feasible[row], feasibility.infeasible_kpoints[row])
end

report = wannier_feasibility(build(6, "frag_S_pz"))
iΓ = findfirst(k -> all(isapprox.(k, 0; atol = 1.0e-8)), report.kpoints_ibz)
report[iΓ]

irreps(target) = bloch_irreps(build(6, target), setting)
quartet = irreps("frag_S_pz")

decompose_band_representation(quartet)

classify_band_topology(quartet)

induced(target) = induced_irreps(read_nnkp(path(target) * ".nnkp").spinor_projections, setting)
[target => [m.klabel for m in irreps_mismatch(quartet, induced(target))] for target in ("frag_S_pz", "frag_Cs_spz")]

spreads = read_table(joinpath(reference_dir, "spreads.csv"))
# a long run returns its stored result, unless the environment sets
# WANNIER_EXAMPLES_RECOMPUTE=1 to rerun it
stored(compute, result) = get(ENV, "WANNIER_EXAMPLES_RECOMPUTE", "0") == "1" ? compute() : result
function sawf_spread(mesh, target, layout_name, sm)
    i = findfirst(j -> spreads.mesh[j] == mesh && spreads.target[j] == target && spreads.layout[j] == layout_name, eachindex(spreads.mesh))
    U_ibz = read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_sawf_$(layout_name)_u_ibz.mat")).U
    result = stored((; solution = U_ibz, iterations = Int(spreads.sawf_iterations[i]), gradient_norm = spreads.sawf_gradient_norm[i])) do
        layout = layout_name == "schur" ? SchurLayout(sm) : SymmetricXYLayout()
        solve(Problem(sm, MarzariVanderbilt(), layout), OptimLBFGS(; max_iter = 3000, g_tol = 1.0e-7, perturbation = 1.0e-8, seed = 1))
    end
    return spread(sm, result.solution), result.iterations, result.gradient_norm
end
@printf("%-5s %10s %10s %10s %10s   %s\n", "mesh", "Ω SAWF", "max ω_n", "Ω MLWF", "Ω_SAWF-Ω_MLWF", "reference SAWF / MLWF")
for mesh in (4, 6, 8)
    sm = build(mesh, "comp_Au_d_S_p")
    sp, _, _ = sawf_spread(mesh, "comp_Au_d_S_p", "schur", sm)
    i = findfirst(j -> spreads.mesh[j] == mesh && spreads.target[j] == "comp_Au_d_S_p", eachindex(spreads.mesh))
    @printf("%-5d %10.4f %10.4f %10.4f %10.4f   %.4f / %.4f\n", mesh, sp.Ω, maximum(sp.ω), spreads.omega_mlwf_A2[i], sp.Ω - spreads.omega_mlwf_A2[i], spreads.omega_sawf_A2[i], spreads.omega_mlwf_A2[i])
end

using QuantumEspressoIO
using CairoMakie

qe = QuantumEspressoIO.read_pw_xml(joinpath(root, "outputs", "qe_bands.xml"))
sm_block = build(8, "comp_Au_d_S_p")
U_block = read_u_mat(joinpath(root, "gauges", "k8_comp_Au_d_S_p_sawf_schur_u_ibz.mat")).U
tb_block = TightBindingModel(sm_block, U_block; centers = :target)
kpath = KPath(
    reciprocal_lattice(real_lattice(sm_block)), map(Vector{Float64}, qe.kpoints),
    [1, 31, 51, 81, 101, 131, 151, 181], ["Γ", "M", "K", "Γ", "A", "L", "H", "A"],
)
E_tb = band_structure(tb_block, kpath).band_energy
residual = band_energy_residual(E_tb, qe.eigenvalues; bands = 37:78)
@printf("RMS %.2f meV, max %.2f meV\n", 1000 * residual.rms, 1000 * residual.max)

fig, ax, plt = Wannier.get_bandplot(
    kpath, qe.eigenvalues[33:82, :], E_tb;
    kwargs1 = (label = "QE DFT", linecolor = :grey),
    kwargs2 = (label = "SAWF Au d + S p, 8³", linecolor = :firebrick, linestyle = :dash),
    fermi_energy = qe.fermi_energy,
)
fig

block = irreps("comp_Au_d_S_p")
irreps_mismatch(block, induced("comp_Au_d_S_p"))

decompose_band_representation(block)

combinations = decompose_band_representation(block; basis = :projections, max_solutions = 5)
println(join(first(split(format_projections(suggest_projections(first(combinations), setting)), "\n"), 4), "\n"))

complement = bloch_irreps(build(6, "comp_Au_d_S_p"), setting; bands = 1:38)
classify_band_topology(complement)

terms(c) = join(string.(c.terms), " + ")
chemical = filter(
    c -> occursin("4×(3f|2a(s½))", terms(c)) && occursin("(2d|2b(p½))", terms(c)) && occursin("(1b|2a(s½))", terms(c)) && !occursin("3e", terms(c)),
    decompose_band_representation(complement)
)
terms(only(chemical))

comp = read_table(joinpath(reference_dir, "complement.csv"))
compq = read_table(joinpath(reference_dir, "complement_quartic.csv"))
@printf("%-5s %10s %10s %10s %8s   %-22s %8s   %8s %8s\n", "mesh", "Ω SAWF", "max ω_n", "Ω MLWF", "cost", "start", "move", "Q4/Ω²", "ΔQ4 (%)")
for (i, mesh) in enumerate(comp.mesh)
    q = compq.quartic_sawf_min_A4[i] / comp.omega_sawf_A2[i]^2
    Δ = 100 * (compq.quartic_sawf_min_A4[i] - compq.quartic_free_min_A4[i]) / compq.quartic_free_min_A4[i]
    @printf(
        "%-5d %10.4f %10.4f %10.4f %8.4f   %-22s %8.3f   %8.3f %8.1f\n", mesh, comp.omega_sawf_A2[i], comp.omega_sawf_n_max_A2[i],
        comp.omega_mlwf_A2[i], comp.omega_sawf_A2[i] - comp.omega_mlwf_A2[i], comp.start[i], comp.start_covariant_move[i], q, Δ
    )
end

sm6, sm8 = build(6, "comp_Au_d_S_p"), build(8, "comp_Au_d_S_p")
Uref6 = reconstruct_gauges(read_u_mat(joinpath(root, "gauges", "k6_comp_Au_d_S_p_sawf_schur_u_ibz.mat")).U, sm6.constraint)
Uref8 = reconstruct_gauges(read_u_mat(joinpath(root, "gauges", "k8_comp_Au_d_S_p_sawf_schur_u_ibz.mat")).U, sm8.constraint)
U6 = read_u_mat(joinpath(root, "gauges", "k6_complement_sawf_schur_u.mat")).U   # the complement gauge on the full mesh
U8_dst, W = transfer_gauges(U6, Uref6, sm6.constraint.kpoint_stars.kpoints_fbz, Uref8, sm8.constraint.kpoint_stars.kpoints_fbz)
@printf(
    "home-cell fraction %.3f, singular values %.3f–%.3f\n", sum(abs2, W[zero(Wannier.Vec3{Int})]) / 38,
    minimum(minimum(svdvals(U8_dst[1:38, :, ik])) for ik in axes(U8_dst, 3)), maximum(maximum(svdvals(U8_dst[1:38, :, ik])) for ik in axes(U8_dst, 3))
)

block_quartic = read_table(joinpath(reference_dir, "quartic_block.csv"))
@printf("%-5s %10s %12s %8s %10s\n", "mesh", "Ω SAWF", "Q4 min (Å⁴)", "Q4/Ω²", "ΔQ4 (Å⁴)")
for (i, mesh) in enumerate(block_quartic.mesh)
    @printf(
        "%-5d %10.4f %12.2f %8.3f %10.1f\n", mesh, block_quartic.omega_sawf_A2[i], block_quartic.quartic_sawf_min_A4[i],
        block_quartic.quartic_sawf_min_A4[i] / block_quartic.omega_sawf_A2[i]^2, block_quartic.delta_quartic_A4[i]
    )
end

projection_start = read_table(joinpath(reference_dir, "complement_projection.csv"))
@printf("%-5s %14s %20s %16s %14s\n", "mesh", "min |M̃_nn|", "Ω from projection", "Ω from sym. MLWF", "Ω above")
for (i, mesh) in enumerate(projection_start.mesh)
    j = findfirst(==(mesh), comp.mesh)
    @printf(
        "%-5d %14.3f %20.4f %16.4f %14.4f\n", mesh, projection_start.start_min_diagonal_overlap[i],
        projection_start.omega_sawf_A2[i], projection_start.omega_sawf_sym_A2[i], comp.omega_sawf_A2[j]
    )
end

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
