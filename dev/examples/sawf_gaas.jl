using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
using TOML
using QuantumEspressoIO
using CairoMakie

dataset_dir = dataset"GaAs_soc"
reference_dir = joinpath(dataset_dir, "reference")
config = TOML.parsefile(joinpath(reference_dir, "config.toml"))
solver = (;
    max_iter = config["solver"]["max_iter"], g_tol = config["solver"]["g_tol"],
    f_tol = 0, spread_tol = 0, show_every = 0,
)
# a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end

win = read_win(joinpath(dataset_dir, "GaAs.win"))
orb = read_orb(joinpath(dataset_dir, "atom_proj", "GaAs.orb"))
[(o.species, o.l, o.label) for o in orb.orbitals]

sm_l = read_w90_ibz(joinpath(dataset_dir, "GaAs"))
sm_j = read_w90_ibz(joinpath(dataset_dir, "atom_proj", "GaAs"))
(n_kpoints(sm_l), n_symmetry_operations(sm_l), sm_j.constraint.wannier_symmetry.centers[[1, 9]])

sm_j_energy = set_disentanglement_states!(
    read_w90_ibz(joinpath(dataset_dir, "atom_proj", "GaAs")); dis_froz_max = win["dis_froz_max"]
)
U_l = localize(sm_l, Frechet(); solver...)
U_j = localize(sm_j_energy, Frechet(); solver...)
F_l, F_j = evaluate(sm_l, Frechet(), U_l), evaluate(sm_j_energy, Frechet(), U_j)
spreads = read_table(joinpath(reference_dir, "spreads.csv"))
spread_reference(name) = spreads.omega_F_A2[findfirst(==(name), spreads.method)]
@printf("l basis  Ω_F = %.8f Å²   reference %.8f\n", F_l.Ω, spread_reference("lbasis"))
@printf("j basis  Ω_F = %.8f Å²   reference %.8f\n", F_j.Ω, spread_reference("atom_proj_energy"))
projector(U, k) = U[:, :, k] * U[:, :, k]'
maximum(norm(projector(U_l, k) - projector(U_j, k)) for k in axes(U_l, 3))

ga_p = 3:8
(F_l.ω[ga_p], F_j.ω[ga_p], sum(F_l.ω[ga_p]) - sum(F_j.ω[ga_p]))

onsite = read_table(joinpath(reference_dir, "onsite.csv"))
function onsite_blocks(sm, U, ls)
    tb = TightBindingModel(sm, U; centers = :target)
    H0 = tb.operators.hamiltonian.coefficients[:, :, findfirst(iszero, tb.Rspace.vectors)]
    centers = sm.constraint.wannier_symmetry.centers
    return map(win["atoms_frac"]) do (atom, τ)
        site = findall(c -> norm(c - τ - round.(c - τ)) < 1.0e-6, centers)
        p = filter(n -> ls[n] == 1, site)
        ε = eigvals(Hermitian(H0[p, p]))
        block = H0[site, site]
        (; atom, splitting = sum(ε[3:6]) / 4 - sum(ε[1:2]) / 2, offdiagonal = norm(block - Diagonal(diag(block))))
    end
end
ls_l = [p.l for p in read_nnkp(joinpath(dataset_dir, "GaAs.nnkp")).spinor_projections]
ls_j = [o.l for o in orb.orbitals]
onsite_reference(name, atom) = findfirst(i -> onsite.method[i] == name && onsite.atom[i] == atom, eachindex(onsite.method))
for (name, sm, U, ls) in (("lbasis", sm_l, U_l, ls_l), ("atom_proj_energy", sm_j_energy, U_j, ls_j))
    for b in onsite_blocks(sm, U, ls)
        i = onsite_reference(name, b.atom)
        @printf(
            "%-17s %s: p-shell splitting %.4f eV (reference %.4f), off-diagonal %.1e eV\n",
            name, b.atom, b.splitting, onsite.splitting_eV[i], b.offdiagonal
        )
    end
end

qe = QuantumEspressoIO.read_pw_xml(joinpath(reference_dir, "dft.xml"))
E_dft = qe.eigenvalues
path = read_table(joinpath(reference_dir, "path.csv"))
iΓ = findfirst(==("Γ"), path.label)
excluded = length(win["exclude_bands"])
Δ0 = E_dft[excluded + 5, iΓ] - E_dft[excluded + 3, iΓ]   # Γ8 − Γ7 valence levels

frozen_counts(sm) = extrema(vec(sum(sm.frozen_states; dims = 1)))
(; l_basis = frozen_counts(sm_l), projectability = frozen_counts(sm_j))

U_pd = localize(sm_j, Frechet(); solver...)
F_pd = evaluate(sm_j, Frechet(), U_pd)
@printf("projectability-disentangled SAWF  Ω_F = %.8f Å²   reference %.8f\n", F_pd.Ω, spread_reference("atom_proj"))

points = Wannier.Vec3.(path.kx, path.ky, path.kz)
tb = (;
    lbasis = TightBindingModel(sm_l, U_l; centers = :target),
    atom_proj = TightBindingModel(sm_j, U_pd; centers = :target),
)
bands = map(t -> interpolate(t, BandEnergy(), points).band_energy, tb)
rms = read_table(joinpath(reference_dir, "rms.csv"))
for name in keys(tb), cutoff in ("valence", "conduction")
    i = findfirst(j -> rms.method[j] == String(name) && rms.cutoff[j] == cutoff, eachindex(rms.method))
    r = band_energy_residual(
        bands[name], E_dft; bands = (excluded + 1):size(E_dft, 1), window = (-Inf, rms.cutoff_eV[i])
    )
    @printf(
        "%-10s %-10s RMS %6.3f meV, max %6.3f meV   reference %6.3f / %6.3f\n",
        name, cutoff, 1000r.rms, 1000r.max, rms.rms_meV[i], rms.max_meV[i]
    )
end

VBM = maximum(E_dft[excluded + 8, :])
fig = Figure(; size = (900, 450))
ticks = (path.distance_Ainv[path.label .!= ""], String.(path.label[path.label .!= ""]))
titles = (lbasis = "l basis, energy window", atom_proj = "j basis, projectability")
for (col, name) in enumerate(keys(tb))
    ax = Axis(
        fig[1, col]; title = titles[name], xticks = ticks, ylabel = col == 1 ? "E − VBM (eV)" : "",
        limits = (nothing, (-14, 4))
    )
    for n in axes(E_dft, 1)
        lines!(ax, path.distance_Ainv, E_dft[n, :] .- VBM; color = :gray60, linewidth = 2.5)
    end
    for n in axes(bands[name], 1)
        lines!(ax, path.distance_Ainv, bands[name][n, :] .- VBM; color = :crimson, linewidth = 1.2, linestyle = :dash)
    end
    hlines!(
        ax, [(col == 1 ? win["dis_froz_max"] : read_win(joinpath(dataset_dir, "atom_proj", "GaAs.win"))["dis_froz_max"]) - VBM];
        color = :black, linestyle = :dot
    )
end
fig

spin_ibz = BlochOperator(read_spn(joinpath(dataset_dir, "GaAs.ispn")))
tb_spin = TightBindingModel(
    sm_j, U_pd; centers = :target, operators = (; spin = reconstruct_bloch_operator(spin_ibz, sm_j))
)
spin_reference = read_table(joinpath(reference_dir, "spin.csv"))
spin_value(name) = spin_reference.value[findfirst(==(name), spin_reference.quantity)]

lattice = real_lattice(sm_j)
a = sqrt(2) * norm(lattice[:, 1])                       # cubic lattice constant, Å
to_fractional(u) = Wannier.Vec3((lattice' * u / a)...)  # Cartesian k in units of 2π/a
kmax = config["spin"]["splitting_kmax"]
segment = filter(findlast(==("K"), path.label):findlast(==("Γ"), path.label)) do i
    norm(inv(lattice') * points[i] * a) <= kmax + 1.0e-9
end
k_segment = [norm(inv(lattice') * points[i] * a) for i in segment]
E_segment = interpolate(tb_spin, BandEnergy(), points[segment]).band_energy
# splitting of the Wannier bands (m, n), and of the same DFT bands above the excluded ones
splitting_sawf(m, n) = E_segment[n, :] - E_segment[m, :]
splitting_dft(m, n) = E_dft[excluded + n, segment] - E_dft[excluded + m, segment]
@printf(
    "Γ-K splitting error: conduction %.3f meV (reference %.3f), valence %.3f meV (reference %.3f)\n",
    1000maximum(abs, splitting_sawf(9, 10) - splitting_dft(9, 10)), spin_value("conduction_splitting_error_meV"),
    1000maximum(abs, splitting_sawf(7, 8) - splitting_dft(7, 8)), spin_value("valence_splitting_error_meV")
)

ring_radius = config["spin"]["ring_radius"]
θs = range(0, 2π; length = 25)[1:(end - 1)]
ring_k = [ring_radius .* [cos(θ), sin(θ), 0.0] for θ in θs]
ring = interpolate(tb_spin, (BandEnergy(), SpinExpectation()), to_fractional.(ring_k))
dresselhaus(k) = [k[1] * (k[2]^2 - k[3]^2), k[2] * (k[3]^2 - k[1]^2), k[3] * (k[1]^2 - k[2]^2)]
alignment = minimum(eachindex(ring_k)) do i
    g = dresselhaus(ring_k[i])
    norm(g) < 1.0e-3 * ring_radius^3 && return 1.0   # degenerate on the axes
    s = ring.spin_expectation[:, 9, i]
    abs(dot(s, g)) / (norm(s) * norm(g))
end
@printf("min |cos(⟨σ⟩, g)| on the ring: %.6f   reference %.6f\n", alignment, spin_value("texture_min_abs_cosine"))

grid = range(-0.15, 0.15; length = 13)
plane_k = [[x, y, 0.0] for y in grid for x in grid]
plane = interpolate(tb_spin, (BandEnergy(), SpinExpectation()), to_fractional.(plane_k))
plane_splitting = 1000 .* (plane.band_energy[10, :] - plane.band_energy[9, :])
split = findall(>(0.05), plane_splitting)   # meV
fig_spin = Figure(; size = (950, 430))
ax1 = Axis(fig_spin[1, 1]; xlabel = "|k| along Γ–K (2π/a)", ylabel = "spin splitting (meV)")
scatter!(ax1, k_segment, 1000splitting_dft(9, 10); color = :gray40, label = "conduction, DFT")
lines!(ax1, k_segment, 1000splitting_sawf(9, 10); color = :crimson, label = "conduction, SAWF")
scatter!(ax1, k_segment, 1000splitting_dft(7, 8); color = :gray40, marker = :utriangle, label = "valence, DFT")
lines!(ax1, k_segment, 1000splitting_sawf(7, 8); color = :royalblue, label = "valence, SAWF")
axislegend(ax1; position = :lt)
ax2 = Axis(fig_spin[1, 2]; aspect = 1, xlabel = "k_x (2π/a)", ylabel = "k_y (2π/a)", title = "lower conduction band, k_z = 0")
arrows2d!(
    ax2, [plane_k[i][1] for i in split], [plane_k[i][2] for i in split],
    plane.spin_expectation[1, 9, split], plane.spin_expectation[2, 9, split];
    lengthscale = 0.02, color = plane_splitting[split], colormap = :viridis,
)
Colorbar(fig_spin[1, 3]; colormap = :viridis, colorrange = extrema(plane_splitting[split]), label = "spin splitting (meV)")
fig_spin

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
