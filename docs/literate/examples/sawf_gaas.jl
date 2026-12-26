# # Projectability-disentangled SAWFs: GaAs with SOC

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial builds symmetry-adapted Wannier functions (SAWFs) of GaAs with
spin–orbit coupling on the irreducible Brillouin zone (IBZ), starting from
the pseudo-atomic orbitals of the pseudopotentials instead of hand-written
trial orbitals, and uses their projectability to choose the frozen states.
Every number printed below is compared with the value shipped in the
`reference/` folder of the dataset.

With `atom_proj = .true.` and `irr_bz = .true.`, `pw2wannier90.x` projects
the Bloch states of the irreducible k-points onto the pseudo-atomic orbitals
(`.iamn`), writes the symmetry representations of these orbitals (`.isym`),
and lists them in `prefix.orb`: atom, angular momentum, and their exact
coefficients in the real spherical harmonics of Wannier90. In a fully
relativistic calculation these orbitals are the ``|l, j, m_j⟩`` spinors (the
*j basis*), while the Wannier90 spinor projections `Ga: s;p` are real
harmonics times spin up or down (the *l basis*). Both describe the same
shells, related by a constant unitary matrix on each shell.

We will

1. read the two sets of IBZ files of one DFT run
2. see why the bases are compared with the Fréchet spread
3. optimize both bases with the same frozen window: one Wannier subspace
4. read the spin–orbit splitting from the on-site Hamiltonian
5. let the projectability choose the frozen states
6. compare the interpolated bands with DFT
7. interpolate the spin texture of the Dresselhaus splitting
=#

# ## Preparation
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
## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end

#=
## The two sets of IBZ files

Zincblende GaAs on an 8 × 8 × 8 mesh (29 irreducible k-points), 40 bands
after excluding the 20 Ga and As 3d semicore spinor bands, 16 spinor Wannier
functions of s and p character on both atoms. The top level holds the files
of the Wannier90 projections; `atom_proj/` those of the pseudo-atomic
orbitals, whose overlaps and eigenvalues (`.immn`, `.ieig`) are the same
files, since both come from one DFT run.
=#
win = read_win(joinpath(dataset_dir, "GaAs.win"))
orb = read_orb(joinpath(dataset_dir, "atom_proj", "GaAs.orb"))
[(o.species, o.l, o.label) for o in orb.orbitals]

#=
Without projections in the `.nnkp` (the `auto_projections` of `atom_proj`),
[`read_w90_ibz`](@ref) takes the Wannier centers, the atoms, and the exact
symmetry representations of the orbitals from the `.orb` file.
=#
sm_l = read_w90_ibz(joinpath(dataset_dir, "GaAs"))
sm_j = read_w90_ibz(joinpath(dataset_dir, "atom_proj", "GaAs"))
(n_kpoints(sm_l), n_symmetry_operations(sm_l), sm_j.constraint.wannier_symmetry.centers[[1, 9]])

#=
## Why the Fréchet spread

The two bases differ only within each shell of each atom. At the ``T_d`` sites
of GaAs the symmetry pins every Wannier center to its atom, so in the
continuum the spread ``\sum_n \langle r^2 \rangle_n - |\langle \mathbf r
\rangle_n|^2`` cannot tell them apart: ``\sum_n \langle r^2 \rangle_n`` is a
trace, and the centers do not move.

On a k mesh, the Marzari–Vanderbilt spread evaluates each ``\langle r^2
\rangle_n`` from the diagonal overlaps ``M_{nn}^{(\mathbf k, \mathbf b)}``
through ``1 - |M_{nn}|^2`` and ``(\mathrm{Im} \ln M_{nn})^2``. These
expressions are not linear in the overlaps, so the sum over a shell is no
longer a trace, and its finite-difference error depends on the basis within
the shell. The two bases then minimize slightly different functions, and
their optima differ by a small amount that depends on the mesh.

The Fréchet spread ([`Frechet`](@ref)) is linear in the zone-averaged
diagonal overlaps and gives all members of a shell one center. Its value for
a shell is the trace of the overlap block of that shell, which a basis change
within the shell does not change, on any mesh. It is the right functional to
compare the bases.

## One Wannier subspace in two bases

With the same frozen window (the `dis_froz_max` of the l basis, 0.57 eV above
the conduction-band minimum) the two Fréchet SAWFs coincide: the spreads are
equal, and so are the projectors onto the Wannier subspace.
=#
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

#=
The Wannier functions themselves differ. The six Ga p functions of the l
basis are equivalent and share one spread; in the j basis they split into a
``p_{3/2}`` quartet and a ``p_{1/2}`` doublet, with the same total.
=#
ga_p = 3:8
(F_l.ω[ga_p], F_j.ω[ga_p], sum(F_l.ω[ga_p]) - sum(F_j.ω[ga_p]))

#=
## The on-site Hamiltonian

The physics of the j basis shows in the on-site block ``H(\mathbf R = 0)``.
At a ``T_d`` site, spin–orbit coupling splits a p shell into ``j = 3/2`` and
``j = 1/2`` multiplets, two different irreducible representations of the
double group, so the on-site Hamiltonian is diagonal in the j basis. In the
l basis the same coupling appears as off-diagonal elements. The eigenvalues
of the p block, the same in both bases, give the spin–orbit splitting of the
Wannier p shells.
=#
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

#=
The splitting of the As p functions is close to the spin–orbit splitting
``Δ_0`` of the valence bands at Γ, which mostly have As p character:
=#
qe = QuantumEspressoIO.read_pw_xml(joinpath(reference_dir, "dft.xml"))
E_dft = qe.eigenvalues
path = read_table(joinpath(reference_dir, "path.csv"))
iΓ = findfirst(==("Γ"), path.label)
excluded = length(win["exclude_bands"])
Δ0 = E_dft[excluded + 5, iΓ] - E_dft[excluded + 3, iΓ]   # Γ8 − Γ7 valence levels

#=
## Projectability disentanglement

A pseudo-atomic orbital is a natural measure of how much of a Bloch state
the Wannier functions should hold. After Löwdin orthonormalization of the
orbitals, the projectability ``p_{n\mathbf k} = \sum_i |⟨ψ_{n\mathbf k}|φ_i⟩|^2``
lies between 0 and 1. The `.win` of `atom_proj/` freezes every state with
``p \ge 0.95``, excludes those with ``p < 0.01``, and freezes the valence
bands by energy (`dis_froz_max` just above the valence-band maximum). The
conduction states of high s, p character are then frozen without choosing a
conduction window by hand.
=#
frozen_counts(sm) = extrema(vec(sum(sm.frozen_states; dims = 1)))
(; l_basis = frozen_counts(sm_l), projectability = frozen_counts(sm_j))

#
U_pd = localize(sm_j, Frechet(); solver...)
F_pd = evaluate(sm_j, Frechet(), U_pd)
@printf("projectability-disentangled SAWF  Ω_F = %.8f Å²   reference %.8f\n", F_pd.Ω, spread_reference("atom_proj"))

#=
## Bands against DFT

The DFT bands were computed on the 190 points of the path L–Γ–X–W–K–Γ. The
RMS is taken over the DFT states below the valence-band maximum, and below
the conduction-band minimum plus 0.5 eV.
=#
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

#=
Both reproduce the valence bands. With the energy window, the conduction
band is followed only below the frozen window (dotted line) and not, for
example, along L–Γ above it. The projectability windows freeze the
conduction states of high s, p character wherever they are, and follow the
lowest conduction band along L–Γ and K–Γ. Near X and W it acquires Ga d and
higher s character, which a basis of s and p functions does not hold.
=#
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

#=
## Spin texture: the Dresselhaus splitting

GaAs has no inversion center, so spin–orbit coupling splits the bands into
pairs of opposite spin away from Γ and the other time-reversal-invariant
momenta (the Dresselhaus effect). The spin of the interpolated bands needs
the spin operator in the band gauge of the states reconstructed from the IBZ.
`pw2wannier90.x` with `write_spn = .true.` and `irr_bz = .true.` writes the
spin matrices of the irreducible k-points to `GaAs.ispn`, in the format of a
`.spn` file, and [`reconstruct_bloch_operator`](@ref) expands them to the full
mesh. The same file serves both bases, since it describes the Bloch states.
=#
spin_ibz = BlochOperator(read_spn(joinpath(dataset_dir, "GaAs.ispn")))
tb_spin = TightBindingModel(
    sm_j, U_pd; centers = :target, operators = (; spin = reconstruct_bloch_operator(spin_ibz, sm_j))
)
spin_reference = read_table(joinpath(reference_dir, "spin.csv"))
spin_value(name) = spin_reference.value[findfirst(==(name), spin_reference.quantity)]

#=
The splitting is small near Γ, cubic in ``|\mathbf k|`` for the conduction
band, and only a dense enough mesh resolves it. On this 8 × 8 × 8 mesh the
SAWF follows the DFT splitting along Γ–K to about a meV within ``0.3 \times
2π/a`` of Γ; on a 6 × 6 × 6 mesh the error is of the size of the splitting
itself.
=#
lattice = real_lattice(sm_j)
a = sqrt(2) * norm(lattice[:, 1])                       # cubic lattice constant, Å
to_fractional(u) = Wannier.Vec3((lattice' * u / a)...)  # Cartesian k in units of 2π/a
kmax = config["spin"]["splitting_kmax"]
segment = filter(findlast(==("K"), path.label):findlast(==("Γ"), path.label)) do i
    norm(inv(lattice') * points[i] * a) <= kmax + 1.0e-9
end
k_segment = [norm(inv(lattice') * points[i] * a) for i in segment]
E_segment = interpolate(tb_spin, BandEnergy(), points[segment]).band_energy
## splitting of the Wannier bands (m, n), and of the same DFT bands above the excluded ones
splitting_sawf(m, n) = E_segment[n, :] - E_segment[m, :]
splitting_dft(m, n) = E_dft[excluded + n, segment] - E_dft[excluded + m, segment]
@printf(
    "Γ-K splitting error: conduction %.3f meV (reference %.3f), valence %.3f meV (reference %.3f)\n",
    1000maximum(abs, splitting_sawf(9, 10) - splitting_dft(9, 10)), spin_value("conduction_splitting_error_meV"),
    1000maximum(abs, splitting_sawf(7, 8) - splitting_dft(7, 8)), spin_value("valence_splitting_error_meV")
)

#=
In the ``k_z = 0`` plane, ``T_d`` symmetry fixes the direction of the spin of the
split conduction band near Γ along the Dresselhaus vector
``\mathbf g(\mathbf k) = (k_x(k_y^2 - k_z^2), k_y(k_z^2 - k_x^2), k_z(k_x^2 - k_y^2))``:
in the plane it is tangential, ``\propto k_x k_y (k_y, -k_x, 0)``, and vanishes
on the [100] and [010] axes, where the pair stays degenerate. On a ring
around Γ, the interpolated spin of the lower band is parallel or
antiparallel to ``\mathbf g`` everywhere:
=#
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

#=
Left: the spin splitting of the lowest conduction pair and of the top
valence pair along Γ–K, SAWF against DFT. Right: the spin texture of the
lower conduction band in the ``k_z = 0`` plane, the arrows giving the
in-plane ``\langle \boldsymbol\sigma \rangle`` and the color the splitting.
On the axes the pair is degenerate, the spin of one band of it is not
defined, and those points are left out.
=#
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

#=
## What to take away

- `pw2wannier90.x` with `atom_proj` and `irr_bz` writes the IBZ files of the
  pseudo-atomic orbitals together with their `.orb` list, from which
  `read_w90_ibz` takes the centers and the exact orbital representations.
- On a ``T_d`` site the l and j bases span the same Wannier subspace; with the
  Fréchet spread the two SAWFs coincide on any mesh, while the
  Marzari–Vanderbilt spread separates them by a small, mesh-dependent amount
  because it is not linear in the overlaps.
- Only the j basis makes the on-site Hamiltonian diagonal and gives the
  spin–orbit splitting of the p shells directly (0.3 eV for As p).
- Projectability windows freeze the conduction states of s, p character by
  themselves and reproduce the valence and the lowest conduction bands to a
  few meV.
- The spin matrices of the IBZ run (`.ispn`) give the spin of the
  interpolated bands. On this mesh the SAWF follows the Dresselhaus
  splitting of DFT to about a meV near Γ, and its spin texture has the
  direction the ``T_d`` symmetry prescribes.
=#
