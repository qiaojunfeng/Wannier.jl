# # Symmetry-adapted Wannier functions: Berry curvature of bcc Fe

#=
```@meta
CurrentModule = Wannier
```
=#

#=
This tutorial reproduces the iron example of the paper on symmetry-adapted
Wannier functions (SAWF) optimized on the irreducible Brillouin zone (IBZ):
the Berry-curvature panels of the interpolation figure and the "Wannier
interpolation from the IBZ" numbers of the main text, and the Fe section of
the Supplementary Material (SM). Every number printed below is compared with
the value shipped in the `reference/` folder of the dataset.

Ferromagnetic bcc Fe with spin–orbit coupling, magnetized along ``z``, keeps
16 of the 96 operations of the paramagnetic double group, half of them
antiunitary (a rotation combined with time reversal). The Berry curvature
``\Omega(\mathbf k)`` is an axial vector field that must transform covariantly
under every one of them: ``\Omega(g\mathbf k) = \pm R_g\,\Omega(\mathbf k)``,
with the minus sign for the antiunitary operations. An ordinary MLWF
interpolation violates this by O(1) at generic k-points. The SAWF gauge
satisfies it up to the noise of the representation data, and exactly, to
roundoff, once the interpolated operators are symmetrized (SAWF + OS, for
operator symmetrization).

We will

1. read the spinor IBZ files on the 8 × 8 × 8 mesh
2. load the shipped gauges and compare spreads and residuals
3. interpolate the bands along the DFT path and measure the RMS error
4. test the covariance of the Berry curvature at random k-points
5. draw the curvature and its covariance residual on a plane through Γ
6. interpolate the spin from the spin matrices of the IBZ run
7. evaluate a dense-mesh Brillouin-zone sum on the irreducible kpoints alone
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using Random
using Statistics
using DelimitedFiles
using TOML

prefix = dataset"Fe_soc_sawf/Fe"
reference_dir = dataset"Fe_soc_sawf/reference"
gauges_dir = dataset"Fe_soc_sawf/gauges"
readdir(dataset"Fe_soc_sawf")

#=
## The spinor IBZ files

The IBZ files (`.iamn`, `.immn`, `.ieig`, `.isym`) hold 40 bands after
excluding the eight lowest, and target 18 spinor Wannier functions of ``s``,
``p`` and ``d`` character, all centered on the single Fe atom at the origin.
The frozen window reaches 2 eV above the Fermi level, as in the paper:
`dis_froz_max` of the `.win` file, which also records the Fermi energy.
=#
win = read_win("$prefix.win")
E_F = win["fermi_energy"]
sm = read_w90_ibz(prefix)
# the full mesh reconstructed from the IBZ files, for the MLWF and
# the tight-binding models below
model = Wannier.Model(sm)
(
    n_kpoints(model), n_kpoints(sm), n_symmetry_operations(sm),
    count(op -> op.time_reversal, symmetry_operations(sm)),
)

#
(extrema(vec(sum(model.frozen_states; dims = 1))), isfeasible(wannier_feasibility(sm)))

#=
## Optimized gauges

The MLWF gauge optimized on the reconstructed full mesh (the reconstructed
MLWF, which shares the SAWF input, so that its difference from the SAWF is
due to the gauge alone) and the SAWF gauge on the 59 irreducible
representatives. Both runs stop at the 600-iteration cap before the gradient
tolerance of ``10^{-8}`` is reached; the SAWF ends at
``|g| = 6 \times 10^{-8}``.
=#
read_gauge(name) = read_u_mat(joinpath(gauges_dir, name)).U
U_recon = read_gauge("mlwf_reconstructed_u.mat")
U_sawf_ibz = read_gauge("sawf_schur_u_ibz.mat")
U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)

## a reference table as a named tuple of its columns, keyed by the CSV header
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
optimization = read_table(joinpath(reference_dir, "optimization.csv"))
row(name) = map(column -> column[findfirst(==(name), optimization.method)], optimization)
@printf(
    "%-20s Ω = %.9f Å²   reference %.9f (%d iterations)\n", "reconstructed MLWF",
    spread(model, U_recon).Ω, row("mlwf_reconstructed").omega_A2, row("mlwf_reconstructed").iterations
)
@printf(
    "%-20s Ω = %.9f Å²   reference %.9f (%d iterations)\n", "SAWF",
    spread(model, U_sawf).Ω, row("sawf_schur").omega_A2, row("sawf_schur").iterations
)

# The SAWF gauge is covariant to the noise of the spinor representations.
metrics = read_table(joinpath(reference_dir, "gauge_and_input_metrics.csv"))
metric(name) = metrics.value[findfirst(==(name), metrics.quantity)]
@printf(
    "SAWF little-group residual %.4e (reference %.4e), reconstruction %.1e\n",
    covariance_residual(U_sawf_ibz, sm), metric("sawf_little_group_residual"),
    reconstruction_residual(U_sawf, U_sawf_ibz, sm)
)
symmetry_residual(U_recon, sm)

#=
## Tight-binding models with the Berry connection

Besides the Hamiltonian, the Berry curvature needs the position operator in
the Wannier basis. The models below carry it as an extra Wannier operator
(`BerryConnection`). Three interpolants are compared: the reconstructed MLWF,
the raw Fourier interpolant of the SAWF gauge, and SAWF + OS, built from the
IBZ model: operator symmetrization averages the Hamiltonian and the Berry
connection over the little groups of the irreducible kpoints, around the
prescribed centers (`centers = :target`, all at the origin here), which makes
every Fourier-interpolated operator exactly covariant without changing the
gauge.

The models also carry the spin operator. A Bloch operator must be given in
the band gauge of the states reconstructed from the IBZ, so the `.spn` of a
separate full-mesh run cannot be used. With `irr_bz = .true.` and
`write_spn = .true.`, `pw2wannier90.x` writes the spin matrices of the 59
irreducible kpoints to `Fe.ispn`, in the format of a `.spn` file, and
[`reconstruct_bloch_operator`](@ref) expands them to the full mesh as an axial
vector odd under time reversal, ``S(g\mathbf k) = \pm \det(R_g) R_g\,
\mathcal K[S(\mathbf k)]``.
=#
spin_ibz = BlochOperator(read_spn("$prefix.ispn"))
spin = reconstruct_bloch_operator(spin_ibz, sm)
operators = (; berry_connection = BerryConnection(imlog_diag = false), spin)
tb_recon = TightBindingModel(model, U_recon; operators)
tb_raw = TightBindingModel(model, U_sawf; operators)
tb_sawf = TightBindingModel(sm, U_sawf_ibz; operators, centers = :target)
map(n_Rvectors, (; tb_recon, tb_raw, tb_sawf))

#=
## Bands along the DFT path

The path Γ–H–N–Γ–P–H|P–N has 374 points; the DFT bands were computed on
exactly these points. The RMS is taken over every DFT state below a cutoff,
comparing energy-ordered eigenvalues directly, once up to the Fermi level and
once up to the frozen-window edge.
=#
using QuantumEspressoIO
path = read_table(joinpath(reference_dir, "path.csv"))
points = Wannier.Vec3.(path.kx, path.ky, path.kz)
distance = path.distance_Ainv
qe = QuantumEspressoIO.read_pw_xml(joinpath(reference_dir, "dft.xml"))
E_dft = qe.eigenvalues
size(E_dft)

#
bands = (;
    mlwf_reconstructed = interpolate(tb_recon, BandEnergy(), points).band_energy,
    sawf_raw = interpolate(tb_raw, BandEnergy(), points).band_energy,
    sawf_os = interpolate(tb_sawf, BandEnergy(), points).band_energy,
)
# The DFT states below the cutoff, above the excluded bands, are paired by
# index with the Wannier bands: the lowest Wannier band belongs to the lowest
# DFT band that is not excluded.
excluded = length(win["exclude_bands"])
rms = read_table(joinpath(reference_dir, "bands", "rms.csv"))
rms_reference(name, cutoff) = rms.rms_meV[findfirst(i -> rms.method[i] == name && rms.cutoff_eV[i] == cutoff, eachindex(rms.method))]
for cutoff in (E_F, win["dis_froz_max"]), key in keys(bands)
    residual = band_energy_residual(
        getproperty(bands, key), E_dft; bands = (excluded + 1):size(E_dft, 1), window = (-Inf, cutoff),
    )
    @printf(
        "%-20s cutoff %.4f eV: RMS = %7.4f meV over %d states   reference %7.4f\n",
        key, cutoff, 1000 * residual.rms, residual.weight, rms_reference(String(key), cutoff)
    )
end

#=
## Covariance of the Berry curvature at random k-points

32 random k-points, the same as the paper (seeded). For each symmetry
operation ``g = \{W|v\}`` the curvature at ``g\mathbf k`` is compared with
``\pm R_g\,\Omega(\mathbf k)\,R_g^{T}``, ``R_g`` being the Cartesian rotation
and the sign ``-1`` for antiunitary operations; [`covariance_residual`](@ref
covariance_residual(::TightBindingModel, ::Wannier.Observable, ::AbstractVector{<:Wannier.SymOp}, ::AbstractVector))
returns the residual ``Δ_g(\mathbf k)`` for every pair of a k-point and an
operation. It is summarised as its maximum, RMS and global relative size
``δ_Ω`` over all of them, relative to the larger of the two curvatures
compared (SM, Fe section).
=#
observable = BerryCurvature(E_F; formulation = LVTS12())
rng = MersenneTwister(20260904)
test_kpoints = [Wannier.vec3(rand(rng, 3) .- 0.5) for _ in 1:32]
lattice = real_lattice(model)
cartesian_rotation(op) = real.(lattice * op.W * inv(lattice))

function covariance_residuals(tb, kpoints)
    (; residual, source_norm, target_norm) = covariance_residual(tb, observable, symmetry_operations(sm), kpoints)
    scale = max.(source_norm, target_norm)
    return (;
        residual, maximum = maximum(residual), rms = sqrt(mean(abs2, residual)),
        global_relative = sqrt(sum(abs2, residual) / sum(abs2, scale)),
    )
end
summary_reference = read_table(joinpath(reference_dir, "berry_covariance_summary.csv"))
reference_residual(name) = map(column -> column[findfirst(==(name), summary_reference.method)], summary_reference)
covariance = map(tb -> covariance_residuals(tb, test_kpoints), (; mlwf_reconstructed = tb_recon, sawf_raw = tb_raw, sawf_os = tb_sawf))
@printf("%-20s %12s %12s %12s   %s\n", "model", "max Δ_g (Å²)", "RMS (Å²)", "δ_Ω", "reference max / δ_Ω")
for (name, d) in pairs(covariance)
    r = reference_residual(String(name))
    @printf("%-20s %12.2e %12.2e %12.2e   %.2e / %.2e\n", name, d.maximum, d.rms, d.global_relative, r.max_absolute_A2, r.global_relative)
end

#=
The raw Fourier interpolant of the SAWF gauge is already covariant to a few
``10^{-8}`` Å², because the gauge itself is covariant on the mesh up to the
noise of the representation data; operator symmetrization removes the
remaining off-mesh residual down to roundoff. The MLWF interpolant breaks the
symmetry at the level of the curvature itself.

The order-one ``δ_Ω`` of the MLWF does not mean an order-one error at every
momentum. One of the 32 momenta lies within a few meV of the Fermi surface,
and the symmetry breaking of the MLWF moves a band across the Fermi level at
some of its images, where the curvature peaks (SM, Fe section). That one
momentum carries almost all of the numerator of ``δ_Ω``:
=#
outlier_share(residual) = let squared = vec(sum(abs2, residual; dims = 2))
    (argmax(squared), 100 * maximum(squared) / sum(squared))
end
outliers = read_table(joinpath(reference_dir, "summary.csv"))
outlier_reference(name) = outliers.value[findfirst(==(name), outliers.quantity)]
ik_outlier, share = outlier_share(covariance.mlwf_reconstructed.residual)
@printf(
    "momentum %d carries %.2f%% of the squared MLWF residual (reference: momentum %d, %.2f%%)\n",
    ik_outlier, share, outlier_reference("mlwf_reconstructed_outlier_kpoint_index"),
    outlier_reference("mlwf_reconstructed_outlier_share_percent")
)

#=
## The curvature on a plane through Γ

A 200 × 200 slice spanned by ``(\tfrac12, -\tfrac12, -\tfrac12)`` and
``(\tfrac12, \tfrac12, \tfrac12)``, the Cartesian ``k_y = 0`` plane,
sampled at half-cell offsets so that no point of the 8 × 8 × 8 input mesh is
hit; the paper's figure samples the same square with 400 × 400 points. The
covariance residual is drawn for one operation, the one with the largest RMS
residual of the reconstructed MLWF over the 32 random momenta above.
=#
N = 200
first_vector, second_vector = Wannier.vec3([0.5, -0.5, -0.5]), Wannier.vec3([0.5, 0.5, 0.5])
uv = [((i + 0.5) / N, (j + 0.5) / N) for j in 0:(N - 1) for i in 0:(N - 1)]
slice_kpoints = [u * first_vector + v * second_vector for (u, v) in uv]
slice_reference = read_table(joinpath(reference_dir, "berry_slice.csv"))
berry_summary = TOML.parsefile(joinpath(reference_dir, "berry_summary.toml"))
operation_rms = vec(sqrt.(mean(abs2, covariance.mlwf_reconstructed.residual; dims = 1)))
iworst = argmax(operation_rms)
worst = symmetry_operations(sm)[iworst]
(iworst, berry_summary["slice_operation_index"], worst.comment)

#=
It is the inversion ``\{\bar 1|0\}``, as in the paper.
=#

#
R_worst = cartesian_rotation(worst)
parity_worst = worst.time_reversal ? -1.0 : 1.0
rotated_kpoints = [Wannier.rotate_kpoint(k, worst) for k in slice_kpoints]
slices = map((; mlwf_reconstructed = tb_recon, sawf_raw = tb_raw, sawf_os = tb_sawf)) do tb
    source = interpolate(tb, observable, slice_kpoints).berry_curvature
    target = interpolate(tb, observable, rotated_kpoints).berry_curvature
    axial = [Wannier.antisymmetrictensor_to_axialvector(source[:, :, i]) for i in eachindex(slice_kpoints)]
    residual = [norm(target[:, :, i] - parity_worst .* R_worst * source[:, :, i] * R_worst') for i in eachindex(slice_kpoints)]
    (; axial, residual)
end
# agreement with the SAWF + OS reference on a 20 × 20 sub-grid of the slice;
# point (i, j) of the grid is entry j N + i + 1 of `slice_kpoints`
reference_points = @. Int(slice_reference.j) * N + Int(slice_reference.i) + 1
reference_norm = hypot.(slice_reference.omega_x_A2, slice_reference.omega_y_A2, slice_reference.omega_z_A2)
maximum(abs, [norm(slices.sawf_os.axial[k]) for k in reference_points] .- reference_norm)

#=
## Figure

Top row: ``\Omega_z`` on the slice, on a symmetric logarithmic scale clipped
at the 98th percentile of ``|\Omega_z|``, as in the paper. Bottom row: the
covariance residual ``Δ_g`` for the inversion, logarithmic, on one shared color
scale. The MLWF residual is of the size of the curvature; the SAWF + OS
residual is at floating-point precision. The axes are ``k_x a / 2π = u`` and
``k_z a / 2π = v``.
=#
using CairoMakie

grid(values) = reshape(values, N, N)
Ω_z = map(s -> [Ω[3] for Ω in s.axial], slices)
limit = quantile(abs.(reduce(vcat, collect(Ω_z))), 0.98)
fig = Figure(; size = (1050, 640))
titles = ("reconstructed MLWF", "SAWF, raw Fourier", "SAWF + OS")
for (col, (key, title)) in enumerate(zip(keys(slices), titles))
    s = getproperty(slices, key)
    ax1 = Axis(fig[1, col]; title, aspect = 1, xlabel = "u", ylabel = col == 1 ? "v" : "")
    hm1 = heatmap!(
        ax1, range(0, 1; length = N), range(0, 1; length = N), grid(clamp.(getproperty(Ω_z, key), -limit, limit));
        colormap = Reverse(:RdBu), colorrange = (-limit, limit), colorscale = Makie.Symlog10(1.0e-3 * limit)
    )
    ax2 = Axis(fig[2, col]; aspect = 1, xlabel = "u", ylabel = col == 1 ? "v" : "")
    hm2 = heatmap!(
        ax2, range(0, 1; length = N), range(0, 1; length = N), grid(log10.(s.residual .+ 1.0e-16));
        colormap = :magma, colorrange = (-14, 3)
    )
    col == 3 && Colorbar(fig[1, 4], hm1; label = "Ω_z (Å²)")
    col == 3 && Colorbar(fig[2, 4], hm2; label = "log₁₀ covariance residual (Å²)")
end
fig

#=
## Spin from the irreducible wedge

On the mesh, every interpolant reproduces the DFT spin of the frozen states,
which lie in the Wannier subspace. The comparison sums the expectations over
each degenerate multiplet, since the value of a single band of a multiplet
depends on its gauge.
=#
function multiplet_sums(S, E; atol = 1.0e-5)
    sums, first_band = Vector{Vector{Float64}}(), 1
    for n in eachindex(E)
        n == lastindex(E) || E[n + 1] - E[n] > atol || continue
        push!(sums, vec(sum(S[:, first_band:n]; dims = 2)))
        first_band = n + 1
    end
    return sums
end
models = (; mlwf_reconstructed = tb_recon, sawf_raw = tb_raw, sawf_os = tb_sawf)
spin_mesh = read_table(joinpath(reference_dir, "spin_mesh.csv"))
kpoints_ibz = sm.constraint.kpoint_stars.kpoints_ibz
for (name, tb) in pairs(models)
    result = interpolate(tb, (BandEnergy(), SpinExpectation()), kpoints_ibz)
    mismatch = maximum(eachindex(kpoints_ibz)) do iki
        E = sm.eigenvalues[:, iki]
        frozen = findall(<=(win["dis_froz_max"]), E)
        S_dft = real.(reduce(hcat, [diag(spin_ibz.values[:, :, a, iki])[frozen] for a in 1:3])')
        maximum(norm, multiplet_sums(result.spin_expectation[:, frozen, iki], E[frozen]) - multiplet_sums(S_dft, E[frozen]))
    end
    i = findfirst(==(String(name)), spin_mesh.method)
    @printf("%-20s max |ΔS| over the frozen states %.1e   reference %.1e\n", name, mismatch, spin_mesh.max_spin_mismatch[i])
end

#=
Off the mesh, the spin of the occupied states,
``\mathbf M(\mathbf k) = \sum_{\varepsilon_n(\mathbf k) < E_F} \langle \boldsymbol\sigma \rangle_n(\mathbf k)``,
must transform like the magnetization: ``\mathbf M(g\mathbf k) = \pm \det(R_g) R_g \mathbf M(\mathbf k)``,
with the minus sign for the antiunitary operations. The test uses the same 32
random momenta and all 16 operations as the Berry curvature.
=#
law = Wannier.AxialVector(time_reversal = Wannier.Odd())
occupied_spin(tb, ks) = let r = interpolate(tb, (BandEnergy(), SpinExpectation()), ks)
    reduce(hcat, [vec(sum(r.spin_expectation[:, r.band_energy[:, ik] .< E_F, ik]; dims = 2)) for ik in eachindex(ks)])
end
function spin_covariance(tb)
    M = occupied_spin(tb, test_kpoints)
    residual, scale = Float64[], Float64[]
    for op in symmetry_operations(sm)
        Mg = occupied_spin(tb, [Wannier.rotate_kpoint(k, op) for k in test_kpoints])
        for ik in eachindex(test_kpoints)
            push!(residual, norm(Mg[:, ik] - Wannier._transform_observable(M[:, ik], law, op, lattice)))
            push!(scale, max(norm(M[:, ik]), norm(Mg[:, ik])))
        end
    end
    return (; maximum = maximum(residual), global_relative = sqrt(sum(abs2, residual) / sum(abs2, scale)))
end
spin_reference = read_table(joinpath(reference_dir, "spin_covariance_summary.csv"))
@printf("%-20s %14s %12s   %s\n", "model", "max |ΔM|", "δ_M", "reference max / δ_M")
for (name, tb) in pairs(models)
    d = spin_covariance(tb)
    i = findfirst(==(String(name)), spin_reference.method)
    @printf(
        "%-20s %14.2e %12.2e   %.2e / %.2e\n", name, d.maximum, d.global_relative,
        spin_reference.max_absolute[i], spin_reference.global_relative[i]
    )
end

#=
The spin texture of the bands along the DFT path, from SAWF + OS: the color
is ``\langle \sigma_z \rangle`` of each band, along the magnetization.
=#
spin_path = interpolate(tb_sawf, (BandEnergy(), SpinExpectation([0, 0, 1])), points)
# the path jumps from H to P at one distance: break the lines there
jumps = findall(iszero, diff(distance))
function with_breaks(values)
    v = collect(Float64, values)
    for i in reverse(jumps)
        insert!(v, i + 1, NaN)
    end
    return v
end
fig_spin = Figure(; size = (720, 420))
ax = Axis(fig_spin[1, 1]; xlabel = "path (Å⁻¹)", ylabel = "E - E_F (eV)", limits = (nothing, (-8, 4)))
for n in axes(spin_path.band_energy, 1)
    lines!(
        ax, with_breaks(distance), with_breaks(spin_path.band_energy[n, :] .- E_F);
        color = with_breaks(spin_path.spin_expectation[n, :]), colormap = :RdBu, colorrange = (-1, 1), linewidth = 2,
    )
end
hlines!(ax, [0.0]; color = :gray, linestyle = :dash)
Colorbar(fig_spin[1, 2]; colormap = :RdBu, colorrange = (-1, 1), label = "⟨σ_z⟩")
fig_spin

#=
## Brillouin-zone sums from the irreducible kpoints

A covariant interpolant need not be evaluated on a whole dense mesh: its
values at the irreducible kpoints of the mesh determine all others through
the symmetry operations (SM, "Mesh observables from the irreducible
momenta"). [`interpolate`](@ref) does this when given an
[`IrreducibleKpoints`](@ref) instead of a list of kpoints: it interpolates at
the irreducible kpoints only and expands the band energies and the Berry
curvature to the full mesh. On a 20 × 20 × 20 mesh the 16 magnetic
operations leave
=#
kgrid = [20, 20, 20]
ibz = IrreducibleKpoints(kgrid, tb_sawf.symmetry.symops)
mesh_kpoints = Wannier.uniform_kpoints(kgrid)
@printf(
    "%d irreducible of %d kpoints, a reduction by %.1f (%.1f on the paper's 40 × 40 × 40 mesh)\n",
    n_kpoints(ibz), length(mesh_kpoints), length(mesh_kpoints) / n_kpoints(ibz),
    40^3 / n_kpoints(IrreducibleKpoints([40, 40, 40], tb_sawf.symmetry.symops))
)

#=
The expansion is exact only for an interpolant that is covariant at every
momentum. Comparing it with the direct interpolation on all 8000 kpoints
shows the three regimes: exact to roundoff for SAWF + OS, exact up to the
representation noise of the gauge for the raw SAWF, and a silent
symmetrization of the MLWF interpolant, whose Berry curvature on the
expanded mesh differs from its own interpolation at order one.
=#
observables = (BandEnergy(), observable)
dense_reference = read_table(joinpath(reference_dir, "reconstruction_benchmark.csv"))
dense_row(name) = findfirst(i -> dense_reference.mesh[i] == 20 && dense_reference.method[i] == name, eachindex(dense_reference.mesh))
@printf("%-20s %16s %22s   %s\n", "model", "max |Δε| (eV)", "‖ΔΩ‖/‖Ω‖ mismatch", "reference")
for (name, tb) in pairs((; mlwf_reconstructed = tb_recon, sawf_raw = tb_raw, sawf_os = tb_sawf))
    direct = interpolate(tb, observables, mesh_kpoints)
    expanded = interpolate(tb, observables, ibz)
    mismatch = norm(expanded.berry_curvature - direct.berry_curvature) / norm(direct.berry_curvature)
    i = dense_row(String(name))
    @printf(
        "%-20s %16.1e %22.1e   %.1e / %.1e\n", name, maximum(abs, expanded.band_energy - direct.band_energy),
        mismatch, dense_reference.max_energy_mismatch_eV[i], dense_reference.relative_curvature_mismatch[i]
    )
end

#=
## What to take away

- The SAWF gauge costs 6.5 Å² of spread against the MLWF and about 1.5 meV of
  RMS below the Fermi level.
- At 32 random momenta and all 16 magnetic operations, the relative Berry
  curvature covariance residual ``δ_Ω`` is ``1.1`` for the reconstructed
  MLWF, ``1.3 \times 10^{-9}`` for the SAWF and a few
  ``10^{-13}``, roundoff, for SAWF + OS (``2.4 \times 10^{-13}`` in the
  paper); one momentum at the Fermi surface carries more than 99.9% of the
  MLWF residual.
- The spin matrices of the IBZ run (`Fe.ispn`) give the spin operator of all
  three interpolants, which reproduce the DFT spin of the frozen states on the
  mesh to ``10^{-11}``. Off the mesh the occupied-state spin of the
  reconstructed MLWF breaks its covariance by up to ``1`` (``δ_M = 0.07``),
  that of the SAWF by ``10^{-10}``, and SAWF + OS is covariant to roundoff.
- Evaluated on the irreducible kpoints of a dense mesh and expanded, SAWF + OS
  reproduces the full-mesh Berry curvature to roundoff, at a cost reduced by
  the mesh reduction factor; an MLWF interpolant is silently symmetrized
  instead.
=#
