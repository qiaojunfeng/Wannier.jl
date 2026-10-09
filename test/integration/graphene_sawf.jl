@testmodule GrapheneSAWF begin
    # Shipped gauges and reference numbers of the graphene SAWF paper example;
    # the tutorial docs/literate/examples/sawf_graphene.jl shows the same
    # quantities with prose. Both must agree with reference/ in the artifact.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles, TOML
    export prefix, model, sm, reconstructed, gauges, reference_dir, metrics, reference_summary, read_table

    prefix = dataset"graphene_sawf/graphene_sawf"
    reference_dir = dataset"graphene_sawf/reference"
    gauges_dir = dataset"graphene_sawf/gauges"

    model = read_w90(prefix)
    # the full-mesh .win carries no disentanglement window; the paper freezes bands 1-4
    model.frozen_states[1:4, :] .= true
    sm = read_w90_ibz(prefix)
    sm.frozen_states[1:4, :] .= true
    # the full mesh reconstructed from the IBZ files
    reconstructed = Wannier.Model(sm)

    read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U
    gauges = (;
        mlwf = read_gauge("mlwf_u.mat"),
        reconstructed_mlwf = read_gauge("reconstructed_mlwf_u.mat"),
        sawf = read_gauge("sawf_u.mat"),
        sawf_ibz = read_gauge("sawf_u_ibz.mat"),
    )

    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    raw = read_table(joinpath(reference_dir, "method_metrics.csv"))
    metrics = Dict(
        String(raw.method[i]) => (;
            omega = raw.omega_A2[i], iterations = Int(raw.iterations[i]), covariance = raw.little_group_residual[i],
            reconstruction = raw.full_constraint_residual[i], dirac_gap = raw.dirac_gap_eV[i],
        ) for i in eachindex(raw.method)
    )
    reference_summary = TOML.parsefile(joinpath(reference_dir, "summary.toml"))
end

@testitem "graphene SAWF: inputs and constraint" setup = [GrapheneSAWF] begin
    @test n_kpoints(model) == 49 == reference_summary["nk_fbz"]
    @test n_kpoints(sm) == 8 == reference_summary["nk_ibz"]
    @test n_bands(model) == 20 && n_wannier(model) == 5
    @test n_symmetry_operations(sm) == reference_summary["nsymmetry_operations"]
    # the five-decimal .nnkp centers snap back to the exact Wyckoff positions
    exact = [[1 / 3, 2 / 3, 0], [2 / 3, 1 / 3, 0], [1 / 2, 1 / 2, 0], [0, 1 / 2, 0], [1 / 2, 0, 0]]
    @test all(isapprox.(sm.constraint.wannier_symmetry.centers, exact; atol = 1.0e-11))
    @test all(model.frozen_states[1:4, :]) && all(sm.frozen_states[1:4, :])
    @test !any(sm.frozen_states[5:end, :])
    @test reconstructed.frozen_states == model.frozen_states
    # both sets of files describe one calculation
    mismatch = eigenvalue_mismatch(reconstructed, model)
    @test isapprox(mismatch, reference_summary["direct_vs_reconstructed_eigenvalue_max_error_eV"]; rtol = 1.0e-6)
    @test mismatch < 1.0e-9
    @test isfeasible(wannier_feasibility(sm))
end

@testitem "graphene SAWF: published gauges" setup = [GrapheneSAWF] begin
    using LinearAlgebra
    for (key, m, U) in (
            ("direct_fbz_mlwf", model, gauges.mlwf),
            ("ibz_reconstructed_mlwf", reconstructed, gauges.reconstructed_mlwf),
            ("ibz_sawf", reconstructed, gauges.sawf),
        )
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-12
        # the reference Ω of the SAWF row is the optimizer objective evaluated on
        # the IBZ; it differs from the full-mesh spread by the representation noise
        @test isapprox(spread(m, U).Ω, metrics[key].omega; atol = key == "ibz_sawf" ? 1.0e-7 : 1.0e-9)
    end
    # the spread of the SymmetricModel, evaluated on the IBZ, is that of the full mesh
    @test isapprox(spread(sm, gauges.sawf_ibz).Ω, spread(reconstructed, gauges.sawf).Ω; atol = 1.0e-10)
    # the ordinary MLWF happens to be nearly symmetric for graphene, both at the
    # representatives and across the stars (~1e-7)
    res = symmetry_residual(gauges.reconstructed_mlwf, sm)
    @test isapprox(res.covariance, metrics["ibz_reconstructed_mlwf"].covariance; rtol = 1.0e-6)
    @test isapprox(res.reconstruction, metrics["ibz_reconstructed_mlwf"].reconstruction; rtol = 1.0e-6)
    # the SAWF gauge is covariant to the representation noise and exactly reconstructed
    @test isapprox(
        covariance_residual(gauges.sawf_ibz, sm), metrics["ibz_sawf"].covariance; rtol = 1.0e-6
    )
    @test reconstruction_residual(gauges.sawf, gauges.sawf_ibz, sm) < 1.0e-12
    @test frozen_eigenvalue_residual(reconstructed, gauges.sawf) < 1.0e-10
    # a short optimization from the projection start heads towards the reference spread
    U5 = localize(sm; max_iter = 5, show_every = 0)
    @test spread(sm).Ω > spread(sm, U5).Ω > metrics["ibz_sawf"].omega - 1.0e-6
end

@testitem "graphene SAWF: Dirac point and published bands" setup = [GrapheneSAWF] begin
    # the reference path: the 594 kpoints of reference/bands.csv
    table = read_table(joinpath(reference_dir, "bands.csv"))
    points = Wannier.Vec3.(table.kx, table.ky, table.kz)
    tick_table = read_table(joinpath(reference_dir, "path_ticks.csv"))
    iK = Int(tick_table.index[findfirst(==("K"), tick_table.label)])

    tb_direct = TightBindingModel(model, gauges.mlwf)
    tb_recon = TightBindingModel(reconstructed, gauges.reconstructed_mlwf)
    tb_raw = TightBindingModel(reconstructed, gauges.sawf)
    tb_sawf = TightBindingModel(sm, gauges.sawf_ibz; atol = 1.0e-6)
    @test n_Rvectors(tb_sawf) == n_Rvectors(tb_raw)   # a covariant minimum-distance support is already closed
    bands(tb) = interpolate(tb, BandEnergy(), points).band_energy
    gap(E) = E[5, iK] - E[4, iK]

    E_direct, E_recon, E_raw, E_sawf = bands(tb_direct), bands(tb_recon), bands(tb_raw), bands(tb_sawf)
    # Dirac gaps: the ordinary interpolants split K; with minimum-distance
    # replicas the covariant SAWF gauge already sits at the floor of the
    # tabulated K coordinate (~2e-11 eV), closed or not
    @test isapprox(gap(E_direct), metrics["direct_fbz_mlwf"].dirac_gap; rtol = 1.0e-3)
    @test isapprox(gap(E_recon), metrics["ibz_reconstructed_mlwf"].dirac_gap; rtol = 1.0e-3)
    @test isapprox(gap(E_raw), reference_summary["raw_sawf_fourier_dirac_gap_eV"]; rtol = 1.0e-3)
    @test gap(E_sawf) < 1.0e-9
    @test gap(E_raw) < 1.0e-9
    @test gap(E_direct) > 10 * gap(E_sawf)
    # the interpolated bands reproduce the reference table
    for (E, name) in ((E_direct, "direct"), (E_recon, "reconstructed"), (E_raw, "raw_sawf"), (E_sawf, "Rspace_sawf"))
        reference = permutedims(reduce(hcat, [getproperty(table, Symbol("$(name)_band$(i)_eV")) for i in 1:5]))
        @test maximum(abs, E - reference) < 1.0e-8
    end
    # Dirac energy of the closed interpolant
    @test isapprox((E_sawf[4, iK] + E_sawf[5, iK]) / 2, reference_summary["dirac_energy_eV"]; atol = 1.0e-8)
end
