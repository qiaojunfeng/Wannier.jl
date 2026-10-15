@testmodule GrapheneSAWF begin
    # Shipped gauges and reference numbers of the graphene SAWF paper example;
    # the tutorial docs/literate/examples/sawf_graphene.jl shows the same
    # quantities with prose. Both must agree with reference/ in the artifact.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles, TOML
    export prefix, model, sm, reconstructed, gauges, reference_dir, wigner_seitz_dir, metrics, reference_summary, read_table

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
    # gauge files and method keys are those of the paper's reproduction archive
    sawf_ibz = read_gauge("sawf_schur_u_ibz.mat")
    gauges = (;
        mlwf = read_gauge("mlwf_u.mat"),
        mlwf_reconstructed = read_gauge("mlwf_reconstructed_u.mat"),
        sawf = reconstruct_gauges(sawf_ibz, sm.constraint),
        sawf_ibz,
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
    # the same gauges interpolated with the Wigner-Seitz supercell
    wigner_seitz_dir = joinpath(reference_dir, "wigner_seitz")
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
            ("mlwf", model, gauges.mlwf),
            ("mlwf_reconstructed", reconstructed, gauges.mlwf_reconstructed),
            ("sawf_schur", reconstructed, gauges.sawf),
        )
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-12
        # the reference Ω of the SAWF row is the optimizer objective evaluated on
        # the IBZ; the full-mesh spread of its reconstruction is the same number
        @test isapprox(spread(m, U).Ω, metrics[key].omega; atol = 1.0e-9)
    end
    # the spread of the SymmetricModel, evaluated on the IBZ, is that of the full mesh
    @test isapprox(spread(sm, gauges.sawf_ibz).Ω, spread(reconstructed, gauges.sawf).Ω; atol = 1.0e-10)
    # the ordinary MLWF happens to be nearly symmetric for graphene, both at the
    # representatives and across the stars (~1e-7)
    res = symmetry_residual(gauges.mlwf_reconstructed, sm)
    @test isapprox(res.covariance, metrics["mlwf_reconstructed"].covariance; rtol = 1.0e-6)
    @test isapprox(res.reconstruction, metrics["mlwf_reconstructed"].reconstruction; rtol = 1.0e-6)
    # the SAWF gauge is covariant to the representation noise and exactly reconstructed
    @test isapprox(
        covariance_residual(gauges.sawf_ibz, sm), metrics["sawf_schur"].covariance; rtol = 1.0e-6
    )
    @test reconstruction_residual(gauges.sawf, gauges.sawf_ibz, sm) < 1.0e-12
    @test frozen_eigenvalue_residual(reconstructed, gauges.sawf) < 1.0e-10
    # a short optimization from the projection start heads towards the reference
    # spread; `solve` records that it stopped early, without a warning
    result5 = @test_nowarn solve(Problem(sm, Variance()), OptimLBFGS(; max_iter = 5))
    @test !result5.converged
    @test spread(sm).Ω > spread(sm, result5.solution).Ω > metrics["sawf_schur"].omega - 1.0e-6
end

@testitem "graphene SAWF: K splitting with minimum-distance and Wigner-Seitz replicas" setup = [GrapheneSAWF] begin
    using TOML
    # the reference path: the 594 kpoints of reference/bands.csv
    table = read_table(joinpath(reference_dir, "bands.csv"))
    points = Wannier.Vec3.(table.kx, table.ky, table.kz)
    tick_table = read_table(joinpath(reference_dir, "path_ticks.csv"))
    iK = Int(tick_table.index[findfirst(==("K"), tick_table.label)])
    splitting(E) = E[5, iK] - E[4, iK]

    # the four interpolants of the SI table: two MLWFs, the raw SAWF and SAWF +
    # operator symmetrization (OS), keyed as in the reference tables
    interpolants(scheme) = (;
        mlwf = TightBindingModel(model, gauges.mlwf; Rspace_scheme = scheme),
        mlwf_reconstructed = TightBindingModel(reconstructed, gauges.mlwf_reconstructed; Rspace_scheme = scheme),
        sawf_raw = TightBindingModel(reconstructed, gauges.sawf; Rspace_scheme = scheme),
        sawf_closed = TightBindingModel(sm, gauges.sawf_ibz; Rspace_scheme = scheme, atol = 1.0e-6),
    )
    bands(tbs) = map(tb -> interpolate(tb, BandEnergy(), points).band_energy, tbs)
    reference_bands(table, key) = permutedims(reduce(hcat, [getproperty(table, Symbol("$(key)_band$(i)_eV")) for i in 1:5]))

    for (scheme, dir) in ((MinimumDistance(), reference_dir), (WignerSeitz(), wigner_seitz_dir))
        tbs = interpolants(scheme)
        E = bands(tbs)
        summary = TOML.parsefile(joinpath(dir, "summary.toml"))
        @test n_Rvectors(tbs.sawf_raw) == summary["n_rvectors_raw"]
        @test n_Rvectors(tbs.sawf_closed) == summary["n_rvectors_symmetrized"]
        # the interpolated bands reproduce the reference table
        dir_table = read_table(joinpath(dir, "bands.csv"))
        for key in keys(E)
            @test maximum(abs, E[key] - reference_bands(dir_table, key)) < 1.0e-8
        end
        # K splittings (table_interpolation.csv, meV)
        interpolation = read_table(joinpath(dir, "table_interpolation.csv"))
        for key in keys(E)
            reference = interpolation.dirac_gap_meV[findfirst(==(String(key)), interpolation.method)] / 1000
            @test isapprox(splitting(E[key]), reference; rtol = 1.0e-3, atol = 1.0e-12)
        end
        # SAWF + OS sits at the floor of the band path (K given to 12 decimals)
        # in either realization
        @test splitting(E.sawf_closed) < 1.0e-10
        @test isapprox((E.sawf_closed[4, iK] + E.sawf_closed[5, iK]) / 2, summary["dirac_energy_eV"]; atol = 1.0e-8)
        if scheme isa MinimumDistance
            # a covariant gauge gives a covariant minimum-distance realization:
            # OS adds no R-vector, and every interpolant keeps K degenerate
            @test n_Rvectors(tbs.sawf_closed) == n_Rvectors(tbs.sawf_raw) == 67
            @test covariance_residual(tbs.sawf_raw, tbs.sawf_closed.symmetry).hamiltonian < 1.0e-10
            @test all(splitting(E[key]) < 1.0e-8 for key in keys(E))
        else
            # the Wigner-Seitz realization is not covariant: the raw interpolants
            # split K by ~3.8 meV, gauge or no gauge, and OS completes the stars
            @test (n_Rvectors(tbs.sawf_raw), n_Rvectors(tbs.sawf_closed)) == (55, 95)
            @test covariance_residual(tbs.sawf_raw, tbs.sawf_closed.symmetry).hamiltonian > 1.0e-3
            for key in (:mlwf, :mlwf_reconstructed, :sawf_raw)
                @test 3.5e-3 < splitting(E[key]) < 4.0e-3
            end
        end
    end
end
