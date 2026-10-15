@testmodule FeSOC begin
    # Shipped gauges and reference numbers of the bcc Fe Berry-curvature
    # example of the SAWF paper; docs/literate/examples/sawf_fe.jl shows the same
    # quantities with prose. Both must agree with reference/ in the artifact.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    export sm, model, win, U_recon, U_sawf, U_sawf_ibz, reference_dir, operators, tb_recon, tb_raw, tb_sawf, read_table

    prefix = dataset"Fe_soc_sawf/Fe"
    reference_dir = dataset"Fe_soc_sawf/reference"
    gauges_dir = dataset"Fe_soc_sawf/gauges"
    # the excluded bands, the frozen window (E_F + 2 eV) and the Fermi energy
    win = read_win("$prefix.win")

    sm = read_w90_ibz(prefix)
    model = Wannier.Model(sm)

    # file names of the paper's reproduction archive
    read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U
    U_recon = read_gauge("mlwf_reconstructed_u.mat")
    U_sawf_ibz = read_gauge("sawf_schur_u_ibz.mat")
    U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)

    operators = (; berry_connection = BerryConnection(imlog_diag = false))
    tb_recon = TightBindingModel(model, U_recon; operators)
    tb_raw = TightBindingModel(model, U_sawf; operators)
    tb_sawf = TightBindingModel(sm, U_sawf_ibz; operators, centers = :target)

    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
end

@testitem "Fe SOC: IBZ files, gauges and residuals" setup = [FeSOC] begin
    using LinearAlgebra
    @test n_bands(model) == 40 && n_wannier(model) == 18
    @test n_kpoints(model) == 512 && n_kpoints(sm) == 59
    symops = symmetry_operations(sm)
    @test length(symops) == 16 && count(op -> op.time_reversal, symops) == 8
    @test isfeasible(wannier_feasibility(sm))
    @test model.frozen_states == (model.eigenvalues .<= win["dis_froz_max"])
    @test extrema(vec(sum(model.frozen_states; dims = 1))) == (7, 12)

    optimization = read_table(joinpath(reference_dir, "optimization.csv"))
    row(name) = map(column -> column[findfirst(==(name), optimization.method)], optimization)
    for U in (U_recon, U_sawf)
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-11
    end
    @test isapprox(spread(model, U_recon).Ω, row("mlwf_reconstructed").omega_A2; atol = 1.0e-8)
    @test isapprox(spread(model, U_sawf).Ω, row("sawf_schur").omega_A2; atol = 1.0e-6)   # IBZ objective vs full-mesh spread

    metrics = read_table(joinpath(reference_dir, "gauge_and_input_metrics.csv"))
    metric(name) = metrics.value[findfirst(==(name), metrics.quantity)]
    @test isapprox(covariance_residual(U_sawf_ibz, sm), metric("sawf_little_group_residual"); rtol = 1.0e-6)
    @test reconstruction_residual(U_sawf, U_sawf_ibz, sm) < 1.0e-13
    res = symmetry_residual(U_recon, sm)
    @test res.covariance > 1 && res.reconstruction > res.covariance
    @test frozen_eigenvalue_residual(model, U_sawf) < 1.0e-10
end

@testitem "Fe SOC: bands along the DFT path" setup = [FeSOC] begin
    path = read_table(joinpath(reference_dir, "path.csv"))
    points = Wannier.Vec3.(path.kx, path.ky, path.kz)
    @test length(points) == 374
    # the columns band1_eV, band2_eV, ... of a band table, as n_bands × n_kpoints
    function band_energies(table)
        n = count(startswith("band"), String.(keys(table)))
        return permutedims(reduce(hcat, [getproperty(table, Symbol("band$(i)_eV")) for i in 1:n]))
    end
    # the DFT bands on the same path, exported from the QE XML by the paper scripts
    dft = read_table(joinpath(reference_dir, "bands", "dft.csv"))
    @test maximum(maximum(abs, Wannier.Vec3(dft.kx[i], dft.ky[i], dft.kz[i]) - points[i]) for i in eachindex(dft.kx)) < 1.0e-12
    E_dft = band_energies(dft)   # the eight excluded bands are already dropped
    @test size(E_dft, 2) == length(points)

    rms = read_table(joinpath(reference_dir, "bands", "rms.csv"))
    for (name, tb) in (("mlwf_reconstructed", tb_recon), ("sawf_raw", tb_raw), ("sawf_closed", tb_sawf))
        E = interpolate(tb, BandEnergy(), points).band_energy
        reference = read_table(joinpath(reference_dir, "bands", "$name.csv"))
        @test maximum(abs, E - band_energies(reference)) < 1.0e-8
        for cutoff in (win["fermi_energy"], win["dis_froz_max"])
            i = findfirst(j -> rms.method[j] == name && rms.cutoff_eV[j] == cutoff, eachindex(rms.method))
            residual = band_energy_residual(E, E_dft; window = (-Inf, cutoff))
            @test isapprox(1000 * residual.rms, rms.rms_meV[i]; rtol = 1.0e-6)
            @test residual.weight == rms.selected_states[i]
            @test all(==(1), residual.first_band)
        end
    end
end

@testitem "Fe SOC: Berry-curvature covariance" setup = [FeSOC] begin
    using LinearAlgebra, Random, Statistics, TOML
    observable = BerryCurvature(win["fermi_energy"]; formulation = LVTS12())
    # the 32 seeded random k-points of the reference
    rng = MersenneTwister(20260904)
    kpoints = [Wannier.vec3(rand(rng, 3) .- 0.5) for _ in 1:32]
    symops = symmetry_operations(sm)

    function residuals(tb)
        r = covariance_residual(tb, observable, symops, kpoints)
        @test size(r.residual) == size(r.target_norm) == (length(kpoints), length(symops))
        scale = max.(r.source_norm, r.target_norm)
        return (;
            maximum = maximum(r.residual), rms = sqrt(mean(abs2, r.residual)),
            global_relative = sqrt(sum(abs2, r.residual) / sum(abs2, scale)),
        )
    end
    covariance_summary = read_table(joinpath(reference_dir, "berry_covariance_summary.csv"))
    reference(name) = map(column -> column[findfirst(==(name), covariance_summary.method)], covariance_summary)
    d = map(residuals, (; mlwf_reconstructed = tb_recon, sawf_raw = tb_raw, sawf_closed = tb_sawf))
    for (name, tol) in (("mlwf_reconstructed", 1.0e-6), ("sawf_raw", 1.0e-3))
        r = reference(name)
        @test isapprox(d[Symbol(name)].maximum, r.max_absolute_A2; rtol = tol)
        @test isapprox(d[Symbol(name)].rms, r.rms_absolute_A2; rtol = tol)
        @test isapprox(d[Symbol(name)].global_relative, r.global_relative; rtol = tol)
    end
    # the SAWF + OS residual is floating-point round-off (1.3e-11 Å² in the
    # reference); only its order of magnitude is reproducible
    @test d.sawf_closed.maximum < 1.0e-10 && reference("sawf_closed").max_absolute_A2 < 1.0e-10
    # the paper's numbers: δ_Ω = 9.76e-1 (max 2.55e2 Å²) for the reconstructed
    # MLWF, 1.28e-9 (max 2.65e-8 Å²) for the raw SAWF
    @test 0.9 < d.mlwf_reconstructed.global_relative < 1 && 200 < d.mlwf_reconstructed.maximum < 300
    @test d.sawf_raw.maximum < 1.0e-7 && d.sawf_raw.global_relative < 1.0e-8

    # the slice operation: the largest RMS residual of the reconstructed MLWF, C2z
    berry_summary = TOML.parsefile(joinpath(reference_dir, "berry_summary.toml"))
    r = covariance_residual(tb_recon, observable, symops, kpoints).residual
    iworst = argmax(vec(sum(abs2, r; dims = 1)))
    @test iworst == berry_summary["slice_operation_index"] == 2
    @test !symops[iworst].time_reversal && occursin("180 deg rotation - cart. axis [0,0,1]", symops[iworst].comment)
    # one momentum carries > 99.9% of the squared MLWF residual
    outliers = read_table(joinpath(reference_dir, "summary.csv"))
    outlier(name) = outliers.value[findfirst(==(name), outliers.quantity)]
    squared = vec(sum(abs2, r; dims = 2))
    @test argmax(squared) == outlier("mlwf_reconstructed_outlier_kpoint_index")
    @test isapprox(100 * maximum(squared) / sum(squared), outlier("mlwf_reconstructed_outlier_share_percent"); rtol = 1.0e-6)
    @test 100 * maximum(squared) / sum(squared) > 99.9
end

@testitem "Fe SOC: dense-mesh observables from the irreducible kpoints" setup = [FeSOC] begin
    using LinearAlgebra
    observables = (BandEnergy(), BerryCurvature(win["fermi_energy"]; formulation = LVTS12()))
    kgrid = [20, 20, 20]
    ibz = IrreducibleKpoints(kgrid, tb_sawf.symmetry.symops)
    mesh = Wannier.uniform_kpoints(kgrid)
    reference = read_table(joinpath(reference_dir, "reconstruction_benchmark.csv"))
    @test n_kpoints(ibz) == 641
    mismatch = map((; mlwf_reconstructed = tb_recon, sawf_raw = tb_raw, sawf_closed = tb_sawf)) do tb
        direct = interpolate(tb, observables, mesh)
        expanded = interpolate(tb, observables, ibz)
        (;
            energy = maximum(abs, expanded.band_energy - direct.band_energy),
            curvature = norm(expanded.berry_curvature - direct.berry_curvature) / norm(direct.berry_curvature),
        )
    end
    for name in (:mlwf_reconstructed, :sawf_raw)
        i = findfirst(j -> reference.mesh[j] == 20 && reference.method[j] == String(name), eachindex(reference.mesh))
        @test isapprox(mismatch[name].curvature, reference.relative_curvature_mismatch[i]; rtol = 1.0e-3)
        @test isapprox(mismatch[name].energy, reference.max_energy_mismatch_eV[i]; rtol = 1.0e-3)
    end
    # three regimes: roundoff for SAWF + OS, the gauge's representation noise
    # for the raw SAWF, order one for the MLWF
    @test mismatch.sawf_closed.curvature < 1.0e-11 && mismatch.sawf_closed.energy < 1.0e-11
    @test 1.0e-11 < mismatch.sawf_raw.curvature < 1.0e-7
    @test mismatch.mlwf_reconstructed.curvature > 0.1
end
