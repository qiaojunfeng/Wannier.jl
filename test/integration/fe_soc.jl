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

    read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U
    U_recon = read_gauge("reconstructed_mlwf_u.mat")
    U_sawf_ibz = read_gauge("sawf_u_ibz.mat")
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

@testitem "Fe SOC: interface, gauges and residuals" setup = [FeSOC] begin
    using LinearAlgebra
    @test n_bands(model) == 40 && n_wannier(model) == 18
    @test n_kpoints(model) == 512 && n_kpoints(sm) == 59
    symops = sm.constraint.wannier_symmetry.symops
    @test length(symops) == 16 && count(op -> op.time_reversal, symops) == 8
    @test isfeasible(wannier_feasibility(sm))
    @test model.frozen_states == (model.eigenvalues .<= win["dis_froz_max"])
    @test extrema(vec(sum(model.frozen_states; dims = 1))) == (7, 12)

    optimization = read_table(joinpath(reference_dir, "optimization.csv"))
    row(name) = map(column -> column[findfirst(==(name), optimization.method)], optimization)
    for U in (U_recon, U_sawf)
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-11
    end
    @test isapprox(spread(model, U_recon).Ω, row("ibz_reconstructed_mlwf").omega_A2; atol = 1.0e-8)
    @test isapprox(spread(model, U_sawf).Ω, row("ibz_sawf").omega_A2; atol = 1.0e-6)   # IBZ objective vs full-mesh spread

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

    function rms_meV(E, cutoff)
        reference = E_dft
        n = min(size(E, 1), size(reference, 1))
        mask = reference[1:n, :] .<= cutoff
        return 1000 * sqrt(sum(abs2, (E[1:n, :] - reference[1:n, :])[mask]) / count(mask)), count(mask)
    end
    rms = read_table(joinpath(reference_dir, "bands", "rms.csv"))
    for (name, tb) in (("reconstructed_mlwf", tb_recon), ("sawf_raw", tb_raw), ("sawf_closed", tb_sawf))
        E = interpolate(tb, BandEnergy(), points).band_energy
        reference = read_table(joinpath(reference_dir, "bands", "$name.csv"))
        @test maximum(abs, E - band_energies(reference)) < 1.0e-8
        for cutoff in (win["fermi_energy"], win["dis_froz_max"])
            i = findfirst(j -> rms.method[j] == name && rms.cutoff_eV[j] == cutoff, eachindex(rms.method))
            value, n = rms_meV(E, cutoff)
            @test isapprox(value, rms.rms_meV[i]; rtol = 1.0e-6)
            @test n == Int(rms.selected_states[i])
        end
    end
end

@testitem "Fe SOC: Berry-curvature covariance" setup = [FeSOC] begin
    using LinearAlgebra, Random, Statistics
    observable = BerryCurvature(win["fermi_energy"]; formulation = LVTS12())
    # the 32 seeded random k-points of the reference
    rng = MersenneTwister(20260904)
    kpoints = [Wannier.vec3(rand(rng, 3) .- 0.5) for _ in 1:32]
    lattice = real_lattice(model)
    symops = sm.constraint.wannier_symmetry.symops

    function residuals(tb)
        source = interpolate(tb, observable, kpoints).berry_curvature
        absolute = Float64[]
        scale = Float64[]
        for op in symops
            target = interpolate(tb, observable, [Wannier.rotate_kpoint(k, op) for k in kpoints]).berry_curvature
            R = real.(lattice * op.W * inv(lattice))
            parity = op.time_reversal ? -1.0 : 1.0
            for ik in eachindex(kpoints)
                push!(absolute, norm(target[:, :, ik] - parity .* R * source[:, :, ik] * R'))
                push!(scale, max(norm(source[:, :, ik]), norm(target[:, :, ik])))
            end
        end
        return (;
            maximum = maximum(absolute), rms = sqrt(mean(abs2, absolute)),
            global_relative = sqrt(sum(abs2, absolute) / sum(abs2, scale)),
        )
    end
    covariance_summary = read_table(joinpath(reference_dir, "berry_covariance_summary.csv"))
    reference(name) = map(column -> column[findfirst(==(name), covariance_summary.method)], covariance_summary)
    for (name, tb, tol) in (("reconstructed_mlwf", tb_recon, 1.0e-6), ("sawf_raw", tb_raw, 1.0e-3))
        d = residuals(tb)
        r = reference(name)
        @test isapprox(d.maximum, r.max_absolute_A2; rtol = tol)
        @test isapprox(d.rms, r.rms_absolute_A2; rtol = tol)
        @test isapprox(d.global_relative, r.global_relative; rtol = tol)
    end
    # the closed-SAWF residual is floating-point round-off (1e-11 Å² in the reference);
    # only its order of magnitude is reproducible
    closed = residuals(tb_sawf)
    @test closed.maximum < 1.0e-10 && reference("sawf_closed").max_absolute_A2 < 1.0e-10
    @test residuals(tb_recon).global_relative > 0.9
    @test residuals(tb_raw).maximum < 1.0e-6
    @test residuals(tb_sawf).maximum < 1.0e-9
end
