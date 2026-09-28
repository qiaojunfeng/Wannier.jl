@testmodule FeSOC begin
    # Published gauges and reference numbers of the bcc Fe Berry-curvature
    # example of the SAWF paper; docs/literate/examples/sawf_fe.jl shows the same
    # quantities with prose. Both must agree with reference/ in the artifact.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles, TOML
    export sm, model, paper, U_recon, U_sawf, U_sawf_ibz, reference_dir, operators, tb_recon, tb_raw, tb_sawf

    prefix = dataset"Fe_soc_sawf/Fe"
    reference_dir = dataset"Fe_soc_sawf/reference"
    gauges_dir = dataset"Fe_soc_sawf/gauges"
    paper = TOML.parsefile(joinpath(reference_dir, "paper_config.toml"))

    sm = read_w90_ibz(prefix; centers = fill(Wannier.vec3([0.0, 0.0, 0.0]), paper["wannier"]["num_wann"]))
    model = sm.model
    model.frozen_states .= Wannier.get_frozen_states(model.eigenvalues, paper["wannier"]["frozen_max_eV"])

    read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U
    U_recon = read_gauge("reconstructed_mlwf_u.mat")
    U_sawf_ibz = read_gauge("sawf_u_ibz.mat")
    U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)

    operators = (; berry_connection = BerryConnection(imlog_diag = false))
    tb_recon = TightBindingModel(model, U_recon; operators)
    tb_raw = TightBindingModel(model, U_sawf; operators)
    tb_sawf = TightBindingModel(sm, U_sawf_ibz; operators, centers = :target)
end

@testitem "Fe SOC: interface, gauges and residuals" setup = [FeSOC] begin
    using LinearAlgebra, DelimitedFiles
    @test n_bands(model) == 40 && n_wannier(model) == 18
    @test n_kpoints(model) == 512 && Wannier.n_kpoints_ibz(sm) == 59
    symops = sm.constraint.wannier_symmetry.symops
    @test length(symops) == 16 && count(op -> op.time_reversal, symops) == 8
    @test isfeasible(feasibility_report(sm))

    optimization = readdlm(joinpath(reference_dir, "optimization.csv"), ','; skipstart = 1)
    row(name) = optimization[findfirst(==(name), String.(optimization[:, 1])), :]
    for U in (U_recon, U_sawf)
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-11
    end
    @test isapprox(spread(model, U_recon).Ω, row("ibz_reconstructed_mlwf")[2]; atol = 1.0e-8)
    @test isapprox(spread(model, U_sawf).Ω, row("ibz_sawf")[2]; atol = 1.0e-6)   # IBZ objective vs full-mesh spread

    metrics = readdlm(joinpath(reference_dir, "gauge_and_input_metrics.csv"), ','; skipstart = 1)
    metric(name) = metrics[findfirst(==(name), String.(metrics[:, 1])), 2]
    @test isapprox(covariance_residual(U_sawf_ibz, sm), metric("sawf_little_group_residual"); rtol = 1.0e-6)
    @test reconstruction_residual(U_sawf, U_sawf_ibz, sm) < 1.0e-13
    res = constraint_residual(U_recon, sm)
    @test res.littlegroup > 1 && res.full_mesh > res.littlegroup
    @test frozen_eigenvalue_defect(model, U_sawf) < 1.0e-10
end

@testitem "Fe SOC: bands along the DFT path" setup = [FeSOC] begin
    using DelimitedFiles
    path = readdlm(joinpath(reference_dir, "path.csv"), ','; skipstart = 1)
    points = [Wannier.Vec3(path[i, 3], path[i, 4], path[i, 5]) for i in axes(path, 1)]
    @test length(points) == 374
    # the DFT bands on the same path, exported from the QE XML by the paper scripts
    dft = readdlm(joinpath(reference_dir, "bands", "dft.csv"), ','; skipstart = 1)
    @test maximum(maximum(abs, dft[i, 3:5] - points[i]) for i in axes(dft, 1)) < 1.0e-12
    E_dft = permutedims(dft[:, 6:end])   # the eight excluded bands are already dropped
    @test size(E_dft, 2) == length(points)

    function rms_meV(E, cutoff)
        reference = E_dft
        n = min(size(E, 1), size(reference, 1))
        mask = reference[1:n, :] .<= cutoff
        return 1000 * sqrt(sum(abs2, (E[1:n, :] - reference[1:n, :])[mask]) / count(mask)), count(mask)
    end
    rms = readdlm(joinpath(reference_dir, "bands", "rms.csv"), ','; skipstart = 1)
    for (name, tb) in (("reconstructed_mlwf", tb_recon), ("sawf_raw", tb_raw), ("sawf_closed", tb_sawf))
        E = interpolate(tb, BandEnergy(), points).band_energy
        reference = readdlm(joinpath(reference_dir, "bands", "$name.csv"), ','; skipstart = 1)
        @test maximum(abs, E - permutedims(reference[:, 6:end])) < 1.0e-8
        for cutoff in (paper["wannier"]["fermi_energy_eV"], paper["wannier"]["frozen_max_eV"])
            i = findfirst(j -> rms[j, 1] == name && rms[j, 2] == cutoff, axes(rms, 1))
            value, n = rms_meV(E, cutoff)
            @test isapprox(value, rms[i, 3]; rtol = 1.0e-6)
            @test n == Int(rms[i, 4])
        end
    end
end

@testitem "Fe SOC: Berry-curvature covariance" setup = [FeSOC] begin
    using LinearAlgebra, Random, Statistics, DelimitedFiles
    observable = BerryCurvature(paper["wannier"]["fermi_energy_eV"]; formulation = LVTS12())
    rng = MersenneTwister(paper["run"]["random_seed"])
    kpoints = [Wannier.vec3(rand(rng, 3) .- 0.5) for _ in 1:paper["berry"]["test_points"]]
    lattice = real_lattice(model)
    symops = sm.constraint.wannier_symmetry.symops

    function defects(tb)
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
    covariance_summary = readdlm(joinpath(reference_dir, "berry_covariance_summary.csv"), ','; skipstart = 1)
    reference(name) = covariance_summary[findfirst(==(name), String.(covariance_summary[:, 1])), :]
    for (name, tb, tol) in (("reconstructed_mlwf", tb_recon, 1.0e-6), ("sawf_raw", tb_raw, 1.0e-3))
        d = defects(tb)
        r = reference(name)
        @test isapprox(d.maximum, r[2]; rtol = tol)
        @test isapprox(d.rms, r[3]; rtol = tol)
        @test isapprox(d.global_relative, r[4]; rtol = tol)
    end
    # the closed-SAWF defect is floating-point round-off (1e-11 Å² published);
    # only its order of magnitude is reproducible
    closed = defects(tb_sawf)
    @test closed.maximum < 1.0e-10 && reference("sawf_closed")[2] < 1.0e-10
    @test defects(tb_recon).global_relative > 0.9
    @test defects(tb_raw).maximum < 1.0e-6
    @test defects(tb_sawf).maximum < 1.0e-9
end
