@testmodule ZrSiSSOC begin
    # Published gauges and reference numbers of the ZrSiS SOC paper example on
    # the 5x5x3 comparison mesh; docs/literate/examples/sawf_zrsis.jl shows the
    # same quantities with prose. Both must agree with reference/ in the artifact.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles, TOML
    export sm, model, U_recon, U_sawf, U_sawf_ibz, reference_dir, paper, metrics, points, kpath, E_dft,
        E_direct, reference_bands, ticks, ordered_assignment

    dataset_dir = dataset"ZrSiS_soc"
    prefix = joinpath(dataset_dir, "ZrSiS")
    reference_dir = joinpath(dataset_dir, "reference")
    gauges_dir = joinpath(dataset_dir, "gauges")

    zr1 = Wannier.vec3([0.5, 0.0, 0.231736154976]); zr2 = Wannier.vec3([0.0, 0.5, 0.768263845024])
    si1 = Wannier.vec3([0.5, 0.5, 0.5]); si2 = Wannier.vec3([0.0, 0.0, 0.5])
    s1 = Wannier.vec3([0.0, 0.5, 0.122376153197]); s2 = Wannier.vec3([0.5, 0.0, 0.877623846803])
    centers = repeat(vcat(fill(zr1, 6), fill(zr2, 6), fill(si1, 4), fill(si2, 4), fill(s1, 4), fill(s2, 4)); inner = 2)
    sm = read_w90_ibz(prefix; centers)
    model = sm.model

    read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U
    U_recon = read_gauge("reconstructed_mlwf_u.mat")
    U_sawf_ibz = read_gauge("sawf_u_ibz.mat")
    U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)

    paper = TOML.parsefile(joinpath(reference_dir, "paper_config.toml"))
    metrics = readdlm(joinpath(reference_dir, "method_metrics.csv"), ','; skipstart = 1)

    win = read_win("$prefix.win")
    generated = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"]; n_points_first_segment = 40)
    points = [Wannier.Vec3(round.(k; digits = 14)) for k in kpoints(generated)]
    kpath = KPath(reciprocal_lattice(generated), points, tick_indices(generated), tick_labels(generated))
    ticks = Dict(zip(tick_labels(kpath), tick_indices(kpath)))

    gnu = read(joinpath(reference_dir, "ZrSiS_bands.dat.gnu"), String)
    E_dft = permutedims(reduce(hcat, [readdlm(IOBuffer(b))[:, 2] for b in split(strip(gnu), "\n\n")]))

    table, header = readdlm(joinpath(reference_dir, "bands.csv"), ','; header = true)
    column(name) = findfirst(==(name), vec(header))
    reference_bands = Dict(
        key => permutedims(table[:, [column("$(key)_band$(i)_eV") for i in 1:56]])
            for key in ("direct", "reconstructed", "raw_sawf", "sawf")
    )
    E_direct = reference_bands["direct"]
    # the published path is the one generated above
    @assert maximum(maximum(abs, table[i, 3:5] - points[i]) for i in axes(table, 1)) < 1.0e-13

    # order-preserving minimum-squared-error assignment of reference states (paper rule)
    function ordered_assignment(values, reference)
        n, m = length(reference), length(values)
        cost = fill(Inf, n + 1, m + 1)
        take = falses(n + 1, m + 1)
        cost[1, :] .= 0
        for i in 2:(n + 1), j in 2:(m + 1)
            candidate = cost[i - 1, j - 1] + (reference[i - 1] - values[j - 1])^2
            if candidate < cost[i, j - 1]
                cost[i, j], take[i, j] = candidate, true
            else
                cost[i, j] = cost[i, j - 1]
            end
        end
        indices = Int[]
        i, j = n + 1, m + 1
        while i > 1
            j > 1 || error("not enough states")
            take[i, j] && (pushfirst!(indices, j - 1); i -= 1)
            j -= 1
        end
        return indices
    end
end

@testitem "ZrSiS SOC: interface, gauges and residuals" setup = [ZrSiSSOC] begin
    using LinearAlgebra, TOML
    summary = TOML.parsefile(joinpath(reference_dir, "summary.toml"))
    @test n_bands(model) == 80 && n_wannier(model) == 56
    @test n_kpoints(model) == summary["nk_fbz"] == 75
    @test Wannier.n_kpoints_ibz(sm) == summary["nk_ibz"] == 12
    @test length(sm.constraint.wannier_symmetry.symops) == summary["nsymmetry_operations"] == 32
    frozen_counts = vec(sum(model.frozen_bands; dims = 1))
    @test extrema(frozen_counts) == (summary["nfrozen_min"], summary["nfrozen_max"]) == (28, 40)
    @test model.frozen_bands == (model.eigenvalues .<= summary["frozen_energy_max_eV"])
    @test isfeasible(feasibility_report(sm))

    row(name) = metrics[findfirst(==(name), String.(metrics[:, 1])), :]
    for U in (U_recon, U_sawf)
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-11
    end
    @test isapprox(spread(model, U_recon).Ω, row("ibz_reconstructed_mlwf")[2]; atol = 1.0e-8)
    @test isapprox(spread(model, U_sawf).Ω, row("ibz_sawf")[2]; atol = 1.0e-6)   # IBZ objective vs full-mesh spread
    res = constraint_residual(U_recon, sm)
    @test isapprox(res.little_group, row("ibz_reconstructed_mlwf")[5]; rtol = 1.0e-6)
    @test isapprox(res.full_mesh, row("ibz_reconstructed_mlwf")[6]; rtol = 1.0e-6)
    @test isapprox(covariance_residual(U_sawf_ibz, sm), row("ibz_sawf")[5]; rtol = 1.0e-6)
    @test reconstruction_residual(U_sawf, U_sawf_ibz, sm) < 1.0e-13
end

@testitem "ZrSiS SOC: interpolation, frozen states, quartets and doublets" setup = [ZrSiSSOC] begin
    using DelimitedFiles
    tb_recon = TightBindingModel(model, U_recon)
    tb_raw = TightBindingModel(model, U_sawf)
    tb_sawf = TightBindingModel(sm, U_sawf_ibz; atol = 1.0e-6)
    @test n_Rvectors(tb_sawf) > n_Rvectors(tb_raw)

    # frozen states survive: gauge, raw Fourier, closed Fourier (mesh_validation.csv)
    mesh_validation = readdlm(joinpath(reference_dir, "mesh_validation.csv"), ','; skipstart = 1)
    @test frozen_eigenvalue_defect(model, U_sawf) < 1.0e-11
    @test isapprox(frozen_eigenvalue_defect(model, tb_raw), mesh_validation[1, 3]; rtol = 1.0e-4)
    @test isapprox(frozen_eigenvalue_defect(model, tb_sawf), mesh_validation[1, 4]; rtol = 1.0e-4)

    bands = Dict(
        "reconstructed" => interpolate(tb_recon, points, BandEnergy()).band_energy,
        "raw_sawf" => interpolate(tb_raw, points, BandEnergy()).band_energy,
        "sawf" => interpolate(tb_sawf, points, BandEnergy()).band_energy,
    )
    for (key, E) in bands
        @test maximum(abs, E - reference_bands[key]) < 1.0e-8
    end

    # RMS against DFT over every state below the frozen cutoff (table_interpolation.csv)
    excluded = length(paper["wannier"]["excluded_bands"])
    energy_max = paper["wannier"]["frozen_energy_max_eV"]
    function frozen_rms_meV(E)
        reference = E_dft[(excluded + 1):end, :]
        n = min(size(E, 1), size(reference, 1))
        mask = reference[1:n, :] .<= energy_max
        return 1000 * sqrt(sum(abs2, (E[1:n, :] - reference[1:n, :])[mask]) / count(mask))
    end
    interpolation = readdlm(joinpath(reference_dir, "table_interpolation.csv"), ','; skipstart = 1)
    rms(name) = interpolation[findfirst(==(name), String.(interpolation[:, 1])), 3]
    @test isapprox(frozen_rms_meV(E_direct), rms("direct_fbz_mlwf"); rtol = 1.0e-8)
    @test isapprox(frozen_rms_meV(bands["reconstructed"]), rms("ibz_reconstructed_mlwf"); rtol = 1.0e-6)
    @test isapprox(frozen_rms_meV(bands["sawf"]), rms("ibz_sawf"); rtol = 1.0e-6)
    @test isapprox(frozen_rms_meV(bands["raw_sawf"]), rms("ibz_sawf_no_closure"); rtol = 1.0e-6)

    # nonsymmorphic quartets at X, M, R, A (table_degeneracies.csv)
    selected = paper["bands"]["reference_bands"]
    degeneracies = readdlm(joinpath(reference_dir, "table_degeneracies.csv"), ','; skipstart = 1)
    width(E, ik, idx) = 1000 * (maximum(E[idx, ik]) - minimum(E[idx, ik]))
    columns = Dict("direct" => 6, "reconstructed" => 8, "sawf" => 10, "raw_sawf" => 12)
    for point in ("X", "M", "R", "A"), quartet in (37:40, 41:44, 45:48)
        ik = ticks[point]
        @test width(E_dft, ik, quartet) < 1.0e-9                      # exactly degenerate in DFT
        row = findfirst(i -> degeneracies[i, 1] == point && degeneracies[i, 2] == "$(first(quartet))-$(last(quartet))", axes(degeneracies, 1))
        for (key, E) in (("direct", E_direct), ("reconstructed", bands["reconstructed"]), ("sawf", bands["sawf"]), ("raw_sawf", bands["raw_sawf"]))
            matched = ordered_assignment(E[:, ik], E_dft[selected, ik])
            w = width(E, ik, matched[indexin(quartet, selected)])
            @test isapprox(w, degeneracies[row, columns[key]]; atol = 1.0e-9, rtol = 1.0e-6)
            key == "sawf" && @test w < 1.0e-9
            key in ("direct", "reconstructed") && @test w > 5
        end
    end

    # Kramers doublets at Z: split by the MLWF interpolants, exact after closure
    iz = ticks["Z"]
    doublets = readdlm(joinpath(reference_dir, "table_Z_doublets.csv"), ','; skipstart = 1)
    for (key, E) in (("reconstructed", bands["reconstructed"]), ("sawf", bands["sawf"]), ("raw_sawf", bands["raw_sawf"]))
        matched = ordered_assignment(E[:, iz], E_dft[selected, iz])
        for pair in (45:46, 47:48)
            idx = matched[indexin(pair, selected)]
            splitting = width(E, iz, idx)
            row = findfirst(i -> doublets[i, 1] == key && doublets[i, 2] == "$(first(pair))-$(last(pair))", axes(doublets, 1))
            @test isapprox(splitting, doublets[row, 6]; atol = 1.0e-9, rtol = 1.0e-6)
            key == "sawf" && @test splitting < 1.0e-9
        end
    end
end
