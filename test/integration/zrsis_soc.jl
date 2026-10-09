@testmodule ZrSiSSOC begin
    # Shipped gauges and reference numbers of the ZrSiS SOC paper example on
    # the 5x5x3 comparison mesh; docs/literate/examples/sawf_zrsis.jl shows the
    # same quantities with prose. Both must agree with reference/ in the artifact.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    export sm, model, U_recon, U_sawf, U_sawf_ibz, reference_dir, win, metrics, points, kpath, E_dft,
        E_direct, reference_bands, tick_index, matched_bands, read_table

    dataset_dir = dataset"ZrSiS_soc"
    prefix = joinpath(dataset_dir, "ZrSiS")
    reference_dir = joinpath(dataset_dir, "reference")
    gauges_dir = joinpath(dataset_dir, "gauges")

    sm = read_w90_ibz(prefix)
    model = Wannier.Model(sm)

    read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U
    U_recon = read_gauge("reconstructed_mlwf_u.mat")
    U_sawf_ibz = read_gauge("sawf_u_ibz.mat")
    U_sawf = reconstruct_gauges(U_sawf_ibz, sm.constraint)

    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    metrics = read_table(joinpath(reference_dir, "method_metrics.csv"))

    # the excluded bands, the frozen window and the Fermi energy
    win = read_win("$prefix.win")
    generated = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"]; n_points_first_segment = 40)
    points = [Wannier.Vec3(round.(k; digits = 14)) for k in kpoints(generated)]
    kpath = KPath(reciprocal_lattice(generated), points, ticks(generated)...)
    tick_index = Dict(zip(ticks(kpath).labels, ticks(kpath).indices))

    gnu = read(joinpath(reference_dir, "ZrSiS_bands.dat.gnu"), String)
    E_dft = permutedims(reduce(hcat, [readdlm(IOBuffer(b))[:, 2] for b in split(strip(gnu), "\n\n")]))

    table = read_table(joinpath(reference_dir, "bands.csv"))
    reference_bands = Dict(
        key => permutedims(reduce(hcat, [getproperty(table, Symbol("$(key)_band$(i)_eV")) for i in 1:56]))
            for key in ("direct", "reconstructed", "raw_sawf", "sawf")
    )
    E_direct = reference_bands["direct"]
    # the reference path is the one generated above
    @assert maximum(maximum(abs, Wannier.Vec3(table.kx[i], table.ky[i], table.kz[i]) - points[i]) for i in eachindex(table.kx)) < 1.0e-13

    # the interpolated bands matched one to one to the DFT bands `selected` at
    # kpoint `ik`: the contiguous block of least squared error (paper rule)
    function matched_bands(E, ik, selected)
        residual = band_energy_residual(view(E, :, ik:ik), view(E_dft, :, ik:ik); bands = selected, block_search = true)
        return only(residual.first_band) .+ (0:(length(selected) - 1))
    end
end

@testitem "ZrSiS SOC: IBZ files, gauges and residuals" setup = [ZrSiSSOC] begin
    using LinearAlgebra, TOML
    summary = TOML.parsefile(joinpath(reference_dir, "summary.toml"))
    @test n_bands(model) == 80 && n_wannier(model) == 56
    @test n_kpoints(model) == summary["nk_fbz"] == 75
    @test n_kpoints(sm) == summary["nk_ibz"] == 12
    @test n_symmetry_operations(sm) == summary["nsymmetry_operations"] == 32
    frozen_counts = vec(sum(model.frozen_states; dims = 1))
    @test extrema(frozen_counts) == (summary["nfrozen_min"], summary["nfrozen_max"]) == (28, 40)
    @test model.frozen_states == (model.eigenvalues .<= summary["frozen_energy_max_eV"])
    @test isfeasible(wannier_feasibility(sm))

    row(name) = map(column -> column[findfirst(==(name), metrics.method)], metrics)
    for U in (U_recon, U_sawf)
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-11
    end
    @test isapprox(spread(model, U_recon).Ω, row("ibz_reconstructed_mlwf").omega_A2; atol = 1.0e-8)
    @test isapprox(spread(model, U_sawf).Ω, row("ibz_sawf").omega_A2; atol = 1.0e-6)   # IBZ objective vs full-mesh spread
    res = symmetry_residual(U_recon, sm)
    @test isapprox(res.covariance, row("ibz_reconstructed_mlwf").little_group_residual; rtol = 1.0e-6)
    @test isapprox(res.reconstruction, row("ibz_reconstructed_mlwf").full_constraint_residual; rtol = 1.0e-6)
    @test isapprox(covariance_residual(U_sawf_ibz, sm), row("ibz_sawf").little_group_residual; rtol = 1.0e-6)
    @test reconstruction_residual(U_sawf, U_sawf_ibz, sm) < 1.0e-13
end

@testitem "ZrSiS SOC: interpolation, frozen states, quartets and doublets" setup = [ZrSiSSOC] begin
    tb_recon = TightBindingModel(model, U_recon)
    tb_raw = TightBindingModel(model, U_sawf)
    tb_sawf = TightBindingModel(sm, U_sawf_ibz; atol = 1.0e-6)
    @test n_Rvectors(tb_sawf) == n_Rvectors(tb_raw)   # a covariant minimum-distance support is already closed

    # frozen states survive: gauge, raw Fourier, closed Fourier (mesh_validation.csv)
    mesh_validation = read_table(joinpath(reference_dir, "mesh_validation.csv"))
    validation(name) = map(column -> column[findfirst(==(name), mesh_validation.method)], mesh_validation)
    @test frozen_eigenvalue_residual(model, U_sawf) < 1.0e-11
    # on the exact mesh the Fourier sums reproduce the frozen states to roundoff
    # (~1e-13 eV), so the stored values are reproduced to an absolute tolerance
    @test isapprox(frozen_eigenvalue_residual(model, tb_raw), validation("sawf").raw_fourier_frozen_max_error_eV; atol = 1.0e-13)
    @test isapprox(frozen_eigenvalue_residual(model, tb_sawf), validation("sawf").closed_fourier_frozen_max_error_eV; atol = 1.0e-13)
    @test isapprox(frozen_eigenvalue_residual(model, tb_recon), validation("reconstructed").raw_fourier_frozen_max_error_eV; atol = 1.0e-13)

    bands = Dict(
        "reconstructed" => interpolate(tb_recon, BandEnergy(), points).band_energy,
        "raw_sawf" => interpolate(tb_raw, BandEnergy(), points).band_energy,
        "sawf" => interpolate(tb_sawf, BandEnergy(), points).band_energy,
    )
    for (key, E) in bands
        @test maximum(abs, E - reference_bands[key]) < 1.0e-8
    end

    # RMS against DFT over every state below the frozen cutoff (table_interpolation.csv)
    excluded = length(win["exclude_bands"])
    energy_max = win["dis_froz_max"]
    frozen_rms_meV(E) = 1000 * band_energy_residual(E, E_dft; bands = (excluded + 1):size(E_dft, 1), window = (-Inf, energy_max)).rms
    interpolation = read_table(joinpath(reference_dir, "table_interpolation.csv"))
    rms(name) = interpolation.frozen_rms_meV[findfirst(==(name), interpolation.method)]
    @test isapprox(frozen_rms_meV(E_direct), rms("direct_fbz_mlwf"); rtol = 1.0e-8)
    @test isapprox(frozen_rms_meV(bands["reconstructed"]), rms("ibz_reconstructed_mlwf"); rtol = 1.0e-6)
    @test isapprox(frozen_rms_meV(bands["sawf"]), rms("ibz_sawf"); rtol = 1.0e-6)
    @test isapprox(frozen_rms_meV(bands["raw_sawf"]), rms("ibz_sawf_no_closure"); rtol = 1.0e-6)

    # nonsymmorphic quartets at X, M, R, A (table_degeneracies.csv)
    selected = 37:48   # the DFT bands of the three quartets
    degeneracies = read_table(joinpath(reference_dir, "table_degeneracies.csv"))
    width(E, ik, idx) = 1000 * (maximum(E[idx, ik]) - minimum(E[idx, ik]))
    for point in ("X", "M", "R", "A"), quartet in (37:40, 41:44, 45:48)
        ik = tick_index[point]
        @test width(E_dft, ik, quartet) < 1.0e-9                      # exactly degenerate in DFT
        row = findfirst(i -> degeneracies.point[i] == point && degeneracies.bands[i] == "$(first(quartet))-$(last(quartet))", eachindex(degeneracies.point))
        for (key, E) in (("direct", E_direct), ("reconstructed", bands["reconstructed"]), ("sawf", bands["sawf"]), ("raw_sawf", bands["raw_sawf"]))
            matched = matched_bands(E, ik, selected)
            w = width(E, ik, matched[indexin(quartet, selected)])
            @test isapprox(w, getproperty(degeneracies, Symbol("$(key)_gap_meV"))[row]; atol = 1.0e-9, rtol = 1.0e-6)
            key == "sawf" && @test w < 1.0e-9
            key in ("direct", "reconstructed") && @test w > 5
        end
    end

    # Kramers doublets at Z: split by the MLWF interpolants, exact after closure
    iz = tick_index["Z"]
    doublets = read_table(joinpath(reference_dir, "table_Z_doublets.csv"))
    for (key, E) in (("reconstructed", bands["reconstructed"]), ("sawf", bands["sawf"]), ("raw_sawf", bands["raw_sawf"]))
        matched = matched_bands(E, iz, selected)
        for pair in (45:46, 47:48)
            idx = matched[indexin(pair, selected)]
            splitting = width(E, iz, idx)
            row = findfirst(i -> doublets.method[i] == key && doublets.qe_doublet[i] == "$(first(pair))-$(last(pair))", eachindex(doublets.method))
            @test isapprox(splitting, doublets.splitting_meV[row]; atol = 1.0e-9, rtol = 1.0e-6)
            key == "sawf" && @test splitting < 1.0e-9
        end
    end
end
