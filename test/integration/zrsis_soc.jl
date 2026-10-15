@testmodule ZrSiSSOC begin
    # Shipped gauges and reference numbers of the ZrSiS SOC paper example on
    # the 5x5x3 comparison mesh; docs/literate/examples/sawf_zrsis.jl shows the
    # same quantities with prose. Both must agree with reference/ in the artifact.
    # Gauge files and method keys are those of the paper's reproduction archive.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    export sm, model, U_recon, U_sawf, U_sawf_ibz, reference_dir, wigner_seitz_dir, win, metrics, points, kpath,
        E_dft, reference_bands, tick_index, matched_bands, read_table, interpolants

    dataset_dir = dataset"ZrSiS_soc"
    prefix = joinpath(dataset_dir, "ZrSiS")
    reference_dir = joinpath(dataset_dir, "reference")
    # the same gauges interpolated with the Wigner-Seitz supercell
    wigner_seitz_dir = joinpath(reference_dir, "wigner_seitz")
    gauges_dir = joinpath(dataset_dir, "gauges")

    sm = read_w90_ibz(prefix)
    model = Wannier.Model(sm)

    read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U
    U_recon = read_gauge("mlwf_reconstructed_u.mat")
    U_sawf_ibz = read_gauge("sawf_schur_u_ibz.mat")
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

    # the bands.csv of `dir` as a Dict of n_wannier × n_kpoints matrices, keyed by method
    function reference_bands(dir)
        table = read_table(joinpath(dir, "bands.csv"))
        # the reference path is the one generated above
        @assert maximum(maximum(abs, Wannier.Vec3(table.kx[i], table.ky[i], table.kz[i]) - points[i]) for i in eachindex(table.kx)) < 1.0e-13
        return Dict(
            key => permutedims(reduce(hcat, [getproperty(table, Symbol("$(key)_band$(i)_eV")) for i in 1:56]))
                for key in ("mlwf", "mlwf_reconstructed", "sawf_raw", "sawf_closed")
        )
    end

    # the interpolants of the shipped gauges, keyed as in the reference tables:
    # the MLWF, the raw SAWF and SAWF + operator symmetrization (OS)
    interpolants(scheme) = Dict(
        "mlwf_reconstructed" => TightBindingModel(model, U_recon; Rspace_scheme = scheme),
        "sawf_raw" => TightBindingModel(model, U_sawf; Rspace_scheme = scheme),
        "sawf_closed" => TightBindingModel(sm, U_sawf_ibz; Rspace_scheme = scheme, atol = 1.0e-6),
    )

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
    # the spread of the shipped gauge is the sum of its per-WF spreads; the
    # final objective of the capped MLWF run differs from it by 2e-8
    Ω_reference(method) = sum(read_table(joinpath(reference_dir, "wannier_functions_$method.csv")).spread_A2)
    @test isapprox(spread(model, U_recon).Ω, Ω_reference("mlwf_reconstructed"); atol = 1.0e-9)
    @test isapprox(spread(model, U_recon).Ω, row("mlwf_reconstructed").omega_A2; atol = 1.0e-7)
    @test isapprox(spread(model, U_sawf).Ω, Ω_reference("sawf_schur"); atol = 1.0e-9)
    @test isapprox(spread(model, U_sawf).Ω, row("sawf_schur").omega_A2; atol = 1.0e-9)
    res = symmetry_residual(U_recon, sm)
    @test isapprox(res.covariance, row("mlwf_reconstructed").little_group_residual; rtol = 1.0e-6)
    @test isapprox(res.reconstruction, row("mlwf_reconstructed").full_constraint_residual; rtol = 1.0e-6)
    @test isapprox(covariance_residual(U_sawf_ibz, sm), row("sawf_schur").little_group_residual; rtol = 1.0e-6)
    @test reconstruction_residual(U_sawf, U_sawf_ibz, sm) < 1.0e-13
end

@testitem "ZrSiS SOC: interpolation, frozen states, quartets and doublets" setup = [ZrSiSSOC] begin
    using TOML
    tbs = interpolants(MinimumDistance())
    # a covariant minimum-distance realization is already closed: OS adds no R-vector
    summary = TOML.parsefile(joinpath(reference_dir, "summary.toml"))
    @test n_Rvectors(tbs["sawf_closed"]) == n_Rvectors(tbs["sawf_raw"]) == summary["n_rvectors_raw"] == 241

    # frozen states survive: gauge, raw Fourier, SAWF + OS (mesh_validation.csv)
    mesh_validation = read_table(joinpath(reference_dir, "mesh_validation.csv"))
    validation(name) = map(column -> column[findfirst(==(name), mesh_validation.method)], mesh_validation)
    @test frozen_eigenvalue_residual(model, U_sawf) < 1.0e-11
    # on the exact mesh the Fourier sums reproduce the frozen states to roundoff
    # (~1e-13 eV), so the stored values are reproduced to an absolute tolerance
    @test isapprox(frozen_eigenvalue_residual(model, tbs["sawf_raw"]), validation("sawf_schur").raw_fourier_frozen_max_error_eV; atol = 1.0e-13)
    @test isapprox(frozen_eigenvalue_residual(model, tbs["sawf_closed"]), validation("sawf_schur").closed_fourier_frozen_max_error_eV; atol = 1.0e-13)
    @test isapprox(frozen_eigenvalue_residual(model, tbs["mlwf_reconstructed"]), validation("mlwf_reconstructed").raw_fourier_frozen_max_error_eV; atol = 1.0e-13)

    reference = reference_bands(reference_dir)
    bands = Dict(key => interpolate(tb, BandEnergy(), points).band_energy for (key, tb) in tbs)
    for (key, E) in bands
        @test maximum(abs, E - reference[key]) < 1.0e-8
    end
    bands["mlwf"] = reference["mlwf"]   # the direct MLWF, archive data
    # the symmetrization moves the SAWF interpolant only by the covariance
    # residual of the gauge, on and off the mesh
    @test isapprox(maximum(abs, bands["sawf_raw"] - bands["sawf_closed"]), summary["max_raw_to_symmetry_closed_sawf_difference_eV"]; rtol = 1.0e-3)

    # RMS against DFT over every state below the frozen cutoff (table_interpolation.csv)
    excluded = length(win["exclude_bands"])
    energy_max = win["dis_froz_max"]
    frozen_rms_meV(E) = 1000 * band_energy_residual(E, E_dft; bands = (excluded + 1):size(E_dft, 1), window = (-Inf, energy_max)).rms
    interpolation = read_table(joinpath(reference_dir, "table_interpolation.csv"))
    rms(name) = interpolation.frozen_rms_meV[findfirst(==(name), interpolation.method)]
    for (key, E) in bands
        @test isapprox(frozen_rms_meV(E), rms(key); rtol = 1.0e-6)
    end

    # nonsymmorphic quartets at X, M, R, A (table_degeneracies.csv)
    selected = 37:48   # the DFT bands of the three quartets
    degeneracies = read_table(joinpath(reference_dir, "table_degeneracies.csv"))
    width(E, ik, idx) = 1000 * (maximum(E[idx, ik]) - minimum(E[idx, ik]))
    for point in ("X", "M", "R", "A"), quartet in (37:40, 41:44, 45:48)
        ik = tick_index[point]
        @test width(E_dft, ik, quartet) < 1.0e-9                      # exactly degenerate in DFT
        row = findfirst(i -> degeneracies.point[i] == point && degeneracies.bands[i] == "$(first(quartet))-$(last(quartet))", eachindex(degeneracies.point))
        for (key, E) in bands
            matched = matched_bands(E, ik, selected)
            w = width(E, ik, matched[indexin(quartet, selected)])
            if key == "sawf_closed"
                @test w < 1.0e-9    # roundoff, so only bounded
            else
                @test isapprox(w, getproperty(degeneracies, Symbol("$(key)_gap_meV"))[row]; atol = 1.0e-9, rtol = 1.0e-6)
            end
            key == "sawf_raw" && @test w < 1.0e-6                     # by the gauge alone
            key in ("mlwf", "mlwf_reconstructed") && @test w > 5
        end
    end

    # Kramers doublets at Z: split by the MLWF interpolants, not by the SAWF
    iz = tick_index["Z"]
    doublets = read_table(joinpath(reference_dir, "table_Z_doublets.csv"))
    for (key, E) in bands
        matched = matched_bands(E, iz, selected)
        for pair in (45:46, 47:48)
            idx = matched[indexin(pair, selected)]
            splitting = width(E, iz, idx)
            row = findfirst(i -> doublets.method[i] == key && doublets.qe_doublet[i] == "$(first(pair))-$(last(pair))", eachindex(doublets.method))
            if key == "sawf_closed"
                @test splitting < 1.0e-9
            else
                @test isapprox(splitting, doublets.splitting_meV[row]; atol = 1.0e-9, rtol = 1.0e-6)
            end
        end
    end

    # OS requires a covariant gauge: applied to the MLWF gauge, which does not
    # transform under the SAWF orbital representations, it shifts the on-mesh
    # eigenvalues by eV, while it moves the SAWF ones only by the residual
    mesh = kpoints(model)
    mesh_shift(a, b) = maximum(abs, interpolate(a, BandEnergy(), mesh).band_energy - interpolate(b, BandEnergy(), mesh).band_energy)
    tb_recon_os = TightBindingModel(model, U_recon; symmetry = sm.constraint.wannier_symmetry)
    @test isapprox(mesh_shift(tb_recon_os, tbs["mlwf_reconstructed"]), summary["mlwf_symmetrization_mesh_shift_eV"]; rtol = 1.0e-6)
    @test mesh_shift(tb_recon_os, tbs["mlwf_reconstructed"]) > 1
    @test isapprox(mesh_shift(tbs["sawf_closed"], tbs["sawf_raw"]), summary["sawf_symmetrization_mesh_shift_eV"]; rtol = 1.0e-3)
end

@testitem "ZrSiS SOC: Wigner-Seitz realization" setup = [ZrSiSSOC] begin
    using TOML
    # the Wigner-Seitz realization is not covariant for this multi-site cell:
    # OS completes the cut R-vector stars, and only SAWF + OS keeps the quartets
    tbs = interpolants(WignerSeitz())
    summary = TOML.parsefile(joinpath(wigner_seitz_dir, "summary.toml"))
    @test (n_Rvectors(tbs["sawf_raw"]), n_Rvectors(tbs["sawf_closed"])) ==
        (summary["n_rvectors_raw"], summary["n_rvectors_symmetrized"]) == (75, 147)

    reference = reference_bands(wigner_seitz_dir)
    bands = Dict(key => interpolate(tb, BandEnergy(), points).band_energy for (key, tb) in tbs)
    for (key, E) in bands
        @test maximum(abs, E - reference[key]) < 1.0e-8
    end
    bands["mlwf"] = reference["mlwf"]   # the direct MLWF, archive data

    excluded = length(win["exclude_bands"])
    frozen_rms_meV(E) = 1000 * band_energy_residual(E, E_dft; bands = (excluded + 1):size(E_dft, 1), window = (-Inf, win["dis_froz_max"])).rms
    interpolation = read_table(joinpath(wigner_seitz_dir, "table_interpolation.csv"))
    for (key, E) in bands
        @test isapprox(frozen_rms_meV(E), interpolation.frozen_rms_meV[findfirst(==(key), interpolation.method)]; rtol = 1.0e-6)
    end

    selected = 37:48
    degeneracies = read_table(joinpath(wigner_seitz_dir, "table_degeneracies.csv"))
    width(E, ik, idx) = 1000 * (maximum(E[idx, ik]) - minimum(E[idx, ik]))
    for point in ("X", "M", "R", "A"), quartet in (37:40, 41:44, 45:48)
        ik = tick_index[point]
        row = findfirst(i -> degeneracies.point[i] == point && degeneracies.bands[i] == "$(first(quartet))-$(last(quartet))", eachindex(degeneracies.point))
        for (key, E) in bands
            matched = matched_bands(E, ik, selected)
            w = width(E, ik, matched[indexin(quartet, selected)])
            if key == "sawf_closed"
                @test w < 1.0e-9
            else
                @test isapprox(w, getproperty(degeneracies, Symbol("$(key)_gap_meV"))[row]; atol = 1.0e-9, rtol = 1.0e-6)
            end
            key == "sawf_raw" && @test w > 5                          # the gauge alone no longer suffices
        end
    end
end
