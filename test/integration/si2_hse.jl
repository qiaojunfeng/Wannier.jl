@testmodule SiHSE begin
    # Representation noise and load-time cleaning on the silicon HSE dataset
    # (SI table tab:siliconSM); the tutorial
    # docs/literate/examples/sawf_si_hse.jl shows the same quantities with
    # prose. Both must agree with reference/ in the artifact.
    using Wannier, Wannier.Datasets, DelimitedFiles, LinearAlgebra, TOML
    export prefix, prefix_full_acc, sm_raw, sm_clean, probe, noise_table, cleaning_table, reference_summary

    prefix = dataset"Si2_hse/Si2"
    prefix_full_acc = dataset"Si2_hse/diago_full_acc/Si2"
    reference_dir = dataset"Si2_hse/reference"

    sm_raw = read_w90_ibz(prefix; clean_representations = false)
    sm_clean = read_w90_ibz(prefix)
    probe = read_u_mat(joinpath(reference_dir, "probe_u_ibz.mat")).U

    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    noise_table = read_table(joinpath(reference_dir, "table_noise.csv"))
    cleaning_table = read_table(joinpath(reference_dir, "table_cleaning.csv"))
    reference_summary = TOML.parsefile(joinpath(reference_dir, "summary.toml"))
end

@testitem "Si HSE: sizes" setup = [SiHSE] begin
    symops = symmetry_operations(sm_clean)
    @test n_bands(sm_clean) == 16 == reference_summary["n_bands"]
    @test n_wannier(sm_clean) == 8 == reference_summary["n_wannier"]
    @test n_kpoints_fbz(sm_clean) == 512 == reference_summary["n_kpoints_fbz"]
    @test n_kpoints(sm_clean) == 29 == reference_summary["n_kpoints_ibz"]
    @test length(symops) == 96 == reference_summary["n_symmetry_operations"]
    @test count(g -> g.time_reversal, symops) == 48 == reference_summary["n_antiunitary"]
end

@testitem "Si HSE: noise with and without diago_full_acc" setup = [SiHSE] begin
    for (row, p) in enumerate((prefix, prefix_full_acc))
        isym = read_isym("$p.isym")
        eigenvalues_ibz = read_eig("$p.ieig")
        δd = littlegroup_unitarity_residual(isym.littlegroup_reps, eigenvalues_ibz)
        δM = overlap_hermiticity_residual(read_w90_ibz(p; clean_representations = false))
        @test isapprox(δd, noise_table.max_d_unitarity_residual[row]; rtol = 1.0e-3)
        @test isapprox(δM, noise_table.max_overlap_hermiticity_residual[row]; rtol = 1.0e-3)
        # cleaning removes the d noise to roundoff
        clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues_ibz)
        @test littlegroup_unitarity_residual(isym.littlegroup_reps, eigenvalues_ibz) < 1.0e-13
    end
    # converged empty bands: d unitary to 3e-10, overlaps Hermitian to 1.5e-5
    @test noise_table.max_d_unitarity_residual[2] < 1.0e-9 < 1.0e-5 < noise_table.max_d_unitarity_residual[1]
    @test noise_table.max_overlap_hermiticity_residual[2] < 1.0e-4 < 1.0e-3 < noise_table.max_overlap_hermiticity_residual[1]
    # cleaning repairs the representations, not the overlaps
    @test isapprox(
        overlap_hermiticity_residual(sm_clean), noise_table.max_overlap_hermiticity_residual[1]; rtol = 1.0e-3
    )
end

@testitem "Si HSE: raw vs cleaned representations" setup = [SiHSE] begin
    using LinearAlgebra
    for (row, sm) in enumerate((sm_raw, sm_clean))
        sc = sm.constraint
        PX = project_covariant(probe, sc)
        idempotence = norm(project_covariant(PX, sc) - PX)
        reference = Problem(sm, MarzariVanderbilt(), SymmetricXYLayout(); evaluation = FBZEvaluation())
        factorized = Problem(sm, MarzariVanderbilt(), SymmetricXYLayout(); evaluation = IBZEvaluation())
        x = initial_variables(factorized)
        G_reference, G_factorized = zero(x), zero(x)
        ΔΩ = abs(objective_and_gradient!(G_reference, reference, x) - objective_and_gradient!(G_factorized, factorized, x))
        δG = norm(G_reference - G_factorized) / norm(G_reference)
        if row == 1
            # raw: the residuals measure the representation noise; it moves
            # by a few percent between library versions
            @test isapprox(idempotence, cleaning_table.projector_idempotence_residual[1]; rtol = 0.1)
            @test isapprox(ΔΩ, cleaning_table.spread_mismatch_A2[1]; rtol = 0.1)
            @test isapprox(δG, cleaning_table.relative_gradient_mismatch[1]; rtol = 0.1)
            @test covariance_residual(sm.gauges, sm) > 1.0e-6
        else
            # cleaned: roundoff
            @test idempotence < 1.0e-12
            @test ΔΩ < 1.0e-10
            @test δG < 1.0e-12
            @test covariance_residual(sm.gauges, sm) < 1.0e-12
        end
    end
end
