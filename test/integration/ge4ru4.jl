@testmodule Ge4Ru4SAWF begin
    # Shipped gauges and reference numbers of the Ge4Ru4 SAWF paper benchmark;
    # the tutorial docs/literate/examples/sawf_ge4ru4.jl shows the same
    # quantities with prose. Both must agree with reference/ in the artifact.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    export sm, model, gauges, spreads, sectors, reference_dir, benchmark, uniformity, geometry, converged, centroids, method_row

    prefix = dataset"Ge4Ru4/Ge4Ru4"
    reference_dir = dataset"Ge4Ru4/reference"
    gauges_dir = dataset"Ge4Ru4/gauges"

    sm = read_w90_ibz(prefix)
    model = Wannier.Model(sm)
    sectors = symmetry_sectors(sm.constraint.wannier_symmetry)

    read_gauge(name) = WannierIO.read_u_mat(joinpath(gauges_dir, name)).U
    expand(U_ibz) = reconstruct_gauges(U_ibz, sm.constraint)
    gauges = (;
        mlwf = read_gauge("mlwf_u.mat"),
        sawf_reference = expand(read_gauge("sawf_reference_u_ibz.mat")),
        sawf_factorized = expand(read_gauge("sawf_factorized_u_ibz.mat")),
        sawf_schur = expand(read_gauge("sawf_schur_u_ibz.mat")),
        mlwf_converged = read_gauge("mlwf_converged_u.mat"),
        sawf_schur_converged = expand(read_gauge("sawf_schur_converged_u_ibz.mat")),
    )
    spreads = map(U -> spread(model, U), gauges)

    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    table(name) = read_table(joinpath(reference_dir, name))
    # the row of `method` (a key of `gauges`) in a reference table
    method_row(t, method) = findfirst(==(String(method)), t.method)
    benchmark = table("table_benchmark.csv")
    uniformity = table("table_uniformity.csv")
    geometry = table("table_center_geometry.csv")
    centroids = table("table_center_uniformity.csv")
    converged = table("table_converged.csv")
end

@testitem "Ge4Ru4 SAWF: sectors and variable counts" setup = [Ge4Ru4SAWF] begin
    @test n_bands(model) == 80 && n_wannier(model) == 40
    @test n_kpoints(model) == 64 && n_kpoints(sm) == 11
    @test length(sm.constraint.wannier_symmetry.symops) == 24
    @test isfeasible(wannier_feasibility(sm))
    # the five target sectors of the paper, as listed in the reference table
    @test length(sectors) == 5
    @test [join(o, ';') for o in sectors] == String.(uniformity.members)
    @test length.(sectors) == Int.(uniformity.size)
    # real variable counts of the four benchmarked problems
    problems = (;
        mlwf = Problem(model, Variance()),
        sawf_reference = Problem(sm, Variance(), SymmetricXYLayout(); evaluation = FullMeshEvaluation()),
        sawf_factorized = Problem(sm, Variance(), SymmetricXYLayout(); evaluation = IBZFactorizedEvaluation()),
        sawf_schur = Problem(sm, Variance(), SchurLayout(sm)),
    )
    for (key, prob) in pairs(problems)
        @test n_real_variables(prob) == benchmark.real_variables[method_row(benchmark, key)]
    end
    @test [n_real_variables(p) for p in problems] == [285582, 49188, 49188, 11905]
end

@testitem "Ge4Ru4 SAWF: spreads and symmetry residuals of the published gauges" setup = [Ge4Ru4SAWF] begin
    using LinearAlgebra
    for key in (:mlwf, :sawf_reference, :sawf_factorized, :sawf_schur)
        U = getproperty(gauges, key)
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-11
        @test isapprox(getproperty(spreads, key).Ω, benchmark.omega_A2[method_row(benchmark, key)]; atol = 1.0e-9)
    end
    for key in (:sawf_schur_converged, :mlwf_converged)
        @test isapprox(getproperty(spreads, key).Ω, converged.omega_A2[method_row(converged, key)]; atol = 1.0e-9)
    end
    # the constraint costs 7e-4 Å² at convergence
    @test 0 < spreads.sawf_schur_converged.Ω - spreads.mlwf_converged.Ω < 1.0e-3
    # the MLWF gauge is far from covariant, both at the representatives and on the mesh
    res = symmetry_residual(gauges.mlwf, sm)
    @test res.covariance > 1.0e-2 && res.reconstruction > res.covariance
    # SAWF gauges: covariant to representation noise, exactly reconstructed
    for key in (:sawf_reference, :sawf_factorized, :sawf_schur, :sawf_schur_converged)
        U = getproperty(gauges, key)
        U_ibz = extract_ibz_gauges(U, sm.constraint)
        @test covariance_residual(U_ibz, sm) < 1.0e-9
        @test reconstruction_residual(U, U_ibz, sm) < 1.0e-13
    end
    @test isapprox(
        covariance_residual(extract_ibz_gauges(gauges.sawf_schur_converged, sm.constraint), sm),
        converged.covariance_residual[method_row(converged, :sawf_schur_converged)]; rtol = 1.0e-3,
    )
end

@testitem "Ge4Ru4 SAWF: uniformity within symmetry sectors" setup = [Ge4Ru4SAWF] begin
    spread_range(s, sector) = maximum(s.ω[sector]) - minimum(s.ω[sector])
    for (i, sector) in enumerate(sectors)
        @test isapprox(sum(spreads.sawf_schur.ω[sector]) / length(sector), uniformity.sawf_schur_mean_A2[i]; atol = 1.0e-9)
        @test isapprox(spread_range(spreads.sawf_factorized, sector), uniformity.sawf_factorized_delta_A2[i]; atol = 1.0e-11)
        @test isapprox(spread_range(spreads.sawf_schur, sector), uniformity.sawf_schur_delta_A2[i]; atol = 1.0e-11)
        @test isapprox(spread_range(spreads.mlwf, sector), uniformity.mlwf_delta_A2[i]; atol = 1.0e-9)
        # symmetry-adapted: 1e-9..1e-7 Å²; ordinary MLWF: up to 4e-3 Å²
        @test spread_range(spreads.sawf_schur, sector) < 1.0e-6
    end
    @test maximum(spread_range(spreads.mlwf, o) for o in sectors) > 1.0e-3
    for key in (:sawf_schur_converged, :mlwf_converged)
        Δω = maximum(spread_range(getproperty(spreads, key), o) for o in sectors)
        @test isapprox(Δω, converged.max_sector_difference_A2[method_row(converged, key)]; rtol = 1.0e-6)
    end

    # centers: geometric covariance test of the 32 permutation-related functions
    labels = ["Ge s", "Ge p", "Ru s", "Ru d(eg)", "Ru d(t2g)"]
    lattice = real_lattice(model)
    ws = sm.constraint.wannier_symmetry
    for key in (:sawf_schur, :mlwf, :sawf_reference, :sawf_factorized)
        method = String(key)
        residual = center_covariance_residual(getproperty(spreads, key).r, ws, lattice)
        @test count(isnan, residual) == 8                       # the mixed Ru d(eg) sector
        @test all(isnan, residual[sectors[4]])
        for (label, sector) in zip(labels, sectors)
            label == "Ru d(eg)" && continue
            row = findfirst(i -> geometry.method[i] == method && geometry.sector[i] == label, eachindex(geometry.method))
            # reference centers were written with 12 significant digits
            @test isapprox(maximum(residual[sector]), geometry.max_center_mismatch_A[row]; atol = 1.0e-11, rtol = 1.0e-4)
        end
        all_row = findfirst(i -> geometry.method[i] == method && geometry.sector[i] == "all permutation sectors", eachindex(geometry.method))
        @test isapprox(maximum(filter(!isnan, residual)), geometry.max_center_mismatch_A[all_row]; atol = 1.0e-11, rtol = 1.0e-4)
    end
    sawf_residual = center_covariance_residual(spreads.sawf_schur.r, ws, lattice)
    mlwf_residual = center_covariance_residual(spreads.mlwf.r, ws, lattice)
    @test maximum(filter(!isnan, sawf_residual)) < 1.0e-6
    @test maximum(filter(!isnan, mlwf_residual)) > 1.0e-3
end

@testitem "Ge4Ru4 SAWF: centroid covariance in every sector" setup = [Ge4Ru4SAWF] begin
    labels = ["Ge s", "Ge p", "Ru s", "Ru d(eg)", "Ru d(t2g)"]
    ws = sm.constraint.wannier_symmetry
    for key in (:sawf_schur, :mlwf, :sawf_reference, :sawf_factorized)
        ε = centroid_covariance_residual(getproperty(gauges, key), model, ws)
        @test length(ε) == length(sectors)
        for (label, εi) in zip(labels, ε)
            row = findfirst(i -> centroids.method[i] == String(key) && centroids.sector[i] == label, eachindex(centroids.method))
            @test isapprox(εi, centroids.centroid_symmetry_residual_A[row]; rtol = 1.0e-6)
        end
    end
    # the mixed Ru d(eg) sector has no center residual but a centroid one
    ε_sawf = centroid_covariance_residual(gauges.sawf_schur, model, ws)
    ε_mlwf = centroid_covariance_residual(gauges.mlwf, model, ws)
    @test ε_sawf[4] < 1.0e-6 < 1.0e-3 < ε_mlwf[4]
    # one function per site (Ge s, Ru s): the centroids are the centers, and the
    # two residuals differ only by the asymmetry of the prescribed centers
    for key in (:sawf_schur, :mlwf), i in (1, 3)
        residual = center_covariance_residual(getproperty(spreads, key).r, ws, real_lattice(model))
        @test centroid_covariance_residual(getproperty(gauges, key), model, ws)[i] ≈ maximum(residual[sectors[i]]) atol = 1.0e-9
    end
end
