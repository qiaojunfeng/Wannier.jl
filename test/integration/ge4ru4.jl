@testmodule Ge4Ru4SAWF begin
    # Shipped gauges and reference numbers of the Ge4Ru4 SAWF paper benchmark;
    # the tutorial docs/literate/examples/sawf_ge4ru4.jl shows the same
    # quantities with prose. Both must agree with reference/ in the artifact.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    export sm, model, gauges, spreads, orbits, reference_dir, benchmark, uniformity, geometry, converged

    prefix = dataset"Ge4Ru4/Ge4Ru4"
    reference_dir = dataset"Ge4Ru4/reference"
    gauges_dir = dataset"Ge4Ru4/gauges"

    sm = read_w90_ibz(prefix)
    model = Wannier.Model(sm)
    orbits = wannier_orbits(sm.constraint.wannier_symmetry)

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

    table(name) = readdlm(joinpath(reference_dir, name), ','; skipstart = 1)
    benchmark = table("table_benchmark.csv")          # method, omega, real_parameters, iterations
    uniformity = table("table_uniformity.csv")        # sector, members, size, schur_mean, factorized_delta, schur_delta, mlwf_delta
    geometry = table("table_center_geometry.csv")     # method, sector, nwann, noperations, max_center_mismatch
    converged = table("table_converged.csv")          # method, omega, iterations, termination_reason, covariance, max_orbit_difference, transverse_force
end

@testitem "Ge4Ru4 SAWF: orbits and parameter counts" setup = [Ge4Ru4SAWF] begin
    @test n_bands(model) == 80 && n_wannier(model) == 40
    @test n_kpoints(model) == 64 && n_kpoints(sm) == 11
    @test length(sm.constraint.wannier_symmetry.symops) == 24
    @test isfeasible(feasibility_report(sm))
    # the five target orbits of the paper, as listed in the reference table
    @test length(orbits) == 5
    @test [join(o, ';') for o in orbits] == String.(uniformity[:, 2])
    @test length.(orbits) == Int.(uniformity[:, 3])
    # real parameter counts of the four benchmarked problems
    problems = (
        Problem(model, Variance()),
        Problem(sm, Variance(), SymmetricXYLayout(); evaluation = FullMeshEvaluation()),
        Problem(sm, Variance(), SymmetricXYLayout(); evaluation = IBZFactorizedEvaluation()),
        Problem(sm, Variance(), SchurLayout(sm)),
    )
    @test [n_real_parameters(p) for p in problems] == Int.(benchmark[:, 3]) == [285582, 49188, 49188, 11905]
end

@testitem "Ge4Ru4 SAWF: spreads and symmetry residuals of the published gauges" setup = [Ge4Ru4SAWF] begin
    using LinearAlgebra
    for (i, key) in enumerate((:mlwf, :sawf_reference, :sawf_factorized, :sawf_schur))
        U = getproperty(gauges, key)
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-11
        @test isapprox(getproperty(spreads, key).Ω, benchmark[i, 2]; atol = 1.0e-9)
    end
    @test isapprox(spreads.sawf_schur_converged.Ω, converged[1, 2]; atol = 1.0e-9)
    @test isapprox(spreads.mlwf_converged.Ω, converged[2, 2]; atol = 1.0e-9)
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
        converged[1, 5]; rtol = 1.0e-3,
    )
end

@testitem "Ge4Ru4 SAWF: uniformity within symmetry orbits" setup = [Ge4Ru4SAWF] begin
    spread_range(s, orbit) = maximum(s.ω[orbit]) - minimum(s.ω[orbit])
    for (i, orbit) in enumerate(orbits)
        @test isapprox(sum(spreads.sawf_schur.ω[orbit]) / length(orbit), uniformity[i, 4]; atol = 1.0e-9)
        @test isapprox(spread_range(spreads.sawf_factorized, orbit), uniformity[i, 5]; atol = 1.0e-11)
        @test isapprox(spread_range(spreads.sawf_schur, orbit), uniformity[i, 6]; atol = 1.0e-11)
        @test isapprox(spread_range(spreads.mlwf, orbit), uniformity[i, 7]; atol = 1.0e-9)
        # symmetry-adapted: 1e-9..1e-7 Å²; ordinary MLWF: up to 4e-3 Å²
        @test spread_range(spreads.sawf_schur, orbit) < 1.0e-6
    end
    @test maximum(spread_range(spreads.mlwf, o) for o in orbits) > 1.0e-3
    @test isapprox(maximum(spread_range(spreads.sawf_schur_converged, o) for o in orbits), converged[1, 6]; rtol = 1.0e-6)
    @test isapprox(maximum(spread_range(spreads.mlwf_converged, o) for o in orbits), converged[2, 6]; rtol = 1.0e-6)

    # centers: geometric covariance test of the 32 permutation-related functions
    # sector keys of the reference CSVs; d(E), d(T) are the Ru d(eg), d(t2g) orbits
    labels = ["Ge s", "Ge p", "Ru s", "Ru d(E)", "Ru d(T)"]
    lattice = real_lattice(model)
    ws = sm.constraint.wannier_symmetry
    for key in (:sawf_schur, :mlwf, :sawf_reference, :sawf_factorized)
        method = String(key)
        residual = center_covariance_residual(getproperty(spreads, key).r, ws, lattice)
        @test count(isnan, residual) == 8                       # the mixed Ru d(eg) sector
        @test all(isnan, residual[orbits[4]])
        for (label, orbit) in zip(labels, orbits)
            label == "Ru d(E)" && continue
            row = findfirst(i -> geometry[i, 1] == method && geometry[i, 2] == label, axes(geometry, 1))
            # reference centers were written with 12 significant digits
            @test isapprox(maximum(residual[orbit]), geometry[row, 5]; atol = 1.0e-11, rtol = 1.0e-4)
        end
        all_row = findfirst(i -> geometry[i, 1] == method && geometry[i, 2] == "all permutation sectors", axes(geometry, 1))
        @test isapprox(maximum(filter(!isnan, residual)), geometry[all_row, 5]; atol = 1.0e-11, rtol = 1.0e-4)
    end
    sawf_residual = center_covariance_residual(spreads.sawf_schur.r, ws, lattice)
    mlwf_residual = center_covariance_residual(spreads.mlwf.r, ws, lattice)
    @test maximum(filter(!isnan, sawf_residual)) < 1.0e-6
    @test maximum(filter(!isnan, mlwf_residual)) > 1.0e-3
end
