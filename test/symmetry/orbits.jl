@testitem "wannier_orbits and center_covariance_residual" begin
    using LinearAlgebra
    include(joinpath(@__DIR__, "kane_mele_model.jl"))

    model, sm, sc, _ = kane_mele_symmetric_model(6; λ_v = 0.5, target = :B)
    ws = sc.wannier_symmetry
    orbits = wannier_orbits(ws)
    @test sort!(reduce(vcat, orbits)) == 1:n_wannier(ws)
    @test all(issorted, orbits) && issorted(first.(orbits))
    @test length(orbits) >= 1

    # centers of a covariant gauge sit on symmetry-related positions
    U_fbz, U_ibz = localize(sm; max_iter = 300, g_tol = 1.0e-9)
    centers_sawf = Wannier.center(model, U_fbz)
    lattice = real_lattice(model)
    res = center_covariance_residual(centers_sawf, ws, lattice)
    @test length(res) == n_wannier(ws)
    monomial = .!isnan.(res)
    @test any(monomial)
    @test maximum(res[monomial]) < 1.0e-6

    # displacing one center off its Wyckoff position breaks the covariance
    displaced = copy(centers_sawf)
    n1 = findfirst(monomial)
    displaced[n1] = displaced[n1] + lattice * [0.01, 0.02, 0.0]
    res_displaced = center_covariance_residual(displaced, ws, lattice)
    @test res_displaced[n1] > 1.0e-3

    # a center shifted by a lattice vector is the same center
    shifted = [c + lattice * [1, -1, 0] for c in centers_sawf]
    @test isapprox(center_covariance_residual(shifted, ws, lattice), res; atol = 1.0e-12, nans = true)
    @test_throws DimensionMismatch center_covariance_residual(centers_sawf[1:1], ws, lattice)
end
