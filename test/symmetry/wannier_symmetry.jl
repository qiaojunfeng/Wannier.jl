@testitem "orbital_translations" begin
    using WannierIO, Wannier.Datasets
    using DelimitedFiles

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    isym = read_isym(dataset"Si2_hse/Si2.isym")

    centers = [p.center for p in nnkp.projections]
    Rs = Wannier.orbital_translations(isym.symops, isym.orbital_reps, centers)

    ref, header = readdlm(
        dataset"Si2_hse/outputs/test/R_translations.txt",
        ' ',
        Int;
        comments = true,
        header = true,
    )
    nsym, nwann = parse.(Int, header[1, 1:2])
    # Reshape ref into ref[ig][iwf][1:3]
    ref = [eachrow(ref[((ig - 1) * nwann + 1):(ig * nwann), :]) for ig in 1:nsym]

    # The reference file stores the translations of the *exact inverse*
    # operations indexed by the forward operation (the historical
    # convention): ref[ig] = R(g_ig^{-1}). In the standard convention
    # `Rs[ig] = R(g_ig)` of the operation itself, related by
    # Rs[ig_inv] = ref[ig] + L(ig), where g_ig^{-1} = t_{-L} ∘ g_{ig_inv}.
    for ig in 1:nsym
        ig_inv = isym.symops[ig].ig_inv
        L = Wannier.stored_inverse_shift(isym.symops, ig)
        @test all(Rs[ig_inv][iw] == ref[ig][iw] + L for iw in 1:nwann)
    end
end

@testitem "WannierSymmetry owns basis-intrinsic data" begin
    using WannierIO, Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    centers = [projection.center for projection in nnkp.projections]
    symmetry = WannierSymmetry(isym, centers)

    @test Wannier.n_wannier(symmetry) == length(centers)
    @test symmetry.centers == centers
    @test symmetry.symops == isym.symops
    @test symmetry.orbital_reps == isym.orbital_reps
    @test symmetry.translations == Wannier.orbital_translations(
        isym.symops, isym.orbital_reps, centers
    )
end

@testitem "WannierSymmetry display" begin
    using WannierIO, Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    symmetry = WannierSymmetry(isym, [p.center for p in nnkp.projections])

    shown = sprint(show, MIME"text/plain"(), symmetry)
    lines = split(shown, '\n')
    @test lines[1] == "WannierSymmetry{Float64}: 96 operations, 48 with time reversal, 8 WFs on 2 sites"
    # one row per distinct center, with the number of WFs on it
    @test length(lines) == 1 + 1 + 2
    @test occursin(r"^\s+1\s+0\.0\s+0\.0\s+0\.0\s+4$", lines[3])
    @test occursin(r"^\s+2\s+0\.25\s+0\.25\s+0\.25\s+4$", lines[4])
    @test !endswith(shown, "\n")
    @test repr(symmetry) == "WannierSymmetry(96 symops, 8 WFs)"
end

@testitem "symmetry_sectors and center_covariance_residual" begin
    using Wannier.AnalyticModels
    using LinearAlgebra

    sm = SymmetricModel(KaneMele(; sublattice_potential = 0.5), 6; target = :B)
    model = Wannier.Model(sm)
    sc = sm.constraint
    ws = sc.wannier_symmetry
    sectors = symmetry_sectors(ws)
    @test sort!(reduce(vcat, sectors)) == 1:n_wannier(ws)
    @test all(issorted, sectors) && issorted(first.(sectors))
    @test length(sectors) >= 1

    # centers of a covariant gauge sit on symmetry-related positions
    U_fbz = Wannier.reconstruct_gauges(localize(sm; max_iter = 300, g_tol = 1.0e-9, show_every = 0), sc)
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

@testitem "centroid_covariance_residual" begin
    using Wannier.AnalyticModels
    using LinearAlgebra

    # Kane-Mele on one sublattice under C3v × Θ (hexagonal cell): the two spin
    # functions share a site, so the sector has one centroid; the mixing sectors
    # of a DFT basis are tested on Ge4Ru4 (test/integration/ge4ru4.jl)
    sm = SymmetricModel(KaneMele(; sublattice_potential = 0.5), 12; target = :B, group = :p3m1)
    model = Wannier.Model(sm)
    ws = sm.constraint.wannier_symmetry
    U = reconstruct_gauges(
        solve(Problem(sm, MarzariVanderbilt()), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0)).solution,
        sm.constraint,
    )
    @test symmetry_sectors(ws) == [[1, 2]]
    ε = centroid_covariance_residual(U, model, ws)
    @test length(ε) == 1 && ε[1] < 1.0e-8

    # translating one function by a lattice vector, an exact gauge change on the
    # mesh, moves the centroid by half of it, which C3 does not map onto itself
    A = real_lattice(model)
    kpoints = model.kneighbors.kpoints
    U_shifted = copy(U)
    for (ik, k) in enumerate(kpoints)
        U_shifted[:, 1, ik] .*= cispi(2 * k[1])
    end
    @test only(centroid_covariance_residual(U_shifted, model, ws)) > 0.5 * norm(A[:, 1])

    # for a single function the centroid is its Marzari-Vanderbilt center
    r = center(model, U)
    τ = A * ws.centers[1]
    @test Wannier._centroid_displacement(U, model, τ, [1]) + τ ≈ r[1] atol = 1.0e-10

    @test_throws DimensionMismatch centroid_covariance_residual(U[:, :, 1:2], model, ws)
end
