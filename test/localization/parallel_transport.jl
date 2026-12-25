@testmodule BHZ3D begin
    # 3D BHZ (Wilson-Dirac) four-band model on a cubic lattice,
    # H(k) = (m + t Σ cos k_i) Γ0 + A Σ sin k_i Γ_i, Γ0 = τz ⊗ 1, Γ_i = τx ⊗ σ_i:
    # strong Z2 topological insulator for 1 < |m/t| < 3, trivial for |m/t| > 3.
    using Wannier, LinearAlgebra
    export bhz3d, shifted_bhz3d

    # On the Γ-centered mesh, 12 symmetry-related plaquettes tie for largest
    # flux. For comparisons between transport paths with a unique maximum,
    # sample the same Hamiltonian off the symmetry planes. Keep the centered
    # mesh for the tests of band inversion and singular projections.
    shifted_bhz3d() = bhz3d(; shift = (1 / 4, 1 / 8, 3 / 8))

    function bhz3d(; m = -2.0, t = 1.0, A = 1.0, N = 8, shift = (0, 0, 0))
        V3 = Wannier.Vec3
        σ = (ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1])
        Γ0 = kron(ComplexF64[1 0; 0 -1], Matrix{ComplexF64}(I, 2, 2))
        Γ = [kron(ComplexF64[0 1; 1 0], s) for s in σ]
        hop = Dict{V3{Int}, Matrix{ComplexF64}}(V3(0, 0, 0) => m * Γ0)
        for i in 1:3
            e = V3{Int}(ntuple(j -> j == i ? 1 : 0, 3))
            # H(k + δ) has hopping exp(2πi δ⋅R) H(R), with δ = shift / N.
            hop[e] = cispi(2 * shift[i] / N) * ((t / 2) * Γ0 + (A / (2im)) * Γ[i])
            hop[-e] = hop[e]'
        end
        tb = TightBindingModel(Matrix{Float64}(I, 3, 3), fill(V3(0.0, 0.0, 0.0), 4), hop)
        return Wannier.Model(tb, [N, N, N]; bands = 1:2, projections = 1:2)
    end
end

@testitem "parallel_transport valence" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence_coarse/Si2")
    U, _ = parallel_transport(model)
    @test Wannier.isunitary(U)
    ϵ0, ϵ1 = Wannier.compute_error(model, U)
    @test 0 < ϵ1 < 2ϵ0
    # a continuous start: maximal localization reaches the same minimum as from the projection
    Ω_pt = spread(model, localize(Wannier.Model(model; gauges = U); g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)).Ω
    Ω_proj = spread(model, localize(model; g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)).Ω
    @test isapprox(Ω_pt, Ω_proj; atol = 1.0e-5)
end

@testitem "localize(ParallelTransport()) matches parallel_transport" begin
    using Wannier.Datasets
    using LinearAlgebra
    model = read_w90(dataset"Si2_valence_coarse/Si2")
    U1 = localize(model, ParallelTransport())
    U2, _ = parallel_transport(model)
    @test U1 ≈ U2
    @test ParallelTransport().initial_frame === :identity
    @test localize(model, ParallelTransport(; initial_frame = :identity)) == U1
    @test first(parallel_transport(model; initial_frame = :identity)) == U1

    # The comb starts at Γ. Change its frame without changing the Bloch basis.
    _, xyz_k = kpoint_mappings(Wannier.kpoints(model), Wannier.kgrid(model))
    root = xyz_k[1, 1, 1]
    model.gauges[:, :, root] = im * Matrix{ComplexF64}(I, n_wannier(model), n_wannier(model))
    U3, _ = parallel_transport(model; initial_frame = :model)
    @test U3 ≈ localize(model, ParallelTransport(; initial_frame = :model))
    @test U3[:, :, root] ≈ model.gauges[:, :, root]
    @test U1[:, :, root] ≈ I
    @test localize(model, ParallelTransport()) == U1
    @test_throws ArgumentError ParallelTransport(; initial_frame = :unknown)
    @test_throws ArgumentError parallel_transport(model; initial_frame = :unknown)
end

@testitem "matrix_transport: unitary on a coarse t mesh" begin
    using LinearAlgebra, Random
    # a smooth SU(7) loop contracted over three t points: the free columns must
    # be orthonormalized at every slice, not only normalized one by one
    Random.seed!(1)
    n, n_k = 7, 3
    herm() = (A = randn(ComplexF64, n, n); (A + A') / 2)
    H0, H1 = herm(), herm()
    O = zeros(ComplexF64, n, n, n_k)
    for i in 1:n_k
        X = exp(im * (H0 + (i - 1) / n_k * H1))
        O[:, :, i] = X / det(X)^(1 / n)
    end
    t = collect(0:2) / 3
    U = Wannier.matrix_transport(O, t)
    @test all(U[:, :, i, j]' * U[:, :, i, j] ≈ I for i in 1:n_k, j in eachindex(t))
end

@testitem "matrix_transport: multiband loops and faces start at the identity" begin
    using LinearAlgebra, Random
    rng = MersenneTwister(18)
    for n in (3, 7), grid in (nothing, (5, 5))
        # A periodic traceless Hamiltonian gives an SU(n) obstruction.
        A, B, C = (Hermitian(randn(rng, ComplexF64, n, n)) for _ in 1:3)
        n_k = isnothing(grid) ? 12 : prod(grid)
        O = zeros(ComplexF64, n, n, n_k)
        for i in 0:(n_k - 1)
            x, y = isnothing(grid) ? (2π * i / n_k, 0.0) : (2π * mod(i, 5) / 5, 2π * div(i, 5) / 5)
            H = 0.35 * (A * cos(x) + B * sin(x) + C * cos(y))
            O[:, :, i + 1] = exp(im * (H - I * tr(H) / n))
        end
        U = Wannier.matrix_transport(O, collect(0:0.1:1); grid)
        @test maximum(norm(U[:, :, i, 1] - I) for i in 1:n_k) < 1.0e-10
        @test U[:, :, :, end] ≈ O
        @test all(Wannier.isunitary(V) for V in eachslice(U; dims = 4))
        @test maximum(abs(det(V) - 1) for V in eachslice(U; dims = (3, 4))) < 1.0e-10
    end
end

@testitem "matrix_transport: preserve the phase of general unitary paths" begin
    using LinearAlgebra
    for n in (1, 3)
        O = zeros(ComplexF64, n, n, 5)
        for i in 1:5
            O[:, :, i] = Diagonal([ones(n - 1); cis(sinpi(2i / 5))])
        end
        U = Wannier.matrix_transport(O, [0.0, 0.5, 1.0])
        @test maximum(norm(U[:, :, i, 1] - I) for i in 1:5) < 1.0e-10
        @test U[:, :, :, end] ≈ O
    end
end

@testitem "parallel_transport: change the Bloch basis on the QHZ mesh" begin
    using LinearAlgebra, Logging, Random
    using Wannier.AnalyticModels
    model = Wannier.Model(SymmetricModel(QiHughesZhang(), 12))
    rng = MersenneTwister(1)
    G = [Matrix(qr(randn(rng, ComplexF64, 2, 2)).Q) for _ in axes(model.gauges, 3)]
    M = similar(model.overlaps)
    seed = similar(model.gauges)
    for i in eachindex(G)
        seed[:, :, i] = G[i]'
        for b in axes(M, 3)
            j = model.kneighbors.kpb_k[b, i]
            M[:, :, b, i] = G[i]' * model.overlaps[:, :, b, i] * G[j]
        end
    end
    rotated = Wannier.Model(model; overlaps = M, gauges = seed)
    transport(m; kwargs...) = with_logger(NullLogger()) do
        redirect_stdout(() -> localize(m, ParallelTransport(; kwargs...)), devnull)
    end
    # The same physical seed must reproduce the same transported states.
    for tree in (:comb, :flux_adapted, :flux_adapted_3d)
        U = transport(model; tree)
        V = transport(rotated; tree, initial_frame = :model)
        @test maximum(norm(G[i] * V[:, :, i] - U[:, :, i]) for i in eachindex(G)) < 1.0e-10
    end

    # Identity in the new basis changes the physical seed. This rotation
    # used to strand the descent on a vanishing overlap at Ω ≈ 1.618.
    start = transport(rotated)
    prob = Problem(Wannier.Model(rotated; gauges = start), MarzariVanderbilt())
    result = solve(prob, OptimLBFGS(; spread_tol = 0.0, g_tol = 1.0e-6))
    @test result.termination_reason === :gradient_tolerance
    @test spread(rotated, result.solution).Ω ≈ 0.466 atol = 5.0e-4
end

@testitem "flux trees: resolve numerical ties in mesh order" begin
    # Roundoff can move the hottest face or reverse the order of two
    # equidistant vertices. A resolved difference must still change the tree.
    δ = 4 * eps(Float64)
    Φ = [0.5 0.5 + δ; 0.2 0.1]
    @test Wannier._hottest_plaquette(Φ) == CartesianIndex(1, 1)
    Φ[1, 2] += 1.0e-6
    @test Wannier._hottest_plaquette(Φ) == CartesianIndex(1, 2)
    faces = fill(0.5, 2, 2)
    links = Wannier._face_dual_tree(faces, (1, 1))
    faces[2, 1] += δ
    @test Wannier._face_dual_tree(faces, (1, 1)) == links

    function square_parent(offset)
        root = CartesianIndex(1, 1, 1)
        flux(a, d) = a == root && d == 1 ? offset : 0.0
        _, parent, _ = Wannier._flux_dijkstra((2, 2, 1), root, flux, 1.0)
        return parent[2, 2, 1]
    end
    @test square_parent(δ) == square_parent(0.0) == CartesianIndex(2, 1, 1)
    @test square_parent(1.0e-6) == CartesianIndex(1, 2, 1)
end

@testitem "parallel_transport neg coord" begin
    using Wannier.Datasets
    # Test PTG with a kgrid that have negative coordinates, i.e., -0.25 instead of 0.75
    # Before commit a1b05ae, the `parallel_transport` function will fail with at `index_bvector`.
    model = read_w90(dataset"GaAs_coarse/GaAs")
    # only 4 valence bands as an isolated manifold
    model = extract_bands(model, 1:4, 1:4)
    U, _ = parallel_transport(model)
    @test Wannier.isunitary(U)
    ϵ0, ϵ1 = Wannier.compute_error(model, U)
    @test isapprox(ϵ0, 0.20036010968611806; atol = 1.0e-5)
    @test ϵ1 < 1.1ϵ0
end

@testitem "matrix_transport: face contraction across the logarithm cut" begin
    using LinearAlgebra
    # A periodic SU(2) face straddles −I. Pointwise square roots jump across
    # the cut, while the GLS contraction keeps neighboring frames close.
    face = zeros(ComplexF64, 2, 2, 4)
    for (i, δ) in enumerate((-0.1, 0.1, -0.05, 0.05))
        face[:, :, i] = Diagonal([-cis(δ), -cis(-δ)])
    end
    U = Wannier.matrix_transport(face, [0.0, 0.5, 1.0]; grid = (2, 2))
    @test all(U[:, :, i, 1] ≈ I for i in 1:4)
    @test U[:, :, :, end] ≈ face
    @test norm(U[:, :, 1, 2] - U[:, :, 2, 2]) < 0.2
    @test norm(Wannier.powm(face[:, :, 1], 0.5) - Wannier.powm(face[:, :, 2], 0.5)) > 2
end

@testitem "parallel_transport: 3D Z2 insulator needs the face 2-homotopy" setup = [BHZ3D] begin
    using Logging
    ml(model, U) = spread(model, localize(Wannier.Model(model; gauges = U); max_iter = 300, g_tol = 1.0e-6, f_tol = 0.0, show_every = 0)).Ω   # BHZ descents converge slowly; 300 iterations reach the basin
    # strong TI: the s-orbital projection gauge has vanishing diagonal overlaps
    # (the inverted bands are orthogonal to s at some kpoints), so the spread
    # is not differentiable there
    # and the localization refuses it; a transport gauge is needed
    ti = bhz3d(; m = -2.0)
    @test_throws DomainError ml(ti, ti.gauges)
    # Compare the two starts on the same shifted mesh. The Marzari-Vanderbilt
    # descent runs into a vanishing diagonal overlap from either start, where
    # the spread is discontinuous: the spread it stops at depends on the path
    # of the optimizer. The Fréchet spread is smooth there, and converges from
    # both starts to the same value.
    ti = shifted_bhz3d()
    descend(U, objective) = with_logger(NullLogger()) do
        solve(
            Problem(Wannier.Model(ti; gauges = U), objective),
            OptimLBFGS(; max_iter = 300, g_tol = 1.0e-6, show_every = 0),
        )
    end
    transports = (ParallelTransport(; initial_frame = :model), ParallelTransport(; initial_frame = :model, log_interp = true))
    Ω_frechet = map(transports) do pt
        U = with_logger(NullLogger()) do
            redirect_stdout(devnull) do
                localize(ti, pt)
            end
        end
        @test Wannier.isunitary(U)
        mv = descend(U, MarzariVanderbilt())
        @test mv.termination_reason === :vanishing_overlap && !mv.converged
        frechet = descend(U, Frechet())
        @test frechet.converged
        frechet.objective_value
    end
    @test isapprox(Ω_frechet[1], 0.44509; atol = 1.0e-4)
    @test isapprox(Ω_frechet[1], Ω_frechet[2]; atol = 1.0e-5)
    # trivial phase: both contractions give the same continuous gauge and the atomic-limit MLWF
    triv = bhz3d(; m = -4.0)
    for pt in (ParallelTransport(; initial_frame = :model), ParallelTransport(; initial_frame = :model, log_interp = true))
        Ut = with_logger(NullLogger()) do
            redirect_stdout(devnull) do
                localize(triv, pt)
            end
        end
        @test isapprox(ml(triv, Ut), ml(triv, triv.gauges); atol = 1.0e-6)
    end
end

@testitem "plaquette_flux: gauge invariant, small for Si, large for the 3D BHZ insulator" setup = [BHZ3D] begin
    using Wannier.AnalyticModels
    using Wannier.Datasets, LinearAlgebra, Logging, Random
    model = read_w90(dataset"Si2_valence_coarse/Si2")
    Φ = plaquette_flux(model)
    @test size(Φ) == (Wannier.kgrid(model)..., 3)
    @test 0 < maximum(Φ) < 1          # coarse 4-band Si mesh: 0.52 rad, still resolved
    # gauge invariance: a random unitary per kpoint leaves the eigenphases unchanged
    rng = MersenneTwister(1)
    U = similar(model.gauges)
    for ik in axes(U, 3)
        U[:, :, ik] = model.gauges[:, :, ik] * Matrix(qr(randn(rng, ComplexF64, size(U, 2), size(U, 2))).Q)
    end
    @test plaquette_flux(model, U) ≈ Φ atol = 1.0e-8
    # a 2D mesh has flux only in the k₁k₂ plane
    # the band inversion of the Z2 phase concentrates curvature: more flux than the trivial phase
    Φti = plaquette_flux(bhz3d(; m = -2.0))
    @test 0.2 < maximum(Φti) < 1 && maximum(Φti) > 3 * maximum(plaquette_flux(bhz3d(; m = -4.0)))
    km = Wannier.Model(SymmetricModel(KaneMele(; sublattice_potential = 0.1), 6; target = :A, group = :p1))
    Φkm = plaquette_flux(km)
    @test all(iszero, Φkm[:, :, :, 1:2]) && 0.5 < maximum(Φkm[:, :, :, 3]) < 1
    # the warning fires when a plaquette exceeds 1 rad
    coarse = Wannier.Model(TightBindingModel(KaneMele(; sublattice_potential = 0.1)), [3, 3, 1]; bands = 1:2, projections = 3:4)
    if maximum(plaquette_flux(coarse)) > 1
        @test_logs (:warn, r"Berry flux") match_mode = :any redirect_stdout(devnull) do
            parallel_transport(coarse)
        end
    end
end

@testitem "parallel_transport: flux-adapted tree removes tears of the comb" setup = [BHZ3D] begin
    using Wannier.AnalyticModels
    using Logging
    torn(model, U) = Wannier.link_eigenphases(model, U)[2]
    quiet(f) = with_logger(NullLogger()) do
        redirect_stdout(f, devnull)
    end
    ti = shifted_bhz3d()
    flux = plaquette_flux(ti)
    @test count(≈(maximum(flux)), flux) == 1
    U_comb = quiet(() -> localize(ti, ParallelTransport(; initial_frame = :model)))
    U_tree = quiet(() -> localize(ti, ParallelTransport(; initial_frame = :model, tree = :flux_adapted)))
    @test Wannier.isunitary(U_tree)
    @test torn(ti, U_tree) < torn(ti, U_comb) / 2
    # Measure the starts directly. A subsequent solver can stop on a
    # vanishing overlap at different points for the two gauges.
    @test spread(ti, U_tree).Ω < spread(ti, U_comb).Ω
    # the tree reduces to a 2D construction on a single-plane mesh and stays unitary
    km = Wannier.Model(SymmetricModel(KaneMele(; sublattice_potential = 0.1), 4; target = :A, group = :p1))
    U_km = quiet(() -> localize(km, ParallelTransport(; initial_frame = :model, tree = :flux_adapted)))
    @test Wannier.isunitary(U_km)
    @test_throws ArgumentError parallel_transport(km; tree = :spiral)
end

@testitem "parallel_transport: transport start leaves the symmetric saddle on a Z2 mesh" begin
    using Wannier.AnalyticModels
    using LinearAlgebra, Logging
    # Kane-Mele Z2 phase, time reversal the only constraint. The projection start is
    # Θ-symmetric, and localization converges to the symmetric saddle, the spread of
    # the Θ-covariant SAWF (0.830 Å²). The transport gauge breaks Θ, but one of its
    # diagonal overlaps nearly vanishes (min |t| ≈ 0.07), and a localization started
    # from it stops there (`vanishing_overlap`) wherever it happens to be. One
    # Coulomb-gauge step lifts that overlap (≈ 0.27); the localization then converges
    # to a Θ-broken minimum well below the saddle. The 6×6 mesh has several Θ-broken
    # minima (0.516, 0.565, 0.896, ... Å²) and rounding-level changes of the input
    # select among the lowest two, so only the ordering is asserted.
    sm = SymmetricModel(KaneMele(; sublattice_potential = 0.1), 6; target = :A, group = :p1)
    km = Wannier.Model(sm)
    sc = sm.constraint
    quiet(f) = with_logger(NullLogger()) do
        redirect_stdout(f, devnull)
    end
    ml(U) = quiet(
        () -> solve(
            Problem(Wannier.Model(km; gauges = U), MarzariVanderbilt()),
            OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-6, f_tol = 0.0),
        )
    )
    Θ(U) = symmetry_residual(U, sc).reconstruction

    saddle = ml(km.gauges)
    @test saddle.converged
    @test Θ(km.gauges) < 1.0e-10 && Θ(saddle.solution) < 1.0e-10
    Ω_saddle = spread(km, saddle.solution).Ω
    Ω_sawf = spread(sm, quiet(() -> localize(sm; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0))).Ω
    @test isapprox(Ω_saddle, Ω_sawf; atol = 1.0e-6)

    U_pt = quiet(() -> localize(km, ParallelTransport(; initial_frame = :model)))
    @test Θ(U_pt) > 1
    broken = ml(quiet(() -> coulomb_gauge(km, U_pt)))
    @test Θ(broken.solution) > 1
    @test spread(km, broken.solution).Ω < 0.7 < Ω_saddle
end

@testitem "parallel_transport: 3D flux-adapted tree with three seam 2-homotopies" setup = [BHZ3D] begin
    using Wannier.AnalyticModels
    using LinearAlgebra, Logging
    torn(model, U) = Wannier.link_eigenphases(model, U)[2]
    quiet(f) = with_logger(NullLogger()) do
        redirect_stdout(f, devnull)
    end
    ml(model, U) = spread(model, localize(Wannier.Model(model; gauges = U); max_iter = 300, g_tol = 1.0e-6, f_tol = 0.0, show_every = 0)).Ω   # BHZ descents converge slowly; 300 iterations reach the basin
    ti = shifted_bhz3d()
    U_layered = quiet(() -> localize(ti, ParallelTransport(; initial_frame = :model, tree = :flux_adapted)))
    U_3d = quiet(() -> localize(ti, ParallelTransport(; initial_frame = :model, tree = :flux_adapted_3d)))
    @test Wannier.isunitary(U_3d)
    @test torn(ti, U_3d) <= torn(ti, U_layered)
    @test ml(ti, U_3d) < 0.44
    # the cube tree is a different gauge from the layered one, not a relabelling
    @test !(U_3d ≈ U_layered)
    # a coarse mesh: the comb start strands the localization at 1.08, the cube tree does not
    ti4 = bhz3d(; m = -2.0, N = 4)
    U4 = quiet(() -> localize(ti4, ParallelTransport(; initial_frame = :model, tree = :flux_adapted_3d)))
    @test Wannier.isunitary(U4)
    @test ml(ti4, U4) < 0.44
    # trivial phase: same atomic-limit MLWF as from the comb and the projection
    triv = bhz3d(; m = -4.0)
    Ut = quiet(() -> localize(triv, ParallelTransport(; initial_frame = :model, tree = :flux_adapted_3d)))
    @test isapprox(ml(triv, Ut), ml(triv, triv.gauges); atol = 1.0e-6)
    # a single-plane mesh: seam k3 is skipped and the construction is the 2D one
    km = Wannier.Model(SymmetricModel(KaneMele(; sublattice_potential = 0.1), 6; target = :A, group = :p1))
    U_km = quiet(() -> localize(km, ParallelTransport(; initial_frame = :model, tree = :flux_adapted_3d)))
    @test Wannier.isunitary(U_km)
    U_km_layered = quiet(() -> localize(km, ParallelTransport(; initial_frame = :model, tree = :flux_adapted)))
    @test torn(km, U_km) <= torn(km, U_km_layered)
    @test ml(km, U_km) < 0.76                          # leaves the Θ-saddle at 0.83
end

@testitem "coulomb_gauge: exact for one band, covariant, smooths the tree gauge" setup = [BHZ3D] begin
    using Wannier.Datasets, LinearAlgebra, Logging, Random
    quiet(f) = with_logger(NullLogger()) do
        redirect_stdout(f, devnull)
    end
    # (a) one band: the linearization is exact and one step gives div A = 0
    si = read_w90(dataset"Si2_valence_coarse/Si2")
    si1 = extract_bands(si, 1:1, 1:1)
    n = Tuple(Wannier.kgrid(si1))
    function divergence(model, U)
        A, _ = Wannier.link_generators(model, U)
        D = zeros(ComplexF64, size(A, 1), size(A, 2), n...)
        for d in 1:3, idx in CartesianIndices(n)
            jdx = CartesianIndex(ntuple(c -> c == d ? mod1(idx[d] - 1, n[d]) : idx[c], 3))
            D[:, :, idx] .+= A[:, :, idx, d] .- A[:, :, jdx, d]
        end
        return maximum(abs, D)
    end
    @test divergence(si1, si1.gauges) > 1
    U1 = quiet(() -> coulomb_gauge(si1, si1.gauges))
    @test Wannier.isunitary(U1)
    @test divergence(si1, U1) < 1.0e-10
    @test Wannier.connection_norm(si1, U1) < Wannier.connection_norm(si1, si1.gauges)
    # (c) covariance under a constant unitary rotation of the gauge
    U = quiet(() -> localize(si, ParallelTransport(; initial_frame = :model, tree = :flux_adapted_3d)))
    G = Matrix(qr(randn(MersenneTwister(3), ComplexF64, 4, 4)).Q)
    UG = similar(U)
    for ik in axes(U, 3)
        UG[:, :, ik] = U[:, :, ik] * G
    end
    CU = quiet(() -> coulomb_gauge(si, U))
    CUG = quiet(() -> coulomb_gauge(si, UG))
    @test all(CUG[:, :, ik] ≈ CU[:, :, ik] * G for ik in axes(U, 3))
    # several bands: Σ‖A‖² still decreases monotonically over the iterations
    norms = [Wannier.connection_norm(si, quiet(() -> coulomb_gauge(si, U; iterations = it))) for it in 0:2]
    @test issorted(norms; rev = true) && norms[1] > norms[end]
    # (b) 3D BHZ 8^3 from the tree gauge: Σ‖A‖² and Ω decrease, no link is left above 2 rad,
    #     and the smoothed gauge starts a low-spread descent
    ti = shifted_bhz3d()
    Ut = quiet(() -> localize(ti, ParallelTransport(; initial_frame = :model, tree = :flux_adapted_3d)))
    Uc = [Ut, quiet(() -> coulomb_gauge(ti, Ut)), quiet(() -> coulomb_gauge(ti, Ut; iterations = 2))]
    @test all(Wannier.isunitary, Uc)
    @test issorted([Wannier.connection_norm(ti, U) for U in Uc]; rev = true)
    @test issorted([spread(ti, U).Ω for U in Uc]; rev = true)
    @test Wannier.link_eigenphases(ti, Uc[end])[2] == 0
    ml(U) = spread(ti, localize(Wannier.Model(ti; gauges = U); max_iter = 300, g_tol = 1.0e-6, f_tol = 0.0, show_every = 0)).Ω   # BHZ descents converge slowly; 300 iterations reach the basin
    @test ml(Uc[2]) < 0.44
    # an unresolved input (the torn comb gauge) is reported
    U_comb = quiet(() -> localize(ti, ParallelTransport(; initial_frame = :model)))
    @test_logs (:warn, r"not resolved") match_mode = :any redirect_stdout(devnull) do
        coulomb_gauge(ti, U_comb)
    end
end

@testitem "spread gradient refuses gauges with vanishing diagonal overlaps" setup = [BHZ3D] begin
    using LinearAlgebra
    # the s-orbital projection gauge of the band-inverted BHZ model has exactly
    # vanishing diagonal overlaps at some kpoints: the spread is not differentiable
    # there, and the gradient refuses instead of producing NaN
    ti = bhz3d(; m = -2.0, N = 4)
    @test_throws DomainError Wannier._omega_grad(ti.kneighbors, ti.overlaps, ti.gauges)
    @test_throws DomainError localize(ti; max_iter = 5, show_every = 0)
    # a parallel-transport gauge of the same model has no vanishing overlaps
    U = redirect_stdout(() -> localize(ti, ParallelTransport(; initial_frame = :model)), devnull)
    @test all(isfinite, Wannier._omega_grad(ti.kneighbors, ti.overlaps, U))
end

@testitem "foster_boys_rotation: closed-form constant rotation of a transport gauge" setup = [BHZ3D] begin
    using Wannier.AnalyticModels
    using LinearAlgebra, Logging
    quiet(f) = with_logger(NullLogger()) do
        redirect_stdout(f, devnull)
    end
    rot(U, G) = (
        U2 = similar(U); for ik in axes(U, 3)
            U2[:, :, ik] = U[:, :, ik] * G
        end; U2
    )
    # exact joint diagonalization of commuting matrices
    Q = Matrix(qr(ComplexF64[1 2 3; 4 5 6im; 7im 8 9]).Q)
    As = [Hermitian(Q * Diagonal(d) * Q') for d in ([1.0, 2.0, 3.0], [-1.0, 0.5, 2.0])]
    G = Wannier.joint_diagonalize(As)
    @test all(norm(G' * a * G - Diagonal(diag(G' * a * G))) < 1.0e-10 for a in As)
    # Kane-Mele 12x12: the tree gauge is smooth but mixed; the rotation lowers the
    # spread to within 5 % of the iterative WLayout optimum
    km = Wannier.Model(SymmetricModel(KaneMele(; sublattice_potential = 0.1), 12; target = :A, group = :p1))
    U = quiet(() -> localize(km, ParallelTransport(; initial_frame = :model, tree = :flux_adapted_3d)))
    U = quiet(() -> coulomb_gauge(km, U))
    Gfb = foster_boys_rotation(km, U)
    @test Gfb' * Gfb ≈ I atol = 1.0e-12
    Ω0, Ωfb = spread(km, U).Ω, spread(km, rot(U, Gfb)).Ω
    Gw = localize(Wannier.Model(km; gauges = U), MarzariVanderbilt(), WLayout(); show_every = 0)
    Ωw = spread(km, rot(U, Gw)).Ω
    @test Ωfb <= Ω0 && Ωfb <= 1.05 * Ωw
    # BHZ 8^3 likewise
    ti = shifted_bhz3d()
    Ut = quiet(() -> coulomb_gauge(ti, localize(ti, ParallelTransport(; initial_frame = :model, tree = :flux_adapted_3d))))
    Gt = foster_boys_rotation(ti, Ut)
    @test spread(ti, rot(Ut, Gt)).Ω <= spread(ti, Ut).Ω + 1.0e-8
end

@testitem "Laplacian preconditioner: same minimum; vanishing overlaps stop the BHZ descent" setup = [BHZ3D] begin
    using LinearAlgebra, Logging
    using Wannier.Datasets
    quiet(f) = with_logger(NullLogger()) do
        redirect_stdout(f, devnull)
    end
    # the preconditioner is a screened inverse Laplacian: symmetric, positive, and
    # the identity on a constant (R = 0) gradient field
    si = read_w90(dataset"Si2_valence_coarse/Si2")
    P = Wannier.LaplacianPreconditioner(si, 10 * spread(si).Ω / Wannier.n_wannier(si))
    g = randn(ComplexF64, size(si.gauges))
    h = randn(ComplexF64, size(si.gauges))
    @test isapprox(dot(g, P, h), conj(dot(h, P, g)); atol = 1.0e-10)
    @test dot(g, P, g) > 0
    c = repeat(randn(ComplexF64, size(si.gauges, 1), size(si.gauges, 2)), 1, 1, size(si.gauges, 3))
    pc = similar(c)
    @test ldiv!(pc, P, c) ≈ c
    # same minimum with and without preconditioning
    Ω = [
        spread(si, solve(Problem(si, MarzariVanderbilt()), OptimLBFGS(; max_iter = 500, g_tol = 1.0e-8, f_tol = 0.0, precondition)).solution).Ω
            for precondition in (:none, :laplacian)
    ]
    @test isapprox(Ω[1], Ω[2]; atol = 1.0e-6)
    @test_throws ArgumentError OptimLBFGS(; precondition = :fourier)
    # the BHZ Z2 minimum on 8^3 sits on vanishing diagonal overlaps (the mesh is
    # too coarse for these Wannier functions): solve stops there and says so
    ti = shifted_bhz3d()
    U = quiet(() -> localize(ti, ParallelTransport(; initial_frame = :model, tree = :flux_adapted_3d)))
    result = @test_logs (:warn, r"diagonal overlap .* fell to") match_mode = :any solve(
        Problem(Wannier.Model(ti; gauges = U), MarzariVanderbilt()),
        OptimLBFGS(; max_iter = 300, g_tol = 1.0e-6, spread_tol = 0.0)
    )
    @test result.termination_reason === :vanishing_overlap
    @test !result.converged
    @test result.iterations < 300
end
