@testmodule BHZ3D begin
    # 3D BHZ (Wilson-Dirac) four-band model on a cubic lattice,
    # H(k) = (m + t Σ cos k_i) Γ0 + A Σ sin k_i Γ_i, Γ0 = τz ⊗ 1, Γ_i = τx ⊗ σ_i:
    # strong Z2 topological insulator for 1 < |m/t| < 3, trivial for |m/t| > 3.
    using Wannier, LinearAlgebra
    export bhz3d
    function bhz3d(; m = -2.0, t = 1.0, A = 1.0, N = 8)
        V3 = Wannier.Vec3
        σ = (ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1])
        Γ0 = kron(ComplexF64[1 0; 0 -1], Matrix{ComplexF64}(I, 2, 2))
        Γ = [kron(ComplexF64[0 1; 1 0], s) for s in σ]
        hop = Dict{V3{Int}, Matrix{ComplexF64}}(V3(0, 0, 0) => m * Γ0)
        for i in 1:3
            e = V3{Int}(ntuple(j -> j == i ? 1 : 0, 3))
            hop[e] = (t / 2) * Γ0 + (A / (2im)) * Γ[i]
            hop[-e] = (t / 2) * Γ0 - (A / (2im)) * Γ[i]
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
    Ω_pt = spread(model, localize(Wannier.Model(model, model.kstencil, model.overlaps, U); g_tol = 1.0e-8, f_tol = 0.0)).Ω
    Ω_proj = spread(model, localize(model; g_tol = 1.0e-8, f_tol = 0.0)).Ω
    @test isapprox(Ω_pt, Ω_proj; atol = 1.0e-5)
end

@testitem "localize(ParallelTransport()) matches parallel_transport" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence_coarse/Si2")
    U1 = localize(ParallelTransport(), model)
    U2, _ = parallel_transport(model)
    @test U1 ≈ U2
    # the fallback pole choice is seeded, so repeated runs agree exactly
    @test localize(ParallelTransport(), model) == U1
end

@testitem "parallel_transport neg coord" begin
    using Wannier.Datasets
    # Test PTG with a kgrid that have negative coordinates, i.e., -0.25 instead of 0.75
    # Before commit a1b05ae, the `parallel_transport` function will fail with at `index_bvector`.
    model = read_w90(dataset"GaAs_coarse/GaAs")
    # only 4 valence bands as an isolated manifold
    model = Wannier.truncate(model, 1:4, 1:4)
    U, _ = parallel_transport(model)
    @test Wannier.isunitary(U)
    ϵ0, ϵ1 = Wannier.compute_error(model, U)
    @test isapprox(ϵ0, 0.20036010968611806; atol = 1.0e-5)
    @test ϵ1 < 1.1ϵ0
end

@testitem "parallel_transport: 3D Z2 insulator needs the face 2-homotopy" setup = [BHZ3D] begin
    using Logging
    ml(model, U) = spread(model, localize(Wannier.Model(model, model.kstencil, model.overlaps, U); max_iter = 3000, g_tol = 1.0e-8, f_tol = 0.0)).Ω
    # strong TI: the symmetric s-orbital projection is a stationary point on the
    # time-reversal-symmetric manifold, the localization cannot leave it
    ti = bhz3d(; m = -2.0)
    Ω_proj = ml(ti, ti.gauges)
    @test isapprox(Ω_proj, spread(ti).Ω; atol = 1.0e-3)
    # parallel transport breaks time reversal and reaches the lower TR-broken minimum
    U = with_logger(NullLogger()) do
        redirect_stdout(devnull) do
            localize(ParallelTransport(; use_U = true), ti)
        end
    end
    @test Wannier.isunitary(U)
    Ω_pt = ml(ti, U)
    @test Ω_pt < 0.44 < Ω_proj
    # the pointwise-logarithm face contraction is not a homotopy here and strands the localization
    U_log = with_logger(NullLogger()) do
        redirect_stdout(devnull) do
            localize(ParallelTransport(; use_U = true, log_interp = true), ti)
        end
    end
    @test ml(ti, U_log) > 1.0
    # trivial phase: both contractions give the same continuous gauge and the atomic-limit MLWF
    triv = bhz3d(; m = -4.0)
    for pt in (ParallelTransport(; use_U = true), ParallelTransport(; use_U = true, log_interp = true))
        Ut = with_logger(NullLogger()) do
            redirect_stdout(devnull) do
                localize(pt, triv)
            end
        end
        @test isapprox(ml(triv, Ut), ml(triv, triv.gauges); atol = 1.0e-6)
    end
end

@testitem "plaquette_flux: gauge invariant, small for Si, large for the 3D BHZ insulator" setup = [BHZ3D] begin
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
    km, = kane_mele_symmetric_model(6; λ_v = 0.1, target = :A, group = :p1)
    Φkm = plaquette_flux(km)
    @test all(iszero, Φkm[:, :, :, 1:2]) && 0.5 < maximum(Φkm[:, :, :, 3]) < 1
    # the warning fires when a plaquette exceeds 1 rad
    coarse = Wannier.Model(TightBindingModel(KaneMeleModel(; λ_v = 0.1)), [3, 3, 1]; bands = 1:2, projections = 3:4)
    if maximum(plaquette_flux(coarse)) > 1
        @test_logs (:warn, r"Berry flux") match_mode = :any redirect_stdout(devnull) do
            parallel_transport(coarse)
        end
    end
end

@testitem "parallel_transport: flux-adapted tree removes tears of the comb" setup = [BHZ3D] begin
    using LinearAlgebra, Logging
    # bonds whose rotation has an eigenphase above 2 rad
    function torn(model, U)
        n = Wannier.kgrid(model); _, xyz_k = Wannier.get_kpoint_mappings(Wannier.kpoints(model), n)
        c = 0
        for idx in CartesianIndices((n[1], n[2], n[3])), d in 1:3
            n[d] > 1 || continue
            i = collect(Tuple(idx)); j = copy(i); j[d] = mod1(i[d] + 1, n[d])
            dk = [e == d ? 1 / n[d] : 0.0 for e in 1:3]
            O = Wannier.overlap_obstruction(U, model.overlaps, model.kstencil, xyz_k[i...], xyz_k[j...], dk)
            c += maximum(abs, angle.(eigvals(O))) > 2
        end
        return c
    end
    quiet(f) = with_logger(NullLogger()) do
        redirect_stdout(f, devnull)
    end
    ti = bhz3d(; m = -2.0)   # 8^3 strong TI, plaquette flux 0.32 rad
    U_comb = quiet(() -> localize(ParallelTransport(; use_U = true), ti))
    U_tree = quiet(() -> localize(ParallelTransport(; use_U = true, tree = :flux_adapted), ti))
    @test Wannier.isunitary(U_tree)
    @test torn(ti, U_tree) < torn(ti, U_comb) / 2        # 10 against 36 bonds of 1536
    ml(U) = spread(ti, localize(Wannier.Model(ti, ti.kstencil, ti.overlaps, U); max_iter = 3000, g_tol = 1.0e-8, f_tol = 0.0)).Ω
    @test ml(U_tree) < 0.44                               # the TR-broken minimum, as from the comb
    # the tree reduces to a 2D construction on a single-plane mesh and stays unitary
    km, = kane_mele_symmetric_model(4; λ_v = 0.1, target = :A, group = :p1)
    U_km = quiet(() -> localize(ParallelTransport(; use_U = true, tree = :flux_adapted), km))
    @test Wannier.isunitary(U_km)
    @test_throws ArgumentError parallel_transport(km; tree = :spiral)
end

@testitem "parallel_transport: transport start leaves the symmetric saddle on a Z2 mesh" begin
    using LinearAlgebra, Logging
    # Kane-Mele Z2 phase, time reversal the only constraint: the projection start is
    # Θ-symmetric and localization stays on the symmetric saddle; the transport gauge
    # reaches the Θ-broken minimum. (Random starts land far above, 1.3-1.5 for two
    # seeds, but that comparison depends on the RNG stream and the basin reached and
    # is documented in the coarse-mesh notes rather than asserted here.)
    km, = kane_mele_symmetric_model(6; λ_v = 0.1, target = :A, group = :p1)
    ml(U) = spread(km, localize(Wannier.Model(km, km.kstencil, km.overlaps, U); max_iter = 2000, g_tol = 1.0e-6, f_tol = 0.0)).Ω
    U_pt = with_logger(NullLogger()) do
        redirect_stdout(() -> localize(ParallelTransport(; use_U = true), km), devnull)
    end
    @test ml(U_pt) < 0.76 < ml(km.gauges) < 0.9        # 0.745 against the saddle at 0.830
end

@testitem "parallel_transport: 3D flux-adapted tree with three seam 2-homotopies" setup = [BHZ3D] begin
    using LinearAlgebra, Logging
    torn(model, U) = Wannier.bond_eigenphases(model, U)[2]
    quiet(f) = with_logger(NullLogger()) do
        redirect_stdout(f, devnull)
    end
    ml(model, U) = spread(model, localize(Wannier.Model(model, model.kstencil, model.overlaps, U); max_iter = 3000, g_tol = 1.0e-8, f_tol = 0.0)).Ω
    ti = bhz3d(; m = -2.0)   # 8^3 strong TI
    U_layered = quiet(() -> localize(ParallelTransport(; use_U = true, tree = :flux_adapted), ti))
    U_3d = quiet(() -> localize(ParallelTransport(; use_U = true, tree = :flux_adapted_3d), ti))
    @test Wannier.isunitary(U_3d)
    @test torn(ti, U_3d) <= torn(ti, U_layered)       # 0 against 10 bonds of 1536
    @test ml(ti, U_3d) < 0.44                          # the TR-broken minimum
    # the cube tree is a different gauge from the layered one, not a relabelling
    @test !(U_3d ≈ U_layered)
    # a coarse mesh: the comb start strands the localization at 1.08, the cube tree does not
    ti4 = bhz3d(; m = -2.0, N = 4)
    U4 = quiet(() -> localize(ParallelTransport(; use_U = true, tree = :flux_adapted_3d), ti4))
    @test Wannier.isunitary(U4)
    @test ml(ti4, U4) < 0.44
    # trivial phase: same atomic-limit MLWF as from the comb and the projection
    triv = bhz3d(; m = -4.0)
    Ut = quiet(() -> localize(ParallelTransport(; use_U = true, tree = :flux_adapted_3d), triv))
    @test isapprox(ml(triv, Ut), ml(triv, triv.gauges); atol = 1.0e-6)
    # a single-plane mesh: seam k3 is skipped and the construction is the 2D one
    km, = kane_mele_symmetric_model(6; λ_v = 0.1, target = :A, group = :p1)
    U_km = quiet(() -> localize(ParallelTransport(; use_U = true, tree = :flux_adapted_3d), km))
    @test Wannier.isunitary(U_km)
    U_km_layered = quiet(() -> localize(ParallelTransport(; use_U = true, tree = :flux_adapted), km))
    @test torn(km, U_km) <= torn(km, U_km_layered)
    @test ml(km, U_km) < 0.76                          # leaves the Θ-saddle at 0.83
end
