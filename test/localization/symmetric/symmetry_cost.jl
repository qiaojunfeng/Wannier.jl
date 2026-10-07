@testitem "symmetry_cost" begin
    using WannierIO, LinearAlgebra, Random
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G)
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    clean_littlegroup_reps!(isym.littlegroup_reps, Ei)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, BlochSymmetry(isym), WannierSymmetry(isym, centers))
    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    win = read_win(dataset"Si2_hse/Si2.win")
    Ef = Wannier.reconstruct_eigenvalues(Ei, sc)
    frozen = first(Wannier.disentanglement_states(Ef; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    model = Wannier.Model(
        Crystal(win["unit_cell_cart"], win["atoms_frac"]),
        kneighbors, Wannier.reconstruct_overlaps(mmn_i.M, sc),
        Wannier.reconstruct_gauges(Wannier.project_covariant(Ai, sc), sc), Ef, frozen,
    )
    sm = Wannier.SymmetricModel(model, sc)
    layout = Wannier.SymmetricXYLayout()
    U0 = Wannier.finalize_result(sm, layout, Wannier.initial_variables(sm, layout))

    # the symmetric split is the orthogonal projector onto the expansions of
    # covariant tangent vectors, so it fixes them
    rng = MersenneTwister(7)
    X = Wannier.project_covariant(randn(rng, ComplexF64, size(U0)), sc)
    for iki in 1:Wannier.n_kpoints(sc)
        view(X, :, :, iki) .= Wannier._admissible_tangent(
            view(U0, :, :, iki), view(X, :, :, iki), view(sm.frozen_states, :, iki), view(sm.included_states, :, iki)
        )
    end
    EX = Wannier.reconstruct_gauges(X, sc)
    @test norm(Wannier._symmetric_part(EX, U0, sc, sm.frozen_states, sm.included_states) - EX) < 1.0e-8 * norm(EX)

    # the free manifold excludes the bands of cut multiplets, which Si2_hse has
    full = Wannier.Model(sm)
    U = Wannier.reconstruct_gauges(U0, sc)
    nk = size(U, 3)
    covariant_ibz = reduce(hcat, sc.projector.covariant_bands)
    @test !all(covariant_ibz)
    included_ibz = sm.included_states .& covariant_ibz
    included = included_ibz[:, [first(p) for p in sc.kpoint_stars.fbz2ibz]]
    G = Wannier.omega_grad(full.kneighbors, full.overlaps, U)
    g = similar(G)
    for ik in 1:nk
        view(g, :, :, ik) .= nk .* Wannier._admissible_tangent(
            view(U, :, :, ik), view(G, :, :, ik), view(full.frozen_states, :, ik), view(included, :, ik)
        )
    end
    allowed = Wannier._symmetric_part(g, U0, sc, sm.frozen_states, included_ibz)
    breaking = g - allowed
    rms(A) = sqrt(sum(abs2, A) / nk)
    # orthogonal up to the representation noise of the projector
    @test abs(real(sum(conj.(allowed) .* breaking))) / nk < 1.0e-4 * rms(allowed) * rms(breaking)

    # the directional derivative along the allowed direction is −residual:
    # checks the frozen-aware tangent projection, the metric, and the
    # retraction to first order. (The symmetry-breaking direction is checked
    # on the analytic Kane-Mele model below: the loosely converged empty bands of the
    # Si2_hse scf leave its reconstructed overlaps Hermitian only to ~4e-3,
    # which limits a derivative check of the small symmetry-breaking force.)
    xy = Wannier._xy_structure(full.frozen_states, Wannier.n_wannier(full), included)
    Ω(V) = Wannier.spread(full, Wannier._xy_retract(V, full.frozen_states, xy)).Ω
    @test Wannier._xy_retract(U, full.frozen_states, xy) ≈ U
    d = allowed ./ rms(allowed)
    ε = 1.0e-5
    @test isapprox((Ω(U .+ ε .* d) - Ω(U .- ε .* d)) / (2ε), rms(allowed); rtol = 1.0e-4)

    r0 = symmetry_cost(sm, U0)
    @test r0.force ≈ rms(breaking)
    @test r0.residual ≈ rms(allowed)
    @test r0.Ω ≈ Wannier.spread(full, U).Ω
    @test occursin("symmetry-breaking force", sprint(show, MIME"text/plain"(), r0))
end

@testitem "symmetry_cost on Kane-Mele" begin
    using Wannier.AnalyticModels
    # Θ-only constraint on a Kramers pair: D̃(Θ) only swaps the two partners,
    # so the spread is invariant under the symmetry action on the free gauge
    # manifold, and by symmetric criticality its gradient at a covariant gauge
    # is itself covariant. The symmetry-breaking force then vanishes
    # identically, in the trivial phase and also in the Z2 phase, where lifting
    # Θ lowers the spread (tqc_table: 1.0495 constrained, 0.6259 free at
    # N = 12) only through a finite step into another basin.
    using LinearAlgebra
    for (λ_v, target) in ((0.5, :B), (0.1, :A))
        sm = SymmetricModel(KaneMele(; sublattice_potential = λ_v), 12; target, group = :p1)
        model = Wannier.Model(sm)
        sc = sm.constraint
        U0 = Wannier.finalize_result(sm, SymmetricXYLayout(), Wannier.initial_variables(sm, SymmetricXYLayout()))
        U_ibz = localize(sm; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)
        for (U, converged) in ((U0, false), (U_ibz, true))
            r = symmetry_cost(sm, U)
            @test r.Ω ≈ spread(model, reconstruct_gauges(U, sc)).Ω
            @test r.force < 1.0e-10
            @test r.gain == 0
            converged ? (@test r.residual < 1.0e-3) : (@test r.residual > 0.1)
        end
    end
end
