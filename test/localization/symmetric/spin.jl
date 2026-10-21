@testitem "SpinModel of two SymmetricModels" begin
    using Wannier.AnalyticModels
    using LinearAlgebra, Random

    # two identical symmetry-constrained channels; ⟨u↑|u↓⟩ = 1 at every k
    sm_up = SymmetricModel(KaneMele(; sublattice_potential = 0.5), 6; target = :B)
    model_up = Wannier.Model(sm_up)
    sc = sm_up.constraint
    sm_dn = SymmetricModel(KaneMele(; sublattice_potential = 0.5), 6; target = :B)
    model_dn = Wannier.Model(sm_dn)
    # the ↑↓ overlaps stay on the full mesh
    nb, nk = Wannier.n_bands(sm_up), Wannier.n_kpoints_fbz(sc)
    M_updn = zeros(ComplexF64, nb, nb, nk)
    for ik in 1:nk
        M_updn[:, :, ik] .= Matrix{ComplexF64}(I, nb, nb)
    end
    spin = Wannier.SpinModel(sm_up, sm_dn, M_updn)
    @test spin isa Wannier.SpinModel{<:Wannier.SymmetricModel}
    @test Wannier.n_kpoints(spin) == Wannier.n_kpoints(sc)

    λ = 0.7
    obj = Wannier.CoupledSpins(Wannier.MarzariVanderbilt(), λ)
    layout = Wannier.default_layout(spin, obj)
    @test layout isa Wannier.ProductLayout{<:Wannier.SchurLayout, <:Wannier.SchurLayout}
    prob = Wannier.Problem(spin, obj)
    @test prob.workspace.coupling isa Wannier.SymmetricCouplingWorkspace

    # move the two channels apart so the coupling term is nonzero
    x0 = Wannier.initial_variables(spin, layout)
    rng = MersenneTwister(1234)
    x = x0 .+ 0.2 .* randn(rng, length(x0))
    Wannier.Optim.retract!(Wannier.manifold(spin, layout), x)
    G = zero(x)
    Ω = objective_and_gradient!(G, prob, x)

    # value: per-channel spreads of the reconstructed gauges plus λ Ω↑↓
    Ui_up, Ui_dn = Wannier.finalize_result(spin, layout, x)
    Uf_up, Uf_dn = Wannier.reconstruct_gauges(Ui_up, sc), Wannier.reconstruct_gauges(Ui_dn, sc)
    @test Wannier.covariance_residual(Ui_up, sc) < 1.0e-10
    Ω_up = Wannier.spread(model_up.kneighbors, model_up.overlaps, Uf_up).Ω
    Ω_dn = Wannier.spread(model_dn.kneighbors, model_dn.overlaps, Uf_dn).Ω
    Ω_updn = Wannier._omega_updn(M_updn, Uf_up, Uf_dn)
    @test Ω_updn > 1.0e-3
    @test isapprox(Ω, Ω_up + Ω_dn + λ * Ω_updn; atol = 1.0e-8)

    # the same through the full-mesh SpinModel of the two channel Models
    spin_fbz = Wannier.SpinModel(model_up, model_dn, M_updn)
    prob_fbz = Wannier.Problem(spin_fbz, obj, Wannier.ProductLayout(Wannier.ULayout(), Wannier.ULayout()))
    ws_fbz = prob_fbz.workspace
    Ω_fbz = Wannier.fg!(1.0, nothing, spin_fbz, obj, (Uf_up, Uf_dn), ws_fbz)
    @test isapprox(Ω, Ω_fbz; atol = 1.0e-8)

    # λ_spin = 0 decouples into two symmetry-constrained problems
    prob0 = Wannier.Problem(spin, Wannier.CoupledSpins(Wannier.MarzariVanderbilt(), 0.0), layout)
    Ω0 = objective_and_gradient!(nothing, prob0, x)
    @test isapprox(Ω0, Ω_up + Ω_dn; atol = 1.0e-8)

    # directional finite differences of the real Schur variables
    f = x -> objective_and_gradient!(nothing, prob, x)
    for _ in 1:3
        dx = randn(rng, length(x))
        dx ./= norm(dx)
        ε = 1.0e-5
        fd = (f(x .+ ε .* dx) - f(x .- ε .* dx)) / (2ε)
        @test isapprox(fd, dot(G, dx); rtol = 1.0e-5)
    end

    # end to end: co-optimization pulls the channels back together
    result = Wannier.solve(prob, Wannier.OptimLBFGS(; max_iter = 200, g_tol = 1.0e-8))
    Vi_up, Vi_dn = result.solution
    Vf_up, Vf_dn = Wannier.reconstruct_gauges(Vi_up, sc), Wannier.reconstruct_gauges(Vi_dn, sc)
    @test Wannier.covariance_residual(Vi_up, sc) < 1.0e-10
    @test Wannier.covariance_residual(Vi_dn, sc) < 1.0e-10
    @test Wannier._omega_updn(M_updn, Vf_up, Vf_dn) < 1.0e-6
    Ωfinal = Wannier.spread(model_up.kneighbors, model_up.overlaps, Vf_up).Ω
    @test Ωfinal <= Wannier.spread(model_up.kneighbors, model_up.overlaps, model_up.gauges).Ω + 1.0e-8

    # localize entry point with the centered objective
    r0 = Wannier.spread(model_up.kneighbors, model_up.overlaps, model_up.gauges).r
    cobj = Wannier.CoupledSpins(Wannier.ConstrainedCenters(Wannier.MarzariVanderbilt(), r0, 0.5), λ)
    cprob = Wannier.Problem(spin, cobj)
    xc = Wannier.initial_variables(spin, cprob.layout)
    Gc = zero(xc)
    Ωc = objective_and_gradient!(Gc, cprob, xc)
    @test isfinite(Ωc) && all(isfinite, Gc)
    Wi_up, _ = Wannier.localize(spin; λ_spin = λ, max_iter = 20, show_every = 0)
    @test size(Wi_up) == size(sm_up.gauges)
end
