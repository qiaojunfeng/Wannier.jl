# Synthetic lattice Dirac (3D BHZ) model (src/analytic_models/qi_hughes_zhang.jl):
# the strong Z₂ phase whose time-reversal obstruction neither the pointwise
# feasibility test nor the spread detects. The symmetry-reduced pipeline is
# generated analytically, so the identities below are machine-precision
# statements about the conventions of the builders.
@testitem "Qi-Hughes-Zhang Hamiltonian and symmetry operations" begin
    using Wannier.AnalyticModels
    using LinearAlgebra
    const AM = Wannier.AnalyticModels

    σ = (ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1])
    τy, τz, I2 = ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1], Matrix{ComplexF64}(I, 2, 2)
    qhz = QiHughesZhang()
    tb = TightBindingModel(qhz)
    @test Wannier.n_wannier(tb) == 4

    # H(k) of the header, k in [−π, π)³ = 2π × fractional
    for k in ([0.1, 0.2, 0.3], [0.5, 0.0, 0.0], [-0.25, 0.4, 0.05])
        Hk = bloch_hamiltonians(tb, [k])[:, :, 1]
        Href = sum(sin(2π * k[j]) * kron(τy, σ[j]) for j in 1:3) + (qhz.mass + sum(cos.(2π .* k))) * kron(τz, I2)
        @test norm(Hk - Href) < 1.0e-12
        E = sqrt((qhz.mass + sum(cos.(2π .* k)))^2 + sum(abs2, sin.(2π .* k)))
        @test eigvals(Hermitian(Hk)) ≈ [-E, -E, E, E]
        @test E ≥ 1
    end

    # SU(2) lifts rotate the Pauli vector by the proper part of W; closure up
    # to the double-group sign
    orders = Dict(:P1 => 1, Symbol("P-1") => 2, Symbol("Pm-3m") => 48)
    for (group, order) in orders
        pg = AM.qhz_pointgroup(group)
        @test length(pg) == order
        for (W, u) in pg
            @test u * u' ≈ I && det(u) ≈ 1
            R = det(W) * W
            for j in 1:3
                @test u * σ[j] * u' ≈ sum(R[i, j] * σ[i] for i in 1:3)
            end
        end
        for (Wa, ua) in pg, (Wb, ub) in pg
            _, uc = pg[findfirst(o -> o[1] == Wa * Wb, pg)]
            @test ua * ub ≈ uc || ua * ub ≈ -uc
        end
    end
    @test_throws ArgumentError AM.qhz_pointgroup(:P2)

    # every group × {E, Θ} is a symmetry of the Bloch Hamiltonian:
    # S(g,k) K_g[H(k)] S(g,k)† = H(gk)
    kpoints = Wannier.uniform_kpoints([4, 4, 4])
    H = bloch_hamiltonians(tb, kpoints)
    T = Matrix(Wannier._TIME_REVERSAL_SPIN)
    for group in keys(orders)
        symops = AM.qhz_symops(group)
        basis = AM.qhz_basis_symmetry(qhz, symops)
        @test n_symmetry_operations(basis) == 2 * orders[group]
        # D = (det W < 0 ? τ_z : I) ⊗ u, times τ_z for antiunitary operations
        # (the (−1)^l of time reversal on the p_{1/2} doublet)
        for (op, rep) in zip(symops, basis.orbital_reps)
            parity = (det(op.W) < 0) ⊻ op.time_reversal ? τz : I2
            u = op.time_reversal ? T * conj(Matrix(op.u)) : Matrix(op.u)
            @test rep.D ≈ kron(parity, u)
        end
        residual = maximum(Iterators.product(eachindex(kpoints), symops)) do (ik, op)
            kf = Wannier.rotate_kpoint(kpoints[ik], op)
            S = Wannier._tb_symmetry_operator(basis, op.ig, kf)
            Hk = op.time_reversal ? conj(H[:, :, ik]) : H[:, :, ik]
            norm(S * Hk * S' - bloch_hamiltonians(tb, [kf])[:, :, 1])
        end
        @test residual < 1.0e-12
    end
    # the check has teeth: with two s_{1/2} doublets (no parity on the odd
    # one), inversion is no longer a symmetry
    symops = AM.qhz_symops(Symbol("P-1"); time_reversal = false)
    wrong = WannierSymmetry(symops, [WannierIO.OrbitalRep(Matrix{ComplexF64}(I, 4, 4)) for _ in symops], AM.qhz_centers(); spinors = true)
    @test norm(
        Wannier._tb_symmetry_operator(wrong, 2, -kpoints[2]) * H[:, :, 2] * Wannier._tb_symmetry_operator(wrong, 2, -kpoints[2])' -
            bloch_hamiltonians(tb, [-kpoints[2]])[:, :, 1]
    ) > 0.1
end

@testitem "Qi-Hughes-Zhang feasibility outcomes" begin
    using Wannier.AnalyticModels

    isΓ(k) = all(isapprox.(mod.(k, 1), 0; atol = 1.0e-8))
    istrim(k) = all(isapprox.(mod.(2k, 1), 0; atol = 1.0e-8))
    verdict(sm) = [all(c.feasible for c in rows) for rows in Wannier.wannier_feasibility(sm)]

    # strong Z₂ phase, odd occupied pair at Γ, even at the seven other TRIMs
    qhz = QiHughesZhang()
    for group in (Symbol("P-1"), Symbol("Pm-3m"))
        sm = SymmetricModel(qhz, 4; target = :even, group)
        @test verdict(sm) == [!isΓ(k) for k in Wannier.kpoints(sm)]
        sm = SymmetricModel(qhz, 4; target = :odd, group)
        @test verdict(sm) == [!istrim(k) || isΓ(k) for k in Wannier.kpoints(sm)]
    end
    # time reversal alone (the default) only asks for Kramers pairs: both
    # targets pass pointwise, and the obstruction is invisible
    for target in (:even, :odd)
        sm = SymmetricModel(qhz, 4; target)
        @test n_symmetry_operations(sm) == 2
        @test Wannier.n_kpoints(sm) == 36
        @test all(verdict(sm))
    end
    @test_throws ArgumentError SymmetricModel(qhz, 4; target = :A)

    # trivial phase (mass = −4): the even pair matches at every TRIM
    trivial = QiHughesZhang(; mass = -4.0)
    @test all(verdict(SymmetricModel(trivial, 4; target = :even, group = Symbol("Pm-3m"))))
    @test !any(verdict(SymmetricModel(trivial, 4; target = :odd, group = Symbol("P-1")))[[isΓ(k) for k in Wannier.kpoints(SymmetricModel(trivial, 4; target = :odd, group = Symbol("P-1")))]])
end

# The Kramers-paired spread of the strong Z₂ phase converges with the mesh,
# where that of the Kane–Mele layer grows without bound: the Kramers-paired
# frame is singular at Γ alone, a finite H¹ cost in three dimensions.
@testitem "Qi-Hughes-Zhang Kramers-paired spread converges" begin
    using Wannier.AnalyticModels

    qhz = QiHughesZhang()
    function spreads(sm)
        @test all(c.feasible for k in Wannier.wannier_feasibility(sm) for c in k)
        Ω_start = Wannier.spread(sm, Wannier._initial_U_ibz(sm)).Ω
        U_ibz = Wannier.localize(sm, Wannier.MarzariVanderbilt(), Wannier.SchurLayout(sm); max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)
        @test Wannier.covariance_residual(U_ibz, sm.constraint) < 1.0e-10
        Ω_sawf = Wannier.spread(sm, U_ibz).Ω
        return (; Ω_start, Ω_sawf)
    end
    sm12 = SymmetricModel(qhz, 12)
    Ω4, Ω8, Ω12 = spreads(SymmetricModel(qhz, 4)), spreads(SymmetricModel(qhz, 8)), spreads(sm12)

    # the start is the Löwdin projection of the even pair, completed at Γ:
    # the exactly Kramers-paired frame of finite second moment, whose discrete
    # spread on the 8³ and 12³ meshes is 0.522387 and 0.534464 a²
    @test isapprox(Ω8.Ω_start, 0.522387; atol = 2.0e-6)
    @test isapprox(Ω12.Ω_start, 0.534464; atol = 2.0e-6)
    # the Kramers-paired minimum converges (reference 0.482, 0.506, 0.519,
    # 0.527 for N = 8, 12, 16, 20)
    @test Ω12.Ω_sawf - Ω8.Ω_sawf < 0.6 * (Ω8.Ω_sawf - Ω4.Ω_sawf)
    @test Ω12.Ω_sawf < 0.52

    # On 8³ the unconstrained descent stops on a vanishing diagonal overlap.
    # On 12³ require gradient convergence to the Θ-broken reference in
    # the QiHughesZhang docstring, quoted to three decimal places.
    model = Wannier.Model(sm12)
    U0 = localize(model, ParallelTransport())
    prob = Problem(Wannier.Model(model; gauges = U0), MarzariVanderbilt())
    result = solve(prob, OptimLBFGS(; spread_tol = 0.0, g_tol = 1.0e-6))
    @test result.termination_reason === :gradient_tolerance
    @test symmetry_residual(result.solution, sm12.constraint).reconstruction > 1
    Ω_mlwf = spread(model, result.solution).Ω
    @test isapprox(Ω_mlwf, 0.466; atol = 5.0e-4)
    @test Ω_mlwf < Ω12.Ω_sawf
end
