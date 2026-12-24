# The Fréchet spread (src/localization/frechet.jl): its centers, its gradient, its
# bound by the Stengel–Spaldin spread, its invariances and its minimization.

# One Wannier function of a scalar frame u(k) = exp[i a Σ sin k_j − i k·τ]
# on the cubic six-neighbor stencil: the ±b pairs of the three axes decouple,
# so the center of each axis is the circular mean −arg(z_b)/|b| and the Fréchet
# spread equals the Stengel–Spaldin one exactly.
@testitem "Fréchet spread of an analytic scalar frame" begin
    using LinearAlgebra
    a, N = 0.4, 8
    τ = Wannier.Vec3(0.3, -0.2, 0.45)
    kgrid = [N, N, N]
    kpts = Wannier.uniform_kpoints(kgrid)
    h = 2π / N
    bvecs = [Wannier.Vec3(s * h .* (j .== (1, 2, 3))...) for j in 1:3 for s in (-1, 1)]
    kstencil = Wannier.KSpaceStencil(Wannier.Mat3(2π * I), kgrid, bvecs, fill(1 / (2h^2), 6))
    kn = Wannier.KpointNeighbors(kstencil, kpts)
    ϕ(k) = cis(a * sum(sin, 2π .* k) - 2π * dot(k, τ))
    bfrac = Wannier.bvectors(kn; fractional = true)
    M = zeros(ComplexF64, 1, 1, 6, length(kpts))
    for ik in eachindex(kpts), ib in 1:6
        M[1, 1, ib, ik] = conj(ϕ(kpts[ik])) * ϕ(kpts[ik] + bfrac[ib])
    end
    U = ones(ComplexF64, 1, 1, length(kpts))
    ws = (; MU = similar(M), Mt = similar(M))
    Wannier.compute_MU_Mt!(ws.MU, ws.Mt, kn, M, U)
    z = Wannier._zone_average_overlaps(ws.Mt)
    start = [zero(Wannier.Vec3{Float64})]
    r_newton = Wannier._frechet_centers(kn.kstencil, z, start)
    r_fixed = Wannier._frechet_centers(kn.kstencil, z, start; center_solver = :fixed_point)
    circular = Wannier.Vec3([-angle(z[1, 2j]) / h for j in 1:3]...)
    @test r_newton[1] ≈ τ atol = 1.0e-10
    @test r_fixed[1] ≈ r_newton[1] atol = 1.0e-9
    @test r_newton[1] ≈ circular atol = 1.0e-12
    # a start a quarter period off on every axis has J = 0: the capped step
    # keeps r near the start and converges to the center up to a period N
    quarter = [τ .+ (N / 4) .* Wannier.Vec3(1, 1, 1)]
    r_quarter = Wannier._frechet_centers(kn.kstencil, z, quarter)[1]
    @test all(abs.(mod.(r_quarter .- τ .+ N / 2, N) .- N / 2) .< 1.0e-9)
    @test norm(r_quarter - quarter[1]) < N
    # half a period off along x is a saddle (a maximum along x, F = 0 exactly):
    # the solver leaves it along the negative curvature to the center
    saddle = [τ .+ Wannier.Vec3(N / 2, 0, 0)]
    r_saddle = Wannier._frechet_centers(kn.kstencil, z, saddle)[1]
    @test all(abs.(mod.(r_saddle .- τ .+ N / 2, N) .- N / 2) .< 1.0e-9)
    Ωc, _, _ = Wannier._omega_frechet_fg!(nothing, Frechet(), kn, M, U, ws.Mt, ws.MU)
    Ωss, _ = Wannier._omega_stengel_spaldin_fg!(nothing, kn, M, U, ws.Mt, ws.MU)
    @test Ωc ≈ Ωss rtol = 1.0e-13
end

@testitem "Fréchet objective constructor" begin
    @test Frechet().center_solver == :newton
    @test Frechet(; center_solver = :fixed_point).guiding_centers === nothing
    @test_throws ArgumentError Frechet(; center_solver = :mean)
    @test_throws ArgumentError Frechet(; guiding_centers = [1.0, 2.0])
end

@testitem "Fréchet spread gradient" begin
    using LinearAlgebra, NLSolversBase, Random
    using Wannier.Datasets
    model = read_w90(dataset"Si2_coarse/Si2"; chk = dataset"Si2_coarse/outputs/Si2.chk")
    Random.seed!(20261020)
    U = copy(model.gauges)
    for ik in axes(U, 3)
        U[:, :, ik] .= U[:, :, ik] * Matrix(qr(randn(ComplexF64, size(U, 2), size(U, 2))).Q)
    end
    fd_gradient(prob, U) = NLSolversBase.gradient!(
        NLSolversBase.OnceDifferentiable(x -> objective_and_gradient!(nothing, prob, x), copy(U), 0.0), U
    )
    kstencil = model.kneighbors.kstencil
    keep = [1, 2, 3, 5, 6]
    w = kstencil.bweights[keep] .* [1, 1, -0.5, 1, 2]
    half = Wannier.KSpaceStencil(kstencil.recip_lattice, kstencil.kgrid, kstencil.bvectors[keep], w)
    model_half = Wannier.Model(
        model; kneighbors = KpointNeighbors(half, kpoints(model)),
        overlaps = model.overlaps[:, :, keep, :],
    )
    for m in (model, model_half), obj in (Frechet(), Frechet(; center_solver = :fixed_point))
        # started at U, the problem's centers are those `evaluate` finds there
        prob = Wannier.Problem(Wannier.Model(m; gauges = U), obj, Wannier.ULayout())
        G = zero(U)
        Ω = objective_and_gradient!(G, prob, U)
        @test Ω ≈ evaluate(m, obj, U).Ω
        G_ref = fd_gradient(prob, U)
        @test isapprox(G, G_ref; atol = 1.0e-6 * max(1, norm(G_ref)))
    end
end

@testitem "Fréchet spread centers and bounds" begin
    using LinearAlgebra
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence/Si2_valence")
    Ω = evaluate(model, Frechet())
    Ωss = evaluate(model, StengelSpaldin())
    @test Ω isa FrechetSpread
    @test Ω.Ω ≈ sum(Ω.ω)
    @test Ω.z ≈ Ωss.z
    # the centers are stationary, and both solvers find them
    bvecs, wb = bvectors(model), model.kneighbors.kstencil.bweights
    for n in eachindex(Ω.r)
        F = sum(wb[ib] * imag(cis(bvecs[ib] ⋅ Ω.r[n]) * Ω.z[n, ib]) * bvecs[ib] for ib in eachindex(bvecs))
        @test norm(F) < 1.0e-10
    end
    @test evaluate(model, Frechet(; center_solver = :fixed_point)).r ≈ Ω.r atol = 1.0e-9
    # relabeling WF 1 by a lattice vector puts its center beyond half a period
    # of the first-order phases: the branch-searched start still finds the
    # center, moved by L·R modulo the supercell of the 6³ mesh, and Ω_c is unchanged
    R = [4, 3, -3]
    V = copy(model.gauges)
    for (ik, k) in enumerate(kpoints(model))
        V[:, 1, ik] .*= cis(-2π * dot(k, R))
    end
    L = real_lattice(model)
    @test maximum(abs(dot(b, L * R + Ω.r[1])) for b in bvecs) > π
    ΩR = evaluate(model, Frechet(), V)
    @test ΩR.Ω ≈ Ω.Ω
    x = inv(L) * (ΩR.r[1] - Ω.r[1] - L * R) ./ 6
    @test maximum(abs, x .- round.(x)) < 1.0e-8
    # a Problem carries the centers from one evaluation to the next, starting
    # from those of its starting gauge
    prob = Problem(model, Frechet(), Wannier.ULayout())
    @test prob.workspace.r ≈ Ω.r
    U = model.gauges .* reshape(cis.(0.01 .* (1:n_kpoints(model))), 1, 1, :)
    objective_and_gradient!(zero(U), prob, U)
    @test prob.workspace.r ≈ evaluate(model, Frechet(), U).r atol = 1.0e-9
    # a separate phase at every b can only do better than one center
    @test all(Ω.ω .>= Ωss.ω .- 1.0e-12)
    @test Ω.Ω - Ωss.Ω < 1.0e-2 * Ω.Ω
    # starting from the centers themselves changes nothing
    @test evaluate(model, Frechet(; guiding_centers = Ω.r)).Ω ≈ Ω.Ω

    # a rigid shift of every WF by τ moves the centers by τ
    τ = Wannier.Vec3(0.37, -0.21, 0.13)
    overlaps = copy(model.overlaps)
    for ib in eachindex(bvecs)
        overlaps[:, :, ib, :] .*= cis(-dot(bvecs[ib], τ))
    end
    Ωs = evaluate(Wannier.Model(model; overlaps), Frechet())
    @test Ωs.Ω ≈ Ω.Ω
    @test Ωs.r ≈ Ω.r .+ Ref(τ)

    rendered = sprint(show, MIME"text/plain"(), Ω)
    @test occursin("Fréchet", rendered) && !endswith(rendered, "\n")
end

@testitem "Fréchet spread minimization" begin
    using LinearAlgebra
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence/Si2_valence")
    Ω0 = evaluate(model, Frechet())
    result = solve(Problem(model, Frechet()), OptimLBFGS(; max_iter = 300, g_tol = 1.0e-7))
    @test result.converged
    Ω = evaluate(model, Frechet(), result.solution)
    @test Ω.Ω < Ω0.Ω
    @test Ω.Ω ≈ result.objective_value
    # Ω_F ≥ Ω_SS, with equality under inversion (Si2), so up to round-off
    @test Ω.Ω >= evaluate(model, StengelSpaldin(), result.solution).Ω - 1.0e-12
    mv = spread(model, localize(model))
    @test isapprox(Ω.Ω, mv.Ω; rtol = 0.05)

    out = mktemp() do path, io
        redirect_stdout(() -> localize(model, Frechet(); max_iter = 2, show_every = 1), io)
        close(io)
        read(path, String)
    end
    @test occursin("Fréchet", out)

    # no vanishing-overlap stop: from WF 1 and 2 swapped at one kpoint the
    # minimization converges to the same minimum
    @test !Wannier._stops_on_vanishing_overlap(Frechet())
    U0 = copy(model.gauges)
    U0[:, 1, 1], U0[:, 2, 1] = model.gauges[:, 2, 1], -model.gauges[:, 1, 1]
    swapped = solve(Problem(Wannier.Model(model; gauges = U0), Frechet()), OptimLBFGS(; max_iter = 500, g_tol = 1.0e-7))
    @test swapped.converged && swapped.termination_reason != :vanishing_overlap
    @test swapped.objective_value ≈ Ω.Ω rtol = 1.0e-6
end

# The center margin certifies the global minimum over the centers and flags
# every other local minimum: Newton from random points of the supercell.
@testitem "Fréchet center margin" begin
    using LinearAlgebra, Random
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence/Si2_valence")
    Ω = evaluate(model, Frechet())
    @test length(Ω.center_margin) == n_wannier(model) && all(>(0), Ω.center_margin)
    # the second-order stencil b, 2b (weights 4/3, -1/12) of the 6³ mesh and
    # the z of a localized WF: the negative 2b weights give Ω_c further local
    # minima over r̄
    ks = model.kneighbors.kstencil
    stencil = Wannier.KSpaceStencil(ks.recip_lattice, ks.kgrid, [ks.bvectors; 2 .* ks.bvectors], [4 / 3 .* ks.bweights; -1 / 12 .* ks.bweights])
    kn = KpointNeighbors(stencil, kpoints(model))
    r0 = Wannier.Vec3(0.68, -0.68, -0.68)
    z = [(norm(b) < 0.5 ? 0.97 : 0.89) * cis(-dot(b, r0)) for _ in 1:1, b in stencil.bvectors]
    supercell = real_lattice(model) * Diagonal(kn.kstencil.kgrid)
    Random.seed!(2)
    ωmin = minimum(1:200) do _
        r = try
            Wannier._frechet_centers(kn.kstencil, z, [Wannier.Vec3(supercell * rand(3))])
        catch
            return Inf
        end
        Wannier._omega_frechet_wf(kn.kstencil, z, r)[1]
    end
    wrong = Float64[]
    for _ in 1:100
        r = try
            Wannier._frechet_centers(kn.kstencil, z, [Wannier.Vec3(supercell * rand(3))])
        catch
            continue
        end
        margin = Wannier._center_margin(kn.kstencil, z, r)[1]
        Wannier._omega_frechet_wf(kn.kstencil, z, r)[1] > ωmin + 1.0e-8 && push!(wrong, margin)
    end
    @test !isempty(wrong) && all(<=(0), wrong)
    # the global minimum over r̄ is certified
    rg = Wannier._frechet_centers(kn.kstencil, z, Wannier._zone_average_centers(kn.kstencil, z))
    @test Wannier._omega_frechet_wf(kn.kstencil, z, rg)[1] ≈ ωmin && Wannier._center_margin(kn.kstencil, z, rg)[1] > 0
end
