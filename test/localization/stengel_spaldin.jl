# The Stengel–Spaldin spread (src/localization/stengel_spaldin.jl): its
# gradient, its invariances, its agreement with the Marzari–Vanderbilt spread
# and its minimization.

@testitem "Stengel-Spaldin spread gradient" begin
    using LinearAlgebra, NLSolversBase, Random
    using Wannier.Datasets
    model = read_w90(dataset"Si2_coarse/Si2"; chk = dataset"Si2_coarse/outputs/Si2.chk")
    # a generic gauge: the MLWF gauge rotated at random at every kpoint
    Random.seed!(20261020)
    U = copy(model.gauges)
    for ik in axes(U, 3)
        U[:, :, ik] .= U[:, :, ik] * Matrix(qr(randn(ComplexF64, size(U, 2), size(U, 2))).Q)
    end
    fd_gradient(prob, U) = NLSolversBase.gradient!(
        NLSolversBase.OnceDifferentiable(x -> objective_and_gradient!(nothing, prob, x), copy(U), 0.0), U
    )
    # a stencil that is not closed under b → -b and has a negative weight:
    # the gradient assembles both endpoints of every link
    kstencil = model.kneighbors.kstencil
    keep = [1, 2, 3, 5, 6]
    w = kstencil.bweights[keep] .* [1, 1, -0.5, 1, 2]
    half = Wannier.KSpaceStencil(kstencil.recip_lattice, kstencil.kgrid, kstencil.bvectors[keep], w)
    model_half = Wannier.Model(
        model; kneighbors = KpointNeighbors(half, kpoints(model)),
        overlaps = model.overlaps[:, :, keep, :],
    )
    for m in (model, model_half)
        prob = Wannier.Problem(m, StengelSpaldin(), Wannier.ULayout())
        G = zero(U)
        Ω = objective_and_gradient!(G, prob, U)
        @test Ω ≈ evaluate(m, StengelSpaldin(), U).Ω
        G_ref = fd_gradient(prob, U)
        @test isapprox(G, G_ref; atol = 1.0e-6 * max(1, norm(G_ref)))
    end
end

@testitem "Stengel-Spaldin spread invariances" begin
    using LinearAlgebra
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence/Si2_valence")
    Ω = evaluate(model, StengelSpaldin())
    @test Ω isa StengelSpaldinSpread
    @test Ω.Ω ≈ sum(Ω.ω)
    @test all(Ω.ω .> 0)
    # z(n, -b) = conj z(n, b)
    bvecs = bvectors(model)
    for ib in eachindex(bvecs)
        jb = findfirst(b -> isapprox(b, -bvecs[ib]; atol = 1.0e-8), bvecs)
        @test Ω.z[:, jb] ≈ conj.(Ω.z[:, ib])
    end

    # a rigid shift of every WF by τ, M(k, b) → e^{-ib·τ} M(k, b), leaves the
    # spread unchanged and moves every center by τ
    τ = Wannier.Vec3(0.37, -0.21, 0.13)
    overlaps = copy(model.overlaps)
    for ib in eachindex(bvecs)
        overlaps[:, :, ib, :] .*= cis(-dot(bvecs[ib], τ))
    end
    Ωs = evaluate(Wannier.Model(model; overlaps), StengelSpaldin())
    @test Ωs.Ω ≈ Ω.Ω
    @test Ωs.r ≈ Ω.r .+ Ref(τ)

    # relabeling WF 1 by a lattice vector moves its center by that vector
    R = [1, 0, 0]
    V = copy(model.gauges)
    for (ik, k) in enumerate(kpoints(model))
        V[:, 1, ik] .*= cis(-2π * dot(k, R))
    end
    Ωr = evaluate(model, StengelSpaldin(), V)
    @test Ωr.Ω ≈ Ω.Ω
    @test Ωr.r[1] ≈ Ω.r[1] + real_lattice(model) * R
    @test Ωr.r[2:end] ≈ Ω.r[2:end]

    rendered = sprint(show, MIME"text/plain"(), Ω)
    @test occursin("Stengel-Spaldin", rendered) && !endswith(rendered, "\n")
end

@testitem "Stengel-Spaldin spread minimization" begin
    using LinearAlgebra
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence/Si2_valence")
    Ω0 = evaluate(model, StengelSpaldin())
    result = solve(Problem(model, StengelSpaldin()), OptimLBFGS(; max_iter = 300, g_tol = 1.0e-7))
    @test result.converged
    U = result.solution
    @test all(norm(U[:, :, ik]' * U[:, :, ik] - I) < 1.0e-10 for ik in axes(U, 3))
    Ω = evaluate(model, StengelSpaldin(), U)
    @test Ω.Ω < Ω0.Ω
    @test Ω.Ω ≈ result.objective_value
    # on the 6³ mesh the minimum is close to the Marzari-Vanderbilt one, and
    # the gauge-invariant part bounds both from below
    mv = spread(model, localize(model))
    @test isapprox(Ω.Ω, mv.Ω; rtol = 0.05)
    @test Ω.Ω > spread(model, U).ΩI
    @test maximum(norm, sort(Ω.r) .- sort(mv.r)) < 0.05

    out = mktemp() do path, io
        redirect_stdout(() -> localize(model, StengelSpaldin(); max_iter = 2, show_every = 1), io)
        close(io)
        read(path, String)
    end
    @test occursin("Stengel-Spaldin", out)
end

# The spread has no logarithm of an overlap, so the solver does not stop on a
# vanishing diagonal overlap: from a gauge with WF 1 and 2 swapped at one
# kpoint, whose diagonal overlaps there are off-diagonal ones, it converges.
@testitem "Stengel-Spaldin spread through a vanishing overlap" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence/Si2_valence")
    @test Wannier._stops_on_vanishing_overlap(MarzariVanderbilt())
    @test !Wannier._stops_on_vanishing_overlap(StengelSpaldin())
    U0 = copy(model.gauges)
    U0[:, 1, 1], U0[:, 2, 1] = model.gauges[:, 2, 1], -model.gauges[:, 1, 1]
    ws = Wannier.FullMeshWorkspace(model)
    Wannier.compute_MU_Mt!(ws, model.kneighbors, model.overlaps, U0)
    @test Wannier._smallest_diagonal_overlap(ws) < 1.0e-2
    m = Wannier.Model(model; gauges = U0)
    result = solve(Problem(m, StengelSpaldin()), OptimLBFGS(; max_iter = 500, g_tol = 1.0e-7))
    @test result.converged && result.termination_reason != :vanishing_overlap
    @test result.objective_value ≈ evaluate(model, StengelSpaldin(), localize(model, StengelSpaldin())).Ω rtol = 1.0e-6
end

# On a stencil with the multiples b and 2b (weights 4/3 and -1/12 of the
# first-order ones) the phase of z(2b) wraps already where |b·r| > π/2: the
# centers unwrap it against 2 arg z(b), so a center a few Å from the origin
# is recovered exactly.
@testitem "Stengel-Spaldin centers on a stencil with multiples" begin
    using LinearAlgebra
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence/Si2_valence")
    ks = model.kneighbors.kstencil
    bvecs = [ks.bvectors; 2 .* ks.bvectors]
    stencil = Wannier.KSpaceStencil(ks.recip_lattice, ks.kgrid, bvecs, [4 / 3 .* ks.bweights; -1 / 12 .* ks.bweights])
    kn = KpointNeighbors(stencil, kpoints(model))
    r = [Wannier.Vec3(5.0, -4.0, 3.0), Wannier.Vec3(0.3, 0.2, -0.1)]
    @test maximum(abs(dot(b, r[1])) for b in bvecs) > π
    z = [0.9 * cis(-dot(b, rn)) for rn in r, b in bvecs]
    @test Wannier._zone_average_centers(kn.kstencil, z) ≈ r
    # relabeling WF 1 by a lattice vector puts it beyond half a period of the
    # first-order phases, which then wrap independently per b: the
    # consistent branches still give its center, moved by L·R modulo the
    # supercell of the 6³ mesh
    R = [4, 3, -3]
    V = copy(model.gauges)
    for (ik, k) in enumerate(kpoints(model))
        V[:, 1, ik] .*= cis(-2π * dot(k, R))
    end
    L = real_lattice(model)
    Ω, ΩR = evaluate(model, StengelSpaldin()), evaluate(model, StengelSpaldin(), V)
    @test maximum(abs(dot(b, L * R + Ω.r[1])) for b in ks.bvectors) > π
    @test ΩR.Ω ≈ Ω.Ω
    x = inv(L) * (ΩR.r[1] - Ω.r[1] - L * R) ./ 6
    @test maximum(abs, x .- round.(x)) < 1.0e-8
    @test ΩR.r[2:end] ≈ Ω.r[2:end]
end

# The branch search on a low-symmetry first-order stencil with several loops
# (monoclinically strained Si, 6×8×10): synthetic overlaps z = |z| e^{-ib·r}
# of centers anywhere in the supercell give back r modulo the supercell.
@testitem "consistent phases on a stencil with several loops" begin
    using LinearAlgebra, Random
    fcc = 5.43053 / 2 * [0 1 1; 1 0 1; 1 1 0]
    lattice = (I + [0 0 0.06; 0 -0.02 0; 0.06 0 0]) * fcc
    kgrid = [6, 8, 10]
    ks = kspace_stencil(Wannier.Mat3(reciprocal_lattice(Wannier.Mat3(lattice))), kgrid, Wannier.uniform_kpoints(kgrid))
    @test minimum(ks.bweights) < 0
    kn = KpointNeighbors(ks, Wannier.uniform_kpoints(kgrid))
    supercell = lattice * Diagonal(kgrid)
    Random.seed!(3)
    r = [Wannier.Vec3(supercell * rand(3)) for _ in 1:20]
    z = [0.9 * cis(-dot(b, rn)) for rn in r, b in ks.bvectors]
    bs = Wannier._branch_structure(ks)
    B = reduce(hcat, ks.bvectors[bs.reps])
    @test size(bs.loops) == (length(bs.reps), length(bs.reps) - 3)
    @test maximum(abs, B * bs.loops) < 1.0e-10 && rank(bs.loops) == length(bs.reps) - 3
    rc = Wannier._zone_average_centers(kn.kstencil, z)
    for (a, b) in zip(rc, r)
        x = supercell \ (a - b)
        @test maximum(abs, x .- round.(x)) < 1.0e-8
    end
end

@testitem "link sources invert k → k + b" begin
    using Wannier.Datasets
    kneighbors = read_w90(dataset"Si2_valence/Si2_valence").kneighbors
    kpb_k = kneighbors.kpb_k
    source = Wannier._link_sources(kneighbors)
    @test all(source[ib, kpb_k[ib, ik]] == ik for ib in axes(kpb_k, 1), ik in axes(kpb_k, 2))
    # a table that is not a permutation of the kpoints is refused
    broken = deepcopy(kneighbors)
    broken.kpb_k[1, 2] = broken.kpb_k[1, 1]
    @test_throws ArgumentError Wannier._link_sources(broken)
end
