@testitem "spread" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_coarse/Si2"; chk = dataset"Si2_coarse/outputs/Si2.chk")
    wout = read_wout(dataset"Si2_coarse/outputs/Si2.wout")

    Ω = spread(model)

    @test Ω.Ω ≈ wout["Ωtotal"]
    @test Ω.ΩI ≈ wout["ΩI"]
    @test Ω.ΩOD ≈ wout["ΩOD"]
    @test Ω.ΩD ≈ wout["ΩD"]
    @test Ω.Ωtilde ≈ wout["ΩD"] + wout["ΩOD"]

    @test isapprox(Ω.ω, wout["spreads"]; atol = 1.0e-8)
    @test all(isapprox.(Ω.r, wout["centers"]; atol = 1.0e-6))

    # printed with the lattice display's 8 decimals, not truncated to 5
    rendered = sprint(show, MIME"text/plain"(), Ω)
    @test occursin("Ω   = " * CrystalBase._fmt(Ω.Ω), rendered)
    @test occursin(CrystalBase._fmt(Ω.ω[1]), rendered)
    @test !endswith(rendered, "\n")
end

@testitem "spread gradient" begin
    using NLSolversBase
    using Wannier.Datasets
    model = read_w90(dataset"Si2_coarse/Si2"; chk = dataset"Si2_coarse/outputs/Si2.chk")
    prob = Wannier.Problem(model, Wannier.MarzariVanderbilt(), Wannier.ULayout())

    U = copy(model.gauges)
    G = zero(U)
    objective_and_gradient!(G, prob, U)

    # Use finite difference as reference
    Uinit = deepcopy(U)
    d = NLSolversBase.OnceDifferentiable(
        x -> objective_and_gradient!(nothing, prob, x), Uinit, real(zero(eltype(Uinit)))
    )
    G_ref = NLSolversBase.gradient!(d, U)

    @test isapprox(G, G_ref; atol = 1.0e-7)
end

@testitem "center" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_coarse/Si2"; chk = dataset"Si2_coarse/outputs/Si2.chk")
    wout = read_wout(dataset"Si2_coarse/outputs/Si2.wout")

    r = center(model)
    @test all(isapprox.(r, wout["centers"]; atol = 1.0e-6))

    r_frac = center(model; fractional = true)
    @test all(isapprox.(Ref(real_lattice(model)) .* r_frac, r; atol = 1.0e-10))
    @test center(model, model.gauges; fractional = true) ≈ r_frac
end

@testitem "imaglog_guided" begin
    using LinearAlgebra
    # principal branch at zero guide
    for z in (1.0 + 0.5im, -1.0 + 1.0e-3im, cis(3.0))
        @test Wannier.imaglog_guided(z, 0.0) == Wannier.imaglog(z)
    end
    # picks the branch closest to -θ: continuous across the cut
    z = cis(3.14)   # imaglog ≈ +3.14
    @test Wannier.imaglog_guided(z, 3.15) ≈ 3.14 - 2π atol = 1.0e-12
    @test Wannier.imaglog_guided(z, -3.15) ≈ 3.14 atol = 1.0e-12
    # guided value differs from principal by an exact multiple of 2π
    for θ in (-7.0, 2.0, 9.9)
        d = Wannier.imaglog_guided(z, θ) - Wannier.imaglog(z)
        @test isapprox(rem(d, 2π, RoundNearest), 0; atol = 1.0e-12)
    end
end

@testitem "spread and gradient do not depend on the thread count" begin
    using Serialization
    # the same evaluations in this process and in a child with another thread
    # count must agree bitwise (`_foreach_chunk` and its per-kpoint partials)
    code = raw"""
    using Wannier, Wannier.Datasets, Random
    function threading_results()
        results = Dict{String, Any}()
        valence = read_w90(dataset"Si2_valence/Si2_valence")
        entangled = read_w90(dataset"Si2_coarse/Si2")
        spin = Wannier.SpinModel(
            read_w90(dataset"Fe_collinear_coarse/Fe_up"), read_w90(dataset"Fe_collinear_coarse/Fe_dn"),
            read_amn(dataset"Fe_collinear_coarse/Fe_updn.mud").A,
        )
        sm = read_w90_ibz(dataset"Si2_hse/Si2")
        MV = Wannier.MarzariVanderbilt()
        cases = (
            ("isolated", valence, MV, Wannier.ULayout(), nothing),
            ("entangled", entangled, MV, Wannier.XYLayout(), nothing),
            ("rotation", valence, MV, Wannier.WLayout(), nothing),
            ("quartic", entangled, Wannier.Quartic(), Wannier.XYLayout(), nothing),
            ("stengel_spaldin", entangled, Wannier.StengelSpaldin(), Wannier.XYLayout(), nothing),
            ("frechet", valence, Wannier.Frechet(), Wannier.ULayout(), nothing),
            ("coupled_spins", spin, Wannier.CoupledSpins(MV, 1.0), Wannier.default_layout(spin, Wannier.CoupledSpins(MV, 1.0)), nothing),
            # symmetric: Schur layout, both evaluations
            ("symmetric_ibz", sm, MV, Wannier.SchurLayout(sm), Wannier.IBZEvaluation()),
            ("symmetric_fbz", sm, MV, Wannier.SchurLayout(sm), Wannier.FBZEvaluation()),
            ("symmetric_quartic", sm, Wannier.Quartic(), Wannier.SchurLayout(sm), Wannier.IBZEvaluation()),
            ("symmetric_stengel_spaldin", sm, Wannier.StengelSpaldin(), Wannier.SchurLayout(sm), Wannier.IBZEvaluation()),
        )
        for (name, model, obj, layout, evaluation) in cases
            prob = Wannier.Problem(model, obj, layout; evaluation)
            M = Wannier.manifold(model, layout)
            x = Wannier.initial_variables(model, layout)
            x .+= 1.0e-3 .* randn(Xoshiro(1), eltype(x), size(x))
            Wannier.Optim.retract!(M, x)
            G = zero(x)
            Ω = objective_and_gradient!(G, prob, x)
            PG = Wannier.Optim.project_tangent!(M, copy(G), x)
            smallest = Wannier._smallest_diagonal_overlap(prob.workspace)
            results[name] = (; Ω, G, x, PG, smallest)
        end
        Ω = spread(valence)
        results["spread"] = (Ω.Ω, Ω.ΩI, Ω.ΩOD, Ω.ΩD, Ω.ω, Ω.r, center(valence))
        results["overlap_updn"] = (Wannier.overlap_updn(spin), Wannier.overlap_updn_grad(spin, spin.up.gauges, spin.dn.gauges))
        sc = sm.constraint
        U_fbz = reconstruct_gauges(sm.gauges, sc)
        G_fbz = U_fbz .+ 1.0e-3 .* randn(Xoshiro(2), eltype(U_fbz), size(U_fbz))
        results["transfer"] = (U_fbz, Wannier.pullback_gauges!(similar(sm.gauges), G_fbz, sc), project_covariant(sm.gauges .+ 1.0e-3, sc))
        return results
    end
    """
    include_string(@__MODULE__, code)
    here = threading_results()

    child_threads = Threads.nthreads() == 3 ? 2 : 3
    out = tempname()
    script = code * "\nusing Serialization; serialize(ARGS[1], threading_results())"
    julia = `$(Base.julia_cmd()) --project=$(Base.active_project()) -t $child_threads`
    run(`$julia -e $script $out`)
    there = deserialize(out)
    rm(out)

    @test keys(here) == keys(there)
    for name in keys(here)
        @test isequal(here[name], there[name])
    end
end
