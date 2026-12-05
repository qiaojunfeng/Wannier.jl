@testitem "_radial_variants: one candidate per radial shell of the superset" begin
    using WannierIO: WannierIO, AtomicOrbital, HydrogenOrbital
    crystal = Crystal([4.0 0 0; 0 4.0 0; 0 0 4.0], [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]], ["Si", "Ge"])
    axes = (; zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0])
    hydrogen(center, l, m; n = 1, α = 1.0) = HydrogenOrbital(; center, n, l, m, α, axes...)
    si, ge = [0.0, 0.0, 0.0], [0.5, 0.5, 0.5]

    # hydrogen-like superset: Si s, two p shells on Si (α = 1 and 2), Ge s
    projections = [
        hydrogen(si, 0, 1); [hydrogen(si, 1, m) for m in 1:3]; [hydrogen(si, 1, m; α = 2.0) for m in 1:3]; hydrogen(ge, 0, 1)
    ]
    shells = Wannier._superset_shells(projections, crystal)
    @test shells[("Si", 1)] == [(1, 1.0), (1, 2.0)] && shells[("Si", 0)] == [(1, 1.0)] && shells[("Ge", 0)] == [(1, 1.0)]
    @test Wannier._superset_shells(projections, crystal, 1:4)[("Si", 1)] == [(1, 1.0)]
    # an s + p option, with a radial function the superset does not hold
    option = [hydrogen(si, 0, 1; α = 7.0); [hydrogen(si, 1, m; α = 7.0) for m in 1:3]]
    variants = Wannier._radial_variants(option, projections, crystal)
    @test length(variants) == 2
    @test [o.α for o in variants[1]] == [1.0, 1.0, 1.0, 1.0] && [o.α for o in variants[2]] == [1.0, 2.0, 2.0, 2.0]
    # each variant is a subset of the superset
    @test Wannier._projection_combination(projections, variants[2])[[1, 5, 6, 7], :] ≈ [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1]
    @test length(Wannier._radial_variants(option, projections, crystal; max_variants = 1)) == 1
    @test length(Wannier._radial_variants(option, projections, crystal, [1, 2, 3, 4, 8])) == 1
    # what the superset cannot hold comes back unchanged: a d shell, an empty site
    for outside in ([hydrogen(si, 2, 1)], [hydrogen([0.25, 0.0, 0.0], 0, 1)], [hydrogen(ge, 1, 1)])
        @test Wannier._radial_variants(outside, projections, crystal) == [outside]
    end

    # a PAO superset: the hydrogen-like option becomes AtomicOrbitals of each radial key
    atomic(l, radial) = [
        AtomicOrbital(;
            center = si, atom = 1, species = "Si", radial, l, label = "m= $m",
            coefficients = reshape(ComplexF64.(1:(2l + 1) .== m), :, 1),
        ) for m in 1:(2l + 1)
    ]
    paos = [atomic(0, 1); atomic(1, 2); atomic(1, 3)]
    variants = Wannier._radial_variants(option, paos, crystal)
    @test length(variants) == 2 && all(o -> o isa AtomicOrbital, variants[1])
    @test [o.radial for o in variants[2]] == [1, 3, 3, 3]
    C = Wannier._projection_combination(paos, variants[2])
    @test C' * C ≈ [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1] && all(iszero, C[2:4, :])
end
