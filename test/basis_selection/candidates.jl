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
    @test shells[("Si", 1, nothing)] == [(1, 1.0), (1, 2.0)] && shells[("Si", 0, nothing)] == [(1, 1.0)] && shells[("Ge", 0, nothing)] == [(1, 1.0)]
    @test Wannier._superset_shells(projections, crystal, 1:4)[("Si", 1, nothing)] == [(1, 1.0)]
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

@testitem "_radial_variants: |l j m_j⟩ shells of a fully relativistic superset" begin
    using LinearAlgebra
    using WannierIO: WannierIO, AtomicOrbital, SpinorHydrogenOrbital
    crystal = Crystal([4.0 0 0; 0 4.0 0; 0 0 4.0], [[0.0, 0.0, 0.0]], ["Pb"])
    site, z, x = [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]
    relativistic(l, j, mj) = Wannier.RelativisticHydrogenOrbital(; center = site, n = 1, l, j, mj)
    # the columns pw2wannier90 lists for a shell: one radial key per (l, j)
    shell(l, j, radial) = [
        AtomicOrbital(;
            center = site, atom = 1, species = "Pb", radial, l, label = "j=$(float(j)) m_j=$(float(mj))",
            coefficients = Wannier._spinor_coefficients(relativistic(l, j, mj))[l],
        ) for mj in (-j):j
    ]
    # 6s½, 6p½, 6p3/2, and a second p3/2 shell (7p3/2)
    paos = [shell(0, 1 // 2, 1); shell(1, 1 // 2, 2); shell(1, 3 // 2, 3); shell(1, 3 // 2, 4)]
    @test Wannier._column_j(paos) == [fill(1 // 2, 4); fill(3 // 2, 8)]
    @test Wannier._is_j_resolved(paos)
    shells = Wannier._superset_shells(paos, crystal)
    @test shells[("Pb", 1, 3 // 2)] == [("Pb", 3), ("Pb", 4)] && shells[("Pb", 1, 1 // 2)] == [("Pb", 2)]

    # a p3/2 quartet: one candidate per radial shell, each a subset of the superset
    quartet = [relativistic(1, 3 // 2, mj) for mj in (-3 // 2):(3 // 2)]
    variants = Wannier._radial_variants(quartet, paos, crystal)
    @test length(variants) == 2 && [o.radial for o in variants[2]] == fill(4, 4)
    C = Wannier._projection_combination(paos, variants[1])
    @test C[5:8, :] ≈ I atol = 1.0e-12
    @test all(iszero, C[[1:4; 9:12], :])
    # an s spinor is a member of s½
    s_up = SpinorHydrogenOrbital(; center = site, n = 1, l = 0, m = 1, α = 1.0, zaxis = z, xaxis = x, spin = 1, spin_qaxis = z)
    variant = only(Wannier._radial_variants([s_up], paos, crystal))
    @test only(variant) isa AtomicOrbital && only(variant).radial == 1
    @test norm(Wannier._projection_combination(paos, variant)[1:2, :]) ≈ 1
    # p_x ↑ mixes p½ and p3/2, whose radial functions differ: no candidate
    px_up = SpinorHydrogenOrbital(; center = site, n = 1, l = 1, m = 2, α = 1.0, zaxis = z, xaxis = x, spin = 1, spin_qaxis = z)
    @test Wannier._radial_variants([px_up], paos, crystal) == [[px_up]]

    # a product shell p ⊗ ½ of one radial function (scalar-relativistic) is not j-resolved
    product = [
        AtomicOrbital(;
            center = site, atom = 1, species = "Pb", radial = 1, l = 1, label = "m= $m s_z= $(spin / 2)",
            coefficients = Wannier._spinor_coefficients(
                SpinorHydrogenOrbital(; center = site, n = 1, l = 1, m, α = 1.0, zaxis = z, xaxis = x, spin, spin_qaxis = z)
            )[1],
        ) for m in 1:3 for spin in (1, -1)
    ]
    @test !Wannier._is_j_resolved(product) && all(isnothing, Wannier._column_j(product))
    @test only(Wannier._radial_variants([px_up], product, crystal))[1] isa AtomicOrbital
    # where a relativistic candidate stays as it is, for the caller to combine
    @test Wannier._radial_variants(quartet, product, crystal) == [quartet]
end
