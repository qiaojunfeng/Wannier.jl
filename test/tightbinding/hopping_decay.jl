@testitem "hopping_decay: nearest-neighbor hoppings against a long tail" begin
    lattice = [1.0 0 0; 0 1.0 0; 0 0 1.0]
    centers = [[0.0, 0.0, 0.0]]
    hop(t) = fill(ComplexF64(t), 1, 1)
    # hoppings out to R = (4, 0, 0): only the tail reaches the outer shell
    chain(tail) = TightBindingModel(
        lattice, centers,
        Dict([n, 0, 0] => hop(abs(n) == 4 ? tail : abs(n) == 0 ? 2.0 : 0.5) for n in -4:4),
    )
    @test hopping_decay(chain(1.0e-4)) ≈ 5.0e-5
    @test hopping_decay(chain(1.0)) ≈ 0.5
    # the outer shell widens with outer_fraction
    @test hopping_decay(chain(1.0e-4); outer_fraction = 0.5) ≈ 0.25
    @test_throws ArgumentError hopping_decay(chain(1.0); outer_fraction = 0.0)
end
