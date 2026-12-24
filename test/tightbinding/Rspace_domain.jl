@testitem "RSpaceDomain lookup" begin
    lattice = [2.0 0.0 0.0; 0.0 3.0 0.0; 0.0 0.0 4.0]
    Rspace = Wannier.RSpaceDomain(lattice, [[1, 0, 0], [0, 0, 0], [-1, 0, 0]])

    @test Rspace.vectors == [Vec3(-1, 0, 0), Vec3(0, 0, 0), Vec3(1, 0, 0)]
    @test Rspace.vectors_cart == [Vec3(-2.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), Vec3(2.0, 0.0, 0.0)]
    for R in Rspace.vectors
        @test R in Rspace
        @test Rspace[Wannier.index_Rvector(Rspace, R)] == R
    end
    @test [0, 0, 0] in Rspace
    @test !(Vec3(0, 1, 0) in Rspace)
    @test_throws KeyError Wannier.index_Rvector(Rspace, Vec3(0, 1, 0))
end
