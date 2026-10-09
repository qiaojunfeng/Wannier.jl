@testitem "n_components of operator laws" begin
    @test n_components(Scalar()) == 1
    @test n_components(PolarVector()) == 3
    @test n_components(AxialVector(time_reversal = Odd())) == 3
    @test n_components(CartesianTensor(0)) == 1
    @test n_components(CartesianTensor(2)) == 9
    @test n_components(CartesianTensor(3; axial = true)) == 27
end
