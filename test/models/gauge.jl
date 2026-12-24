@testitem "gauge allocators take sizes in array-axis order" begin
    @test size(identity_gauge(ComplexF64, 3, 5)) == (3, 3, 5)
    @test size(zeros_gauge(ComplexF64, 4, 3, 5)) == (4, 3, 5)
    @test size(zeros_gauge(ComplexF64, 3, 5)) == (3, 3, 5)
    @test size(zeros_overlap(ComplexF64, 4, 8, 5)) == (4, 4, 8, 5)
    @test size(zeros_eigenvalues(Float64, 4, 5)) == (4, 5)

    U = rand_gauge(ComplexF64, 4, 3, 5)
    @test size(U) == (4, 3, 5)
    @test isunitary(U)
end
