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

@testitem "projectability of dense gauges" begin
    U = rand_gauge(ComplexF64, 4, 3, 5)

    P = Wannier.projectability(U)
    @test size(P) == (4, 3, 5)
    @test P ≈ abs2.(U)

    P_grouped = Wannier.projectability(U, [[1], [2, 3]])
    @test size(P_grouped) == (4, 2, 5)
    @test P_grouped[:, 1, :] ≈ P[:, 1, :]
    @test P_grouped[:, 2, :] ≈ P[:, 2, :] + P[:, 3, :]
    @test_throws ErrorException Wannier.projectability(U, [[1, 4]])

    P_total = Wannier.total_projectability(U)
    @test size(P_total) == (4, 5)
    @test P_total ≈ dropdims(sum(P; dims = 2); dims = 2)
    @test Wannier.sum_projectability(P) ≈ P_total

    P_summed, labels = Wannier.sum_projectability(P, ["s", "p", "p"])
    @test labels == ["s", "p"]
    @test P_summed ≈ P_grouped
end
