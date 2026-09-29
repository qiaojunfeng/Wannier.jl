@testitem "IO functions are WannierIO's, extended not shadowed" begin
    # Wannier re-exports WannierIO, so a same-named function defined here would
    # hide every WannierIO method of it after `using Wannier`
    for name in (:write_nnkp, :read_xsf, :write_xsf, :read_cube, :write_cube, :read_bxsf, :write_bxsf)
        @test getfield(Wannier, name) === getfield(WannierIO, name)
    end
end

@testitem "write_bxsf on an RGrid" begin
    using LinearAlgebra
    recip_lattice = Wannier.mat3(Matrix(2.0I, 3, 3))
    X, Y, Z = (collect(range(0.0, 1.0, n)) for n in (3, 4, 5))
    rgrid = RGrid(recip_lattice, zeros(3), X, Y, Z)
    E = rand(2, 3, 4, 5)

    file = tempname(; cleanup = true)
    write_bxsf(file, rgrid, 1.5, E)
    bxsf = read_bxsf(file)
    @test bxsf.fermi_energy ≈ 1.5
    @test bxsf.E ≈ E atol = 1.0e-5
    @test RGrid(bxsf).basis ≈ rgrid.basis
    @test RGrid(bxsf).X ≈ rgrid.X
end
