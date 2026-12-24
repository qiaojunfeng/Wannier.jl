@testitem "IO functions are WannierIO's, extended not shadowed" begin
    # Wannier re-exports WannierIO, so a same-named function defined here would
    # hide every WannierIO method of it after `using Wannier`
    for name in (:write_nnkp, :read_xsf, :write_xsf, :read_cube, :write_cube, :read_bxsf, :write_bxsf)
        @test getfield(Wannier, name) === getfield(WannierIO, name)
    end
end
