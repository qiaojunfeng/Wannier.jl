@testitem "size functions are CrystalBase's and WannierIO's, extended not shadowed" begin
    # Wannier re-exports both packages, so a same-named function defined here
    # would make an unqualified `n_bands(...)` ambiguous after `using Wannier`
    for name in (:n_atoms, :n_kpoints)
        @test getfield(Wannier, name) === getfield(CrystalBase, name)
    end
    for name in (:n_bvectors, :n_bands, :n_wannier, :n_Rvectors)
        @test getfield(Wannier, name) === getfield(WannierIO, name)
    end
    @test n_bands === Wannier.n_bands
end
