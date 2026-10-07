@testitem "density_of_states integrates to the band count" begin
    using Wannier.Datasets
    model = read_w90(
        dataset"Si2_valence/Si2_valence"; chk = dataset"Si2_valence/outputs/Si2_valence.chk.fmt"
    )
    tb = TightBindingModel(model)
    energies = range(-15, 10; step = 0.01)
    for smearing in (Wannier.FermiDiracSmearing(), Wannier.ColdSmearing())
        dos = density_of_states(tb, energies, 0.05, smearing, [8, 8, 8])
        @test all(>=(-1.0e-12), dos) || smearing isa Wannier.ColdSmearing   # cold smearing is not positive
        @test isapprox(sum(dos) * step(energies), 2 * n_wannier(tb); rtol = 1.0e-3)
    end
    @test_throws ArgumentError density_of_states(tb, energies, 0.05, Wannier.NoneSmearing(), [4, 4, 4])
    @test_throws ArgumentError density_of_states(tb, energies, 0.0, Wannier.ColdSmearing(), [4, 4, 4])
    # the smeared deltas integrate to one
    x = range(-30, 30; step = 0.001)
    @test isapprox(sum(Wannier._delta.(x, Wannier.FermiDiracSmearing())) * step(x), 1; atol = 1.0e-6)
    @test isapprox(sum(Wannier._delta.(x, Wannier.ColdSmearing())) * step(x), 1; atol = 1.0e-6)
end

@testitem "density_of_states of a symmetrized model uses the irreducible kpoints" setup = [FeSOC] begin
    kgrid = [6, 6, 6]
    energies = range(win["fermi_energy"] - 12, win["fermi_energy"] + 40; step = 0.02)
    ibz = IrreducibleKpoints(tb_sawf, kgrid)
    dos_ibz = density_of_states(tb_sawf, energies, 0.1, Wannier.ColdSmearing(), kgrid; prefactor = 1)
    @test dos_ibz == density_of_states(tb_sawf, energies, 0.1, Wannier.ColdSmearing(), ibz; prefactor = 1)
    # the full mesh, forced through the unsymmetrized constructor path
    kpoints = Wannier.uniform_kpoints(kgrid)
    eigenvalues = interpolate(tb_sawf, BandEnergy(), kpoints).band_energy
    dos_fbz = Wannier._density_of_states(
        energies, eigenvalues, fill(1 / length(kpoints), length(kpoints)), 0.1, Wannier.ColdSmearing(); prefactor = 1
    )
    @test maximum(abs, dos_ibz - dos_fbz) < 1.0e-8 * maximum(dos_fbz)
    @test isapprox(sum(dos_ibz) * step(energies), n_wannier(tb_sawf); rtol = 1.0e-2)
end
