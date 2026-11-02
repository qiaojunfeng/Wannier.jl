@testitem "compute_fermi_energy of a tb.dat" begin
    using Wannier.Datasets

    prefix = dataset"Si2_valence/outputs/MDRS/Si2_valence"
    εF = redirect_stdout(devnull) do
        Wannier.compute_fermi_energy(prefix, 7.1, [12, 12, 12]; kBT = 1.0e-2)
    end
    # the reference of the TightBindingModel method, test/interpolation/fermi_energy.jl
    @test isapprox(εF, 4.637512665199997; atol = 1.0e-3)
    # the same through the command line
    code = redirect_stdout(devnull) do
        Wannier.Tools.main(["compute-fermi-energy", prefix, "7.1", "12,12,12", "--kBT=0.01"])
    end
    @test code == 0

    @test_throws "unknown smearing \"gauss\"" Wannier.compute_fermi_energy(
        prefix, 7.1, [12, 12, 12]; smearing = "gauss"
    )
    @test_throws "kgrid needs 3 entries" Wannier.compute_fermi_energy(prefix, 7.1, [12, 12])
end
