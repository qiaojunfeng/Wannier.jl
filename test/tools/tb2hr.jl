@testitem "Tools.tb2hr keeps the Hamiltonian of tb.dat" begin
    using Wannier.Datasets

    prefix = dataset"Si2_valence/outputs/MDRS/Si2_valence"
    out_prefix = joinpath(mktempdir(), "si")
    @test Wannier.Tools.main(["tb2hr", prefix, out_prefix]) == 0
    tb = read_w90_tb(prefix)
    # the MDRS replicas are expanded into the hr.dat, so its trivial wsvec suffices
    hr = read_w90_hr(out_prefix, real_lattice(tb); fractional_centers = tb.centers)
    kpts = [[0.1, 0.2, 0.3], [0.5, 0.0, 0.25], [0.0, 0.0, 0.0]]
    E_hr = interpolate(hr, BandEnergy(), kpts).band_energy
    E_tb = interpolate(tb, BandEnergy(), kpts).band_energy
    # hr.dat stores H with 6 decimals
    @test maximum(abs, E_hr - E_tb) < 1.0e-4

    # its wsvec would overwrite the MDRS wsvec that tb.dat needs
    @test_throws "out_prefix must differ from prefix" Wannier.Tools.tb2hr(prefix, prefix)
end
