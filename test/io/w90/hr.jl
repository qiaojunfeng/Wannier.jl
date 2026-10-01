@testitem "read_w90_hr WS" begin
    using Wannier.Datasets
    reference = read_w90_tb(dataset"Si2_valence/outputs/WS/Si2_valence")
    model = read_w90_hr(
        dataset"Si2_valence/outputs/WS/Si2_valence",
        real_lattice(reference);
        fractional_centers = reference.basis.fractional_centers,
    )
    kpoints = [Vec3(0.13, 0.21, -0.07), Vec3(-0.19, 0.04, 0.31)]
    energy = interpolate(model, BandEnergy(), kpoints).band_energy
    reference_energy = interpolate(
        reference, BandEnergy(), kpoints
    ).band_energy
    @test maximum(abs, energy - reference_energy) < 5.0e-5
end

@testitem "read_w90_hr MDRS" begin
    using Wannier.Datasets
    reference = read_w90_tb(dataset"Si2_valence/outputs/MDRS/Si2_valence")
    model = read_w90_hr(
        dataset"Si2_valence/outputs/MDRS/Si2_valence",
        real_lattice(reference);
        fractional_centers = reference.basis.fractional_centers,
    )
    kpoints = [Vec3(0.13, 0.21, -0.07), Vec3(-0.19, 0.04, 0.31)]
    energy = interpolate(model, BandEnergy(), kpoints).band_energy
    reference_energy = interpolate(
        reference, BandEnergy(), kpoints
    ).band_energy
    @test maximum(abs, energy - reference_energy) < 5.0e-5
end

@testitem "write_w90_hr" begin
    using Wannier.Datasets
    reference = read_w90_tb(dataset"Si2_valence/outputs/MDRS/Si2_valence")

    outdir = mktempdir(; cleanup = true)
    outprefix = joinpath(outdir, "Si2_valence")
    write_w90_hr(outprefix, reference)

    model = read_w90_hr(
        outprefix,
        real_lattice(reference);
        fractional_centers = reference.basis.fractional_centers,
    )
    @test model.real_space.vectors == reference.real_space.vectors
    @test maximum(
        abs,
        reference.operators.hamiltonian.coefficients -
            model.operators.hamiltonian.coefficients,
    ) < 1.0e-6
end
