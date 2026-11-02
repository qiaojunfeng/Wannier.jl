@testitem "Tools.tight_binding_model of a localize gauge, full mesh and IBZ" begin
    using Wannier.Datasets

    quiet(f) = redirect_stdout(f, devnull)
    kpts = [[0.1, 0.2, 0.0], [0.5, 0.0, 0.0], [1 / 3, 1 / 3, 0.0]]
    band_energy(tb) = interpolate(tb, BandEnergy(), kpts).band_energy

    prefix = dataset"graphene_sawf/graphene_sawf"
    out = joinpath(mktempdir(), "out")

    # full mesh: localize, then tb on its u.mat
    U = quiet(() -> localize(prefix; out_prefix = out, max_iter = 20))
    @test quiet(() -> Wannier.Tools.main(["tb", prefix, "$(out)_u.mat", "--out-prefix=$out"])) == 0
    tb_ref = TightBindingModel(read_w90(prefix), U)
    # the tb.dat stores the Hamiltonian with 6 decimals
    @test maximum(abs, band_energy(read_w90_tb(out)) - band_energy(tb_ref)) < 1.0e-4

    # irreducible kpoints: localize --symmetric, then tb --symmetric
    U_ibz = quiet(() -> localize(prefix; symmetric = true, out_prefix = out, max_iter = 20))
    out_sym = "$(out)_sym"
    tb = quiet(() -> Wannier.Tools.tight_binding_model(prefix, "$(out)_u_ibz.mat"; symmetric = true, out_prefix = out_sym))
    @test maximum(abs, band_energy(read_w90_tb(out_sym)) - band_energy(tb)) < 1.0e-4
    @test haskey(tb.operators, :berry_connection)

    # an IBZ gauge without --symmetric is refused
    code = redirect_stdio(stdout = devnull, stderr = devnull) do
        Wannier.Tools.main(["tb", prefix, "$(out)_u_ibz.mat"])
    end
    @test code == 1
end
