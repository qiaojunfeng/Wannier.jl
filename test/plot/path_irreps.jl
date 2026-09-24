@testitem "bandplot with irrep labels" begin
    using Wannier.Datasets, WannierIO, CairoMakie
    import Crystalline, Spglib
    root = dataset"Si2_wyckoff"
    sm = read_w90_ibz(joinpath(root, "k8", "16c", "Si2"); bloch_prefix = joinpath(root, "k8", "Si2"))
    U_ibz = WannierIO.read_u_mat(joinpath(root, "gauges", "k8_16c_u_ibz.mat")).U
    tb = TightBindingModel(sm, U_ibz; centers = :target)
    setting = standard_setting(read_win(joinpath(root, "k8", "16c", "Si2.win")))
    corners = [transpose(setting.transformation) * k for k in ([0, 0, 0], [0, 1, 0], [0.5, 1, 0], [0.5, 0.5, 0.5], [0, 0, 0])]
    kpath = KPath(reciprocal_lattice(real_lattice(sm.model)), [Subpath(corners, ["Γ", "X", "W", "L", "Γ"]; divisions = 10)])
    irreps = path_irreps(tb, kpath, setting)
    bands = band_structure(tb, kpath)
    eigenvals = collect(eachcol(bands.band_energy))

    fig, ax, p = Wannier.get_bandplot(kpath, eigenvals; irreps, fermi_energy = 6.0, shift_fermi = true)
    @test p isa Plot{Wannier.bandplot}
    @test p.irreps[] === irreps
    # one text per labeled multiplet at the five special kpoints
    texts = [c for c in p.plots if c isa Makie.Text]
    @test length(texts) == 1
    @test length(texts[1].text[]) == sum(length(irreps.multiplets[ik]) for ik in Wannier.ticks(kpath).indices)
    # labels of another path are refused
    @test_throws "irreps has 5 kpoints" Wannier.get_bandplot(kpath, eigenvals; irreps = path_irreps(tb, corners, setting))
end
