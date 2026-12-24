@testitem "bandplot with irrep labels" begin
    using Wannier.Datasets, WannierIO, CairoMakie
    import Crystalline, Spglib
    root = dataset"Si2_wyckoff"
    sm = read_w90_ibz(joinpath(root, "k8", "16c", "Si2"))
    U_ibz = WannierIO.read_u_mat(joinpath(root, "gauges", "k8_16c_u_ibz.mat")).U
    tb = TightBindingModel(sm, U_ibz; centers = :target)
    win = read_win(joinpath(root, "k8", "16c", "Si2.win"))
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    corners = [transpose(setting.transformation) * k for k in ([0, 0, 0], [0, 1, 0], [0.5, 1, 0], [0.5, 0.5, 0.5], [0, 0, 0])]
    kpath = KPath(reciprocal_lattice(real_lattice(sm)), [Subpath(corners, ["Γ", "X", "W", "L", "Γ"]; divisions = 10)])
    irreps = kpath_irreps(tb, setting, kpath)
    bands = band_structure(tb, kpath)
    eigenvals = bands.band_energy

    fig, ax, p = Wannier.get_bandplot(kpath, eigenvals; irreps, fermi_energy = 6.0, shift_fermi = true)
    @test p isa Plot{Wannier.bandplot}
    @test p.irreps[] === irreps
    # one text per labeled multiplet at the five special kpoints
    texts = [c for c in p.plots if c isa Makie.Text]
    @test length(texts) == 1
    @test length(texts[1].text[]) == sum(length(irreps.multiplets[ik]) for ik in Wannier.ticks(kpath).indices)
    # labels of another path are refused
    @test_throws "irreps has 5 kpoints" Wannier.get_bandplot(kpath, eigenvals; irreps = kpath_irreps(tb, setting, corners))
end
