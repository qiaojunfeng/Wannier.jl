using Wannier
using Wannier.Datasets
using QuantumEspressoIO

model = read_w90(dataset"CuBr2/CuBr2")

spread(model)

model.kneighbors.kstencil

Wannier.has_cubic_neighbors(model.kneighbors)

win = read_win(dataset"CuBr2/CuBr2.win")
write_nnkp("CuBr2_nn.nnkp", generate_nnkp(win, Wannier.CubicNearestKSpaceStencil()))

kneighbors_nn = KpointNeighbors(read_nnkp("CuBr2_nn.nnkp"), zeros(6))

overlaps_nn = read_mmn(dataset"CuBr2/CuBr2_nn.mmn").M;

model_nn = Wannier.Model(model; kneighbors = kneighbors_nn, overlaps = overlaps_nn)

U, _ = parallel_transport(model_nn)

model.gauges .= U;

spread(model)

U = localize(model)
model.gauges .= U;
spread(model)

kpoints_qe, E_qe = QuantumEspressoIO.read_band_dat(dataset"CuBr2/outputs/qe_bands.dat");

ef = 4.6459

win = read_win(dataset"CuBr2/CuBr2.win")

kpath = KPath(
    reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"];
    n_points_first_segment = 50,
)

tb = TightBindingModel(model)

E = interpolate(tb, BandEnergy(), Wannier.kpoints(kpath)).band_energy

using CairoMakie
fig, ax, plt = Wannier.get_bandplot(
    kpath, E_qe, E;
    kwargs1 = (label = "QE",),
    kwargs2 = (label = "Wannier.jl", linestyle = :dash),
    fermi_energy = ef,
)

ylims!(ax, ef - 2, ef + 2)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
