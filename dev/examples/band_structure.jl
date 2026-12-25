using Wannier
using Wannier.Datasets

model = read_w90(dataset"Si2/Si2"; chk = dataset"Si2/outputs/Si2.chk")

spread(model)

tb = TightBindingModel(model)

win = read_win(dataset"Si2/Si2.win")

kpath = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"]; n_points_first_segment = 100)

using Spglib
import Brillouin
kpath_auto = KPath(model; n_points_first_segment = 100)

result = interpolate(tb, BandEnergy(), kpoints(kpath))

E = result.band_energy

write_w90_band("wjl", kpath, E)

using CairoMakie

fig, ax, plt = Wannier.get_bandplot(kpath, E; fermi_energy = win["fermi_energy"])
fig

kpath_w90, E_w90 = read_w90_band(dataset"Si2/outputs/MDRS/Si2", reciprocal_lattice(model))

fig, ax, plt = Wannier.get_bandplot(
    kpath_w90, E_w90, E;
    kwargs1 = (label = "Wannier90",),
    kwargs2 = (label = "Wannier.jl", linestyle = :dash),
)
fig

using QuantumEspressoIO
qe = QuantumEspressoIO.read_pw_xml(dataset"Si2/outputs/qe_bands.xml")
fig, ax, plt = Wannier.get_bandplot(
    kpath_w90, qe.eigenvalues, E;
    kwargs1 = (label = "QE DFT",),
    kwargs2 = (label = "Wannier.jl", linestyle = :dash),
)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
