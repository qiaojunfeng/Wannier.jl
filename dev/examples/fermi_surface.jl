using WannierIO
using Wannier
using Wannier.Datasets
using CairoMakie

model = read_w90(dataset"Cu/Cu")

U = localize(model);

model.gauges .= U;

using QuantumEspressoIO
qe_bands = QuantumEspressoIO.read_band_dat(dataset"Cu/outputs/qe_bands.dat");

εF = 16.8985

using Spglib
import Brillouin
kpath = KPath(model; n_points_first_segment = 100)

tb = TightBindingModel(model)

E = interpolate(tb, BandEnergy(), kpoints(kpath)).band_energy;

fig, ax, plt = Wannier.get_bandplot(
    kpath, qe_bands.eigenvalues, E;
    kwargs1 = (label = "QE",),
    kwargs2 = (label = "Wannier.jl", linestyle = :dash),
    fermi_energy = εF,
)
fig

Wannier.Tools.fermi_surface(tb; kgrid = [30, 30, 30], fermi_energy = εF, out_prefix = "Cu");

bxsf = WannierIO.read_bxsf("Cu.bxsf")

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
