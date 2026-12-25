using Wannier
using Wannier.Datasets
using CairoMakie

model = read_w90(dataset"Si2/Si2")

U = localize(model);

n_val = 4
(model_v, Uv), (model_c, Uc) = split_model(model, n_val)

Uv, _ = parallel_transport(model_v)
model_v.gauges .= Uv;

Uc, _ = parallel_transport(model_c)
model_c.gauges .= Uc;

spread(model_v)
spread(model_c)

Uv = localize(model_v)
model_v.gauges .= Uv;

Uc = localize(model_c)
model_c.gauges .= Uc;

model.gauges .= U;
spread(model)

spread(model_v)

spread(model_c)

using Spglib
import Brillouin
kpath = KPath(model; n_points_first_segment = 100)
kpoints = Wannier.kpoints(kpath)

tb = TightBindingModel(model)
E = interpolate(tb, BandEnergy(), kpoints).band_energy

tb_v = TightBindingModel(model_v)
Ev = interpolate(tb_v, BandEnergy(), kpoints).band_energy

tb_c = TightBindingModel(model_c)
Ec = interpolate(tb_c, BandEnergy(), kpoints).band_energy

fig, ax, plt = Wannier.get_bandplot(
    kpath, E, Ev;
    kwargs1 = (label = "val+cond",),
    kwargs2 = (label = "valence", linestyle = :dash),
)
fig

fig, ax, plt = Wannier.get_bandplot(
    kpath, E, Ec;
    kwargs1 = (label = "val+cond",),
    kwargs2 = (label = "conduction", linestyle = :dash),
)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
