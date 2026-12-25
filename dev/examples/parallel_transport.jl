using Wannier
using Wannier.Datasets

model = read_w90(dataset"MoS2/MoS2")

U = localize(model);

model_val = extract_bands(model, 1:7, 1:7)

spread(model_val)

using Random
Random.seed!(12345)
R = Wannier.rand_gauge(
    eltype(model_val.gauges),
    n_bands(model_val),
    n_wannier(model_val),
    n_kpoints(model_val),
)
model_val.gauges .= R;
spread(model_val)

U2, _ = parallel_transport(model_val; initial_frame = :model)
spread(model_val, U2)

model_val.gauges .= U2;
W = localize(model_val, MarzariVanderbilt(), WLayout())

U3 = merge_gauge(U2, W);

spread(model_val, U3)

model_val.gauges .= U3;
U4 = localize(model_val; show_every = 20);

using Spglib
import Brillouin
kpath = KPath(model_val)
kpi = kpoints(kpath)

model.gauges .= U;
tb = TightBindingModel(model)
E = interpolate(tb, BandEnergy(), kpi).band_energy

model_val.gauges .= U4;
tb_val = TightBindingModel(model_val)
E_val = interpolate(tb_val, BandEnergy(), kpi).band_energy

using CairoMakie
fig, ax, plt = Wannier.get_bandplot(
    kpath, E, E_val;
    kwargs1 = (label = "val+cond",),
    kwargs2 = (label = "valence", linestyle = :dash),
)
fig

model_top = extract_bands(model, [7], [1])

spread(model_top)

U_top, _ = parallel_transport(model_top)
spread(model_top, U_top)

model_top.gauges .= U_top;
U_top2 = localize(model_top)
spread(model_top, U_top2)

tb_top = TightBindingModel(model_top)
E_top = interpolate(tb_top, BandEnergy(), kpi).band_energy

fig, ax, plt = Wannier.get_bandplot(
    kpath, E, E_top;
    kwargs1 = (label = "val+cond",),
    kwargs2 = (label = "top valence", linestyle = :dash),
)
fig

extract_bands(dataset"MoS2/MoS2", [7]; unk = true)

write_realspace_wf("wjl", model_top; n_supercells = [3, 3, 1], unkdir = "extracted")

xsf = read_xsf("wjl_00001.xsf");
X, Y, Z = Wannier.cartesianize_xyz(RealSpaceGrid(xsf));
iMo = findfirst(==("42"), xsf.atom_labels)  # Mo, atomic number 42
z_Mo = xsf.atom_positions[iMo][3]
iz = argmin(abs.(Z[1, 1, :] .- z_Mo))

x, y, w = vec(X[:, :, iz]), vec(Y[:, :, iz]), vec(xsf.W[:, :, iz])
w_max = maximum(abs, w)
a1, a2 = xsf.primvec[:, 1], xsf.primvec[:, 2]
atoms = [xsf.atom_positions[iMo] + i * a1 + j * a2 for i in -3:3 for j in -3:3]
# keep the atoms inside the (parallelogram) grid, using fractional coordinates
g = RealSpaceGrid(xsf)
filter!(atoms) do pos
    f = g.basis \ pos
    return minimum(g.X) <= f[1] <= maximum(g.X) && minimum(g.Y) <= f[2] <= maximum(g.Y)
end

fig = Figure(; size = (600, 480))
ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "x (Å)", ylabel = "y (Å)")
plt = tricontourf!(ax, x, y, w; levels = range(-w_max, w_max; length = 21), colormap = :RdBu)
scatter!(ax, first.(atoms), getindex.(atoms, 2); color = :black, markersize = 8)
Colorbar(fig[1, 2], plt; label = "WF (real part)")
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
