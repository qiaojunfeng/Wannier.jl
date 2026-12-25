using Wannier
using Wannier.Datasets
using QuantumEspressoIO

using CairoMakie

model = read_w90(dataset"TiO2/TiO2"; chk = dataset"TiO2/outputs/TiO2.chk")

qe = QuantumEspressoIO.read_pw_xml(dataset"TiO2/outputs/qe_bands.xml");
kpath, w90 = read_w90_band(dataset"TiO2/outputs/TiO2", reciprocal_lattice(model));
fig, ax, plt = Wannier.get_bandplot(
    kpath, qe.eigenvalues, w90;
    kwargs1 = (label = "QE",),
    kwargs2 = (label = "Wannier90", linestyle = :dash),
    qe.fermi_energy,
)
fig

Wannier.has_cubic_neighbors(model.kneighbors)

Wannier.has_cubic_neighbors(dataset"TiO2/outputs/TiO2.nnkp")

win = read_win(dataset"TiO2/TiO2.win")
write_nnkp("TiO2_cubic.nnkp", generate_nnkp(win, Wannier.CubicNearestKSpaceStencil()))

kneighbors_cubic = KpointNeighbors(read_nnkp("TiO2_cubic.nnkp"), zeros(6))

overlaps_cubic = read_mmn(dataset"TiO2/TiO2_cubic.mmn").M;

model_cubic = Wannier.Model(model; kneighbors = kneighbors_cubic, overlaps = overlaps_cubic)

indices = [1:16, 17:26]

(model_v, U_v), (model_c, U_c) = Wannier.Tools.remix_manifolds(model, indices, model_cubic);

model_v

size(U_v[1])

model_c

size(U_c[1])

spread(model_v)

spread(model_c)

model_v_test = transform_gauge(model, U_v)

model_v_test.gauges .= model_v.gauges;

model_v_test ≈ model_v

spread(model_v_test)

model_c_test = transform_gauge(model, U_c)

model_c_test.gauges .= model_c.gauges;

model_c_test ≈ model_c

spread(model_c_test)

outdirs = ["val", "cond"]
Wannier.Tools.remix_manifolds(dataset"TiO2/TiO2", indices, outdirs, dataset"TiO2/TiO2_cubic.mmn")

U_v = read_amn(dataset"TiO2/val/TiO2_split.amn").A;
U_c = read_amn(dataset"TiO2/cond/TiO2_split.amn").A;

U_v2 = WannierIO.gauge_matrices(read_chk(dataset"TiO2/outputs/val/TiO2.chk"));
U_c2 = WannierIO.gauge_matrices(read_chk(dataset"TiO2/outputs/cond/TiO2.chk"));

model_v = transform_gauge(model, U_v);
spread(model_v, U_v2)

open(dataset"TiO2/outputs/val/TiO2.wout") do io
    print(join(readlines(io)[(end - 52):(end - 30)], "\n"))
end

model_c = transform_gauge(model, U_c);
spread(model_c, U_c2)

open(dataset"TiO2/outputs/cond/TiO2.wout") do io
    print(join(readlines(io)[(end - 48):(end - 30)], "\n"))
end

write_amn("val/TiO2.chk.amn", U_v2)
write_amn("cond/TiO2.chk.amn", U_c2)

U_v_tot = merge_gauge(U_v, U_v2);
size(U_v_tot)

U_c_tot = merge_gauge(U_c, U_c2);
size(U_c_tot)

U_v2_test = WannierIO.read_u_mat(dataset"TiO2/outputs/val/TiO2_u.mat")[1];
U_v2_test ≈ U_v2

U_c2_test = WannierIO.read_u_mat(dataset"TiO2/outputs/cond/TiO2_u.mat")[1];
U_c2_test ≈ U_c2

U_tot = cat(U_v_tot, U_c_tot; dims = 2);
size(U_tot)

spread(model, U_tot)

# the `chk` files below come from Wannier90 runs shipped with the dataset,
# while `TiO2_mrwf.amn` is written next to this page
outdirs = [dataset"TiO2/val", dataset"TiO2/cond"];
Utot_test = Wannier.Tools.merge_gauge("TiO2", outdirs);
Utot_test ≈ U_tot

open("TiO2_mrwf.amn") do io
    println(readline(io))
    println(readline(io))
end

w90_v = read_w90_band(
    dataset"TiO2/outputs/val/TiO2", reciprocal_lattice(model_v)
)[2];
fig, ax, plt = Wannier.get_bandplot(
    kpath, w90, w90_v;
    kwargs1 = (label = "val+cond",),
    kwargs2 = (label = "valence", linestyle = :dash),
    qe.fermi_energy,
)
fig

w90_c = read_w90_band(
    dataset"TiO2/outputs/cond/TiO2", reciprocal_lattice(model_c)
)[2];
fig, ax, plt = Wannier.get_bandplot(
    kpath, w90, w90_c;
    kwargs1 = (label = "val+cond",),
    kwargs2 = (label = "conduction", linestyle = :dash),
    qe.fermi_energy,
)
fig

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
