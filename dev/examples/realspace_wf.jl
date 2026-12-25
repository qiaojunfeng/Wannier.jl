using Wannier
using Wannier.Datasets

model = read_w90(dataset"graphene_coarse/graphene")

U = localize(model);

model.gauges .= U;

unkdir = dataset"graphene_coarse"
write_realspace_wf("wjl", model; unkdir, n_supercells = 3, format = :xsf)

xsf = read_xsf("wjl_00001.xsf");
X, Y, Z = Wannier.cartesianize_xyz(RealSpaceGrid(xsf));

z_atoms = xsf.atom_positions[1][3]
iz = argmin(abs.(Z[1, 1, :] .- z_atoms))

using CairoMakie

x, y, w = vec(X[:, :, iz]), vec(Y[:, :, iz]), vec(xsf.W[:, :, iz])
w_max = maximum(abs, w)
a1, a2 = xsf.primvec[:, 1], xsf.primvec[:, 2]
atoms = [pos + i * a1 + j * a2 for pos in xsf.atom_positions for i in -3:3 for j in -3:3]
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

rgrid, W = read_realspace_wf(model, kgrid(model), unkdir)

Wannier.normalize!.(W);

center(rgrid, W)

center(model)

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
