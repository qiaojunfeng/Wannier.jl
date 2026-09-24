# # Parallel transport for Wannierization of MoS2 top valence band

#=
```@meta
CurrentModule = Wannier
```
=#

#=
In this tutorial, we will Wannierize the top valence band of MoS2,
by constructing the parallel transport gauge (PTG).

Usually, Wannierization of selected group of bands is difficult because
there is no prior knowledge of the initial projections. Possible solutions are

- use random Gaussian as initial projections, then run many iterations of maxiaml localization
- use SCDM for the isolated manifold, then run maximal localization

The PTG does not need any initial projections, rather it constructs smooth
Bloch frames sequentially in the reciprocal space, thus getting rid of
the need of initial projections. Moreover, PTG only works in reciprocal space,
thus more efficient than SCDM, which requires wavefunctions in real space.

## Outline

1. construct a [`Model`](@ref), by reading the `win`, `amn`, `mmn`, and `eig` files
2. truncate the `Model` to the valence bands
3. run `Wannier.jl` [`parallel_transport`](@ref) on the new `Model` to construct PTG
4. further rotate the gauge to remove the gauge arbitraness of the first kpoint
5. maxiaml localize to smoothen the gauge
6. interpolate band, and write the real space WF
7. similarly, Wannierize the top valence band
=#

# ## Preparation
# Load the package
using Wannier
using Wannier.Datasets

#=
## Model construction

We will use the [`read_w90`](@ref) function to read the
`win`, `amn`, `mmn`, and `eig` files, and construct a [`Model`](@ref) that abstracts the calculation
=#
model = read_w90(dataset"MoS2/MoS2")

#=
## Maximal localization

Although results from this section is not used in the following sections,
it's good to have a general feeling of the system by maximal localizing
the valence + conduction manifolds of MoS2.

Since we are focusing on the isolated manifolds of MoS2,
we only need to run [`localize`](@ref) function,
=#
U = localize(model; show_every = 10);

# The initial spread is
spread(model)

# The final spread is
spread(model, U)

#=
!!! note

    The convergence thresholds is determined by the
    keyword arguments of [`localize`](@ref), e.g., `f_tol` for the tolerance on spread,
    and `g_tol` for the tolerance on the norm of spread gradient, etc. You can use stricter thresholds
    to further minimize a bit the spread.
=#

#=
## Truncate bands

To Wannierize the valence bands, we need to remove the conduction bands from the `model`,
i.e., keeping the first 7 bands (the second `1:7` means targeting 7 WFs)
=#
model_val = Wannier.truncate(model, 1:7, 1:7)
#=
In most cases, the initial gauge after truncation is often useless,
we can inspect the initial spread by
=#
spread(model_val)
#=
not particularly bad but this is mostly due to luck.

## Parallel transport

In such case, we run the [`parallel_transport`](@ref) which will construct a smooth gauge.

Before running PTG, let me assure you that indeed there is no initial projection:
we will generate a series of random unitary matrices, and run PTG starting from
those matrices.

However, to make the tutorial reproducible, we will use a fixed random seed.
=#
using Random
Random.seed!(12345)
R = Wannier.rand_gauge(
    eltype(model_val.gauges),
    n_bands(model_val),
    n_wannier(model_val),
    n_kpoints(model_val),
)
# and assign it to the `model_val`
model_val.gauges .= R;
# of course now we have totally destroyed the gauge 😈
spread(model_val)
# and we will ask `parallel_transport` to explicitly use our random matrices,
# by setting argument `use_U = true`,
U2, _ = parallel_transport(model_val; use_U = true)
#=
note the function returns a lit bit extra information which is irrelevant to this tutorial,
so we discard it by a `_`.

Then we inspect the new gauge
=#
spread(model_val, U2)

#=
## Fix gauge at first kpoint

However, the [`parallel_transport`](@ref) itself does not fix the gauge of the first kpoint,
which is arbitrary. We can fix it by maximal localizing w.r.t. a single (i.e. independent of kpoints)
`n_wann * n_wann` rotation matrix `W`. This is the `opt_rotate` path — in the
unified API it reads `localize(Variance(), model, WLayout())`, which hands the
`Problem` a single-W rotation [`Layout`](@ref) instead of a per-k-point gauge.
=#
model_val.gauges .= U2;
W = localize(Variance(), model_val, WLayout())
#=
This is convenient since the calculation is cheap, and helps evade local minimum.

Then let's rotate the input gauge by `W`,
=#
U3 = merge_gauge(U2, W);
#=
and inspect the new gauge,
=#
spread(model_val, U3)

#=
## Final maximal localization

Often it is helpful to run a final maximal localization that could further
smoothen the gauge,
=#
model_val.gauges .= U3;
U4 = localize(model_val; show_every = 10);
# and inspect the final gauge
spread(model_val, U4)

#=
## Band interpolation

Finally, let's have a look at the band interpolation.

Valence + conduction bands,
=#
using Spglib
import Brillouin
kpath = KPath(model_val)
kpi = kpoints(kpath)

model.gauges .= U;
tb = TightBindingModel(model)
E = interpolate(tb, kpi, BandEnergy()).band_energy

# and top valence band,
model_val.gauges .= U4;
tb_val = TightBindingModel(model_val)
E_val = interpolate(tb_val, kpi, BandEnergy()).band_energy
# and plot the band structure, which needs a Makie backend
using CairoMakie
fig, ax, plt = Wannier.get_bandplot(
    kpath, E, E_val;
    kwargs1 = (label = "val+cond",),
    kwargs2 = (label = "valence", linestyle = :dash),
)
fig

#=
Oh, no! The band interpolation is not working well 😰.

This is because we are using a very coarse kgrid!
Rerun with a finer kgrid and look at the differences.

## Wannierization of top valence band

Similarly, we can Wannierize only the top valence band, with PTG
=#
model_top = Wannier.truncate(model, [7], [1])
#=
note the `[1]` specifies which WF to be kept, but this does not matter
since we won't use the gauge from the previous `model.gauges`. We use
this `[1]` to specify that we only need 1 WF.

The initial spread is
=#
spread(model_top)
# with PTG,
U_top, _ = parallel_transport(model_top)
spread(model_top, U_top)
#=
In the single-band case, there is no need to run optimal rotation.
But we can still run maximal localization,
=#
model_top.gauges .= U_top;
U_top2 = localize(model_top)
spread(model_top, U_top2)
# and band interpolation
tb_top = TightBindingModel(model_top)
E_top = interpolate(tb_top, kpi, BandEnergy()).band_energy
# and compare
fig, ax, plt = Wannier.get_bandplot(
    kpath, E, E_top;
    kwargs1 = (label = "val+cond",),
    kwargs2 = (label = "top valence", linestyle = :dash),
)
fig

#=
Again, rerun with a finer kgrid and see the improvements of interpolation quality.

## Real space WF of the top valence band

To plot the WF, first keep only the 7th band in the `UNK` files of the dataset,
=#
Wannier.truncate_unk(dataset"MoS2", [7], "truncate")
# the new `UNK`s are stored in a subfolder `truncate`,
# now write the real space WF
write_realspace_wf("wjl", model_top; n_supercells = [3, 3, 1], unkdir = "truncate")
#=
and visualize the `wjl_00001.xsf` with your favorite tool, e.g., `vesta`.

Here we draw a slice through the plane of the Mo atoms. Read the WF back and
convert the fractional grid to Cartesian coordinates,
=#
xsf = read_xsf("wjl_00001.xsf");
X, Y, Z = Wannier.cartesianize_xyz(xsf.rgrid);
iMo = findfirst(==("42"), xsf.atoms)  # Mo, atomic number 42
z_Mo = xsf.atom_positions[iMo][3]
iz = argmin(abs.(Z[1, 1, :] .- z_Mo))

# then draw the WF on this slice, together with the Mo atoms of the supercell
x, y, w = vec(X[:, :, iz]), vec(Y[:, :, iz]), vec(xsf.W[:, :, iz])
w_max = maximum(abs, w)
a1, a2 = xsf.primvec[:, 1], xsf.primvec[:, 2]
atoms = [xsf.atom_positions[iMo] + i * a1 + j * a2 for i in -3:3 for j in -3:3]
## keep the atoms inside the (parallelogram) grid, using fractional coordinates
g = xsf.rgrid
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
#=
The `UNK` files of this dataset use a very coarse real space grid, hence the
jagged contours.
=#

#=
Now we have automated Wannierization of the valence manifold,
and the top valence band of MoS2, without any initial projection!
=#
