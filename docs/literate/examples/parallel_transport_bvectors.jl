# # Parallel transport using custom ``b``-vectors

#=
```@meta
CurrentModule = Wannier
```
=#

#=
In this tutorial, we will Wannierize a single isolated band of CuBr2,
by constructing the parallel transport gauge (PTG).

!!! warning "Model reconstruction uses low-level fields"
    The `Wannier.Model(...)` reconstruction below deliberately exposes the
    overlap-stencil fields because replacing that stencil is the subject of this
    tutorial. Ordinary interpolation does not require those details.

However, the CuBr2 system has a special set of b-vectors: some nearest neighbors
are not included. This breaks the requirement of the PTG, since it needs the
overlap matrices of nearest neighbors along 6 directions. Therefore, we need to
generate a custom set of b-vectors, write them to a `nnkp` file, rerun
`pw2wannier90.x`, and use the new `mmn` file to construct the PTG.

!!! warning

    The generated b-vectors do not satisfy the completeness condition, therefore
    it should not be used to compute the spread and other physical operators.

## Outline

1. construct a [`Model`](@ref), by reading the `win`, `amn`, `mmn`, and `eig` files
2. generate a new set of b-vectors containing only the 6 directions
3. write the new b-vectors to a `nnkp` file
4. launch `pw2wannier90.x` to compute a new `mmn` file
5. read the new `mmn` file, and construct the PTG
6. use the PTG gauge matrices in the `Model`
7. maxiaml localize to smoothen the gauge
8. interpolate band structure
=#

# ## Preparation
# Load the package
using Wannier
using Wannier.Datasets
using QuantumEspressoIO
using WannierPlots

#=
## Model construction

We will use the [`read_w90`](@ref) function to read the
`win`, `amn`, `mmn`, and `eig` files, and construct a [`Model`](@ref)

!!! tip

    Before you do the actual calculations, if you don't know the kpath of your
    structure, you can use the following functions to auto generate a kpath
    ```julia
    win = read_win("CuBr2.win")
    kp = KPath(Crystal(win); n_points_first_segment = 100)
    WannierIO.write_w90_band_kpt_labelinfo("CuBr2", kp)
    ```
    The outputs are two files: `CuBr2_band.kpt` and `CuBr2_band.labelinfo.dat`,
    which are exactly in the same format as the `Wannier90` output bands, you
    can inspect these two files and use them to populate the `kpoint_path` block
    in the `win` file, or the `K_POINTS` block in the `pw.x` bands calculation.
=#
model = read_w90(dataset"CuBr2/CuBr2")

#=
!!! note

    This is a simple system, you can even get good WFs with a simple
    `localize(model)`. However, we will use this tutorial to demonstrate
    the method to overcome the b-vector problem in PTG.
=#

# The initial spread is
spread(model)

#=
## Custom b-vectors

As shown here, the b-vectors are a bit strange that some nearest neighbors are not included,
=#
using PlotlyJS
WannierPlots.plot(model.bvectors)

# thus we need to use a different set of b-vectors, which simply includes all the
# 6 nearest neighbors.
bvectors_nn = Wannier.generate_bvectors_nearest(model.kpoints, model.recip_lattice)
WannierPlots.plot(bvectors_nn)

# now write to a new `nnkp` file
n_wann = model.n_wann
exclude_bands = collect(1:16)
Wannier.write_nnkp("CuBr2_nn.nnkp", bvectors_nn, n_wann, exclude_bands)

#=
now we can run `pw2wannier90.x` to generate a new `mmn` file.
A template input file for `pw2wannier90.x` is provided here

```fortran
&INPUTPP
    outdir = './out/'
    prefix = 'cubr2'
    seedname = 'CuBr2_nn'
    write_amn = .false.
    write_eig = .false.
    scdm_proj = .true.  ! this is useless, but we need it to avoid p2w error
/
```
=#

#=
## Parallel transport

Now, we load the new `mmn` file, and construct a new [`Model`](@ref)
=#
M_nn, _, _ = read_mmn("CuBr2_nn.mmn");
model_nn = Wannier.Model(
    model.crystal,
    model.kgrid,
    model.kpoints,
    bvectors_nn,
    model.frozen_bands,
    M_nn,
    model.gauges,
    model.E,
)

# finally, we run parallel transport
U, _ = parallel_transport(model_nn)

#=
Since the b-vectors are not complete, computing spread on top of `model_nn`
is meaningless, we assign back the gauge matrices to `model`
=#
model.gauges .= U;

# and the new spread is
spread(model)

# then further maximal localize it
U = localize(model)
model.gauges .= U;
spread(model)

#=
## Band interpolation

Finally, let's have a look at the band interpolation.

First load the QE band structure
=#
kpoints_qe, E_qe = QuantumEspressoIO.read_band_dat(dataset"CuBr2/outputs/qe_bands.dat");
# the Fermi energy from scf calculation
ef = 4.6459

# Force using `kpoint_path` in `win` file
win = read_win(dataset"CuBr2/CuBr2.win")
# the QE bands use 50 points per segment, so we use 50 here as well
kpath = KPath(
    reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"];
    n_points_first_segment = 50,
)

tb = TightBindingModel(model)

# interpolate band structure
E = collect.(eachcol(interpolate(tb, Wannier.kpoints(kpath), BandEnergy()).band_energy))

# plot band difference
fig, ax, plt = Wannier.get_bandplot(
    kpath, E_qe, E;
    kwargs1 = (label = "QE",),
    kwargs2 = (label = "Wannier.jl", linestyle = :dash),
    fermi_energy = ef,
)
fig

#=
That's all!
=#
