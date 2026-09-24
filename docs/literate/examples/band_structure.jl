# # Wannier interpolation of band structure

#=
```@meta
CurrentModule = Wannier
```
=#

#=
In this tutorial, we will use Wannier interpolation to compute the band structure
of silicon valence + conduction bands. A bit different from previous tutorials, we will

1. Construct a [`Model`](@ref) by reading the `win`, `mmn`, `eig`, and `chk` files
2. Construct an [`TightBindingModel`](@ref) from the `Model`
3. Request [`BandEnergy`](@ref) through [`interpolate`](@ref)
4. Read wannier90 interpolated `band.dat` and compare with our interpolated bands
=#

# ## Preparation
# Load the package
using Wannier
using Wannier.Datasets

#=
## Model construction

We will use [`read_w90`](@ref) with its `chk` keyword to read the `win`,
`mmn`, `eig`, and `chk` files, so that the U matrix is already the optimized one.
=#
model = read_w90(dataset"Si2/Si2"; chk = dataset"Si2/outputs/Si2.chk")

# and check the spread to make sure our `Model` is sensible
spread(model)

# Construct the persistent interpolation model. This transforms the Hamiltonian
# into a compact real-space representation once; subsequent observable requests
# reuse it.
tb = TightBindingModel(model)

#=
!!! tip

    `Model` stores the sampled quantities needed for Wannierization, whereas
    `TightBindingModel` stores the resulting real-space operators. Additional
    physical operators can be constructed on the same real-space domain and
    evaluated together without changing either data model.

## Band-structure kpoint path

There are two possible ways to generate a kpath for band-structure interpolation.

### From `win` file `kpoint_path` block

First read the `win` file,
=#
win = read_win(dataset"Si2/Si2.win")
# the returned `win` is an `OrderedDict` that contains all the input tags in the `win` file.
#
# Then generate a `KPath` based on the reciprocal lattice and the `kpoint_path` block.
# The path stores the labeled corners and a division count per segment;
# 100 points along the first segment matches Wannier90's default spacing.
kpath = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"]; n_points_first_segment = 100)

#=
### Auto generate kpath from lattice

Another approach is to auto-generate a kpath from the crystal structure
stored in the `Model` (uses spacegroup symmetry via `Brillouin.jl` and `Spglib.jl`):
=#
using Spglib
import Brillouin
kpath_auto = KPath(model; n_points_first_segment = 100)

#=
## Band interpolation

Request the band energy at all points on the path:
=#
result = interpolate(tb, kpoints(kpath), BandEnergy())

#=
The named result keeps k point as its final axis: `result.band_energy` is an
`n_bands × n_kpoints` matrix, the layout the plotting and IO functions take.
=#
E = result.band_energy

#=
## Plotting band structure

### Saving interpolated band

You can save the result to the same format
as `Wannier90` `band.dat`, by
=#
write_w90_band("wjl", kpath, E)
#=
where `wjl` is the prefix of the output,
i.e., written files are
- `wjl_band.kpt`
- `wjl_band.dat`
- `wjl_band.labelinfo.dat`
=#

#=
### Visualization in the Julia world

Instead of saving, you can also plot the band structure using the
[`Wannier.get_bandplot`](@ref) function, which is activated by loading any
Makie backend:
=#
using CairoMakie

# then plot the band structure by
fig, ax, plt = Wannier.get_bandplot(kpath, E; fermi_energy = win["fermi_energy"])
fig

#=
## Comparing band structures

Now we load the `Wannier90` interpolated band,
to compare between the two codes,
=#
kpath_w90, E_w90 = read_w90_band(dataset"Si2/outputs/MDRS/Si2", reciprocal_lattice(model))
#=
!!! tip

    Passing `recip_lattice` to [`read_w90_band`](@ref) returns a
    `(KPath, Matrix{Float64})` pair ready for plotting.
    Without it, the function returns verbose raw data.

The two-argument form of [`Wannier.get_bandplot`](@ref) overlays both band structures:
=#
fig, ax, plt = Wannier.get_bandplot(
    kpath_w90, E_w90, E;
    kwargs1 = (label = "Wannier90",),
    kwargs2 = (label = "Wannier.jl", linestyle = :dash),
)
fig

# Finally, compare with DFT bands from the QE XML output, which stores one
# eigenvalue vector per kpoint; `reduce(hcat, ...)` stacks them into a matrix
using QuantumEspressoIO
qe = QuantumEspressoIO.read_pw_xml(dataset"Si2/outputs/qe_bands.xml")
fig, ax, plt = Wannier.get_bandplot(
    kpath_w90, reduce(hcat, qe.eigenvalues), E;
    kwargs1 = (label = "QE DFT",),
    kwargs2 = (label = "Wannier.jl", linestyle = :dash),
)
fig
#=
As expected, the Wannier-interpolated band structures nicely reproduce
DFT bands.
=#

#=
Well done! You have finished the first Wannier interpolation 🥳.
=#
