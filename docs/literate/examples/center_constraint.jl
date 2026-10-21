# # Constraining Wannier function centers

#=
```@meta
CurrentModule = Wannier
```
=#

#=
The matrix manifold based view point of Wannierization provides a transparent
way to apply constraint on WF centers, during both disentanglement and maximal
localization. Instead of localizing the MV spread functional, we optimize

```math
\Omega_r = \Omega + \lambda(\langle \bm{r} \rangle - \bm{r}_0)^{2},
```

where ``\lambda`` is a Lagrange multiplier, and ``r_0`` is the desired center.

In this tutorial, we will start from the `s, p` initial projections of
silicon valence + conduction bands, add WF center penalty, to force the
WFs to be centered at the bond centers, i.e., bonding and anti-bonding orbitals.

## Outline

1. construct a [`Model`](@ref), by reading the `win`, `amn`, `mmn`, and `eig` files
2. localize without WF center penalty — `localize(model)`
3. localize with WF center penalty — `localize(model, ConstrainedCenters(MarzariVanderbilt(), r0, λ))`
=#

# ## Preparation
# Load the package
using Wannier
using Wannier.Datasets
using Wannier: Vec3

#=
## Model construction

We will use the [`read_w90`](@ref) function to read the
`win`, `amn`, `mmn`, and `eig` files, and construct a [`Model`](@ref) that abstracts the calculation
=#
model = read_w90(dataset"Si2/Si2")

#=
## Localization without center penalty

First let's localize the valence + conduction manifold, without any WF
center penalty.
=#
U = localize(model);
# Now we arrive at `s, p` WFs centered at atom centers.

#=
## Localization with center penalty

The bond centers are the midpoints between the 1st Si atom and its four
nearest neighbors, i.e. periodic images of the 2nd atom. [`find_neighbors`](@ref)
returns the atom itself first, so we ask for 5 neighbors and drop the 1st,
=#
(; lattice, atom_positions) = model.crystal
distances, indices, translations = find_neighbors(lattice, atom_positions, 5, atom_positions[1])
# the four neighbors all sit at the Si--Si bond length (Å),
distances[2:5]
# and the bond centers are the midpoints, in Cartesian coordinates (Å),
bond_centers = map(zip(indices[2:5], translations[2:5])) do (i, t)
    Vec3(lattice * (atom_positions[1] + atom_positions[i] + t) / 2)
end

#=
We target each bond center with two WFs, the bonding and the anti-bonding
combination,
=#
r0 = [bond_centers; bond_centers]

#=
We use `1.0` as the Lagrange multiplier,
=#
λ = 1.0

#=
The fused penalty-aware spread + gradient is exposed through the
[`ConstrainedCenters`](@ref) objective. Running [`localize`](@ref) on it
dispatches to the same LBFGS driver used for the plain variance case, only
with the WF-center penalty folded into every `fg!` sweep.
=#
U1 = localize(model, ConstrainedCenters(MarzariVanderbilt(), r0, λ); show_every = 50);

#=
Inspect the final base spread and centers
=#
spread(model, U1)

#=
The WFs are now positioned where we want, giving 4 degenerate bonding WFs
and 4 degenerate anti-bonding WFs. The base spread is typically smaller than
the plain `s, p` disentanglement case because these are
bonding/anti-bonding combinations. 🎉
=#
