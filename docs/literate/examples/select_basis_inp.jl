# # Selecting a basis from a superset: InP

#=
```@meta
CurrentModule = Wannier
```
=#

#=
Which orbitals make a good Wannier basis for the bands up to some energy?
The valence shells of the atoms are the first guess, but the answer depends
on how far up the bands should be reproduced, and the shells that have to be
added first are not obvious from chemistry.

[`select_basis`](@ref) turns the question into a search. One projection run
supplies a *superset* of pseudo-atomic orbitals, more than any basis needs.
The search enumerates the symmetry-adapted bases that can be recombined from
it, localizes them, and returns the smallest one that reproduces the DFT
bands of a target window within a tolerance. No candidate needs a new
`pw2wannier90.x` run.

This tutorial runs it on zincblende InP. We will

1. look at the superset and at the overlaps between its orbitals,
2. select a basis for the bands up to 2 eV above the conduction-band minimum,
3. interpolate the bands with the selected basis,
4. raise the window, and read what the search reports when the mesh, and
   then the superset, are no longer enough.

Every number below is compared with the `reference/` folder of the dataset.
=#

# ## Preparation
using Wannier
using Wannier.Datasets
using LinearAlgebra
using Printf
using DelimitedFiles
import WannierIO, TOML
import Crystalline, Spglib
using CairoMakie

root = dataset"InP"
prefix = joinpath(root, "InP")
readdir(root)

#=
The dataset holds the IBZ files of 30 bands on the 8 × 8 × 8 mesh (29
irreducible kpoints), from one `pw2wannier90.x` run with `atom_proj`. Beside
the usual files there are two that describe the projectors themselves.

`InP.orb` lists them, one per column of the `.iamn`:
=#
orb = WannierIO.read_orb(prefix * ".orb")
shells = Dict("In" => ["5s", "4d", "5p", "5d"], "P" => ["3s", "3p", "3d"])
for o in orb.orbitals[[1, 2, 7, 10, 15, 16, 19]]
    @printf("%-2s %-2s  l = %d  %d orbitals\n", o.species, shells[o.species][o.radial], o.l, 2 * o.l + 1)
end
length(orb.orbitals)

#=
These are 23 pseudo-atomic orbitals. The pseudopotential files carry only In
5s, 5p, 4d and P 3s, 3p; the In 5d and P 3d shells come from the `pao` tool
of PseudoAtomicOrbitals.jl, which writes every shell of the superset in one
format.

`InP.isao` holds the overlaps ``S_{ij}(\mathbf{k}) = ⟨φ_{i\mathbf{k}}|\hat{S}|φ_{j\mathbf{k}}⟩``
of the projectors at each irreducible kpoint. Orbitals on neighbouring atoms
overlap, so ``S`` is far from the identity:
=#
S = WannierIO.read_sao(prefix * ".isao").S
maximum(abs, S[:, :, 1] - I)

#=
The projectability of a Bloch state onto a set of non-orthogonal orbitals is
``A S^{-1} A^†``, not ``A A^†``. With the `.isao` next to the projections,
`select_basis` uses this metric; without it, it falls back to the overlaps
seen inside the bands of the file.
=#

# ## The request
#=
The search is driven by a request file, the same one the command line takes
(`wannier select-basis InP select_basis.toml`):
=#
request_file = joinpath(root, "select_basis.toml")
print(read(request_file, String))

#=
- `target` is the window to reproduce, here every band up to 2 eV above the
  conduction-band minimum, and `outer` the states the Wannier functions may
  mix.
- `reference_bands` names the DFT bands on a path, in the Wannier90 band
  format. A basis is judged on these kpoints, which lie between the points
  of the mesh.
- `tolerance` is the acceptable error on the target states.
- `superset` names the shell of each radial function of the `.orb`, and the
  shells that may be detached as semicore.
=#

# ## Selecting a basis
workdir = mktempdir()
out = joinpath(workdir, "selected")
selection = redirect_stdout(devnull) do
    select_basis(prefix, request_file; out_prefix = out)
end

#=
The search selected 12 functions, and it localized only this one basis.

Before the search, the five In 4d bands were recognized as a *detached
group*: bands separated by a gap from everything above and carried by the In
4d orbitals alone. They are taken out together with those orbitals:
=#
group = only(selection.detached_groups)
(; group.bands, group.gap, group.removed)

#=
The candidates are then tried in an order that favours the smallest basis
whose frozen states lie almost entirely inside it (a projectability of at
least 0.9). The basis that came first is
=#
chosen = selection.candidates[selection.selected]
chosen.combination

#=
that is, on each atom the s orbital (``A_1``), the p orbitals (``T_2``) and
the ``E`` doublet of the d shell, ``d_{z^2}`` and ``d_{x^2-y^2}``. The sp³
basis of 8 functions is a candidate too, but its frozen states are only 73 %
inside it; the two d doublets raise that to 96 %:
=#
@printf(
    "%d functions, projectability %.2f, rms %.1f meV, max %.1f meV\n", n_wannier(chosen),
    chosen.projectability, 1000 * chosen.residual.rms, 1000 * chosen.residual.max
)

# The reference values of the dataset:
function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
reference = read_table(joinpath(root, "reference", "selection.csv"))
(reference.n_wann[1], reference.residual_rms_meV[1], reference.residual_max_meV[1])

#=
So the first d orbitals a basis of InP needs are not a whole d shell but its
``E`` doublets, on both atoms: four functions on top of sp³.
=#

# ## Using the selected basis
#=
`select_basis` writes the IBZ files of the selected basis under `out_prefix`,
with its gauge, so that any other tool can go on from there:
=#
filter(startswith("selected"), readdir(workdir))

#-
sm = read_w90_ibz(out)
U = read_u_mat(out * "_u_ibz.mat").U
tb = TightBindingModel(sm, U)

#=
The reference bands are those of the request. We interpolate on the same
kpoints and compare:
=#
dft_kpoints = WannierIO.read_w90_band_kpt(joinpath(root, "qe_band.kpt")).kpoints
E_dft = WannierIO.read_w90_band_dat(joinpath(root, "qe_band.dat")).eigenvalues
E_tb = interpolate(tb, BandEnergy(), dft_kpoints).band_energy

E_ref = TOML.parsefile(request_file)["energy"]["reference"]
fig = Figure(; size = (800, 450))
ax = Axis(fig[1, 1]; xlabel = "kpoint along Γ–X–U, K–Γ–L–W–X", ylabel = "E − E(CBM) (eV)")
for n in axes(E_dft, 1)
    lines!(ax, E_dft[n, :] .- E_ref; color = :gray60, linewidth = 2.5, label = n == 1 ? "DFT" : nothing)
end
for n in axes(E_tb, 1)
    lines!(ax, E_tb[n, :] .- E_ref; color = :crimson, linestyle = :dash, label = n == 1 ? "12 functions" : nothing)
end
hlines!(ax, [2.0]; color = :black, linestyle = :dot, label = "top of the target window")
ylims!(ax, -13, 8)
axislegend(ax; position = :rb)
fig

#=
Below the dotted line the interpolated bands lie on the DFT ones. The In 4d
bands, detached before the search, are not part of the basis.
=#

# ## Raising the window
#=
The same request with a higher target shows the two ways a search can end
without a basis. We only change `target`:
=#
function select(target_max)
    request = TOML.parsefile(request_file)
    request["energy"]["target"] = [-Inf, target_max]
    request["reference_bands"]["prefix"] = joinpath(root, "qe")
    file = joinpath(workdir, "target_$(target_max).toml")
    open(io -> TOML.print(io, request), file, "w")
    return redirect_stdout(devnull) do
        select_basis(prefix, file; out_prefix = joinpath(workdir, "target_$(target_max)"))
    end
end

# Up to 6 eV:
selection6 = select(6.0)

#=
Eight bases of 13 to 18 functions were localized and none passes, although
each one contains the frozen states and converged. The frozen states are
reproduced exactly at the mesh points, so the remaining error is that of the
interpolation between them: each candidate has the status `mesh_too_coarse`.
A larger basis would not help; a denser mesh would. On a 12 × 12 × 12 mesh
the same request selects 16 functions.

The search stops after eight failures (`max_failures`), with candidates left
untested, hence the outcome:
=#
(selection6.outcome, reference.outcome[2])

# Up to 8 eV:
selection8 = select(8.0)

#=
Here the search does not start. One band inside the window, at ``Γ``, has
almost no weight on any of the 23 orbitals, so no basis made from them can
hold it. The message names the band and the kpoint: the superset has to
grow, not the basis.
=#
selection8.message

#=
## Summary

- One projection run on a superset of pseudo-atomic orbitals, with its
  `.orb` and `.isao`, is enough to compare every basis that can be
  recombined from it.
- For InP up to 2 eV above the conduction-band minimum, the answer is sp³
  plus the ``E`` doublets of the In 5d and P 3d shells: 12 functions, 1.4 meV
  rms on the 8 × 8 × 8 mesh.
- When no basis passes, the report says why: candidates that are
  `mesh_too_coarse` ask for a denser mesh, the outcome
  `projector_outside_superset` for more orbitals in the superset.
=#
