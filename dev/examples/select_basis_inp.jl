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

orb = WannierIO.read_orb(prefix * ".orb")
shells = Dict("In" => ["5s", "4d", "5p", "5d"], "P" => ["3s", "3p", "3d"])
for o in orb.orbitals[[1, 2, 7, 10, 15, 16, 19]]
    @printf("%-2s %-2s  l = %d  %d orbitals\n", o.species, shells[o.species][o.radial], o.l, 2 * o.l + 1)
end
length(orb.orbitals)

S = WannierIO.read_sao(prefix * ".isao").S
maximum(abs, S[:, :, 1] - I)

request_file = joinpath(root, "select_basis.toml")
print(read(request_file, String))

workdir = mktempdir()
out = joinpath(workdir, "selected")
selection = redirect_stdout(devnull) do
    select_basis(prefix, request_file; out_prefix = out)
end

group = only(selection.detached_groups)
(; group.bands, group.gap, group.removed)

chosen = selection.candidates[selection.selected]
chosen.combination

@printf(
    "%d functions, projectability %.2f, rms %.1f meV, max %.1f meV\n", n_wannier(chosen),
    chosen.projectability, 1000 * chosen.residual.rms, 1000 * chosen.residual.max
)

function read_table(path)
    data, header = readdlm(path, ','; header = true)
    return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
end
reference = read_table(joinpath(root, "reference", "selection.csv"))
(reference.n_wann[1], reference.residual_rms_meV[1], reference.residual_max_meV[1])

filter(startswith("selected"), readdir(workdir))

sm = read_w90_ibz(out)
U = read_u_mat(out * "_u_ibz.mat").U
tb = TightBindingModel(sm, U)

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

selection6 = select(6.0)

(selection6.outcome, reference.outcome[2])

selection8 = select(8.0)

selection8.message

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
