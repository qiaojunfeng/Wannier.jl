"""
High-level workflows that read input files and write output files, so the
most common operations need no knowledge of the core API. Each one marked
[`@command`](@ref) is also a subcommand of the `wannier` command line, see
[`main`](@ref).
"""
module Tools

using Dates: now
using Printf: @printf
using DocStringExtensions
using LinearAlgebra
using PrecompileTools: @setup_workload, @compile_workload
using ..Wannier
using ..Wannier: Model

include("command.jl")

# In the order of a Wannierization, which is the order `wannier --help` lists
# the commands in: the inputs of the DFT runs (the nnkp for pw2wannier90.x,
# the band path for pw.x), the band subsets and the full-mesh files of the
# pw2wannier90.x outputs, the localization, then what is computed from the gauge
include("nnkp.jl")
include("band_kpath.jl")
include("reconstruct.jl")
include("extract_bands.jl")
include("localize.jl")
include("select_basis.jl")
include("remix_manifolds.jl")
include("spread.jl")
include("tight_binding_model.jl")
include("tb2hr.jl")
include("band_structure.jl")
include("fermi_energy.jl")
include("fermi_surface.jl")

# The command line on a synthetic Kane-Mele `_tb.dat`, so the first `wannier`
# call does not compile the parsing, the tb reader and the interpolation
@setup_workload begin
    tb = TightBindingModel(Wannier.AnalyticModels.KaneMele())
    hamiltonian = tb.operators.hamiltonian
    n_wann, _, n_Rvecs = size(hamiltonian.coefficients)
    # `_tb.dat` also stores the Berry connection, which is zero here
    berry_connection = Wannier.WannierOperator(
        zeros(ComplexF64, n_wann, n_wann, 3, n_Rvecs),
        Wannier._BerryConnectionLaw(), tb.Rspace; hermitian = true,
    )
    tb = TightBindingModel(
        tb.crystal, tb.centers, tb.Rspace, (; hamiltonian, berry_connection), nothing
    )
    directory = mktempdir()
    prefix = joinpath(directory, "kane_mele")
    write_w90_tb(prefix, tb)
    @compile_workload begin
        redirect_stdout(devnull) do
            main(["--help"])
            main(["fermi-surface", "--help"])
            main(["fermi-surface", prefix, "--kgrid=3,3,3", "--out-prefix=$prefix"])
        end
    end
    rm(directory; recursive = true)
end

end
