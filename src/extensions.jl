# Functions whose methods live in the package extensions: the plotting
# recipes (WannierMakieExt) and, in `band_topology/`, the band-representation
# analysis (WannierCrystallineExt). `__init__` registers the hint printed when
# one is called before its extension is loaded.

"""
    bandplot(kpath, eigenvals; kwargs...)

Plot the band structure given a `KPath` and the corresponding eigenvalues, an
`n_bands × n_kpoints` matrix such as the `band_energy` of
[`band_structure`](@ref) or the eigenvalues of [`read_w90_band`](@ref).
"""
function bandplot end

function bandplot! end

"""
Current Makie recipe does not allow setting up Axis labels and ticks.
This is a custom wrapper function to create the FigAxisPlot object and set the
labels and ticks, then call the bandplot! recipe to plot the bands.
"""
function get_bandplot end


"""
    projbandplot(kpath, eigenvals, projs, labels; kwargs...)

The `eigenvals` is an `n_bands × n_kpoints` matrix, as in [`bandplot`](@ref).
The `projs` is the `n_bands × n_projs × n_kpoints` projectability onto each
orbital, which can be obtained from the gauge matrices by
```julia
projs = Wannier.projectability(gauges)
```
"""
function projbandplot end

function projbandplot! end

function get_projbandplot end

function __init__()
    return Base.Experimental.register_error_hint(MethodError) do io, exc, argtypes, kwargs
        if exc.f in [bandplot, bandplot!, get_bandplot, projbandplot, projbandplot!, get_projbandplot]
            if isempty(methods(exc.f))
                print(io, "\n$(exc.f) has no methods, yet. Makie has to be loaded for the plotting extension to be activated. Run `using Makie`, `using CairoMakie`, `using GLMakie` or any other package that also loads Makie.")
            end
        end
        band_representation_functions = [
            standard_setting, wyckoff_position, bloch_irreps, induced_irreps, decompose_band_representation,
            classify_band_topology, site_irreps, decompose_site_orbitals, suggest_projections, projection_options, kpath_irreps,
            compatibility_relations, kpoint_label, kpoint_locus,
        ]
        if exc.f in band_representation_functions
            if isempty(methods(exc.f))
                print(io, "\n$(exc.f) has no methods, yet. Run `using Crystalline, Spglib` to activate the band-representation extension.")
            end
        end
    end
end
