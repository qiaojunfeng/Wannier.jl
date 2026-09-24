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
The `projs` is the projectability onto each orbital, i.e., a real-valued vector
of matrices, can be obtained from the gauge matrices by
```julia
nprojs = size(gauges[1], 2)
projs = Wannier.projectability(gauges)
```
"""
function projbandplot end

function projbandplot! end

function get_projbandplot end
