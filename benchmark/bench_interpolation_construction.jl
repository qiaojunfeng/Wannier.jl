module BenchInterpolationConstruction

    using BenchmarkTools
    using Wannier
    using Wannier.Datasets

    SUITE = BenchmarkGroup()

    model = read_w90(dataset"Si2_valence/Si2_valence")

    SUITE["Wigner-Seitz"] =
        @benchmarkable InterpolationModel($model; Rspace_scheme = WignerSeitz())
    SUITE["minimum distance"] =
        @benchmarkable InterpolationModel($model; Rspace_scheme = MinimumDistance())

end  # module

BenchInterpolationConstruction.SUITE
