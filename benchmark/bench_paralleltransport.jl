module BenchParalleltransport

    using BenchmarkTools
    using Wannier
    using Wannier.Datasets

    SUITE = BenchmarkGroup()

    model = read_w90(dataset"Si2_valence/Si2_valence")

    SUITE["parallel_transport"] = @benchmarkable parallel_transport($model)

end  # module

BenchParalleltransport.SUITE
