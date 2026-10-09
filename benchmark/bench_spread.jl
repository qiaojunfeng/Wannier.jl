module BenchSpread

    using BenchmarkTools
    using Wannier
    using Wannier.Datasets

    SUITE = BenchmarkGroup()

    model = read_w90(dataset"Si2/Si2")
    kstencil = model.kstencil
    overlaps = model.overlaps
    gauges = model.gauges

    SUITE["spread"] = @benchmarkable spread($kstencil, $overlaps, $gauges)

    ws = Wannier.Workspace(model)
    Wannier.compute_MU_UtMU!(ws, kstencil, overlaps, gauges)
    SUITE["_omega!"] = @benchmarkable Wannier._omega!($kstencil, $overlaps, $ws)

end  # module

BenchSpread.SUITE
