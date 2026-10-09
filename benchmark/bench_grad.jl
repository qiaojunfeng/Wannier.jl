module BenchGrad

    using BenchmarkTools
    using Wannier
    using Wannier.Datasets

    SUITE = BenchmarkGroup()

    model = read_w90(dataset"Si2/Si2")
    kstencil = model.kstencil
    overlaps = model.overlaps
    gauges = model.gauges

    ws = Wannier.Workspace(model)
    Wannier.compute_MU_UtMU!(ws, kstencil, overlaps, gauges)
    SUITE["_omega_grad!"] = @benchmarkable Wannier._omega_grad!($(ws.GU), $kstencil, $overlaps, $ws)

end  # module

BenchGrad.SUITE
