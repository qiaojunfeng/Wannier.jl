module BenchDisentangle

    using BenchmarkTools
    using Wannier
    using Wannier.Datasets

    SUITE = BenchmarkGroup()

    model = read_w90(dataset"Si2/Si2")
    layout = Wannier.XYLayout()
    SUITE["initial XY parameters"] =
        @benchmarkable Wannier.initial_parameters($model, $layout)

    XY = Wannier.initial_parameters(model, layout)
    workspace = Wannier.Workspace(model)
    SUITE["assemble compact XY gauge"] =
        @benchmarkable Wannier.assemble_gauge!($model, $layout, $XY, $workspace)
    Wannier.assemble_gauge!(model, layout, XY, workspace)
    workspace.GU .= workspace.U
    G = similar(XY)
    SUITE["pull back compact XY gradient"] =
        @benchmarkable Wannier.pullback_gradient!($G, $model, $layout, $workspace)

    # end-to-end XYLayout path — 10 iterations
    SUITE["localize"] = @benchmarkable localize($model, max_iter = 10)

    # fused fg! closure, one call
    # Note: `_optimizer_callback` is private (for internal use) but exposed here for
    # low-level micro-benchmarking the kernel. Public API routes through localize().
    prob = Wannier.Problem(model, Wannier.Variance())
    fg! = Wannier._optimizer_callback(prob)
    XYbuf = copy(XY)
    SUITE["fg!"] = @benchmarkable $fg!(1.0, $G, $XYbuf)

end  # module

BenchDisentangle.SUITE
