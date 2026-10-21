module BenchDisentangle

    using BenchmarkTools
    using Wannier
    using Wannier.Datasets

    SUITE = BenchmarkGroup()

    model = read_w90(dataset"Si2/Si2")
    layout = Wannier.XYLayout()
    SUITE["initial XY variables"] =
        @benchmarkable Wannier.initial_variables($model, $layout)

    XY = Wannier.initial_variables(model, layout)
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

    # one objective-and-gradient evaluation, as the solver calls it
    prob = Wannier.Problem(model, Wannier.MarzariVanderbilt())
    XYbuf = copy(XY)
    SUITE["fg!"] = @benchmarkable objective_and_gradient!($G, $prob, $XYbuf)

end  # module

BenchDisentangle.SUITE
