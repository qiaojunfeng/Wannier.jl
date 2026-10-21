module BenchMaxloc

    using BenchmarkTools
    using Wannier
    using Wannier.Datasets

    SUITE = BenchmarkGroup()

    model = read_w90(dataset"Si2_valence/Si2_valence")

    # just run 10 iterations (ULayout path — isolated bands)
    SUITE["localize"] = @benchmarkable localize($model, max_iter = 10)

    # one objective-and-gradient evaluation, as the solver calls it
    prob = Wannier.Problem(model, Wannier.MarzariVanderbilt())
    U = initial_variables(prob)
    G = similar(U)
    SUITE["fg!"] = @benchmarkable objective_and_gradient!($G, $prob, $U)

end  # module

BenchMaxloc.SUITE
