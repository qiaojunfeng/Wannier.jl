using Wannier
using Wannier.Datasets

model = read_w90(dataset"Si2_valence/Si2_valence")

(
    n_bands = n_bands(model),
    n_wannier = n_wannier(model),
    n_kpoints = n_kpoints(model),
    n_bvectors = n_bvectors(model),
    n_atoms = n_atoms(model),
    kgrid = kgrid(model),
)

(overlaps = size(model.overlaps), gauges = size(model.gauges), eigenvalues = size(model.eigenvalues))

(isisolated = isisolated(model), isentangled = isentangled(model))

objective = MarzariVanderbilt()

prob = Problem(model, objective)

model_entangled = read_w90(dataset"Si2/Si2")
(isentangled = isentangled(model_entangled), layout = Problem(model_entangled, objective).layout)

ws = prob.workspace

(MU = size(ws.MU), Mt = size(ws.Mt), GU = size(ws.GU), U = size(ws.U))

solver = OptimLBFGS(; max_iter = 4, g_tol = 1.0e-6)

gauges_before = copy(model.gauges);

result = solve(prob, solver);
U = result.solution;

spread(model, U)

spread(model)

model.gauges == gauges_before

U_driver = localize(model; max_iter = 4, g_tol = 1.0e-6)
U_manual = solve(Problem(model, MarzariVanderbilt()), OptimLBFGS(; max_iter = 4, g_tol = 1.0e-6)).solution
U_driver ≈ U_manual

W = localize(model, MarzariVanderbilt(), WLayout(); max_iter = 4)

size(W)

spread(model, merge_gauge(model.gauges, W))

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
