@testmodule CsSnI3Selection begin
    # select_basis on the CsSnI3 superset (Cs 6s 5d, Sn 5s 5p, I 5p): the three
    # bases of test/integration/cssni3.jl compete for one shared window, the
    # gap edges 3.0-5.6 eV, against the DFT band path.
    using Wannier, Wannier.Datasets, WannierIO
    import Crystalline, Spglib
    using QuantumEspressoIO: read_pw_xml
    export superset, projections, candidates, reference, select, TARGET, OUTER

    root = dataset"CsSnI3"
    prefix(mesh) = joinpath(root, "k$mesh", "CsSnI3")
    superset(mesh) = read_w90_ibz(prefix(mesh); orthonormalize_projections = false)
    projections = read_nnkp(prefix(4) * ".nnkp").projections
    win = read_win(prefix(4) * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    const TARGET, OUTER = (3.0, 5.6), (-6.0, 9.0)
    bands = bloch_irreps(superset(4), setting; window = OUTER)
    # Sn s p (4), I p + Sn p (12), Sn s p + I p (13)
    candidates = [
        suggest_projections(only(decompose_band_representation(bands; frozen, dimension)), setting)
            for (frozen, dimension) in ((TARGET, nothing), ((-1.0, 5.6), 12), ((-6.0, 5.6), nothing))
    ]
    qe = read_pw_xml(joinpath(root, "outputs", "qe_bands.xml"))
    # the 12 semicore bands of the DFT run are not in the export
    reference = (; kpoints = qe.kpoints, E = qe.eigenvalues, bands = 13:40)
    select(mesh, list = candidates; kwargs...) = select_basis(
        superset(mesh), projections, list, reference.kpoints, reference.E;
        target_window = TARGET, outer_window = OUTER, atol_rms = 0.01, atol_max = 0.08,
        reference_bands = reference.bands, max_iter = 3000, g_tol = 1.0e-6,
        # the smallest basis that passes with hard windows and no margin, not the defaults
        order = :dimension, projectability_weight = nothing, frozen_margin = 0, kwargs...,
    )
end

@testitem "select_basis on CsSnI3: the mesh decides between 4 and 12 functions" setup = [CsSnI3Selection] begin
    # 4^3: the 4-function basis is feasible but fails the residual; the search
    # goes on to 12 functions and stops there
    coarse = select(4)
    @test coarse.outcome === :selected
    @test n_wannier.(coarse.candidates) == [4, 12, 13]
    @test [c.status for c in coarse.candidates] == [:mesh_too_coarse, :passed, :not_run]
    @test coarse.selected == 2 && coarse.smallest_feasible_dimension == 4
    @test occursin("4 functions are feasible but the mesh is too coarse", coarse.message)
    sn_sp, i_sn = coarse.candidates
    @test sn_sp.converged && sn_sp.residual.rms > 0.1 && isnothing(sn_sp.gauges)
    @test isfeasible(sn_sp.feasibility)
    # the frozen states carry much I 5p weight: a low projectability does not
    # disqualify the Sn basis
    @test sn_sp.projectability < 0.3 < i_sn.projectability
    @test i_sn.residual.rms < 0.01 && i_sn.residual.max < 0.08
    @test size(i_sn.gauges) == (28, 12, n_kpoints(superset(4)))
    @test i_sn.covariance_residual < 1.0e-6
    # the worst kpoint is a reference kpoint off the mesh
    @test i_sn.residual_max_kpoint in Wannier.Vec3{Float64}.(reference.kpoints)
    @test !all(isinteger, 4 .* i_sn.residual_max_kpoint)
    # the superset spans the frozen states
    @test minimum(coarse.superset_projectability[coarse.frozen_states]) > 0.9
    @test coarse.target_states == coarse.frozen_states
    @test maximum(count(coarse.frozen_states; dims = 1)) == 4

    # 12^3: the 4-function basis passes, the larger ones are not localized
    fine = select(12)
    @test fine.outcome === :selected && fine.selected == 1
    @test [c.status for c in fine.candidates] == [:passed, :not_run, :not_run]
    @test fine.candidates[1].residual.rms < 0.01
    @test fine.candidates[1].Ω.Ω ≈ 27.7 atol = 0.2
end

@testitem "select_basis on CsSnI3: outcomes without a selection" setup = [CsSnI3Selection] begin
    using WannierIO
    # tolerances no basis meets on 4^3: the search reports the mesh
    strict = select(4; atol_rms = 1.0e-5, atol_max = 1.0e-5)
    @test strict.outcome === :mesh_too_coarse && isnothing(strict.selected)
    @test all(c -> c.status === :mesh_too_coarse, strict.candidates)
    @test strict.smallest_feasible_dimension == 4
    # the bands of the export end below the top of the outer window
    short = select(4; outer_window = (-6.0, 40.0))
    @test short.outcome === :insufficient_band_coverage && isempty(short.candidates)
    @test short.limiting_kpoint isa Int
    # an outer window that holds fewer states at one kpoint than are frozen at another
    narrow = select(4; target_window = (-6.0, 5.6), outer_window = (-6.0, 5.7))
    @test narrow.outcome === :outer_window_too_narrow && isempty(narrow.candidates)
    @test occursin("raise its upper edge", narrow.message)
    # an orbital the superset does not hold, and a basis too small for the window
    sn_d = [
        WannierIO.HydrogenOrbital(; center = [0.5, 0.5, 0.5], n = 1, l = 2, m, α = 1.0, zaxis = [0.0, 0, 1], xaxis = [1.0, 0, 0])
            for m in 1:5
    ]
    outside = select(4, [sn_d])
    @test outside.outcome === :projector_outside_superset
    @test only(outside.candidates).status === :outside_superset
    small = select(4, [candidates[1][1:3]])
    @test small.outcome === :no_passing_basis && only(small.candidates).status === :infeasible
    # a superset that misses the frozen states: the Sn 5p triplet without Sn
    @test select(4; min_superset_projectability = 0.99).outcome === :projector_outside_superset
    # the search can stop at the first passing candidate
    first_pass = select(4; stop_at_first_pass = true)
    @test first_pass.selected == 2 && first_pass.candidates[3].status === :not_run
    # reference bands on the mesh only are no reference
    @test_throws ArgumentError select_basis(
        superset(4), projections, candidates, [[0.0, 0.0, 0.0], [0.25, 0.0, 0.0]], reference.E[:, 1:2];
        target_window = TARGET, outer_window = OUTER, atol_rms = 0.01, atol_max = 0.08, reference_bands = reference.bands,
    )
end
