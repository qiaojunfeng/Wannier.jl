@testitem "_selection_states: margin, multiplets and the outer window" begin
    # 5 bands at 2 kpoints; bands 2 and 3 are degenerate at the first kpoint
    E = [0.0 0.1; 1.0 0.9; 1.0 1.6; 3.0 2.9; 6.0 5.8]
    states = Wannier._selection_states(E, (0.5, 1.5), (-1.0, 4.0), 0.0; atol_degeneracy = 1.0e-4)
    @test states.target == Bool[0 0; 1 1; 1 0; 0 0; 0 0]
    @test states.frozen == states.target
    @test states.included == Bool[1 1; 1 1; 1 1; 1 1; 0 0]
    # the margin widens the frozen window at both finite edges, not the target
    wide = Wannier._selection_states(E, (0.5, 1.5), (-1.0, 4.0), 0.5; atol_degeneracy = 1.0e-4)
    @test wide.target == states.target
    @test wide.frozen == Bool[1 1; 1 1; 1 1; 0 0; 0 0]
    # an open lower edge stays open
    open_below = Wannier._selection_states(E, (-Inf, 1.5), (-Inf, 4.0), 0.5; atol_degeneracy = 1.0e-4)
    @test open_below.frozen == wide.frozen
    # a target edge inside a multiplet takes the whole multiplet
    E_split = [0.0 0.1; 1.0 0.9; 1.00005 1.6; 3.0 2.9; 6.0 5.8]
    closed = Wannier._selection_states(E_split, (0.5, 1.00002), (-1.0, 4.0), 0.0; atol_degeneracy = 1.0e-4)
    @test closed.target[:, 1] == Bool[0, 1, 1, 0, 0]
    # the outer window must hold the frozen one, and must not cut its multiplets
    @test_throws ArgumentError Wannier._selection_states(E, (0.5, 1.5), (0.8, 4.0), 0.0; atol_degeneracy = 1.0e-4)
    @test_throws ArgumentError Wannier._selection_states(E, (0.5, 1.5), (-1.0, 1.7), 0.5; atol_degeneracy = 1.0e-4)
    @test_throws ArgumentError Wannier._selection_states(E_split, (0.5, 1.00002), (-1.0, 1.00003), 0.0; atol_degeneracy = 1.0e-4)
    @test_throws ArgumentError Wannier._selection_states(E, (1.5, 0.5), (-1.0, 4.0), 0.0; atol_degeneracy = 1.0e-4)
    @test_throws ArgumentError Wannier._selection_states(E, (0.5, 1.5), (-1.0, 4.0), -0.1; atol_degeneracy = 1.0e-4)
end

@testitem "_band_coverage and _off_mesh" begin
    E = [0.0 0.1 0.0; 6.0 5.8 6.2]
    @test Wannier._band_coverage(E, 5.0) === nothing
    @test Wannier._band_coverage(E, 5.9) == 2      # the limiting kpoint
    @test Wannier._band_coverage(E, Inf) === nothing
    kpoints = [[0.0, 0.0, 0.0], [0.25, 0.5, 0.75], [0.125, 0.0, 0.0], [1.0, -0.25, 0.0], [0.0, 0.0, 0.3]]
    @test Wannier._off_mesh(kpoints, (4, 4, 4)) == [false, false, true, false, true]
    @test Wannier._off_mesh(kpoints, (8, 4, 4)) == [false, false, false, false, true]
end
