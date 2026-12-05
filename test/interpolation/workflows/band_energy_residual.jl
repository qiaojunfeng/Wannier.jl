@testitem "band_energy_residual pairs by index" begin
    E_ref = [-3.0 -2.9; -1.0 -1.2; 0.5 0.4; 2.0 2.1]
    exact = band_energy_residual(E_ref[1:3, :], E_ref; bands = 1:3)
    @test exact.rms == exact.max == exact.mean == 0
    @test exact.weight == 6
    @test exact.first_band == [1, 1]

    # a rigid shift is charged in full and shows in the signed mean
    shifted = band_energy_residual(E_ref[1:3, :] .+ 0.05, E_ref; bands = 1:3)
    @test shifted.rms ≈ 0.05 && shifted.max ≈ 0.05 && shifted.mean ≈ 0.05

    # the window selects reference states; one beyond the bands of E is an error
    E = E_ref[1:3, :] .+ [0.0, 0.1, 0.0]
    below = band_energy_residual(E, E_ref; window = (-Inf, 0.0))
    @test below.weight == 4 && below.max ≈ 0.1 && below.rms ≈ 0.1 / sqrt(2)
    # by default every reference state must be reproduced
    @test_throws ArgumentError band_energy_residual(E, E_ref)
    @test_throws ArgumentError band_energy_residual(E_ref[1:2, :], E_ref; window = (-Inf, 1.0))
    @test_throws ArgumentError band_energy_residual(E, E_ref; window = (5.0, 6.0))

    # excluded bands: the lowest band of E belongs to the first row of `bands`
    excluded = band_energy_residual(E_ref[2:4, :], E_ref; bands = 2:4)
    @test excluded.max == 0 && excluded.weight == 6

    @test_throws ArgumentError band_energy_residual(E_ref[[2, 1, 3], :], E_ref; bands = 1:3)
    # degenerate eigenvalues inverted by round-off are fine
    @test band_energy_residual([1.0 1.0; 1.0 - 1.0e-12 1.0], [1.0 - 1.0e-12 1.0; 1.0 1.0]).max < 1.0e-11
    @test_throws DimensionMismatch band_energy_residual(E_ref[:, 1:1], E_ref)
end

@testitem "band_energy_residual block search" begin
    # a window in the middle of the spectrum: E has one band below it that
    # is no reference band, and one fewer reference state at the second kpoint
    E_ref = [-5.0 -5.0; 1.0 1.0; 1.5 2.6; 2.0 3.0; 4.0 4.0]
    E = [-0.5 -0.4; 1.01 1.02; 1.49 2.6; 2.0 5.0]
    window = (0.5, 2.5)
    r = band_energy_residual(E, E_ref; window, block_search = true)
    @test r.first_band == [2, 2]
    @test r.weight == 4
    @test r.max ≈ 0.02
    # pairing by index would compare the band below the window instead
    @test band_energy_residual(E, E_ref; bands = 2:5, window).max > 1

    # a band missing inside the window is charged, not shared with a neighbor
    missing_band = [-0.5 -0.4; 1.0 1.0; 1.5 2.6; 3.5 5.0]
    @test band_energy_residual(missing_band, E_ref; window, block_search = true).max ≈ 1.5

    @test_throws ArgumentError band_energy_residual(E[1:2, :], E_ref; window, block_search = true)
    @test_throws ArgumentError band_energy_residual(E, E_ref; window, block_search = true, kBT = 0.1)
end

@testitem "band_energy_residual smeared window" begin
    E_ref = [-2.0 -2.0; -0.1 -0.2; 0.3 0.1; 3.0 3.0]
    exact = band_energy_residual(E_ref, E_ref; window = (-Inf, 0.0), kBT = 0.1)
    @test exact.rms == exact.max == 0
    # deep states weigh one, states far above the edge nothing
    @test 2 < exact.weight < 4
    # a rigid shift: the weighted rms of a constant is that constant
    shifted = band_energy_residual(E_ref .+ 0.02, E_ref; window = (-Inf, 0.0), kBT = 0.1)
    @test shifted.rms ≈ 0.02 && shifted.mean ≈ 0.02
    # a band of E that drops below the edge is charged through its occupation
    dropped = copy(E_ref)
    dropped[3, :] .= -0.5
    strict = band_energy_residual(sort(dropped; dims = 1), E_ref; window = (-Inf, 0.0))
    smeared = band_energy_residual(sort(dropped; dims = 1), E_ref; window = (-Inf, 0.0), kBT = 0.1)
    @test smeared.weight > strict.weight
    @test_throws ArgumentError band_energy_residual(E_ref, E_ref; kBT = -1)
end

@testitem "band_energy_residual reports the kpoint of the largest residual" begin
    E_ref = [0.0 0.0 0.0; 1.0 1.0 1.0]
    E = [0.0 0.1 0.0; 1.0 1.0 0.7]
    @test band_energy_residual(E, E_ref).max_kpoint == 3
    @test band_energy_residual(E, E_ref; window = (-0.5, 0.5)).max_kpoint == 2
    @test band_energy_residual(E_ref, E_ref).max_kpoint == 0
end
