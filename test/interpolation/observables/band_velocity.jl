@testitem "BandEnergy and BandVelocity share one plan" begin
    using Wannier.Datasets

    model = read_w90(dataset"Si2_valence/Si2_valence")
    tb = TightBindingModel(
        model; Rspace_scheme = MinimumDistance()
    )
    kpoints = [Vec3(0.1, 0.2, 0.3), Vec3(0.17, -0.08, 0.23)]

    energy_only = interpolate(tb, BandEnergy(), kpoints)
    velocity_only = interpolate(tb, BandVelocity(), kpoints)
    combined = interpolate(
        tb, (BandEnergy(), BandVelocity()), kpoints
    )

    @test keys(combined) == (:band_energy, :band_velocity)
    @test size(combined.band_energy) == (n_wannier(model), length(kpoints))
    @test size(combined.band_velocity) == (3, n_wannier(model), length(kpoints))
    @test combined.band_energy == energy_only.band_energy
    @test combined.band_velocity == velocity_only.band_velocity

    reciprocal = reciprocal_lattice(model)
    step = 1.0e-5
    for cartesian_component in 1:3
        direction = Vec3(inv(reciprocal)[:, cartesian_component])
        forward_kpoints = map(kpoint -> kpoint + step * direction, kpoints)
        backward_kpoints = map(kpoint -> kpoint - step * direction, kpoints)
        forward = interpolate(tb, BandEnergy(), forward_kpoints)
        backward = interpolate(tb, BandEnergy(), backward_kpoints)
        finite_difference = (forward.band_energy - backward.band_energy) / (2step)
        @test isapprox(
            combined.band_velocity[cartesian_component, :, :],
            finite_difference;
            atol = 2.0e-8,
        )
    end

    plan = Wannier._plan_interpolation(
        tb, (BandEnergy(), BandVelocity()), length(kpoints)
    )
    workspace = Wannier._allocate_interpolation_workspace(plan)
    destination = Wannier._allocate_interpolation_result(
        tb, plan.observables, length(kpoints)
    )
    Wannier.interpolate!(destination, plan, kpoints, workspace)
    # equal to round-off: BLAS rounds differently with the alignment of an array
    @test isapprox(destination.band_energy, combined.band_energy; rtol = 1.0e-13)
    @test isapprox(destination.band_velocity, combined.band_velocity; atol = 1.0e-12)

    energy_plan = Wannier._plan_interpolation(
        tb, (BandEnergy(),), length(kpoints)
    )
    energy_workspace = Wannier._allocate_interpolation_workspace(energy_plan)
    @test isempty(keys(energy_workspace.primitive_derivatives))
    @test keys(workspace.primitive_derivatives) == (:hamiltonian,)

    @test_throws ArgumentError interpolate(
        tb, (BandEnergy(), BandEnergy()), kpoints
    )
    @test_throws ArgumentError interpolate(tb, (), kpoints)

    no_hamiltonian = TightBindingModel(
        tb.crystal,
        tb.centers,
        tb.Rspace,
        (; test_operator = tb.operators.hamiltonian),
        nothing,
    )
    missing_operator_error = try
        interpolate(no_hamiltonian, BandEnergy(), kpoints)
        nothing
    catch error
        error
    end
    @test missing_operator_error isa ArgumentError
    @test occursin("BandEnergy", sprint(showerror, missing_operator_error))
    @test occursin(":hamiltonian", sprint(showerror, missing_operator_error))

    function steady_state_allocations(n_kpts)
        repeated_kpoints = fill(first(kpoints), n_kpts)
        allocation_plan = Wannier._plan_interpolation(
            tb,
            (BandEnergy(), BandVelocity()),
            n_kpts,
        )
        allocation_workspace = Wannier._allocate_interpolation_workspace(
            allocation_plan
        )
        allocation_result = Wannier._allocate_interpolation_result(
            tb, allocation_plan.observables, n_kpts
        )
        Wannier.interpolate!(
            allocation_result,
            allocation_plan,
            repeated_kpoints,
            allocation_workspace,
        )
        return @allocated Wannier.interpolate!(
            allocation_result,
            allocation_plan,
            repeated_kpoints,
            allocation_workspace,
        )
    end

    # Fixed per-batch view bookkeeping is allowed; no allocation scales per k point.
    @test steady_state_allocations(16) <= steady_state_allocations(1) + 256
end
