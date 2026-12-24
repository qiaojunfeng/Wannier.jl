@testitem "operator-symmetrized R-space interpolation" setup = [Si2HSE] begin
    using WannierIO, Wannier.Datasets
    using LinearAlgebra, Random

    (; nnkp, kneighbors, centers) = Si2HSE
    isym, constraint = Si2HSE.isym_cleaned, Si2HSE.sc_cleaned
    eigenvalues_ibz = Si2HSE.eigenvalues_ibz

    global_kneighbors = kneighbors
    overlaps_ibz = read_mmn(dataset"Si2_hse/Si2.immn").M
    overlaps_fbz = Wannier.reconstruct_overlaps(overlaps_ibz, constraint)
    projections_ibz = read_amn(dataset"Si2_hse/Si2.iamn").A
    gauge_ibz = Wannier.project_covariant(projections_ibz, constraint)
    gauge_fbz = Wannier.reconstruct_gauges(gauge_ibz, constraint)
    eigenvalues_fbz = Wannier.reconstruct_eigenvalues(eigenvalues_ibz, constraint)
    win = read_win(dataset"Si2_hse/Si2.win")
    frozen, _ = Wannier.disentanglement_states(
        eigenvalues_fbz; dis_froz_max = get(win, "dis_froz_max", -Inf)
    )
    model = Wannier.Model(
        Crystal(win["unit_cell_cart"], win["atoms_frac"]),
        global_kneighbors,
        overlaps_fbz,
        gauge_fbz,
        eigenvalues_fbz,
        frozen,
    )

    raw_model = TightBindingModel(model; Rspace_scheme = WignerSeitz())
    symmetrized_model = TightBindingModel(
        model;
        Rspace_scheme = WignerSeitz(),
        symmetry = constraint.wannier_symmetry,
    )
    @test symmetrized_model.symmetry === constraint.wannier_symmetry
    @test symmetrized_model.centers == centers
    @test Wannier.n_Rvectors(symmetrized_model) > Wannier.n_Rvectors(raw_model)

    # symmetrizing the raw tb afterwards: the Wigner-Seitz domain does not depend
    # on the centers, so this is the operator symmetrization applied at construction
    symmetrized = symmetrize(raw_model, constraint.wannier_symmetry)
    @test isnothing(raw_model.symmetry)
    @test symmetrized.symmetry === constraint.wannier_symmetry
    @test symmetrized.centers == centers
    @test symmetrized.Rspace.vectors == symmetrized_model.Rspace.vectors
    @test symmetrized.operators.hamiltonian.coefficients ≈
        symmetrized_model.operators.hamiltonian.coefficients
    # minimum-distance replicas are selected around the gauge centers in the raw
    # tb and around the prescribed ones at construction: the two symmetrizations agree
    # on the kpoint mesh
    mesh = Wannier.kpoints(model)
    mesh_bands(tb) = interpolate(tb, BandEnergy(), mesh).band_energy
    @test mesh_bands(symmetrize(TightBindingModel(model), constraint.wannier_symmetry)) ≈
        mesh_bands(TightBindingModel(model; symmetry = constraint.wannier_symmetry)) atol = 1.0e-8
    @test_throws DimensionMismatch symmetrize(
        TightBindingModel(Wannier.AnalyticModels.KaneMele()), constraint.wannier_symmetry
    )

    # R-space covariance residual, one entry per operator. The covariant gauge
    # is covariant on minimum-distance replicas around its symmetric centers,
    # but the Wigner-Seitz domain cuts the stars of R-vectors that the
    # sublattice-swapping operations need; operator symmetrization completes them
    residual(tb) = covariance_residual(tb, constraint.wannier_symmetry)
    @test keys(residual(raw_model)) == keys(raw_model.operators)
    @test residual(raw_model).hamiltonian > 1.0e-3
    @test residual(TightBindingModel(model)).hamiltonian < 1.0e-8
    @test residual(symmetrized).hamiltonian < 1.0e-12
    @test residual(symmetrized_model).hamiltonian < 1.0e-12
    # a gauge rotated by one fixed unitary mixes orbitals of both sites and is
    # far from covariant
    rotation = exp(0.3im * Hermitian(randn(Xoshiro(1), ComplexF64, 8, 8)))
    rotated = Wannier.Model(
        model; gauges = stack(view(gauge_fbz, :, :, ik) * rotation for ik in axes(gauge_fbz, 3))
    )
    @test residual(TightBindingModel(rotated)).hamiltonian > 1

    # the same models through the gauge-taking constructors
    sm = SymmetricModel(model, constraint)
    regauged = TightBindingModel(model, gauge_fbz; Rspace_scheme = WignerSeitz())
    @test regauged.operators.hamiltonian.coefficients ≈ raw_model.operators.hamiltonian.coefficients
    from_target = TightBindingModel(
        sm, gauge_ibz; Rspace_scheme = WignerSeitz(), centers = :target
    )
    @test from_target.symmetry === constraint.wannier_symmetry
    @test from_target.Rspace.vectors == symmetrized_model.Rspace.vectors
    @test from_target.operators.hamiltonian.coefficients ≈
        symmetrized_model.operators.hamiltonian.coefficients
    # the gauge of a SymmetricModel is the IBZ gauge
    @test_throws DimensionMismatch TightBindingModel(sm, gauge_fbz; centers = :target)
    # gauge centers: the Si sites are fixed Wyckoff positions, so the centers of
    # the covariant gauge coincide with the targets up to data noise and the
    # operator symmetrization reproduces the target-center model
    from_gauge = TightBindingModel(sm, gauge_ibz; Rspace_scheme = WignerSeitz(), atol = 1.0e-3)
    @test from_gauge.symmetry !== constraint.wannier_symmetry
    @test from_gauge.symmetry.translations == constraint.wannier_symmetry.translations
    @test maximum(
        norm(c - t) for (c, t) in zip(from_gauge.centers, centers)
    ) < 1.0e-3
    @test from_gauge.operators.hamiltonian.coefficients ≈
        from_target.operators.hamiltonian.coefficients atol = 1.0e-6
    @test_throws DimensionMismatch TightBindingModel(sm, gauge_fbz[:, :, 1:2])
    @test_throws ArgumentError TightBindingModel(sm, gauge_ibz; centers = :nowhere)

    kpoints = [Vec3(0.137, -0.083, 0.219), Vec3(-0.071, 0.191, 0.043)]
    for kpoint in kpoints
        reference = Wannier.symmetrize_operator_at_kpoint(
            raw_model.operators.hamiltonian,
            raw_model.Rspace,
            real_lattice(model),
            constraint.wannier_symmetry,
            kpoint,
        )
        evaluated = view(
            Wannier._evaluate_wannier_operator(
                symmetrized_model.operators.hamiltonian,
                symmetrized_model.Rspace,
                [kpoint],
                Base.OneTo(1),
            ),
            :, :, 1,
        )
        @test norm(evaluated - reference) < 5.0e-12
        @test norm(evaluated - evaluated') < 1.0e-12
    end
    # pointwise covariance at the same kpoints: one entry per operator of a
    # Cartesian tensor law, residuals and norms per (k, g)
    pointwise = covariance_residual(symmetrized_model, constraint.wannier_symmetry, kpoints)
    @test keys(pointwise) == (:hamiltonian,)
    n_symops = length(constraint.wannier_symmetry.symops)
    @test size(pointwise.hamiltonian.residual) == (length(kpoints), n_symops)
    @test size(pointwise.hamiltonian.target_norm) == (length(kpoints), n_symops)
    @test length(pointwise.hamiltonian.source_norm) == length(kpoints)
    @test maximum(pointwise.hamiltonian.residual) < 1.0e-11
    @test pointwise.hamiltonian.target_norm ≈
        repeat(pointwise.hamiltonian.source_norm, 1, n_symops) rtol = 1.0e-8
    # the Wigner-Seitz raw tb breaks the symmetry at a generic kpoint too
    @test maximum(
        covariance_residual(raw_model, constraint.wannier_symmetry, kpoints).hamiltonian.residual
    ) > 1.0e-4

    sample_indices = 1:12
    mesh_hamiltonian = Wannier._evaluate_wannier_operator(
        symmetrized_model.operators.hamiltonian,
        symmetrized_model.Rspace,
        model.kneighbors.kpoints,
        sample_indices,
    )
    mesh_reference = Wannier.transform_gauge(model.eigenvalues, model.gauges)
    # The projection changes the sampled matrices only at the cleaned .isym
    # source-data noise floor.
    @test maximum(
        abs, mesh_hamiltonian - mesh_reference[:, :, sample_indices]
    ) < 2.0e-8

    gamma_hamiltonian = view(
        Wannier._evaluate_wannier_operator(
            symmetrized_model.operators.hamiltonian,
            symmetrized_model.Rspace,
            [Vec3(0.0, 0.0, 0.0)],
            Base.OneTo(1),
        ),
        :, :, 1,
    )
    gamma_energies = eigvals(Hermitian(gamma_hamiltonian))
    # The two cubic triplets are algebraically degenerate after operator symmetrization.
    @test maximum(abs, diff(gamma_energies[2:4])) < 2.0e-14
    @test maximum(abs, diff(gamma_energies[6:8])) < 2.0e-14

    # A small magnetic subgroup exercises nontrivial spatial rotations and
    # antiunitary parity without making every component-law test traverse the
    # full Si2 symmetry group.
    source_indices = [1, 25, 49, 73] # identity, inversion, T, inversion*T
    subgroup_operations = map(enumerate(source_indices)) do (new_index, source_index)
        source = isym.symops[source_index]
        WannierIO.SymOp(
            source.comment,
            source.W,
            source.v,
            source.Wk,
            source.time_reversal,
            source.u,
            new_index,
            new_index,
        )
    end
    n_wann = length(centers)
    subgroup_representations = isym.orbital_reps[source_indices]
    subgroup = WannierSymmetry(subgroup_operations, subgroup_representations, centers; isym.spinors)
    vectors = [Vec3(-1, 0, 0), Vec3(0, 0, 0), Vec3(1, 0, 0)]
    domain = Wannier.RSpaceDomain(real_lattice(model), vectors)
    Random.seed!(1234)

    raw_connection_model = TightBindingModel(
        model;
        operators = (; berry_connection = BerryConnection()),
        Rspace_scheme = WignerSeitz(),
    )
    symmetrized_connection_model = TightBindingModel(
        model;
        operators = (; berry_connection = BerryConnection()),
        Rspace_scheme = WignerSeitz(),
        symmetry = subgroup,
    )
    raw_connection = raw_connection_model.operators.berry_connection
    raw_centered_realization = Wannier._wannier_operator_dictionary(
        raw_connection.coefficients, raw_connection_model.Rspace.vectors
    )
    Wannier._shift_position_center!(
        raw_centered_realization, subgroup, real_lattice(model), -1
    )
    raw_centered_coefficients = Wannier._pack_real_space_dictionary(
        raw_centered_realization,
        raw_connection_model.Rspace.vectors,
        PolarVector(time_reversal = Even()),
    )
    raw_centered_connection = Wannier.WannierOperator(
        raw_centered_coefficients,
        PolarVector(time_reversal = Even()),
        raw_connection_model.Rspace;
        hermitian = true,
    )
    cartesian_centers = map(center -> real_lattice(model) * center, centers)
    for kpoint in kpoints
        reference = Wannier.symmetrize_operator_at_kpoint(
            raw_centered_connection,
            raw_connection_model.Rspace,
            real_lattice(model),
            subgroup,
            kpoint,
        )
        for ib in eachindex(cartesian_centers), component_index in 1:3
            reference[ib, ib, component_index] +=
                cartesian_centers[ib][component_index]
        end
        evaluated = dropdims(
            Wannier._evaluate_wannier_operator(
                symmetrized_connection_model.operators.berry_connection,
                symmetrized_connection_model.Rspace,
                [kpoint],
                Base.OneTo(1),
            );
            dims = 4,
        )
        @test norm(evaluated - reference) < 5.0e-12
    end

    symmetrized_centered_realization = Wannier._wannier_operator_dictionary(
        symmetrized_connection_model.operators.berry_connection.coefficients,
        symmetrized_connection_model.Rspace.vectors,
    )
    Wannier._shift_position_center!(
        symmetrized_centered_realization, subgroup, real_lattice(model), -1
    )
    symmetrized_centered_coefficients = Wannier._pack_real_space_dictionary(
        symmetrized_centered_realization,
        symmetrized_connection_model.Rspace.vectors,
        PolarVector(time_reversal = Even()),
    )
    symmetrized_centered_connection = Wannier.WannierOperator(
        symmetrized_centered_coefficients,
        PolarVector(time_reversal = Even()),
        symmetrized_connection_model.Rspace;
        hermitian = true,
    )
    centered_connection_model = TightBindingModel(
        symmetrized_connection_model.crystal,
        symmetrized_connection_model.centers,
        symmetrized_connection_model.Rspace,
        (; berry_connection = symmetrized_centered_connection),
        subgroup,
    )
    @test maximum(
        covariance_residual(centered_connection_model, centered_connection_model.symmetry, kpoints).berry_connection.residual
    ) < 1.0e-11

    zero_uHu = map(1:Wannier.n_kpoints(model)) do _
        [
            zeros(ComplexF64, Wannier.n_bands(model), Wannier.n_bands(model))
                for _ in 1:Wannier.n_bvectors(model),
                _ in 1:Wannier.n_bvectors(model)
        ]
    end
    symmetrized_moment_model = TightBindingModel(
        model;
        operators = (;
            berry_connection = BerryConnection(),
            hamiltonian_position = HamiltonianPosition(),
            position_hamiltonian_position = PositionHamiltonianPosition(zero_uHu),
        ),
        Rspace_scheme = WignerSeitz(),
        symmetry = subgroup,
    )
    @test keys(symmetrized_moment_model.operators) == (
        :hamiltonian,
        :berry_connection,
        :hamiltonian_position,
        :position_hamiltonian_position,
    )
    @test all(
        Wannier.n_Rvectors(operator) == Wannier.n_Rvectors(symmetrized_moment_model)
            for operator in values(symmetrized_moment_model.operators)
    )

    vector_values = randn(
        ComplexF64,
        Wannier.n_bands(model),
        Wannier.n_bands(model),
        3,
        Wannier.n_kpoints(model),
    )
    vector_operator = BlochOperator(
        vector_values;
        law = PolarVector(time_reversal = Even()),
        hermitian = false,
    )
    multi_operator_model = TightBindingModel(
        model;
        operators = (; test_vector = vector_operator),
        Rspace_scheme = WignerSeitz(),
        symmetry = subgroup,
    )
    @test keys(multi_operator_model.operators) == (:hamiltonian, :test_vector)
    @test all(
        Wannier.n_Rvectors(operator) == Wannier.n_Rvectors(multi_operator_model)
            for operator in values(multi_operator_model.operators)
    )
    @test maximum(
        covariance_residual(multi_operator_model, multi_operator_model.symmetry, kpoints).test_vector.residual
    ) < 1.0e-11

    for law in (
            PolarVector(time_reversal = Even()),
            AxialVector(time_reversal = Odd()),
            CartesianTensor(2; time_reversal = Even()),
        )
        shape = component_size(law)
        coefficients = randn(
            ComplexF64, n_wann, n_wann, shape..., length(vectors)
        )
        raw_operator = Wannier.WannierOperator(
            coefficients, law, domain; hermitian = false
        )
        realization = Wannier._symmetrize_wannier_operator(
            vectors,
            (; law, hermitian = false),
            coefficients,
            subgroup,
            real_lattice(model),
        )
        closed_vectors = sort!(collect(keys(realization)); by = Tuple)
        component_domain = Wannier.RSpaceDomain(real_lattice(model), closed_vectors)
        symmetrized_coefficients = Wannier._pack_real_space_dictionary(
            realization, closed_vectors, law
        )
        symmetrized_operator = Wannier.WannierOperator(
            symmetrized_coefficients, law, component_domain; hermitian = false
        )
        component_model = TightBindingModel(
            symmetrized_model.crystal,
            symmetrized_model.centers,
            component_domain,
            (; test_operator = symmetrized_operator),
            subgroup,
        )

        reference = Wannier.symmetrize_operator_at_kpoint(
            raw_operator, domain, real_lattice(model), subgroup, first(kpoints)
        )
        evaluated = Wannier._evaluate_wannier_operator(
            symmetrized_operator, component_domain, [first(kpoints)], Base.OneTo(1)
        )
        evaluated = dropdims(evaluated; dims = ndims(evaluated))
        @test norm(evaluated - reference) < 5.0e-12
        @test maximum(
            covariance_residual(component_model, component_model.symmetry, kpoints).test_operator.residual
        ) < 1.0e-11
    end

    moment_hamiltonian = randn(
        ComplexF64, n_wann, n_wann, length(vectors)
    )
    moment_hamiltonian = Wannier._pack_real_space_dictionary(
        Wannier._hermitian_wannier_projection(
            Wannier._wannier_operator_dictionary(moment_hamiltonian, vectors)
        ),
        vectors,
        Scalar(time_reversal = Even()),
    )
    moment_position = randn(
        ComplexF64, n_wann, n_wann, 3, length(vectors)
    )
    moment_second = randn(
        ComplexF64, n_wann, n_wann, 3, 3, length(vectors)
    )
    raw_hamiltonian = Wannier._wannier_operator_dictionary(
        moment_hamiltonian, vectors
    )
    raw_position = Wannier._wannier_operator_dictionary(moment_position, vectors)
    raw_second = Wannier._wannier_operator_dictionary(moment_second, vectors)
    centered_position = Wannier._center_hamiltonian_position(
        raw_hamiltonian, raw_position, subgroup, real_lattice(model)
    )
    restored_position = Wannier._restore_hamiltonian_position(
        raw_hamiltonian, centered_position, subgroup, real_lattice(model)
    )
    @test all(
        restored_position[vector] ≈ raw_position[vector] for vector in vectors
    )
    centered_second = Wannier._center_position_hamiltonian_position(
        raw_hamiltonian, raw_position, raw_second, subgroup, real_lattice(model)
    )
    restored_second = Wannier._restore_position_hamiltonian_position(
        raw_hamiltonian,
        centered_position,
        centered_second,
        subgroup,
        real_lattice(model),
    )
    @test all(restored_second[vector] ≈ raw_second[vector] for vector in vectors)

    moment_descriptions = (;
        hamiltonian = (;
            law = Scalar(time_reversal = Even()), hermitian = true,
        ),
        hamiltonian_position = Wannier._operator_description(
            HamiltonianPosition()
        ),
        position_hamiltonian_position = Wannier._operator_description(
            PositionHamiltonianPosition(Any[])
        ),
    )
    closed_moment_vectors, symmetrized_moments = Wannier._symmetrize_wannier_operators(
        real_lattice(model),
        vectors,
        moment_descriptions,
        (moment_hamiltonian, moment_position, moment_second),
        subgroup,
    )
    symmetrized_hamiltonian, symmetrized_position, symmetrized_second = symmetrized_moments
    symmetrized_domain = Wannier.RSpaceDomain(real_lattice(model), closed_moment_vectors)
    symmetrized_hamiltonian_realization = Wannier._wannier_operator_dictionary(
        symmetrized_hamiltonian, closed_moment_vectors
    )
    symmetrized_position_realization = Wannier._wannier_operator_dictionary(
        symmetrized_position, closed_moment_vectors
    )
    symmetrized_second_realization = Wannier._wannier_operator_dictionary(
        symmetrized_second, closed_moment_vectors
    )
    centered_position_realization = Wannier._center_hamiltonian_position(
        symmetrized_hamiltonian_realization,
        symmetrized_position_realization,
        subgroup,
        real_lattice(model),
    )
    centered_second_realization = Wannier._center_position_hamiltonian_position(
        symmetrized_hamiltonian_realization,
        symmetrized_position_realization,
        symmetrized_second_realization,
        subgroup,
        real_lattice(model),
    )
    centered_position_operator = Wannier.WannierOperator(
        Wannier._pack_real_space_dictionary(
            centered_position_realization,
            closed_moment_vectors,
            PolarVector(time_reversal = Even()),
        ),
        PolarVector(time_reversal = Even()),
        symmetrized_domain;
        hermitian = false,
    )
    centered_second_operator = Wannier.WannierOperator(
        Wannier._pack_real_space_dictionary(
            centered_second_realization,
            closed_moment_vectors,
            CartesianTensor(2; time_reversal = Even()),
        ),
        CartesianTensor(2; time_reversal = Even()),
        symmetrized_domain;
        hermitian = false,
    )
    for (name, operator) in (
            :hamiltonian_position => centered_position_operator,
            :position_hamiltonian_position => centered_second_operator,
        )
        moment_model = TightBindingModel(
            symmetrized_model.crystal,
            symmetrized_model.centers,
            symmetrized_domain,
            NamedTuple{(name,)}((operator,)),
            subgroup,
        )
        @test maximum(
            covariance_residual(moment_model, moment_model.symmetry, kpoints)[name].residual
        ) < 1.0e-11
    end
    closed_vector_index = Dict(
        vector => index for (index, vector) in enumerate(closed_moment_vectors)
    )
    @test all(enumerate(closed_moment_vectors)) do (vector_index, vector)
        partner_index = closed_vector_index[-vector]
        all(
            view(symmetrized_second, :, :, first_component, second_component, vector_index) ≈
                view(
                symmetrized_second,
                :,
                :,
                second_component,
                first_component,
                partner_index,
            )' for first_component in 1:3, second_component in 1:3
        )
    end

    # Exercise tied minimum-distance replicas before operator symmetrization. All
    # copies of one (row, column, quotient-vector) contribution retain the
    # same scheme-assigned weight, and the Fourier sum of the symmetrized operator still equals the
    # independent query projector.
    selection = Wannier._Rspace_selection(
        real_lattice(model), (1, 1, 1), centers, MinimumDistance()
    )
    quotient_matrix = randn(ComplexF64, n_wann, n_wann)
    quotient_matrix = (quotient_matrix + quotient_matrix') / 2
    quotient_coefficients = reshape(quotient_matrix, n_wann, n_wann, 1)
    selected_coefficients = Wannier._apply_Rspace_selection(
        selection, quotient_coefficients
    )
    replica_groups = Dict{Tuple{Int, Int, Int}, Vector{Tuple{Int, Int}}}()
    for (representative_index, contributions) in enumerate(selection.contributions)
        for contribution in contributions
            key = (
                contribution.quotient_index, contribution.row, contribution.column,
            )
            push!(
                get!(replica_groups, key, Tuple{Int, Int}[]), (
                    representative_index, contribution.denominator,
                )
            )
        end
    end
    matching_key = first(
        key for (key, group) in replica_groups if length(group) > 1
    )
    tied_group = replica_groups[matching_key]
    @test length(tied_group) > 1
    _, denominator = first(tied_group)
    _, row, column = matching_key
    expected_weighted_value = quotient_matrix[row, column] / denominator
    @test all(tied_group) do (representative_index, replica_denominator)
        replica_denominator == denominator &&
            selected_coefficients[row, column, representative_index] ≈
            expected_weighted_value
    end

    selected_vectors = Wannier._representative_vectors(selection)
    selected_domain = Wannier.RSpaceDomain(real_lattice(model), selected_vectors)
    selected_order = Wannier._canonical_vector_order(selected_domain, selected_vectors)
    selected_coefficients_ordered = Wannier._reorder_vector_axis(
        selected_coefficients, selected_order
    )
    selected_operator = Wannier.WannierOperator(
        selected_coefficients_ordered,
        Scalar(time_reversal = Even()),
        selected_domain;
        hermitian = false,
    )
    tied_realization = Wannier._symmetrize_wannier_operator(
        selected_vectors,
        (; law = selected_operator.law, hermitian = false),
        selected_coefficients,
        subgroup,
        real_lattice(model),
    )
    tied_vectors = sort!(collect(keys(tied_realization)); by = Tuple)
    tied_domain = Wannier.RSpaceDomain(real_lattice(model), tied_vectors)
    tied_coefficients = Wannier._pack_real_space_dictionary(
        tied_realization, tied_vectors, selected_operator.law
    )
    tied_operator = Wannier.WannierOperator(
        tied_coefficients, selected_operator.law, tied_domain; hermitian = false
    )
    tied_reference = Wannier.symmetrize_operator_at_kpoint(
        selected_operator, selected_domain, real_lattice(model), subgroup, first(kpoints)
    )
    tied_evaluated = view(
        Wannier._evaluate_wannier_operator(
            tied_operator, tied_domain, [first(kpoints)], Base.OneTo(1)
        ),
        :, :, 1,
    )
    @test norm(tied_evaluated - tied_reference) < 5.0e-12
end
