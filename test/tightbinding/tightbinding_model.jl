@testitem "TightBindingModel Wigner-Seitz bands" begin
    using Wannier.Datasets

    model = read_w90(
        dataset"Si2_valence/Si2_valence"; chk = dataset"Si2_valence/outputs/Si2_valence.chk.fmt"
    )
    tb = TightBindingModel(model; real_space = WignerSeitz())

    @test keys(tb.operators) == (:hamiltonian,)
    @test issorted(tb.real_space.vectors; by = Tuple)
    @test length(tb.real_space.vector_index) == n_Rvectors(tb)
    @test size(tb.operators.hamiltonian.coefficients) ==
        (n_wannier(model), n_wannier(model), n_Rvectors(tb))
    @test tb.operators.hamiltonian.hermitian

    hamiltonian_on_mesh = Wannier._evaluate_real_space_operator(
        tb.operators.hamiltonian,
        tb.real_space,
        model.kneighbors.kpoints,
        eachindex(model.kneighbors.kpoints),
    )
    # The text win file stores the fractional mesh coordinates to eight digits.
    @test maximum(
        abs,
        hamiltonian_on_mesh -
            Wannier.transform_gauge(model.eigenvalues, model.gauges),
    ) < 5.0e-7

    reference = read_w90_band(dataset"Si2_valence/outputs/WS/Si2_valence")
    win = read_win(dataset"Si2_valence/Si2_valence.win")
    path = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"])
    result = interpolate(tb, BandEnergy(), kpoints(path))
    @test keys(result) == (:band_energy,)
    @test all(
        isapprox(view(result.band_energy, :, index), view(reference.eigenvalues, :, index); atol = 2.0e-6)
            for index in axes(result.band_energy, 2)
    )

    bands = band_structure(tb, path)
    @test bands.band_energy == result.band_energy
    @test bands.kpoints == kpoints(path)
    @test length(bands.path_coordinate) == n_kpoints(path)
end

@testitem "TightBindingModel minimum-distance bands and tensor storage" begin
    using Wannier.Datasets
    using LinearAlgebra: Diagonal

    model = read_w90(
        dataset"Si2_valence/Si2_valence"; chk = dataset"Si2_valence/outputs/Si2_valence.chk.fmt"
    )
    number_bands = n_bands(model)
    number_kpoints = n_kpoints(model)
    vector_values = zeros(ComplexF64, number_bands, number_bands, 3, number_kpoints)
    for kpoint_index in 1:number_kpoints, component_index in 1:3
        vector_values[:, :, component_index, kpoint_index] .=
            Diagonal(fill(component_index, number_bands))
    end
    test_vector = BlochOperator(
        vector_values; law = PolarVector(time_reversal = Even()), hermitian = true
    )
    tb = TightBindingModel(
        model; operators = (; test_vector), real_space = MinimumDistance()
    )

    @test keys(tb.operators) == (:hamiltonian, :test_vector)
    @test component_shape(tb.operators.test_vector) == (3,)
    @test tb.operators.test_vector.hermitian
    @test size(tb.operators.test_vector.coefficients) == (
        n_wannier(model), n_wannier(model), 3, n_Rvectors(tb),
    )
    @test all(
        n_Rvectors(operator) == n_Rvectors(tb)
            for operator in values(tb.operators)
    )

    shown = sprint(show, MIME"text/plain"(), tb)
    @test occursin("hamiltonian  scalar, T-even, hermitian", shown)
    @test occursin("test_vector  polar vector, T-even, hermitian", shown)
    @test startswith(shown, "TightBindingModel: Si2, 4 WFs, $(n_Rvectors(tb)) R-vectors\n")
    @test endswith(shown, "\n  symmetry: none")
    @test sprint(show, tb) ==
        "TightBindingModel(4 WFs, $(n_Rvectors(tb)) R-vectors, hamiltonian, test_vector)"

    evaluated_vector = Wannier._evaluate_real_space_operator(
        tb.operators.test_vector,
        tb.real_space,
        model.kneighbors.kpoints,
        1:3,
    )
    for kpoint_index in 1:3, component_index in 1:3
        @test isapprox(
            evaluated_vector[:, :, component_index, kpoint_index],
            Diagonal(fill(component_index, n_wannier(model)));
            atol = 2.0e-6,
        )
    end

    reference = read_w90_band(dataset"Si2_valence/outputs/MDRS/Si2_valence")
    win = read_win(dataset"Si2_valence/Si2_valence.win")
    path = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"])
    result = interpolate(tb, (BandEnergy(),), kpoints(path))
    @test all(
        isapprox(view(result.band_energy, :, index), view(reference.eigenvalues, :, index); atol = 1.0e-7)
            for index in axes(result.band_energy, 2)
    )
end

@testitem "TightBindingModel operator validation" begin
    using Wannier.Datasets

    model = read_w90(dataset"Si2_valence/Si2_valence")
    number_bands = n_bands(model)
    number_kpoints = n_kpoints(model)
    scalar_even = Scalar(time_reversal = Even())

    explicit_hamiltonian = BlochOperator(
        model.eigenvalues; law = scalar_even, hermitian = true
    )
    tb = TightBindingModel(
        model;
        operators = (; explicit_hamiltonian),
        real_space = WignerSeitz(),
    )
    @test tb.operators.hamiltonian.coefficients ==
        tb.operators.explicit_hamiltonian.coefficients

    missing_law_error = try
        BlochOperator(model.eigenvalues; hermitian = true)
        nothing
    catch error
        error
    end
    @test missing_law_error isa ArgumentError
    @test occursin("explicit transformation law", sprint(showerror, missing_law_error))

    untyped_operator_error = try
        TightBindingModel(model; operators = (; spin = zeros(number_bands, number_kpoints)))
        nothing
    catch error
        error
    end
    @test untyped_operator_error isa ArgumentError
    @test occursin(":spin", sprint(showerror, untyped_operator_error))
    @test occursin("explicit transformation law", sprint(showerror, untyped_operator_error))

    wrong_band_dimension = BlochOperator(
        zeros(ComplexF64, number_bands - 1, number_bands - 1, number_kpoints);
        law = scalar_even,
        hermitian = true,
    )
    band_dimension_error = try
        TightBindingModel(model; operators = (; wrong_band_dimension))
        nothing
    catch error
        error
    end
    @test band_dimension_error isa ArgumentError
    @test occursin(":wrong_band_dimension", sprint(showerror, band_dimension_error))
    @test occursin("leading band axes", sprint(showerror, band_dimension_error))

    wrong_components = BlochOperator(
        zeros(ComplexF64, number_bands, number_bands, 2, number_kpoints);
        law = PolarVector(),
        hermitian = true,
    )
    component_error = try
        TightBindingModel(model; operators = (; wrong_components))
        nothing
    catch error
        error
    end
    @test component_error isa ArgumentError
    @test occursin(":wrong_components", sprint(showerror, component_error))
    @test occursin("requires (3,)", sprint(showerror, component_error))

    energy_model = TightBindingModel(model)
    dependency_error = try
        interpolate(energy_model, SpinExpectation(), [Vec3(0.1, 0.2, 0.3)])
        nothing
    catch error
        error
    end
    @test dependency_error isa ArgumentError
    @test occursin("SpinExpectation", sprint(showerror, dependency_error))
    @test occursin(":spin", sprint(showerror, dependency_error))
end

@testitem "Wannier90 file-data Hamiltonian adapters" begin
    using Wannier.Datasets

    source_model = read_w90(
        dataset"Si2_valence/Si2_valence";
        chk = dataset"Si2_valence/outputs/Si2_valence.chk.fmt",
    )
    inverse_lattice = inv(real_lattice(source_model))
    fractional_centers = map(Wannier.center(source_model)) do cartesian_center
        inverse_lattice * cartesian_center
    end
    win = read_win(dataset"Si2_valence/Si2_valence.win")
    path = KPath(reciprocal_lattice(win["unit_cell_cart"]), win["kpoint_path"])

    for (directory, tolerance) in (("WS", 2.0e-6), ("MDRS", 2.0e-7))
        prefix = joinpath(
            dataset"Si2_valence/outputs", directory, "Si2_valence"
        )
        tbdat = read_w90_tb_dat(prefix * "_tb.dat")
        hrdat = read_w90_hr_dat(prefix * "_hr.dat")
        wsvec = read_w90_wsvec_dat(prefix * "_wsvec.dat")

        from_tb = TightBindingModel(tbdat; fractional_centers, wsvec)
        from_hr = TightBindingModel(
            hrdat, real_lattice(source_model); fractional_centers, wsvec
        )
        @test from_tb.real_space.vectors == from_hr.real_space.vectors
        @test maximum(
            abs,
            from_tb.operators.hamiltonian.coefficients -
                from_hr.operators.hamiltonian.coefficients,
        ) < 6.0e-7

        reference = read_w90_band(prefix)
        result_tb = interpolate(from_tb, BandEnergy(), kpoints(path))
        result_hr = interpolate(from_hr, BandEnergy(), kpoints(path))
        @test all(
            isapprox(
                view(result_tb.band_energy, :, index),
                view(reference.eigenvalues, :, index);
                atol = tolerance,
            )
                for index in axes(result_tb.band_energy, 2)
        )
        # The formatted hr.dat stores fewer decimal places than tb.dat.
        @test all(
            isapprox(
                view(result_hr.band_energy, :, index),
                view(reference.eigenvalues, :, index);
                atol = 5.0e-5,
            )
                for index in axes(result_hr.band_energy, 2)
        )
    end
end

@testitem "TightBindingModel display of a _tb.dat model" begin
    using Wannier.Datasets
    # a _tb.dat has a lattice but no atoms, and a Berry connection operator
    tb = read_w90_tb(dataset"Si2_valence/outputs/WS/Si2_valence")
    shown = sprint(show, MIME"text/plain"(), tb)
    @test startswith(shown, "TightBindingModel: 4 WFs, $(n_Rvectors(tb)) R-vectors\n")
    @test occursin("berry_connection  Berry connection, hermitian", shown)
end
