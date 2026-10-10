# IBZ-factorized assembly of a SymmetricModel (src/tightbinding/ibz_assembly.jl)
# against the full-mesh reference assembly.

@testitem "IBZ-factorized assembly: Kane-Mele" begin
    using Wannier.AnalyticModels
    using LinearAlgebra, Random

    km = KaneMele(; sublattice_potential = 0.5)
    sm = SymmetricModel(km, 6; target = :B, group = :p3m1)
    operators = (; berry_connection = BerryConnection())
    for Rspace_scheme in (MinimumDistance(), WignerSeitz()), centers in (:gauge, :target)
        reference = TightBindingModel(sm; Rspace_scheme, centers, operators, assembly = FullMeshAssembly())
        factorized = TightBindingModel(sm; Rspace_scheme, centers, operators)
        @test maximum(norm, factorized.centers - reference.centers) < 1.0e-10
        @test factorized.Rspace.vectors == reference.Rspace.vectors
        for name in (:hamiltonian, :berry_connection)
            @test factorized.operators[name].coefficients ≈ reference.operators[name].coefficients atol = 1.0e-10
        end
        @test maximum(values(covariance_residual(factorized, factorized.symmetry))) < 1.0e-10
    end
    # a gauge covariant only to an optimizer tolerance takes the projected
    # path, which reproduces the reference projection, not just its order
    U_ibz = Wannier._initial_U_ibz(sm)
    perturbed = Wannier.lowdin_orthonormalize(U_ibz .+ 1.0e-7 .* randn(Xoshiro(5), ComplexF64, size(U_ibz)))
    @test 1.0e-9 < covariance_residual(perturbed, sm.constraint) < 1.0e-5
    reference = TightBindingModel(sm, perturbed; centers = :target, assembly = FullMeshAssembly())
    factorized = TightBindingModel(sm, perturbed; centers = :target)
    @test factorized.operators.hamiltonian.coefficients ≈ reference.operators.hamiltonian.coefficients atol = 1.0e-12

    @test_throws ArgumentError TightBindingModel(sm; operators = (; hamiltonian = BerryConnection()))
    @test_throws ArgumentError TightBindingModel(sm; centers = :nowhere)
end

@testitem "IBZ-factorized assembly: Si2" setup = [Si2HSE] begin
    using WannierIO, Wannier.Datasets
    using LinearAlgebra

    sc = Si2HSE.sc_cleaned
    Mi = read_mmn(dataset"Si2_hse/Si2.immn").M
    Ai = Wannier.lowdin_orthonormalize(Wannier.project_covariant(read_amn(dataset"Si2_hse/Si2.iamn").A, sc))
    Ei = Si2HSE.eigenvalues_ibz
    win = read_win(dataset"Si2_hse/Si2.win")
    frozen = first(Wannier.disentanglement_states(Ei; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    crystal = Crystal(win["unit_cell_cart"], win["atoms_frac"])
    sm = SymmetricModel(crystal, sc, Mi, Ai, Ei, frozen, trues(size(frozen)))

    # a band-diagonal scalar Bloch operator takes the generic rotation path
    squared = BlochOperator(
        Wannier.reconstruct_eigenvalues(Ei, sc) .^ 2;
        law = Wannier.Scalar(time_reversal = Wannier.Even()), hermitian = true,
    )
    operators = (; berry_connection = BerryConnection(; imlog_diag = false), squared)
    reference = TightBindingModel(sm; centers = :target, operators, assembly = FullMeshAssembly())
    factorized = TightBindingModel(sm; centers = :target, operators)
    @test factorized.Rspace.vectors == reference.Rspace.vectors
    # the Berry connection is far from covariant before the projection, so
    # this compares the two projections, not two copies of symmetric data
    raw = TightBindingModel(
        Wannier.Model(Wannier.Model(sm); gauges = Wannier.reconstruct_gauges(Ai, sc));
        operators = (; berry_connection = BerryConnection()),
    )
    @test covariance_residual(raw, sc.wannier_symmetry).berry_connection > 1.0e-2
    for name in keys(factorized.operators)
        O, O_ref = factorized.operators[name].coefficients, reference.operators[name].coefficients
        @test norm(O - O_ref) < 1.0e-7 * norm(O_ref)
    end
    @test maximum(values(covariance_residual(factorized, factorized.symmetry))) < 1.0e-10

    # the gauge centers come from the IBZ-factorized kernels
    from_gauge = TightBindingModel(sm; atol = 1.0e-3)
    from_gauge_ref = TightBindingModel(sm; atol = 1.0e-3, assembly = FullMeshAssembly())
    # to the symmetry noise of the IBZ overlaps (the Hermiticity-pair halving)
    @test maximum(norm, from_gauge.centers - from_gauge_ref.centers) < 1.0e-6
    @test from_gauge.operators.hamiltonian.coefficients ≈ from_gauge_ref.operators.hamiltonian.coefficients
end
