# IBZ construction of a SymmetricModel (src/tightbinding/ibz_construction.jl)
# against the FBZ reference construction.

@testitem "IBZ construction: Kane-Mele" begin
    using Wannier.AnalyticModels
    using LinearAlgebra, Random

    km = KaneMele(; sublattice_potential = 0.5)
    sm = SymmetricModel(km, 6; target = :B, group = :p3m1)
    operators = (; berry_connection = BerryConnection())
    for Rspace_scheme in (MinimumDistance(), WignerSeitz()), centers in (:gauge, :target)
        reference = TightBindingModel(sm; Rspace_scheme, centers, operators, construction = FBZConstruction())
        factorized = TightBindingModel(sm; Rspace_scheme, centers, operators)
        @test maximum(norm, factorized.centers - reference.centers) < 1.0e-10
        @test factorized.Rspace.vectors == reference.Rspace.vectors
        for name in (:hamiltonian, :berry_connection)
            @test factorized.operators[name].coefficients ≈ reference.operators[name].coefficients atol = 1.0e-10
        end
        @test maximum(values(covariance_residual(factorized, factorized.symmetry))) < 1.0e-10
    end
    # a gauge covariant to within atol: the mesh group average reproduces the
    # reference projection exactly, not just to the order of the residual
    U_ibz = Wannier._initial_U_ibz(sm)
    perturbed = Wannier.lowdin_orthonormalize(U_ibz .+ 1.0e-8 .* randn(Xoshiro(5), ComplexF64, size(U_ibz)))
    @test 1.0e-10 < covariance_residual(perturbed, sm.constraint) < 1.0e-6
    reference = TightBindingModel(sm, perturbed; centers = :target, construction = FBZConstruction())
    factorized = TightBindingModel(sm, perturbed; centers = :target)
    @test factorized.operators.hamiltonian.coefficients ≈ reference.operators.hamiltonian.coefficients atol = 1.0e-12
    # a gauge that is not covariant under the constraint is rejected by both
    # constructions instead of being symmetrized away
    broken = Wannier.lowdin_orthonormalize(U_ibz .+ 1.0e-3 .* randn(Xoshiro(6), ComplexF64, size(U_ibz)))
    for construction in (IBZConstruction(), FBZConstruction())
        @test_throws ArgumentError TightBindingModel(sm, broken; construction)
    end
    @test TightBindingModel(sm, broken; atol = 1.0e-1) isa TightBindingModel

    @test_throws ArgumentError TightBindingModel(sm; operators = (; hamiltonian = BerryConnection()))
    # the translation-invariant connection, a Fourier transform over the links
    # at their midpoints, from the overlaps of the irreducible links
    midpoint = (; berry_connection = BerryConnection(; translation_invariant = true))
    for Rspace_scheme in (MinimumDistance(), WignerSeitz()), centers in (:gauge, :target)
        tb_fbz = TightBindingModel(sm; Rspace_scheme, centers, operators = midpoint, construction = FBZConstruction())
        tb_ibz = TightBindingModel(sm; Rspace_scheme, centers, operators = midpoint)
        @test tb_ibz.Rspace.vectors == tb_fbz.Rspace.vectors
        for name in (:hamiltonian, :berry_connection)
            @test tb_ibz.operators[name].coefficients ≈ tb_fbz.operators[name].coefficients atol = 1.0e-10
        end
        @test maximum(values(covariance_residual(tb_ibz, tb_ibz.symmetry))) < 1.0e-10
    end
    # irreducible storage: compressed after the projection
    dense = TightBindingModel(sm; operators = midpoint)
    irreducible = TightBindingModel(sm; operators = midpoint, Rspace_storage = IrreducibleRspace())
    @test irreducible.Rspace.vectors == dense.Rspace.vectors
    A = irreducible.operators.berry_connection.coefficients
    @test A isa Wannier.IrreducibleCoefficients
    @test collect(A) ≈ dense.operators.berry_connection.coefficients atol = 1.0e-10
    # the Hamiltonian-position matrices come from the overlaps and eigenvalues
    # and reconstruct like the overlaps
    hr = (; hamiltonian_position = HamiltonianPosition())
    for centers in (:gauge, :target)
        reference = TightBindingModel(sm; centers, operators = hr, construction = FBZConstruction())
        factorized = TightBindingModel(sm; centers, operators = hr)
        @test factorized.Rspace.vectors == reference.Rspace.vectors
        @test factorized.operators.hamiltonian_position.coefficients ≈
            reference.operators.hamiltonian_position.coefficients atol = 1.0e-10
    end

    # uHu matrices exist only on the full mesh of a separate DFT run
    for construction in (IBZConstruction(), FBZConstruction())
        @test_throws ArgumentError TightBindingModel(
            sm; construction, operators = (; position_hamiltonian_position = PositionHamiltonianPosition(nothing)),
        )
    end
    @test_throws ArgumentError TightBindingModel(sm; centers = :nowhere)
end

@testitem "reconstruct_bloch_operator: Kane-Mele spin" begin
    using Wannier.AnalyticModels
    using LinearAlgebra
    AM = Wannier.AnalyticModels

    # the exact spin matrices of the Bloch states: at the IBZ kpoints in the
    # eigensolver gauge, and on the full mesh in the reconstructed gauge
    # ĝ₀ψ(ki) of the SymmetricModel (basis A↑, A↓, B↑, B↓)
    km = KaneMele(; sublattice_potential = 0.5)
    N = 6
    sm = SymmetricModel(km, N; target = :B, group = :p3m1)
    sc = sm.constraint
    basis = AM.km_basis_symmetry(km, AM.km_symops(:p3m1; time_reversal = true))
    ibz = Wannier.IrreducibleKpoints([N, N, 1], Wannier.symmetry_operations(basis))
    states = Wannier._tb_reconstructed_states(TightBindingModel(km), basis, ibz, 1:2)
    @test ibz.fbz2ibz == sc.kpoint_stars.fbz2ibz
    @test any(sc.kpoint_stars.trev)  # antiunitary star members are exercised
    σ = (ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1])
    spin(C) = cat((C' * kron(Matrix(I, 2, 2), s) * C for s in σ)...; dims = 3)
    S_ibz = stack(spin, states.C_ibz)
    S_fbz = stack(spin, states.Csym)

    law = Wannier.AxialVector(time_reversal = Wannier.Odd())
    spin_fbz = reconstruct_bloch_operator(BlochOperator(S_ibz; law, hermitian = true), sm)
    @test size(spin_fbz.values) == size(S_fbz)
    @test spin_fbz.values ≈ S_fbz atol = 1.0e-12
    @test Wannier._check_reconstructed_gauge(:spin, spin_fbz, sm) === nothing
    # a time-reversal-even law fails at the antiunitary star members
    even = Wannier.AxialVector(time_reversal = Wannier.Even())
    wrong = reconstruct_bloch_operator(BlochOperator(S_ibz; law = even, hermitian = true), sm)
    @test maximum(abs, wrong.values - S_fbz) > 1.0e-2
    # the IBZ construction from the reconstructed operator equals the FBZ
    # construction from the exact full-mesh matrices
    operators = (; spin = spin_fbz)
    factorized = TightBindingModel(sm; centers = :target, operators)
    reference = TightBindingModel(
        sm; centers = :target, construction = FBZConstruction(),
        operators = (; spin = BlochOperator(S_fbz; law, hermitian = true)),
    )
    @test factorized.operators.spin.coefficients ≈ reference.operators.spin.coefficients atol = 1.0e-10
    # a band-diagonal scalar takes the eigenvalue path
    scalar = Wannier.Scalar(time_reversal = Wannier.Even())
    squared = reconstruct_bloch_operator(BlochOperator(sm.eigenvalues .^ 2; law = scalar, hermitian = true), sm)
    @test squared.values ≈ Wannier.reconstruct_eigenvalues(sm.eigenvalues, sc) .^ 2
    @test_throws DimensionMismatch reconstruct_bloch_operator(BlochOperator(S_fbz; law, hermitian = true), sm)
end

@testitem "IBZ construction: Si2" setup = [Si2HSE] begin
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
    # a full-matrix operator in the reconstructed gauge passes the gauge check;
    # one in the gauge of an independent run (here: a random unitary within
    # each star member, as a separate nscf run would give) is rejected
    E = Wannier.reconstruct_eigenvalues(Ei, sc)
    full = zeros(ComplexF64, size(E, 1), size(E, 1), 1, size(E, 2))
    for ik in axes(E, 2)
        full[:, :, 1, ik] .= Diagonal(E[:, ik] .^ 2)
    end
    law = Wannier.Scalar(time_reversal = Wannier.Even())
    @test Wannier._check_reconstructed_gauge(:full, BlochOperator(full; law, hermitian = true), sm) === nothing
    foreign = copy(full)
    for ikf in axes(E, 2)
        ikf in sc.kpoint_stars.ibz2fbz && continue
        V = Wannier.lowdin_orthonormalize(randn(ComplexF64, size(E, 1), size(E, 1)))
        foreign[:, :, 1, ikf] .= V' * full[:, :, 1, ikf] * V
    end
    @test_throws ArgumentError TightBindingModel(
        sm; centers = :target, operators = (; foreign = BlochOperator(foreign; law, hermitian = true)),
    )
    reference = TightBindingModel(sm; centers = :target, operators, construction = FBZConstruction())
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
    hr = (; hamiltonian_position = HamiltonianPosition())
    O = TightBindingModel(sm; centers = :target, operators = hr).operators.hamiltonian_position.coefficients
    O_ref = TightBindingModel(sm; centers = :target, operators = hr, construction = FBZConstruction()).operators.hamiltonian_position.coefficients
    @test norm(O - O_ref) < 1.0e-7 * norm(O_ref)
    @test maximum(values(covariance_residual(factorized, factorized.symmetry))) < 1.0e-10
    midpoint = (; berry_connection = BerryConnection(; translation_invariant = true))
    O = TightBindingModel(sm; centers = :target, operators = midpoint).operators.berry_connection.coefficients
    O_ref = TightBindingModel(sm; centers = :target, operators = midpoint, construction = FBZConstruction()).operators.berry_connection.coefficients
    @test norm(O - O_ref) < 1.0e-7 * norm(O_ref)

    # the gauge centers come from the IBZ-factorized kernels
    from_gauge = TightBindingModel(sm; atol = 1.0e-3)
    from_gauge_ref = TightBindingModel(sm; atol = 1.0e-3, construction = FBZConstruction())
    # to the symmetry noise of the IBZ overlaps (the Hermiticity-pair halving)
    @test maximum(norm, from_gauge.centers - from_gauge_ref.centers) < 1.0e-6
    @test from_gauge.operators.hamiltonian.coefficients ≈ from_gauge_ref.operators.hamiltonian.coefficients
end

# Ge4Ru4: the Ru e_g pairs are mixed by their threefold site symmetry; the
# references of the translation-invariant connection are their common Fréchet
# centers, which the diagonal returns as the mean over each pair.
@testitem "IBZ construction: translation-invariant connection with multiplets" begin
    using LinearAlgebra, WannierIO
    using Wannier.Datasets
    sm = read_w90_ibz(dataset"Ge4Ru4/Ge4Ru4")
    U_ibz = WannierIO.read_u_mat(joinpath(dataset"Ge4Ru4/gauges", "sawf_schur_converged_u_ibz.mat")).U
    operators = (; berry_connection = BerryConnection(; translation_invariant = true))
    tb = TightBindingModel(sm, U_ibz; operators)
    tb_fbz = TightBindingModel(sm, U_ibz; operators, construction = FBZConstruction())
    @test tb.Rspace.vectors == tb_fbz.Rspace.vectors
    A, A_fbz = tb.operators.berry_connection.coefficients, tb_fbz.operators.berry_connection.coefficients
    @test norm(A - A_fbz) < 1.0e-7 * norm(A_fbz)

    frechet = evaluate(sm, Frechet(), U_ibz)
    iR0 = findfirst(iszero, tb.Rspace.vectors)
    diagonal(n) = real(A[n, n, :, iR0])
    for g in Wannier._multiplets(sm.constraint.wannier_symmetry)
        @test norm(sum(diagonal, g) / length(g) - frechet.r[first(g)]) < 1.0e-6
    end
    # the gauge centers of the model are the Fréchet centers, one per multiplet,
    # which define a Wannier symmetry; the Marzari-Vanderbilt centers of the
    # members of an e_g pair differ by 0.04 Å and do not
    lattice = real_lattice(sm)
    @test maximum(norm, [lattice * c for c in tb.centers] - frechet.r) < 1.0e-10
    @test maximum(norm, tb.centers - tb_fbz.centers) < 1.0e-10
    r_mv = spread(sm, U_ibz).r
    @test norm(r_mv[18] - r_mv[21]) > 1.0e-2
end
