# Orbits of Wannier-operator coefficients (src/tightbinding/orbits.jl): the
# orbit map on supercell classes, the group average, and the reconstruction
# of all coefficients from one stabilizer-averaged block per orbit.

@testitem "coefficient orbits: Kane-Mele" begin
    using Wannier.AnalyticModels
    using LinearAlgebra, Random

    km = KaneMele(; sublattice_potential = 0.5)
    tb = TightBindingModel(km)
    symops = Wannier.AnalyticModels.km_symops(:p3m1)
    basis = Wannier.AnalyticModels.km_basis_symmetry(km, symops)
    lattice = Wannier.real_lattice(tb)
    N = [6, 6, 1]

    # the analytic hoppings, folded onto the supercell classes of the kgrid
    H = tb.operators.hamiltonian.coefficients
    C = zeros(ComplexF64, 4, 4, 1, prod(N))
    for (iR, R) in enumerate(tb.Rspace.vectors)
        ic = Wannier._class_index(Wannier._reduce_class(R, N), N)
        C[:, :, 1, ic] .+= H[:, :, iR]
    end

    scalar = Wannier.Scalar(time_reversal = Wannier.Even())
    for hermitian in (false, true)
        orbits = Wannier._coefficient_orbits(basis, N; hermitian)
        order = Wannier._group_order(orbits)
        @test order == length(symops) * (hermitian ? 2 : 1)
        n_blks = Wannier.n_blocks(orbits.blocks)
        @test sum(length, orbits.members) == n_blks^2 * prod(N)
        @test all(k -> length(orbits.members[k]) * length(orbits.stabilizers[k]) == order, 1:Wannier.n_orbits(orbits))
        @test all(k -> first(orbits.members[k]) == orbits.representatives[k], 1:Wannier.n_orbits(orbits))

        # the spinful, time-reversal-symmetric Hamiltonian is invariant, and
        # its orbit representatives determine it
        Γ = Wannier._component_reps(scalar, basis, lattice)
        @test norm(Wannier._orbit_average(C, orbits, Γ) - C) < 1.0e-12
        representatives = Wannier._representative_coefficients(C, orbits, Γ)
        @test norm(Wannier._expand_orbits(representatives, orbits, Γ) - C) < 1.0e-12

        # for any law: the average is a projector, an expansion is invariant,
        # and expanding the representatives of an invariant array returns it
        laws = (
            scalar,
            Wannier.PolarVector(time_reversal = Wannier.Even()),
            Wannier.AxialVector(time_reversal = Wannier.Odd()),
        )
        for law in laws
            Γ = Wannier._component_reps(law, basis, lattice)
            X = randn(Xoshiro(7), ComplexF64, 4, 4, Wannier.n_components(law), prod(N))
            P = Wannier._orbit_average(X, orbits, Γ)
            @test norm(Wannier._orbit_average(P, orbits, Γ) - P) < 1.0e-12 * norm(P)
            E = Wannier._expand_orbits(Wannier._representative_coefficients(X, orbits, Γ), orbits, Γ)
            @test norm(Wannier._orbit_average(E, orbits, Γ) - E) < 1.0e-12 * norm(E)
            P_from_reps = Wannier._expand_orbits(Wannier._representative_coefficients(P, orbits, Γ), orbits, Γ)
            @test norm(P_from_reps - P) < 1.0e-12 * norm(P)
            # the orbit-wise projection of any array is the group average
            projected = Wannier._expand_orbits(Wannier._projected_representative_coefficients(X, orbits, Γ), orbits, Γ)
            @test norm(projected - P) < 1.0e-12 * norm(P)
        end
    end

    # folding onto the classes commutes with the orbit map, so the class-level
    # average agrees with the R-space closure of `symmetrize`, with and
    # without its Hermitian projection
    function fold(coefficients, vectors)
        folded = zeros(ComplexF64, 4, 4, 1, prod(N))
        for (iR, R) in enumerate(vectors)
            ic = Wannier._class_index(Wannier._reduce_class(R, N), N)
            folded[:, :, 1, ic] .+= coefficients[:, :, iR]
        end
        return folded
    end
    for hermitian in (false, true)
        coefficients = randn(Xoshiro(3), ComplexF64, 4, 4, length(tb.Rspace))
        operator = Wannier.WannierOperator(coefficients, scalar, tb.Rspace; hermitian)
        raw = TightBindingModel(tb.crystal, basis.centers, tb.Rspace, (; hamiltonian = operator), nothing)
        closed = symmetrize(raw, basis)
        orbits = Wannier._coefficient_orbits(basis, N; hermitian)
        Γ = Wannier._component_reps(scalar, basis, lattice)
        expected = fold(closed.operators.hamiltonian.coefficients, closed.Rspace.vectors)
        @test norm(Wannier._orbit_average(fold(coefficients, tb.Rspace.vectors), orbits, Γ) - expected) < 1.0e-12 * norm(expected)
    end

    # the Hermiticity pair adds at most a factor of two
    plain = Wannier._coefficient_orbits(basis, N; hermitian = false)
    paired = Wannier._coefficient_orbits(basis, N; hermitian = true)
    @test Wannier.n_orbits(plain) / 2 ≤ Wannier.n_orbits(paired) < Wannier.n_orbits(plain)

    # a kgrid whose supercell the rotations do not preserve has no classes
    @test_throws ArgumentError Wannier._coefficient_orbits(basis, [6, 4, 1]; hermitian = false)
end

@testitem "coefficient orbits: Si2 quotient coefficients" setup = [Si2HSE] begin
    using WannierIO, Wannier.Datasets
    using LinearAlgebra

    sc = Si2HSE.sc_cleaned
    symmetry = sc.wannier_symmetry
    gauge_ibz = Wannier.project_covariant(read_amn(dataset"Si2_hse/Si2.iamn").A, sc)
    U = Wannier.reconstruct_gauges(gauge_ibz, sc)
    ε = Wannier.reconstruct_eigenvalues(Si2HSE.eigenvalues_ibz, sc)
    kpoints = sc.kpoint_stars.kpoints_fbz
    N = Wannier.kgrid(Si2HSE.kneighbors)
    n_wann = size(U, 2)

    # quotient coefficients of the Wannier-gauge Hamiltonian of a covariant
    # gauge, one per supercell class (SM Eq. quotient_coefficient)
    C = zeros(ComplexF64, n_wann, n_wann, 1, prod(N))
    for ic in axes(C, 4)
        c = Wannier._class_vector(ic, N)
        for (ik, k) in enumerate(kpoints)
            Hk = U[:, :, ik]' * Diagonal(ε[:, ik]) * U[:, :, ik]
            C[:, :, 1, ic] .+= cis(-2π * dot(k, c)) .* Hk ./ length(kpoints)
        end
    end

    lattice = read_win(dataset"Si2_hse/Si2.win")["unit_cell_cart"]
    Γ = Wannier._component_reps(Wannier.Scalar(time_reversal = Wannier.Even()), symmetry, lattice)
    for hermitian in (false, true)
        orbits = Wannier._coefficient_orbits(symmetry, N; hermitian)
        @test norm(Wannier._orbit_average(C, orbits, Γ) - C) < 1.0e-8 * norm(C)
        representatives = Wannier._representative_coefficients(C, orbits, Γ)
        @test norm(Wannier._expand_orbits(representatives, orbits, Γ) - C) < 1.0e-8 * norm(C)
        # one block per orbit replaces the full coefficient array
        n_entries = sum(length, representatives)
        @test n_entries < length(C) / 4
    end
end
