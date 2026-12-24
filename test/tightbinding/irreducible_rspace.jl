# Irreducible R storage (src/tightbinding/irreducible_rspace.jl) against the
# full storage of the same symmetric model.

@testitem "irreducible R storage: Kane-Mele and Si2" setup = [Si2HSE] begin
    using Wannier.AnalyticModels
    using WannierIO, Wannier.Datasets
    using LinearAlgebra, Random

    function compare(sm, fermi_energy; kwargs...)
        operators = (; berry_connection = BerryConnection())
        full = TightBindingModel(sm; operators, kwargs...)
        irreducible = TightBindingModel(sm; operators, Rspace_storage = IrreducibleRspace(; chunk_size = 7), kwargs...)
        @test irreducible.Rspace.vectors == full.Rspace.vectors
        for name in keys(full.operators)
            A = irreducible.operators[name].coefficients
            @test A isa Wannier.IrreducibleCoefficients
            @test size(A) == size(full.operators[name].coefficients)
            # indexing expands block by block; it reproduces the dense array
            @test collect(A) ≈ full.operators[name].coefficients atol = 1.0e-12
            # one block per orbit replaces the full array
            @test sum(length, A.representatives) < length(A) / 2
        end
        kpoints = [Wannier.Vec3(rand(Xoshiro(k), 3)...) for k in 1:9]
        observables = (BandEnergy(), BandVelocity(), BerryCurvature(fermi_energy))
        a, b = interpolate(full, observables, kpoints), interpolate(irreducible, observables, kpoints)
        for name in keys(a)
            @test getproperty(b, name) ≈ getproperty(a, name) atol = 1.0e-10
        end
        return full
    end

    km = KaneMele(; sublattice_potential = 0.5)
    compare(SymmetricModel(km, 6; target = :B, group = :p3m1), 0.0)

    sc = Si2HSE.sc_cleaned
    Ai = Wannier.lowdin_orthonormalize(Wannier.project_covariant(read_amn(dataset"Si2_hse/Si2.iamn").A, sc))
    Ei = Si2HSE.eigenvalues_ibz
    win = read_win(dataset"Si2_hse/Si2.win")
    frozen = first(Wannier.disentanglement_states(Ei; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    sm = SymmetricModel(Crystal(win["unit_cell_cart"], win["atoms_frac"]), sc, read_mmn(dataset"Si2_hse/Si2.immn").M, Ai, Ei, frozen, trues(size(frozen)))
    full = compare(sm, 6.0; centers = :target)

    # an inhomogeneous law other than the Berry connection is not supported
    @test_throws ArgumentError TightBindingModel(
        sm; centers = :target, construction = FBZConstruction(),
        operators = (; hamiltonian_position = HamiltonianPosition()), Rspace_storage = IrreducibleRspace(),
    )
    @test_throws ArgumentError IrreducibleRspace(; chunk_size = 0)
end

@testitem "irreducible R storage: direct construction" setup = [Si2HSE] begin
    using Wannier.AnalyticModels
    using WannierIO, Wannier.Datasets
    using LinearAlgebra

    # IBZConstruction with a minimum-distance realization builds the storage
    # from the orbit representatives directly; compressing the dense model
    # afterwards gives the same R-vectors and coefficients
    function compare_direct(sm, U = Wannier._initial_U_ibz(sm); kwargs...)
        operators = (; berry_connection = BerryConnection())
        dense = TightBindingModel(sm, U; operators, kwargs...)
        compressed = Wannier._irreducible_storage(dense, IrreducibleRspace())
        direct = TightBindingModel(sm, U; operators, Rspace_storage = IrreducibleRspace(), kwargs...)
        @test direct.Rspace.vectors == dense.Rspace.vectors
        for name in keys(dense.operators)
            A = direct.operators[name].coefficients
            @test A isa Wannier.IrreducibleCoefficients
            @test collect(A) ≈ dense.operators[name].coefficients atol = 1.0e-10 * maximum(abs, dense.operators[name].coefficients)
            @test Wannier.n_orbits(A.orbits) == Wannier.n_orbits(compressed.operators[name].coefficients.orbits)
        end
        return nothing
    end

    compare_direct(SymmetricModel(KaneMele(; sublattice_potential = 0.5), 6; target = :B, group = :p3m1))
    sc = Si2HSE.sc_cleaned
    Ai = Wannier.lowdin_orthonormalize(Wannier.project_covariant(read_amn(dataset"Si2_hse/Si2.iamn").A, sc))
    Ei = Si2HSE.eigenvalues_ibz
    win = read_win(dataset"Si2_hse/Si2.win")
    frozen = first(Wannier.disentanglement_states(Ei; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    compare_direct(
        SymmetricModel(Crystal(win["unit_cell_cart"], win["atoms_frac"]), sc, read_mmn(dataset"Si2_hse/Si2.immn").M, Ai, Ei, frozen, trues(size(frozen)));
        centers = :target,
    )
    # spinful, nonsymmorphic, with gauge centers off their Wyckoff sites
    prefix = joinpath(dataset"ZrSiS_soc", "ZrSiS")
    compare_direct(read_w90_ibz(prefix), WannierIO.read_u_mat(joinpath(dataset"ZrSiS_soc", "gauges", "sawf_schur_u_ibz.mat")).U)
end
