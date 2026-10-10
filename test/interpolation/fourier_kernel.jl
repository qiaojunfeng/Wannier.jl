# Fourier kernels (src/interpolation/fourier_kernel.jl): the Hermiticity-halved
# sums O(q) = O(0) + A + A†, ∇O = C + C† against the full sums.

@testitem "Hermiticity-halved Fourier sums" setup = [Si2HSE] begin
    using Wannier.AnalyticModels
    using WannierIO, Wannier.Datasets
    using LinearAlgebra, Random

    kpoints = [Wannier.Vec3(rand(Xoshiro(k), 3)...) for k in 1:5]
    function compare_halved(tb, name)
        operator = getproperty(tb.operators, name)
        half_lattice = Wannier._hermitian_half_lattice(operator, tb.Rspace)
        @test half_lattice isa Wannier._HalfLattice
        T = ComplexF64
        phase = Wannier._fourier_phase_block(tb.Rspace, kpoints, eachindex(kpoints), T)
        shape = size(operator.coefficients)[1:(end - 1)]
        full, halved = Array{T}(undef, shape..., length(kpoints)), Array{T}(undef, shape..., length(kpoints))
        Wannier._evaluate_wannier_operator!(full, operator, phase)
        Wannier._evaluate_wannier_operator!(halved, operator, phase, half_lattice)
        @test halved ≈ full atol = 1.0e-12 * maximum(abs, full)
        n_values = prod(shape)
        gradient_full, gradient_halved = (Array{T}(undef, shape..., 3, length(kpoints)) for _ in 1:2)
        buffers() = (similar(phase), Matrix{T}(undef, n_values, length(kpoints)))
        Wannier._evaluate_wannier_operator_gradient!(gradient_full, operator, tb.Rspace, phase, buffers()...)
        Wannier._evaluate_wannier_operator_gradient!(gradient_halved, operator, tb.Rspace, phase, buffers()..., half_lattice)
        @test gradient_halved ≈ gradient_full atol = 1.0e-12 * maximum(abs, gradient_full)
        return nothing
    end

    # analytic hoppings, and a symmetric DFT model with its Berry connection,
    # in full and in irreducible storage
    compare_halved(TightBindingModel(KaneMele(; sublattice_potential = 0.5)), :hamiltonian)
    sc = Si2HSE.sc_cleaned
    Ai = Wannier.lowdin_orthonormalize(Wannier.project_covariant(read_amn(dataset"Si2_hse/Si2.iamn").A, sc))
    Ei = Si2HSE.eigenvalues_ibz
    win = read_win(dataset"Si2_hse/Si2.win")
    frozen = first(Wannier.disentanglement_states(Ei; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    sm = SymmetricModel(Crystal(win["unit_cell_cart"], win["atoms_frac"]), sc, read_mmn(dataset"Si2_hse/Si2.immn").M, Ai, Ei, frozen, trues(size(frozen)))
    operators = (; berry_connection = BerryConnection())
    for Rspace_storage in (FullRspace(), IrreducibleRspace(; chunk_size = 5))
        tb = TightBindingModel(sm; centers = :target, operators, Rspace_storage)
        compare_halved(tb, :hamiltonian)
        compare_halved(tb, :berry_connection)
    end

    # coefficients that are not Hermitian are evaluated in full even when the
    # operator is flagged Hermitian
    model = Wannier.Model(Wannier.Model(sm); gauges = Wannier.reconstruct_gauges(Ai, sc))
    raw = TightBindingModel(model; operators = (; berry_connection = BerryConnection(; force_hermiticity = false)))
    @test isnothing(Wannier._hermitian_half_lattice(raw.operators.berry_connection, raw.Rspace))
end
