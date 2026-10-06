@testitem "Model rejects more frozen bands than Wannier functions" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence_coarse/Si2")
    frozen = falses(size(model.eigenvalues))
    frozen[1:min(n_wannier(model) + 1, n_bands(model)), 1] .= true
    if n_bands(model) > n_wannier(model)
        @test_throws ArgumentError Wannier.Model(
            model.crystal, model.kneighbors, model.overlaps, model.gauges, model.eigenvalues, frozen
        )
    end
    ok = falses(size(model.eigenvalues))
    ok[1:n_wannier(model), :] .= true
    @test Wannier.Model(
        model.crystal, model.kneighbors, model.overlaps, model.gauges, model.eigenvalues, ok
    ) isa Wannier.Model
end

@testitem "bvectors(model)" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence_coarse/Si2")
    @test bvectors(model) == bvectors(model.kneighbors)
    bfrac = bvectors(model; fractional = true)
    @test bfrac == bvectors(model.kneighbors; fractional = true)
    @test Ref(reciprocal_lattice(model)) .* bfrac ≈ bvectors(model)
end

@testitem "Model(model; fields...) replaces only the given fields" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2_valence_coarse/Si2")
    U = Wannier.lowdin_orthonormalize(model.gauges .+ 0.1im)
    copied = Wannier.Model(model; gauges = U)
    @test copied.gauges == U
    @test copied.kneighbors === model.kneighbors
    @test copied.overlaps == model.overlaps
    @test copied.eigenvalues == model.eigenvalues
    @test copied.frozen_states == model.frozen_states
    @test Wannier.Model(model).gauges == model.gauges
    # validated as by the field-wise constructor
    @test_throws AssertionError Wannier.Model(model; gauges = U[:, :, 1:(end - 1)])
end


@testitem "overlap_hermiticity_residual" begin
    using Wannier.Datasets

    model = read_w90(dataset"Si2/Si2")
    ε = overlap_hermiticity_residual(model)
    @test ε < 1.0e-10
    @test overlap_hermiticity_residual(model.overlaps, model.kneighbors) == ε

    # one changed entry shows up as the Frobenius norm of the change
    broken = copy(model.overlaps)
    broken[1, 2, 1, 1] += 0.3
    @test overlap_hermiticity_residual(broken, model.kneighbors) ≈ 0.3 atol = 1.0e-8
    # and disappears when the mask leaves its band out
    keep = [setdiff(1:n_bands(model), 2) for _ in 1:n_kpoints(model)]
    @test overlap_hermiticity_residual(broken, model.kneighbors; bands = keep) <= ε
    mask = [trues(n_bands(model)) for _ in 1:n_kpoints(model)]
    @test overlap_hermiticity_residual(broken, model.kneighbors; bands = mask) ≈ 0.3 atol = 1.0e-8
    @test_throws DimensionMismatch overlap_hermiticity_residual(model; bands = keep[1:1])
end
