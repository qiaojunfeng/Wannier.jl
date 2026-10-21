@testitem "BerryConnection construction" begin
    using Wannier.Datasets
    model = read_w90(
        dataset"Si2_valence/Si2_valence"; chk = dataset"Si2_valence/outputs/Si2_valence.chk.fmt"
    )
    tb = TightBindingModel(
        model;
        operators = (;
            berry_connection = BerryConnection(; force_hermiticity = false),
        ),
        Rspace_scheme = WignerSeitz(),
    )
    connection = Wannier._evaluate_wannier_operator(
        tb.operators.berry_connection,
        tb.Rspace,
        model.kneighbors.kpoints,
        eachindex(model.kneighbors.kpoints),
    )
    reference_connection = Wannier._dense_berry_connection(
        Wannier._berry_connection_kspace(
            model; force_hermiticity = false
        )
    )
    @test maximum(abs, connection - reference_connection) < 5.0e-7
    @test component_size(tb.operators.berry_connection) == (3,)
end

# A rigid shift of every Wannier function by t, M(k, b) → e^{-ib·t} M(k, b),
# moves every center by t, under which ⟨0i|r|Rj⟩ must gain t δ_ij δ_R0 and
# nothing else. Only the midpoint-referenced connection does; the default one
# changes by much more.
@testitem "translation-invariant BerryConnection" begin
    using LinearAlgebra
    using Wannier.Datasets
    model = read_w90(dataset"Si2_coarse/Si2"; chk = dataset"Si2_coarse/outputs/Si2.chk")
    t = Wannier.Vec3(0.37, -0.21, 0.13)
    overlaps = copy(model.overlaps)
    for (ib, b) in enumerate(bvectors(model))
        overlaps[:, :, ib, :] .*= cis(-dot(b, t))
    end
    shifted = Wannier.Model(model; overlaps)
    @test center(shifted) ≈ center(model) .+ Ref(t)

    function deviation(connection, Rspace_scheme)
        operators = (; berry_connection = connection)
        tb = TightBindingModel(model; operators, Rspace_scheme)
        tb_shifted = TightBindingModel(shifted; operators, Rspace_scheme)
        @test tb_shifted.Rspace.vectors == tb.Rspace.vectors
        ΔA = tb_shifted.operators.berry_connection.coefficients - tb.operators.berry_connection.coefficients
        iR0 = findfirst(iszero, tb.Rspace.vectors)
        for i in axes(ΔA, 1), α in 1:3
            ΔA[i, i, α, iR0] -= t[α]
        end
        return maximum(abs, ΔA), tb
    end
    for scheme in (MinimumDistance(), WignerSeitz())
        δ, tb = deviation(BerryConnection(; translation_invariant = true), scheme)
        @test δ < 1.0e-12
        # the R = 0 diagonal of the formula is the Fréchet center, unset by hand
        A = tb.operators.berry_connection.coefficients
        iR0 = findfirst(iszero, tb.Rspace.vectors)
        rc = evaluate(model, Frechet()).r
        @test maximum(i -> norm(A[i, i, :, iR0] - rc[i]), axes(A, 1)) < 1.0e-9
        # Hermitian, ⟨0i|r|Rj⟩ = conj ⟨0j|r|-R i⟩, which the phase e^{-ib·R/2}
        # of the selected R-vectors is needed for (the rigid shift does not
        # see it): with e^{-ib·R}, 1 or e^{+ib·R/2} the residual is 6e-2
        Rs = tb.Rspace.vectors
        for (iR, R) in enumerate(Rs), α in 1:3
            jR = findfirst(==(-R), Rs)
            isnothing(jR) || @test maximum(abs, A[:, :, α, iR] - A[:, :, α, jR]') < 1.0e-12
        end
    end
    δ_default, _ = deviation(BerryConnection(), MinimumDistance())
    @test δ_default > 1.0e-2

    @test BerryConnection(; translation_invariant = true).imlog_diag == false
    @test_throws ArgumentError BerryConnection(; translation_invariant = true, imlog_diag = true)
    @test_throws ArgumentError BerryConnection(; translation_invariant = true, force_hermiticity = true)
end
