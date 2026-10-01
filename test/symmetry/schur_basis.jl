@testitem "irrep-copy decomposition retries accidental eigenvalue collisions" begin
    using LinearAlgebra, Random

    dim = 56
    representation = [Matrix{ComplexF64}(I, dim, dim)]
    copies = Wannier._irrep_copies(representation, MersenneTwister(2370))
    @test length(copies) == dim
    @test all(size(Q, 2) == 1 for (Q, _) in copies)
end

@testitem "irrep alignment does not discard an equivalent copy with zero probe overlap" begin
    using LinearAlgebra

    # Projective two-dimensional irrep of the four-element Pauli quotient.
    # Its commutant consists of scalar matrices: a traceless probe projects
    # to zero even when matching the representation to itself.
    identity = Matrix{ComplexF64}(I, 2, 2)
    x = ComplexF64[0 1; 1 0]
    z = ComplexF64[1 0; 0 -1]
    representation = [identity, x, z, x * z]
    u = Wannier._align_to(representation, representation)
    @test u !== nothing
    if u !== nothing
        @test u' * u ≈ identity
        @test all(a * u ≈ u * a for a in representation)
    end
end

@testitem "deterministic irrep alignment and noisy representation diagnostics" begin
    using LinearAlgebra

    identity = Matrix{ComplexF64}(I, 2, 2)
    x = ComplexF64[0 1; 1 0]
    z = ComplexF64[1 0; 0 -1]
    reference = [identity, x, z, x * z]
    v = ComplexF64[1 im; im 1] / sqrt(2)
    rotated = [v * a * v' for a in reference]
    u = Wannier._align_to(rotated, reference)
    @test u !== nothing
    @test norm(u' * u - I) < 1.0e-12
    @test all(norm(a * u - u * b) < 1.0e-12 for (a, b) in zip(rotated, reference))
    # Same input has no RNG dependence; one arbitrary common phase is allowed.
    @test Wannier._align_to(rotated, reference) ≈ u

    trivial = [ones(ComplexF64, 1, 1), ones(ComplexF64, 1, 1)]
    odd = [ones(ComplexF64, 1, 1), -ones(ComplexF64, 1, 1)]
    @test Wannier._align_to(trivial, odd) === nothing
    @test abs(only(Wannier._align_to(trivial, trivial))) ≈ 1
    @test Wannier._align_to(reference, repeat(trivial, 2)) === nothing
    @test_throws DimensionMismatch Wannier._align_to(reference, reference[1:2])

    noisy = copy(rotated)
    noisy[2] = cis(1.0e-6) * noisy[2]
    un = Wannier._align_to(noisy, reference; rtol = 1.0e-4)
    @test norm(un' * un - I) < 1.0e-12
    @test all(norm(a * un - un * b) < 1.0e-4 for (a, b) in zip(noisy, reference))

    # Characters alone do not certify inconsistent/noisy input matrices.
    broken = copy(rotated)
    broken[2] = cis(0.1) * broken[2]
    @test_throws r"no accurate intertwiner" Wannier._align_to(broken, reference)
    @test_throws r"irreducibility" Wannier._align_to([identity], [identity])
end
