@testitem "irrep-copy decomposition retries accidental eigenvalue collisions" begin
    using LinearAlgebra, Random

    dim = 56
    representation = [Matrix{ComplexF64}(I, dim, dim)]
    copies = Wannier._irrep_copies(representation, MersenneTwister(2370))
    @test length(copies) == dim
    @test all(size(Q, 2) == 1 for (Q, _) in copies)
end

@testitem "irrep-copy decomposition splits clusters that merge inequivalent irreps" begin
    using LinearAlgebra, Random

    # Z2 = {E, C} with 200 copies of each one-dimensional irrep, in a random
    # basis: the commutant spectra of the two isotypic components are
    # independent and collide within the clustering tolerance in practically
    # every draw (as for the 122 bands of Cu2P2Zr under a two-element little
    # group), so redrawing alone fails and the merged clusters must be split
    n = 200
    rng = MersenneTwister(20261109)
    U = Matrix(qr(randn(rng, ComplexF64, 2n, 2n)).Q)
    C = U * Diagonal([ones(n); -ones(n)]) * U'
    representation = [Matrix{ComplexF64}(I, 2n, 2n), C]
    @test !all(Wannier._is_irreducible(ρQ) for (_, ρQ) in Wannier._commutant_copies(representation, MersenneTwister(1)))
    copies = Wannier._irrep_copies(representation, MersenneTwister(1))
    @test length(copies) == 2n
    @test count(((_, ρQ),) -> real(tr(ρQ[2])) > 0, copies) == n
    Q = reduce(hcat, first.(copies))
    @test norm(Q' * Q - I) < 1.0e-10
    @test maximum(norm(ρ * Qc - Qc * ρQ[i]) for (Qc, ρQ) in copies for (i, ρ) in enumerate(representation)) < 1.0e-10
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
