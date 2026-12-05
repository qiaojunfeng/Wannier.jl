@testmodule SyntheticCandidates begin
    using Wannier, WannierIO
    export candidate
    orbital(m) = WannierIO.HydrogenOrbital(;
        center = [0.0, 0.0, 0.0], n = 1, l = 2, m, α = 1.0, zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0],
    )
    # a candidate of `n` functions with a given status, spread and largest residual
    function candidate(n, status; Ω = 1.0, max = 0.01)
        localized = status in (:passed, :mesh_too_coarse)
        spread = localized ? Wannier.Spread(Ω, Ω, 0.0, 0.0, 0.0, fill(Ω / n, n), fill(Wannier.Vec3(0.0, 0.0, 0.0), n)) : nothing
        residual = localized ? BandEnergyResidual{Float64}(max / 2, max, 0.0, 10.0, 1, [1]) : nothing
        return BasisCandidate{Float64}(
            Wannier.Orbital[orbital(m) for m in 1:n], "", status, nothing, 1.0, nothing, spread,
            localized, :gradient_tolerance, 0.0, residual, nothing, 0.0,
        )
    end
end

@testitem "_rank: fewest functions, then spread, then largest residual, then order" setup = [SyntheticCandidates] begin
    @test Wannier._rank([candidate(4, :mesh_too_coarse), candidate(3, :infeasible)]) === nothing
    # the smallest passing basis wins, whatever its spread and residual
    @test Wannier._rank([candidate(5, :passed; Ω = 1.0), candidate(4, :passed; Ω = 9.0, max = 0.05), candidate(3, :mesh_too_coarse)]) == 2
    # equal size: the smaller spread, although its residual is larger
    @test Wannier._rank([candidate(4, :passed; Ω = 3.0, max = 0.01), candidate(4, :passed; Ω = 2.0, max = 0.04)]) == 2
    # equal size and spread: the smaller largest residual
    @test Wannier._rank([candidate(4, :passed; max = 0.04), candidate(4, :passed; max = 0.01)]) == 2
    # an exact tie keeps the order of the list
    @test Wannier._rank([candidate(4, :passed), candidate(4, :passed)]) == 1
end

@testitem "_outcome of a search" setup = [SyntheticCandidates] begin
    @test Wannier._outcome([candidate(4, :mesh_too_coarse), candidate(5, :passed)], Int[]) === :selected
    @test Wannier._outcome([candidate(4, :mesh_too_coarse), candidate(5, :not_converged)], Int[]) === :mesh_too_coarse
    @test Wannier._outcome([candidate(4, :infeasible), candidate(5, :not_run)], Int[]) === :budget_exhausted
    @test Wannier._outcome([candidate(4, :infeasible)], [5, 6]) === :budget_exhausted
    @test Wannier._outcome([candidate(4, :mesh_too_coarse)], [5, 6]) === :budget_exhausted
    @test Wannier._outcome([candidate(4, :outside_superset), candidate(5, :outside_superset)], Int[]) === :projector_outside_superset
    @test Wannier._outcome([candidate(4, :infeasible), candidate(5, :not_converged)], Int[]) === :no_passing_basis
    @test Wannier._outcome(BasisCandidate{Float64}[], Int[]) === :no_passing_basis
end
