@testmodule Bi2Se3SOC begin
    # Bi2Se3 Z2 obstruction as an infeasible band representation (SAWF paper, TQC
    # table). The tutorial docs/literate/examples/tqc_bi2se3.jl shows the same.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    export root, build, feasibility, spreads, mlwf_gauge

    root = dataset"Bi2Se3_soc"
    reference_dir = joinpath(root, "reference")
    build(mesh; kwargs...) = read_w90_ibz(joinpath(root, "k$mesh", "Bi2Se3"); kwargs...)
    mlwf_gauge(mesh) = WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_mlwf_u.mat")).U
    feasibility = readdlm(joinpath(reference_dir, "feasibility.csv"), ','; skipstart = 1)
    spreads = readdlm(joinpath(reference_dir, "spreads.csv"), ','; skipstart = 1)
end

@testitem "Bi2Se3: the Se-p target is infeasible exactly at Γ" setup = [Bi2Se3SOC] begin
    for (i, mesh) in enumerate((4, 6, 8))
        sm = build(mesh)
        @test n_bands(sm) == 18 && n_wannier(sm) == 18
        symops = sm.constraint.wannier_symmetry.symops
        @test length(symops) == Int(feasibility[i, 3]) && count(op -> op.time_reversal, symops) == Int(feasibility[i, 4])
        @test n_kpoints(sm) == Int(feasibility[i, 2])
        report = feasibility_report(sm)
        @test !isfeasible(report)
        bad = infeasible_kpoints(report)
        @test length(bad) == 1
        @test all(isapprox.(report.kpoints_ibz[only(bad)], 0; atol = 1.0e-8))
        # one Kramers pair exchanged parity: the target has 4 and 2 copies of the
        # two two-dimensional irreps where the (all frozen, isolated) bands have 3 and 3
        violating = [(c.dim, c.mf, c.mw, c.mb) for c in report[only(bad)] if !c.feasible]
        @test violating == [(2, 3, 4, 3), (2, 3, 2, 3)]
    end
end

@testitem "Bi2Se3: unconstrained MLWF of the same bands" setup = [Bi2Se3SOC] begin
    using LinearAlgebra
    for (i, mesh) in enumerate((4, 6, 8))
        sm = build(mesh)
        model = Wannier.Model(sm)
        U = mlwf_gauge(mesh)
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-11
        @test isapprox(spread(model, U).Ω, spreads[i, 5]; atol = 1.0e-6)
        # the MLWF starts from the flux-adapted parallel transport (column 4),
        # not from the Se-p projection: the covariant projection of this
        # infeasible target is exactly singular, so its Löwdin-orthonormalized
        # start is fixed by rounding, not by the data
        @test spreads[i, 4] > spreads[i, 5]
    end
    # converged on every mesh, to ~5% from 6^3 on; the 4^3 mesh is too coarse
    # for the 9.8 Å cell to be meaningful
    @test all(==(true), spreads[:, 9])
    @test abs(spreads[3, 5] - spreads[2, 5]) / spreads[3, 5] < 0.05
    @test isapprox(spreads[2, 5], 88.22; atol = 0.01)
    @test isapprox(spreads[3, 5], 92.45; atol = 0.01)
    @test all(<(1.0e-4), spreads[:, 8])
    # a covariant gauge does not exist: the MLWF is far from covariant
    res = constraint_residual(mlwf_gauge(8), build(8))
    @test res.covariance > 1 && res.reconstruction > 1
end
