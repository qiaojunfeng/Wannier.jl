@testmodule Bi2Se3SOC begin
    # Bi2Se3 Z2 obstruction as an infeasible band representation (SAWF paper, TQC
    # table). The tutorial docs/literate/examples/tqc_bi2se3.jl shows the same.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    export root, build, feasibility, spreads, quartic, mlwf_gauge

    root = dataset"Bi2Se3_soc"
    reference_dir = joinpath(root, "reference")
    build(mesh; kwargs...) = read_w90_ibz(joinpath(root, "k$mesh", "Bi2Se3"); kwargs...)
    mlwf_gauge(mesh) = WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_mlwf_u.mat")).U
    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
    spreads = read_table(joinpath(reference_dir, "spreads.csv"))
    quartic = read_table(joinpath(reference_dir, "quartic.csv"))
end

@testitem "Bi2Se3: the Se-p target is infeasible exactly at Γ" setup = [Bi2Se3SOC] begin
    for mesh in (4, 6, 8)
        i = findfirst(==(mesh), feasibility.mesh)
        sm = build(mesh)
        @test n_bands(sm) == 18 && n_wannier(sm) == 18
        symops = symmetry_operations(sm)
        @test length(symops) == Int(feasibility.n_symops[i]) && count(op -> op.time_reversal, symops) == Int(feasibility.n_antiunitary[i])
        @test n_kpoints(sm) == Int(feasibility.nk_ibz[i])
        report = wannier_feasibility(sm)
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
    for mesh in (4, 6, 8)
        i = findfirst(==(mesh), spreads.mesh)
        sm = build(mesh)
        model = Wannier.Model(sm)
        U = mlwf_gauge(mesh)
        @test maximum(opnorm(U[:, :, k]' * U[:, :, k] - I) for k in axes(U, 3)) < 1.0e-11
        @test isapprox(spread(model, U).Ω, spreads.omega_mlwf_A2[i]; atol = 1.0e-6)
        # the MLWF starts from the flux-adapted parallel transport (omega_start_A2),
        # not from the Se-p projection: the covariant projection of this
        # infeasible target is exactly singular, so its Löwdin-orthonormalized
        # start is fixed by rounding, not by the data
        @test spreads.omega_start_A2[i] > spreads.omega_mlwf_A2[i]
    end
    # converged on every mesh, to ~5% from 6^3 on; the 4^3 mesh is too coarse
    # for the 9.8 Å cell to be meaningful
    @test all(==(true), spreads.converged)
    Ω6, Ω8 = (spreads.omega_mlwf_A2[findfirst(==(mesh), spreads.mesh)] for mesh in (6, 8))
    @test abs(Ω8 - Ω6) / Ω8 < 0.05
    @test isapprox(Ω6, 88.22; atol = 0.01)
    @test isapprox(Ω8, 92.45; atol = 0.01)
    @test all(<(1.0e-4), spreads.gradient_norm)
end

@testitem "Bi2Se3: time reversal alone, feasible target and quartic gap" setup = [Bi2Se3SOC] begin
    using LinearAlgebra
    # reference/quartic.csv and gauges/kN_quartic_* (reference/quartic.jl): under
    # {E, Θ} the Se-p target passes the pointwise test, and the quartic energy of
    # the shipped Θ-constrained minimizer exceeds the unconstrained one by a gap
    # that grows with the mesh
    Δ = Float64[]
    for mesh in (4, 6, 8)
        i = findfirst(==(mesh), quartic.mesh)
        sm = build(mesh)
        theta = findall(op -> op.W == I && all(iszero, op.v), symmetry_operations(sm))
        @test length(theta) == 2 && count(ig -> symmetry_operations(sm)[ig].time_reversal, theta) == 1
        sm_theta = SymmetricModel(sm, theta)
        @test n_kpoints(sm_theta) == Int(quartic.nk_ibz_theta[i])
        @test isfeasible(wannier_feasibility(sm_theta)) && quartic.theta_feasible[i] == true
        U_theta = WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_quartic_theta_u_ibz.mat")).U
        U_free = WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_quartic_free_u.mat")).U
        @test covariance_residual(U_theta, sm_theta) < 1.0e-10
        Q4_theta = quartic_energy(sm_theta, U_theta).Q4
        Q4_free = quartic_energy(Wannier.Model(sm), U_free).Q4
        @test isapprox(Q4_theta, quartic.quartic_theta_A4[i]; atol = 1.0e-3)
        @test isapprox(Q4_free, quartic.quartic_free_A4[i]; atol = 1.0e-3)
        @test isapprox(spread(sm_theta, U_theta).Ω, quartic.omega_of_quartic_theta_A2[i]; atol = 1.0e-6)
        push!(Δ, Q4_theta - Q4_free)
        # the Kramers-paired spread minimum stays within 0.03 Å² of the MLWF
        @test 0 < quartic.omega_theta_from_quartic_A2[i] - spreads.omega_mlwf_A2[findfirst(==(mesh), spreads.mesh)] < 0.03
    end
    @test issorted(Δ) && all(>(10), Δ)
    @test round.(Δ) == [13, 26, 47]
end
