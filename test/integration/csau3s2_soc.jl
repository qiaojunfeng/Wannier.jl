@testmodule CsAu3S2SOC begin
    # Fragile bands of CsAu3S2 (SAWF paper, TQC table): four-dimensional targets
    # infeasible, composites feasible. docs/literate/examples/tqc_csau3s2.jl shows
    # the same with prose. Tests use the 4^3 mesh for speed; the reference tables
    # hold all three meshes.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    import Crystalline, Spglib
    export root, build, setting, klabel, feasibility, spreads, sawf_ibz_gauge

    root = dataset"CsAu3S2_soc"
    reference_dir = joinpath(root, "reference")
    frozen = Dict("comp_Au_pz" => 5:8, "comp_Au_s" => 5:8)
    function build(mesh, target)
        sm = read_w90_ibz(joinpath(root, "k$mesh", target, "CsAu3S2"))
        haskey(frozen, target) && (sm.frozen_states[frozen[target], :] .= true)
        return sm
    end
    win = read_win(joinpath(root, "k4", "comp_Au_s", "CsAu3S2.win"))
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    # BCS label of the kpoint locus, with its free parameters off the special points: Σ(0.75)
    klabel(k) = string(kpoint_locus(setting, k))
    sawf_ibz_gauge(mesh, target, layout) = WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_sawf_$(layout)_u_ibz.mat")).U
    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
    spreads = read_table(joinpath(reference_dir, "spreads.csv"))
end

@testitem "CsAu3S2: fragile quartet rejected, composites feasible" setup = [CsAu3S2SOC] begin
    for mesh in (4, 6), target in ("frag_S_pz", "frag_Cs_spz", "comp_Au_pz", "comp_Au_s", "comp_AuS_dp")
        sm = build(mesh, target)
        row = findfirst(i -> feasibility.mesh[i] == mesh && feasibility.target[i] == target, eachindex(feasibility.mesh))
        @test n_bands(sm) == Int(feasibility.n_bands[row]) && n_wannier(sm) == Int(feasibility.n_wann[row])
        report = wannier_feasibility(sm)
        bad = unique(klabel.(report.kpoints_ibz[infeasible_kpoints(report)]))
        @test join(bad, ';') == string(feasibility.infeasible_kpoints[row])
        @test isfeasible(report) == (feasibility.feasible[row] == true || feasibility.feasible[row] == "true")
        if startswith(target, "frag") || target == "comp_Au_pz"
            @test !isfeasible(report)
            @test all(p -> p in bad, ("Γ", "A", "M", "L"))
            if startswith(target, "frag")
                # the two-dimensional target irrep at Γ has no copy in the quartet: (0,1,0)
                iΓ = findfirst(k -> all(isapprox.(k, 0; atol = 1.0e-8)), report.kpoints_ibz)
                @test any(c -> !c.feasible && c.dim == 2 && (c.mf, c.mw, c.mb) == (0, 1, 0), report[iΓ])
            end
        else
            @test isfeasible(report)
        end
    end
end

@testitem "CsAu3S2: composite spreads on the 4^3 mesh" setup = [CsAu3S2SOC] begin
    using LinearAlgebra
    row(target, layout) = findfirst(i -> spreads.mesh[i] == 4 && spreads.target[i] == target && spreads.layout[i] == layout, eachindex(spreads.mesh))
    # Au s composite: irrep-feasible but extended orbitals, spread above the MLWF of the same window
    sm = build(4, "comp_Au_s")
    full = Wannier.Model(sm)
    U_ibz = sawf_ibz_gauge(4, "comp_Au_s", "schur")
    sp = spread(full, reconstruct_gauges(U_ibz, sm.constraint))
    i = row("comp_Au_s", "schur")
    @test isapprox(sp.Ω, spreads.omega_sawf_A2[i]; atol = 1.0e-6)
    @test isapprox(maximum(sp.ω), spreads.omega_sawf_n_max_A2[i]; atol = 1.0e-6)
    @test sp.Ω > spreads.omega_mlwf_A2[i] + 3   # Ω_SAWF 62.0 vs Ω_MLWF 57.6
    @test covariance_residual(U_ibz, sm) < 2.0e-6       # shipped gauge, analytic representations
    U_mlwf = WannierIO.read_u_mat(joinpath(root, "gauges", "k4_comp_Au_s_mlwf_u.mat")).U
    @test isapprox(spread(full, U_mlwf).Ω, spreads.omega_mlwf_A2[i]; atol = 1.0e-6)
    # Au d + S p composite: converged atomic limit within 0.05 Å² of the MLWF
    sm = build(4, "comp_AuS_dp")
    full = Wannier.Model(sm)
    U_ibz = sawf_ibz_gauge(4, "comp_AuS_dp", "schur")
    sp = spread(full, reconstruct_gauges(U_ibz, sm.constraint))
    i = row("comp_AuS_dp", "schur")
    @test isapprox(sp.Ω, spreads.omega_sawf_A2[i]; atol = 1.0e-6)
    @test 0 < sp.Ω - spreads.omega_mlwf_A2[i] < 0.1   # the symmetry constraint costs 0.07 Å²
    @test maximum(sp.ω) < 3.1
    # the shipped gauge was optimized against the quadrature noise (1e-6) of the
    # .isym representations and keeps that floor; a fresh Schur gauge on the
    # analytic representations reaches 5e-6 (test/symmetry/orbital_reps.jl)
    @test covariance_residual(U_ibz, sm) < 5.0e-5
    U_mlwf = WannierIO.read_u_mat(joinpath(root, "gauges", "k4_comp_AuS_dp_mlwf_u.mat")).U
    @test isapprox(spread(full, U_mlwf).Ω, spreads.omega_mlwf_A2[i]; atol = 1.0e-6)
    # across meshes the 42-WF composite converges while the Au s composite does not
    Ω(target, layout) = [spreads.omega_sawf_A2[j] for j in eachindex(spreads.mesh) if spreads.target[j] == target && spreads.layout[j] == layout]
    @test maximum(abs, diff(Ω("comp_AuS_dp", "schur"))) < 3
    @test maximum(Ω("comp_Au_s", "schur")) > 150
end
