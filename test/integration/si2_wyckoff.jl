@testmodule Si2Wyckoff begin
    # Constructive band-representation tests on the Si valence bands (SAWF paper,
    # TQC table): three four-band targets on 4^3..10^3 meshes. The tutorial
    # docs/literate/examples/tqc_silicon.jl shows the same with prose.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    export root, build, klabel, feasibility, spreads, decay, sawf_gauge
    using LinearAlgebra: norm

    root = dataset"Si2_wyckoff"
    reference_dir = joinpath(root, "reference")
    build(mesh, target) = read_w90_ibz(
        joinpath(root, "k$mesh", target, "Si2")
    )
    function klabel(k, sm)
        # Cartesian position in units of 2π/a, modulo the reciprocal lattice (fcc)
        c = abs.(reciprocal_lattice(sm) * k) .* (norm(real_lattice(sm)[:, 1]) * sqrt(2)) ./ (2π)
        near(a, b) = all(isapprox.(a, b; atol = 1.0e-6))
        s = sort(c)
        near(s, [0, 0, 0]) && return "Γ"
        near(s, [0.5, 0.5, 0.5]) && return "L"
        near(s, [0, 0, 1]) && return "X"
        near(s, [0, 0.5, 1]) && return "W"
        return string(round.(mod.(k, 1); digits = 3))
    end
    function sawf_gauge(mesh, target, sm)
        U_ibz = WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_u_ibz.mat")).U
        return reconstruct_gauges(U_ibz, sm.constraint), U_ibz
    end
    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
    spreads = read_table(joinpath(reference_dir, "spreads.csv"))
    decay = read_table(joinpath(reference_dir, "hopping_decay_k9.csv"))
end

@testitem "Si2_wyckoff: feasibility of the three targets on every mesh" setup = [Si2Wyckoff] begin
    for mesh in 4:10, target in ("16c", "8a", "16d")
        sm = build(mesh, target)
        @test n_bands(sm) == 4 && n_wannier(sm) == 4
        report = feasibility_report(sm)
        bad = unique([klabel(k, sm) for k in report.kpoints_ibz[infeasible_kpoints(report)]])
        row = findfirst(i -> feasibility.mesh[i] == mesh && feasibility.target[i] == target, eachindex(feasibility.mesh))
        @test isfeasible(report) == (feasibility.feasible[row] == true || feasibility.feasible[row] == "true")
        if target == "16c"
            @test isfeasible(report)
        elseif target == "8a"
            @test "Γ" in bad                                   # no 3-dim irrep induced from 8a
        else
            # 16c and 16d differ only at L: rejected on even meshes, false pass on odd ones
            @test isfeasible(report) == isodd(mesh)
            iseven(mesh) && @test bad == ["L"]
        end
    end
end

@testitem "Si2_wyckoff: converged spreads and centers" setup = [Si2Wyckoff] begin
    using LinearAlgebra
    for i in eachindex(spreads.mesh)
        mesh, target = Int(spreads.mesh[i]), String(spreads.target[i])
        sm = build(mesh, target)
        U_fbz, U_ibz = sawf_gauge(mesh, target, sm)
        sp = spread(Wannier.Model(sm), U_fbz)
        # The references rebuilt b at each kpoint from the 8-decimal kpoint
        # coordinates of the .win file, as wannier90 does; the stencil uses the
        # exact b-vectors. The coordinate precision (1e-7 relative in b) limits
        # the agreement of the spreads to about 1e-6 relative.
        @test isapprox(sp.Ω, spreads.omega_sawf_A2[i]; rtol = 1.0e-6)
        @test isapprox(minimum(sp.ω), spreads.omega_n_min_A2[i]; rtol = 1.0e-6)
        @test isapprox(maximum(sp.ω), spreads.omega_n_max_A2[i]; rtol = 1.0e-6)
        @test covariance_residual(U_ibz, sm) < 1.0e-8
        if target == "16c"
            # equal spreads, centers at the bond midpoints 1/8(1,1,1) and partners
            @test maximum(sp.ω) - minimum(sp.ω) < 1.0e-6   # equal to the optimizer tolerance
            frac = [inv(real_lattice(sm)) * r for r in sp.r]
            @test all(f -> all(x -> isapprox(abs(x - round(x)), 0.125; atol = 1.0e-6) || isapprox(abs(x - round(x)), 0.375; atol = 1.0e-6), f), frac)
        else
            row_16c = findfirst(j -> spreads.mesh[j] == mesh && spreads.target[j] == "16c", eachindex(spreads.mesh))
            @test sp.Ω > 5 * spreads.omega_sawf_A2[row_16c]
        end
    end
    # 16c converges from below with shrinking increments; 16d grows
    Ω16c = [spreads.omega_sawf_A2[i] for i in eachindex(spreads.mesh) if spreads.target[i] == "16c"]
    @test issorted(Ω16c) && issorted(diff(Ω16c); rev = true)
    @test isapprox(Ω16c[1], 6.434; atol = 1.0e-3) && isapprox(Ω16c[end], 8.487; atol = 1.0e-3)
    Ω16d = [spreads.omega_sawf_A2[i] for i in eachindex(spreads.mesh) if spreads.target[i] == "16d"]
    @test issorted(Ω16d) && Ω16d[1] > 44
end

@testitem "Si2_wyckoff: hopping decay on the 9^3 mesh" setup = [Si2Wyckoff] begin
    using LinearAlgebra
    shells = Dict{String, Vector{Float64}}()
    for target in ("16c", "16d")
        sm = build(9, target)
        _, U_ibz = sawf_gauge(9, target, sm)
        tb = TightBindingModel(sm, U_ibz; centers = :target)
        H = tb.operators.hamiltonian.coefficients
        R = norm.(tb.Rspace.cartesian_vectors)
        values = Float64[]
        for i in eachindex(decay.target)
            decay.target[i] == target || continue
            idx = findall(x -> decay.shell_min_A[i] <= x < decay.shell_max_A[i], R)
            value = maximum(maximum(abs, view(H, :, :, j)) for j in idx)
            @test isapprox(value, decay.max_hopping_eV[i]; rtol = 1.0e-6)
            push!(values, value)
        end
        shells[target] = values
    end
    # the obstructed target decays an order of magnitude slower in the 20-25 Å shell
    far = findfirst(i -> decay.target[i] == "16c" && decay.shell_min_A[i] == 20, eachindex(decay.target)) -
        findfirst(i -> decay.target[i] == "16c", eachindex(decay.target)) + 1
    @test shells["16d"][far] > 10 * shells["16c"][far]
    @test shells["16c"][far] < 1.0e-3     # eV
end

@testitem "Si2_wyckoff: isolated Schur blocks carry only the rotation" setup = [Si2Wyckoff] begin
    # an isolated manifold has every state frozen, so each Schur block is a
    # unitary C = X with no Y variables; the SAWF still converges to the
    # reference spread
    sm = build(8, "16c")
    @test all(sm.frozen_states)
    layout = SchurLayout(sm)
    @test all(blk -> last(Wannier._block_nvariables(blk)) == 0, (blk for blks in layout.basis.blocks for blk in blks))
    @test Wannier.n_real_variables(sm, layout) == 209
    result = solve(Problem(sm, Variance(), layout), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8))
    @test result.converged
    row = findfirst(i -> spreads.mesh[i] == 8 && spreads.target[i] == "16c", eachindex(spreads.mesh))
    @test isapprox(
        spread(Wannier.Model(sm), reconstruct_gauges(result.solution, sm.constraint)).Ω,
        spreads.omega_sawf_A2[row]; atol = 1.0e-6,
    )
end
