@testmodule GaAsWyckoff begin
    # Band-representation tests on the four valence bands of zincblende GaAs
    # (F-43m): the sp3 sets on the four maximal positions, two mixed targets,
    # and the MLWF bond orbitals on 16e. The tutorial
    # docs/literate/examples/tqc_gaas.jl shows the same with prose.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    import Crystalline, Spglib
    using LinearAlgebra: norm, diag
    export root, build, setting, valence, klabel, irreps_table, decomposition
    export feasibility, spreads, mlwf, sawf_gauge, smallest_diagonal_overlap, sp3_hybrids!

    root = dataset"GaAs_wyckoff"
    reference_dir = joinpath(root, "reference")
    build(mesh, target) = read_w90_ibz(
        joinpath(root, "k$mesh", target, "GaAs")
    )
    win = read_win(joinpath(root, "k4", "4c", "GaAs.win"))
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    # BCS label of the kpoint locus, with its free parameters off the special points: Σ(0.75)
    klabel(k) = string(kpoint_locus(setting, k))
    valence(mesh) = bloch_irreps(
        BlochSymmetry(read_isym(joinpath(root, "k$mesh", "4c", "GaAs.isym"))), read_eig(joinpath(root, "k$mesh", "GaAs.ieig")), setting
    )
    function smallest_diagonal_overlap(model, U)
        kpb_k = model.kneighbors.kpb_k
        smallest = Inf
        for ik in axes(U, 3), ib in axes(kpb_k, 1)
            N = view(U, :, :, ik)' * view(model.overlaps, :, :, ib, ik) * view(U, :, :, kpb_k[ib, ik])
            smallest = min(smallest, minimum(abs, diag(N)))
        end
        return smallest
    end
    function sawf_gauge(mesh, target, sm)
        U_ibz = WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_u_ibz.mat")).U
        return reconstruct_gauges(U_ibz, sm.constraint), U_ibz
    end
    # As sp3 hybrids along the four As-Ga bonds; orbital order of `4c`: s, pz, px, py
    function sp3_hybrids!(model)
        directions = [(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)]
        T = hcat([[1, d[3], d[1], d[2]] ./ 2 for d in directions]...)
        for ik in axes(model.gauges, 3)
            model.gauges[:, :, ik] = model.gauges[:, :, ik] * T
        end
        return model
    end
    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    irreps_table = read_table(joinpath(reference_dir, "irreps.csv"))
    decomposition = read_table(joinpath(reference_dir, "decomposition.csv"))
    # the infeasible_kpoints/infeasible_irreps fields may contain commas and
    # are then quoted, which readdlm honors
    feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
    spreads = read_table(joinpath(reference_dir, "spreads.csv"))
    mlwf = read_table(joinpath(reference_dir, "mlwf.csv"))
end

@testitem "GaAs_wyckoff: irreps and decompositions" setup = [GaAsWyckoff] begin
    @test setting.spacegroup_number == 216
    @test setting.atom_labels == ["Ga", "As"] && setting.atom_wyckoff == ["4a", "4c"]
    function reference(mesh, source, k)
        t = irreps_table
        i = findfirst(i -> t.mesh[i] == mesh && t.source[i] == source && t.klabel[i] == k, eachindex(t.mesh))
        return String(t.irreps[i])
    end
    combinations(mesh) = Set(String(decomposition.combination[i]) for i in eachindex(decomposition.mesh) if decomposition.mesh[i] == mesh)
    for mesh in (4, 6)
        bands = valence(mesh)
        @test bands.missing_klabels == (mesh == 4 ? String[] : ["W"])
        for (k, irreps) in zip(bands.klabels, bands.irreps)
            @test irrep_string(irreps) == reference(mesh, "bands", k)
        end
        # trial orbitals give every maximal kpoint, W included
        for target in ("4c", "4a", "4b", "4d", "4a_s_4c_p", "4d_s_4c_p")
            r = induced_irreps(read_nnkp(joinpath(root, "k$mesh", target, "GaAs.nnkp")).projections, setting)
            for (k, irreps) in zip(r.klabels, r.irreps)
                @test irrep_string(irreps) == reference(mesh, target, k)
            end
            # the constraint's own target induces the same, sp3 sets and mixed s + p alike
            @test induced_irreps(build(mesh, target), setting).irreps == r.irreps
        end
    end
    # 4^3: the four sp3 sets; 6^3 misses W and adds the four mixed solutions
    four = decompose_band_representation(valence(4))
    @test Set(join(string.(c.terms), " + ") for c in four) == combinations(4)
    @test all(c -> [t.site_irrep for t in c.terms] == ["A₁", "T₂"] && allequal(t.wyckoff for t in c.terms), four)
    @test_throws ArgumentError decompose_band_representation(valence(6))
    eight = decompose_band_representation(valence(6); allow_missing_kpoints = true)
    @test length(eight) == 8 && Set(join(string.(c.terms), " + ") for c in eight) == combinations(6)
    for c in four
        projections = suggest_projections(c, setting)
        @test length(projections) == 4 && allequal(p.center for p in projections)
    end
end

@testitem "GaAs_wyckoff: feasibility of the six targets" setup = [GaAsWyckoff] begin
    expected_offenders = Dict((4, "4a_s_4c_p") => ["X", "W"], (4, "4d_s_4c_p") => ["W"], (6, "4a_s_4c_p") => ["X", "V(0.3333)"])
    for i in eachindex(feasibility.mesh)
        mesh, target = Int(feasibility.mesh[i]), String(feasibility.target[i])
        sm = build(mesh, target)
        @test n_bands(sm) == 4 && n_wannier(sm) == 4
        report = wannier_feasibility(sm)
        @test isfeasible(report) == (string(feasibility.feasible[i]) == "true")
        offenders = [klabel(report.kpoints_ibz[iki]) for iki in infeasible_kpoints(report)]
        @test offenders == get(expected_offenders, (mesh, target), String[])
        @test join(unique(offenders), ';') == string(feasibility.infeasible_kpoints[i])
        # every violation is a one-dimensional irrep with a different number of
        # copies in the target than in the (all frozen, isolated) bands; the
        # target's excess at a kpoint is balanced by a deficit elsewhere
        for iki in infeasible_kpoints(report)
            bad = [c for c in report[iki] if !c.feasible]
            @test all(c -> c.dim == 1 && c.mw != c.mb && c.mf == c.mb, bad)
            @test any(c -> c.mw > c.mb, bad) && any(c -> c.mw < c.mb, bad)
            @test sum(c -> c.dim * (c.mw - c.mb), report[iki]) == 0
        end
    end
end

@testitem "GaAs_wyckoff: constrained spreads and the vanishing-overlap stop" setup = [GaAsWyckoff] begin
    using LinearAlgebra
    for i in eachindex(spreads.mesh)
        mesh, target = Int(spreads.mesh[i]), String(spreads.target[i])
        sm = build(mesh, target)
        U_fbz, U_ibz = sawf_gauge(mesh, target, sm)
        full = Wannier.Model(sm)
        sp = spread(full, U_fbz)
        # The references rebuilt b at each kpoint from the 8-decimal kpoint
        # coordinates of the .win file, as wannier90 does; the stencil uses the
        # exact b-vectors. The coordinate precision (1e-7 relative in b) limits
        # the agreement of the spreads to about 1e-6 relative.
        @test isapprox(sp.Ω, spreads.omega_sawf_A2[i]; rtol = 1.0e-6)
        @test isapprox(minimum(sp.ω), spreads.omega_n_min_A2[i]; rtol = 1.0e-6)
        @test isapprox(maximum(sp.ω), spreads.omega_n_max_A2[i]; rtol = 1.0e-6)
        @test isapprox(smallest_diagonal_overlap(full, U_fbz), spreads.min_diagonal_overlap[i]; rtol = 1.0e-3)
        @test covariance_residual(U_ibz, sm) < 1.0e-10
        if target in ("4c", "4a", "4b")
            site = Dict("4c" => 0.25, "4a" => 0.0, "4b" => 0.5)[target]
            frac = [inv(real_lattice(sm)) * r for r in sp.r]
            @test all(f -> all(x -> isapprox(mod(x - site + 0.5, 1) - 0.5, 0; atol = 1.0e-6), f), frac)
        end
    end
    Ω(mesh, target) = spreads.omega_sawf_A2[findfirst(i -> spreads.mesh[i] == mesh && spreads.target[i] == target, eachindex(spreads.mesh))]
    # ranking of the four equivalent sp3 targets on 6^3
    @test Ω(6, "4c") < Ω(6, "4a") < Ω(6, "4b") < Ω(6, "4d")
    # the mixed target that passes on 6^3 (no W) puts most of its spread in the s orbital
    row = findfirst(i -> spreads.mesh[i] == 6 && spreads.target[i] == "4d_s_4c_p", eachindex(spreads.mesh))
    @test spreads.omega_n_max_A2[row] > 0.8 * spreads.omega_sawf_A2[row]

    # 4d on 4^3: the Marzari-Vanderbilt localization stops on a vanishing
    # diagonal overlap. The spread is discontinuous there, so the iteration of
    # the stop and the spread it reaches depend on the path of the optimizer
    # and are not compared
    sm = build(4, "4d")
    # with the seeded start of the reference (reference/generate.jl)
    solver = OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1)
    result = solve(Problem(sm, MarzariVanderbilt()), solver)
    @test result.termination_reason == :vanishing_overlap && !result.converged
    U_fbz = reconstruct_gauges(result.solution, sm.constraint)
    @test smallest_diagonal_overlap(Wannier.Model(sm), U_fbz) < Wannier.DIAGONAL_OVERLAP_TOL
    # the Fréchet spread is smooth where an overlap vanishes: the same target
    # converges, to a gauge whose overlaps stay far from zero
    frechet = solve(Problem(sm, Frechet()), solver)
    @test frechet.converged
    @test isapprox(frechet.objective_value, 32.315987; rtol = 1.0e-6)
    @test smallest_diagonal_overlap(Wannier.Model(sm), reconstruct_gauges(frechet.solution, sm.constraint)) > 0.1
end

@testitem "GaAs_wyckoff: MLWF bond orbitals on 16e" setup = [GaAsWyckoff] begin
    using LinearAlgebra
    row = findfirst(i -> mlwf.mesh[i] == 4 && mlwf.initial_gauge[i] == "4c_sp3", eachindex(mlwf.mesh))
    model = sp3_hybrids!(Wannier.Model(build(4, "4c")))
    result = solve(Problem(model, MarzariVanderbilt()), OptimLBFGS(; max_iter = 4000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1))
    sp = spread(model, result.solution)
    @test result.converged
    @test isapprox(sp.Ω, mlwf.omega_mlwf_A2[row]; atol = 1.0e-6)
    @test maximum(sp.ω) - minimum(sp.ω) < 1.0e-5
    # the SAWF spread of the As-centered target is higher
    row_4c = findfirst(i -> spreads.mesh[i] == 4 && spreads.target[i] == "4c", eachindex(spreads.mesh))
    @test sp.Ω < spreads.omega_sawf_A2[row_4c] - 2

    # centers on the Ga-As bonds, 61 % of the way from Ga to As
    lattice = real_lattice(model)
    Ga, As = setting.atom_positions
    centers = [inv(lattice) * r for r in sp.r]
    for x in centers
        ratio = minimum(norm(lattice * (x - Ga + [i, j, k])) for i in -1:1, j in -1:1, k in -1:1) / norm(lattice * (As - Ga))
        @test isapprox(ratio, 0.61; atol = 0.01)
    end
    # s orbitals on these 16e points induce the valence irreps and pass the pointwise test
    orbitals = [WannierIO.HydrogenOrbital(; center = x, n = 1, l = 0, m = 1, α = 1.0, zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0]) for x in centers]
    @test induced_irreps(orbitals, setting).irreps == valence(4).irreps
    isym = read_isym(joinpath(root, "k4", "4c", "GaAs.isym"))
    @test isfeasible(wannier_feasibility(model.kneighbors, BlochSymmetry(isym), orbitals, lattice))
end
