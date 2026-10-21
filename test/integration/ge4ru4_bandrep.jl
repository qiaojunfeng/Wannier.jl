@testmodule Ge4Ru4Bandrep begin
    # One 24-band group of Ge4Ru4 (P2_13), one band representation, four
    # equivalent targets ranked by their constrained spread. The tutorial
    # docs/literate/examples/tqc_ge4ru4_ranking.jl shows the same with prose.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    import Crystalline, Spglib
    using LinearAlgebra: norm, diag
    export root, targets, build, setting, isym, band_irreps, describe, species_of
    export irreps_table, decomposition, feasibility, spreads, mlwf, sawf_gauge, smallest_diagonal_overlap

    root = dataset"Ge4Ru4_bandrep"
    reference_dir = joinpath(root, "reference")
    targets = ("sp_dx2y2dxy", "s_dd", "sp_dxzdyz", "s_pperp")
    build(mesh, target) = read_w90_ibz(
        joinpath(root, "k$mesh", target, "Ge4Ru4")
    )
    win = read_win(joinpath(root, "k4", "s_pperp", "Ge4Ru4.win"))
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    isym(mesh) = read_isym(joinpath(root, "k$mesh", "s_pperp", "Ge4Ru4.isym"))
    band_irreps(mesh) = bloch_irreps(BlochSymmetry(isym(mesh)), read_eig(joinpath(root, "k$mesh", "Ge4Ru4.ieig")), setting)
    # an orbital set by species, e.g. "Ge s,pz,px,py + Ru dx2-y2,dxy"
    const HARMONICS = (("s",), ("pz", "px", "py"), ("dz2", "dxz", "dyz", "dx2-y2", "dxy"))
    species_of(center) = setting.atom_labels[argmin([norm((center - x) .- round.(center - x)) for x in setting.atom_positions])]
    function describe(projections)
        orbitals = Dict{String, Vector{String}}()
        for p in projections
            push!(get!(orbitals, species_of(p.center), String[]), HARMONICS[p.l + 1][p.m])
        end
        return join(["$s " * join(unique(orbitals[s]), ",") for s in sort(collect(keys(orbitals)))], " + ")
    end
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
    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    irreps_table = read_table(joinpath(reference_dir, "irreps.csv"))
    decomposition = read_table(joinpath(reference_dir, "decomposition.csv"))
    feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
    spreads = read_table(joinpath(reference_dir, "spreads.csv"))
    mlwf = read_table(joinpath(reference_dir, "mlwf.csv"))
end

@testitem "Ge4Ru4_bandrep: one band representation, many orbital sets" setup = [Ge4Ru4Bandrep] begin
    @test setting.spacegroup_number == 198 && all(==("4a"), setting.atom_wyckoff)
    t = irreps_table
    reference(mesh, source, k) = String(t.irreps[findfirst(i -> t.mesh[i] == mesh && t.source[i] == source && t.klabel[i] == k, eachindex(t.mesh))])
    for mesh in (4, 6)
        bands = band_irreps(mesh)
        for (k, irreps) in zip(bands.klabels, bands.irreps)
            @test irrep_string(irreps) == reference(mesh, "bands", k)
        end
        combination = only(decompose_band_representation(bands))
        @test join(string.(combination.terms), " + ") == only(decomposition.combination[decomposition.mesh .== mesh])
        for target in targets
            r = induced_irreps(read_nnkp(joinpath(root, "k$mesh", target, "Ge4Ru4.nnkp")).projections, setting)
            @test r.irreps == bands.irreps
        end
    end

    combination = only(decompose_band_representation(band_irreps(4)))
    options = projection_options(combination, setting; max_options = 1000)
    @test length(options) == 225
    @test options[1] == suggest_projections(combination, setting)
    @test issorted([sum(p.l for p in o) for o in options])
    chemical = projection_options(combination, setting; orbitals = Dict("Ru" => [2], "Ge" => [0, 1]))
    @test length(chemical) == 9
    @test all(o -> all(p -> (species_of(p.center) == "Ru") == (p.l == 2), o), chemical)
    # the four shipped targets among the options; the tool default is s_pperp
    position(list, target) = findfirst(o -> describe(o) == describe(read_nnkp(joinpath(root, "k4", target, "Ge4Ru4.nnkp")).projections), list)
    @test position(options, "s_pperp") == 1
    @test all(t -> !isnothing(position(options, t)), targets)
    @test !isnothing(position(chemical, "sp_dx2y2dxy")) && !isnothing(position(chemical, "sp_dxzdyz"))
    @test isnothing(position(chemical, "s_dd")) && isnothing(position(chemical, "s_pperp"))

    # every chemical candidate is pointwise feasible before any .amn
    sm = build(4, "s_pperp")
    @test all(o -> isfeasible(wannier_feasibility(sm, o)), chemical)
    for i in eachindex(feasibility.mesh)
        @test isfeasible(wannier_feasibility(build(Int(feasibility.mesh[i]), String(feasibility.target[i])))) == (string(feasibility.feasible[i]) == "true")
    end
end

@testitem "Ge4Ru4_bandrep: ranking by the constrained spread" setup = [Ge4Ru4Bandrep] begin
    for i in eachindex(spreads.mesh)
        mesh, target = Int(spreads.mesh[i]), String(spreads.target[i])
        local sm = build(mesh, target)
        U_fbz, U_ibz = sawf_gauge(mesh, target, sm)
        full = Wannier.Model(sm)
        sp = spread(full, U_fbz)
        # The references rebuilt b at each kpoint from the 8-decimal kpoint
        # coordinates of the .win file, as wannier90 does; the stencil uses the
        # exact b-vectors. The coordinate precision (1e-7 relative in b) limits
        # the agreement of the spreads to about 1e-6 relative.
        @test isapprox(spread(full).Ω, spreads.omega_initial_A2[i]; rtol = 1.0e-6)
        @test isapprox(sp.Ω, spreads.omega_sawf_A2[i]; rtol = 1.0e-6)
        @test isapprox(minimum(sp.ω), spreads.omega_n_min_A2[i]; rtol = 1.0e-6)
        @test isapprox(maximum(sp.ω), spreads.omega_n_max_A2[i]; rtol = 1.0e-6)
        smallest = smallest_diagonal_overlap(full, U_fbz)
        @test isapprox(smallest, spreads.min_diagonal_overlap[i]; rtol = 1.0e-3)
        # the stopped runs are those with a vanishing diagonal overlap
        @test (spreads.termination_reason[i] == "vanishing_overlap") == (smallest < Wannier.DIAGONAL_OVERLAP_TOL)
        @test covariance_residual(U_ibz, sm) < 1.0e-8
    end
    row(mesh, target) = findfirst(i -> spreads.mesh[i] == mesh && spreads.target[i] == target, eachindex(spreads.mesh))
    Ω(mesh, target) = spreads.omega_sawf_A2[row(mesh, target)]
    stopped(mesh, target) = spreads.termination_reason[row(mesh, target)] == "vanishing_overlap"
    @test Ω(4, "sp_dx2y2dxy") < Ω(4, "sp_dxzdyz") && Ω(6, "sp_dx2y2dxy") < Ω(6, "sp_dxzdyz")
    # s_dd and s_pperp fail on both meshes; the other two converge
    @test all(mesh -> stopped(mesh, "s_pperp") && stopped(mesh, "s_dd"), (4, 6))
    @test count(t -> stopped(4, t) || stopped(6, t), targets) == 2
    @test isapprox(Ω(4, "sp_dx2y2dxy"), 71.2098; atol = 1.0e-4) && isapprox(Ω(6, "sp_dx2y2dxy"), 76.0621; atol = 1.0e-4)
    # the MLWF minimum lies below, and the constraint costs about 13.5 %
    Ω_mlwf(mesh) = mlwf.omega_mlwf_A2[findfirst(i -> mlwf.mesh[i] == mesh && mlwf.initial_gauge[i] == "sawf_sp_dx2y2dxy", eachindex(mlwf.mesh))]
    for mesh in (4, 6)
        @test 0.13 < Ω(mesh, "sp_dx2y2dxy") / Ω_mlwf(mesh) - 1 < 0.14
        # every MLWF start that converges (mlwf.csv) reaches the same minimum
        converged = [i for i in eachindex(mlwf.mesh) if mlwf.mesh[i] == mesh && mlwf.termination_reason[i] == "spread_tolerance"]
        @test length(converged) >= 2
        @test all(i -> isapprox(mlwf.omega_mlwf_A2[i], Ω_mlwf(mesh); rtol = 1.0e-7), converged)
    end

    # the tool default on 4^3 stops on a vanishing overlap
    sm = build(4, "s_pperp")
    # with the seeded start of the reference (reference/generate.jl)
    result = solve(Problem(sm, MarzariVanderbilt()), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, perturbation = 1.0e-8, seed = 1))
    @test result.termination_reason == :vanishing_overlap && !result.converged
    # Where a failed run stops is not reproducible: the path to the vanishing
    # overlap amplifies last-bit differences of the input. Rounding the
    # little-group matrices differently (by at most 2e-16, in
    # `normalize_diagonal_littlegroup_reps!`) moves the stop from iteration 57
    # to 89 and Ω from 106.26 to 105.27 Å². So the reference's iteration count
    # and Ω (spreads.csv) are a record, not a target; test only that the run
    # made progress from its start and stops above the best converged target.
    Ω_stop = spread(Wannier.Model(sm), reconstruct_gauges(result.solution, sm.constraint)).Ω
    @test Ω(4, "sp_dx2y2dxy") < Ω_stop < spreads.omega_initial_A2[row(4, "s_pperp")]
end
