@testmodule SrVO3Data begin
    # Band representations of cubic SrVO3 (Pm-3m): the isolated t2g group and
    # the disentangled V d + O p target on 4^3 and 6^3 meshes. The tutorial
    # docs/literate/examples/tqc_srvo3.jl shows the same with prose.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    import Crystalline, Spglib
    export root, prefix, build, setting, irrep_string, reference_irreps, reference_combinations
    export feasibility, spreads, sawf_gauge

    root = dataset"SrVO3"
    reference_dir = joinpath(root, "reference")
    prefix(mesh, target) = joinpath(root, "k$mesh", target, "SrVO3")
    build(mesh, target) = read_w90_ibz(prefix(mesh, target))
    win = read_win(prefix(4, "t2g") * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    irrep_string(irreps) = join([(m == 1 ? "" : string(m)) * label for (label, m) in irreps], "+")

    # a reference table as a named tuple of its columns, keyed by the CSV header
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    irreps_table = read_table(joinpath(reference_dir, "irreps.csv"))
    function reference_irreps(mesh, source, klabel)
        t = irreps_table
        i = findfirst(i -> t.mesh[i] == mesh && t.source[i] == source && t.klabel[i] == klabel, eachindex(t.mesh))
        return String(t.irreps[i])
    end
    decomposition = read_table(joinpath(reference_dir, "decomposition.csv"))
    reference_combinations(mesh, group) = [String(decomposition.combination[i]) for i in eachindex(decomposition.mesh) if decomposition.mesh[i] == mesh && decomposition.group[i] == group]
    feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
    spreads = read_table(joinpath(reference_dir, "spreads.csv"))
    function sawf_gauge(mesh, target, sm)
        U_ibz = WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(target)_u_ibz.mat")).U
        return reconstruct_gauges(U_ibz, sm.constraint), U_ibz
    end
end

@testitem "SrVO3: standard setting and crystal-field splitting" setup = [SrVO3Data] begin
    @test setting.spacegroup_number == 221
    # the normalizer choice with the atoms on the lowest letters: Sr 1a, V 1b
    @test setting.atom_labels == ["V", "Sr", "O", "O", "O"]
    @test setting.atom_wyckoff == ["1b", "1a", "3c", "3c", "3c"]
    @test setting.origin_shift ≈ [0.5, 0.5, 0.5]

    V_d = decompose_site_orbitals(setting, 1, 2)
    @test (V_d.wyckoff, V_d.site_symmetry) == ("1b", "m-3m")
    @test [(t.site_irrep, t.dimension, t.multiplicity) for t in V_d.terms] == [("Eg", 2, 1), ("T₂g", 3, 1)]
    @test Set((o.l, o.m) for o in only(V_d.terms[2].orbitals)) == Set([(2, 2), (2, 3), (2, 5)])
    O_p = decompose_site_orbitals(setting, 3, 1)
    @test (O_p.wyckoff, O_p.site_symmetry) == ("3c", "4/mmm")
    @test [(t.site_irrep, t.dimension) for t in O_p.terms] == [("A₂ᵤ", 1), ("Eᵤ", 2)]
    @test length(decompose_site_orbitals(setting, 3, 2).terms) == 4
end

@testitem "SrVO3: irreps, decompositions and projections" setup = [SrVO3Data] begin
    for mesh in (4, 6)
        t2g = bloch_irreps(build(mesh, "t2g"), setting)
        @test isempty(t2g.missing_klabels) && Set(t2g.klabels) == Set(["Γ", "X", "M", "R"])
        for (k, irreps) in zip(t2g.klabels, t2g.irreps)
            @test irrep_string(irreps) == reference_irreps(mesh, "bands_t2g", k)
        end
        combinations = decompose_band_representation(t2g)
        @test string.(only(combinations).terms) == ["(1b|T₂g)"]
        @test join(string.(only(combinations).terms), " + ") == only(reference_combinations(mesh, "bands_t2g"))

        # suggest_projections reproduces the dataset's t2g projections
        projections = suggest_projections(only(combinations), setting)
        nnkp = read_nnkp(prefix(mesh, "t2g") * ".nnkp").projections
        @test [(p.center, p.l, p.m) for p in projections] == [(p.center, p.l, p.m) for p in nnkp]

        # O 2p (9 bands) and O 2p + t2g (12 bands) of the dp window; 14 cut a triplet at R
        dp_isym, dp_eig = read_isym(prefix(mesh, "dp") * ".isym"), read_eig(prefix(mesh, "dp") * ".ieig")
        for (group, n) in (("bands_O2p", 9), ("bands_O2p+t2g", 12))
            r = bloch_irreps(dp_isym, dp_eig, setting; bands = 1:n)
            for (k, irreps) in zip(r.klabels, r.irreps)
                @test irrep_string(irreps) == reference_irreps(mesh, group, k)
            end
            @test [join(string.(c.terms), " + ") for c in decompose_band_representation(r)] == reference_combinations(mesh, group)
        end
        @test_throws ArgumentError bloch_irreps(dp_isym, dp_eig, setting; bands = 1:14)

        # the targets induce exactly the reference irreps, without a mesh
        for target in ("t2g", "dp")
            r = induced_irreps(read_nnkp(prefix(mesh, target) * ".nnkp").projections, setting)
            for (k, irreps) in zip(r.klabels, r.irreps)
                @test irrep_string(irreps) == reference_irreps(mesh, "target_$target", k)
            end
        end
    end

    # the other normalizer setting (origin on V) relabels the same bands (1a|T₂g)
    v_origin = StandardSetting(
        setting.spacegroup_number, setting.international_symbol, setting.transformation,
        zero(setting.origin_shift), setting.lattice, setting.atom_positions, setting.atom_labels,
        ["1a", "1b", "3d", "3d", "3d"], setting.symprec,
    )
    r = bloch_irreps(build(4, "t2g"), v_origin)
    @test string.(only(decompose_band_representation(r)).terms) == ["(1a|T₂g)"]
    @test irrep_string(r.irreps[findfirst(==("Γ"), r.klabels)]) == "Γ₅⁺"
    @test irrep_string(r.irreps[findfirst(==("R"), r.klabels)]) == "R₅⁺"
end

@testitem "SrVO3: feasibility and spreads of the shipped gauges" setup = [SrVO3Data] begin
    using LinearAlgebra
    for i in eachindex(feasibility.mesh)
        mesh, target = Int(feasibility.mesh[i]), String(feasibility.target[i])
        s = build(mesh, target)
        @test isfeasible(wannier_feasibility(s)) == (string(feasibility.feasible[i]) == "true")
        @test (n_bands(s), n_wannier(s)) == (Int(feasibility.n_bands[i]), Int(feasibility.n_wann[i]))
    end
    # candidate feasibility from the .isym alone, before any .amn
    sm = build(6, "t2g")
    projections = read_nnkp(prefix(6, "t2g") * ".nnkp").projections
    @test isfeasible(wannier_feasibility(sm, projections))
    # the bands of `sm` are those of its cleaned .isym, its frozen window the default
    isym = read_isym(prefix(6, "t2g") * ".isym")
    Wannier.clean_littlegroup_reps!(isym.littlegroup_reps, read_eig(prefix(6, "t2g") * ".ieig"))
    direct = wannier_feasibility(
        Wannier.KpointNeighbors(read_nnkp(prefix(6, "t2g") * ".nnkp")), isym, projections, real_lattice(sm);
        frozen_ibz = sm.frozen_states,
    )
    @test wannier_feasibility(sm, projections).entries == direct.entries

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
        @test isapprox(sp.ΩI, spreads.omega_i_A2[i]; atol = 1.0e-8)
        @test sp.ΩD < 1.0e-8
        @test covariance_residual(U_ibz, sm) < 1.0e-5
        # all centers on their sites: V at the origin, O at the face centers
        frac = [inv(real_lattice(sm)) * r for r in sp.r]
        @test all(f -> all(x -> isapprox(x, round(2x) / 2; atol = 1.0e-6), f), frac)
        target == "t2g" && @test maximum(sp.ω) - minimum(sp.ω) < 1.0e-5
    end
end

@testitem "SrVO3: irrep labels of the t2g model along a path" setup = [SrVO3Data] begin
    sm = build(6, "t2g")
    _, U_ibz = sawf_gauge(6, "t2g", sm)
    tb = TightBindingModel(sm, U_ibz; centers = :target)
    kpath = resample(
        KPath(
            reciprocal_lattice(real_lattice(sm)),
            [Subpath([[0, 0, 0], [0, 1 / 2, 0], [1 / 2, 1 / 2, 0], [0, 0, 0], [1 / 2, 1 / 2, 1 / 2]], ["Γ", "X", "M", "Γ", "R"])],
        );
        n_points_first_segment = 10,
    )
    labels = kpath_irreps(tb, setting, kpath)
    @test isempty(labels.violations)
    @test maximum(labels.residuals) < 1.0e-10
    bands = bloch_irreps(sm, setting)
    for (k, multiplets) in zip(bands.klabels, bands.multiplets)
        ik = findfirst(==(k), labels.klabels)
        @test [m.irreps for m in labels.multiplets[ik]] == [m.irreps for m in multiplets]
    end
    @test all(i -> labels.klabels[i] != "Ω", eachindex(labels.klabels))   # lines and points only
end

@testitem "SrVO3: entangled decomposition and candidate models from the dp superset" setup = [SrVO3Data] begin
    using LinearAlgebra
    sm = build(6, "dp")
    bands = bloch_irreps(sm, setting; bands = 1:12)
    exact = only(decompose_band_representation(bands))
    @test string(exact) == "(3c|A₂ᵤ) + (3c|Eᵤ) + (1b|T₂g) [12 bands]"

    # frozen t2g energies (11.66-14.14 eV): the smallest band representation
    # containing them is (1b|T2g); at the full window it is the exact one
    t2g = decompose_band_representation(bands; frozen = (11.0, 14.5))
    @test length(t2g) == 1 && t2g[1].dimension == 3 && string(t2g[1]) == "(1b|T₂g) [3 bands]"
    @test string.(decompose_band_representation(bands; frozen = (11.0, 14.5), dimension = 12)) == [string(exact)]
    @test string.(decompose_band_representation(bands; frozen = (5.0, 10.6))) == ["(3c|A₂ᵤ) + (3c|Eᵤ) [9 bands]"]
    # the same from a frozen mask (bands 10-12 of the dp window)
    mask = falses(Wannier.n_bands(sm), Wannier.n_kpoints(sm))
    mask[10:12, :] .= true
    @test string.(decompose_band_representation(bands; frozen = mask)) == ["(1b|T₂g) [3 bands]"]
    # every dimension from the frozen count to the window: t2g alone, with
    # the O σ or π orbitals, and with both
    all_dims = decompose_band_representation(bands; frozen = (11.0, 14.5), dimension = 3:12)
    @test [c.dimension for c in all_dims] == [3, 6, 9, 12]
    @test string(all_dims[2]) == "(3c|A₂ᵤ) + (1b|T₂g) [6 bands]"
    # no frozen bands: the three-band representations inside the window
    @test Set(string.(decompose_band_representation(bands; dimension = 3))) == Set(["(3c|A₂ᵤ) [3 bands]", "(1b|T₂g) [3 bands]"])
    # errors: a mask cutting a multiplet, a dimension outside the bounds, trial orbitals
    cut = copy(mask)
    cut[10, 1] = false
    @test_throws ArgumentError decompose_band_representation(bands; frozen = cut)
    @test_throws ArgumentError decompose_band_representation(bands; frozen = (11.0, 14.5), dimension = 2)
    @test_throws ArgumentError decompose_band_representation(bands; dimension = 13)
    @test_throws ArgumentError decompose_band_representation(induced_irreps(exact, setting); frozen = (11.0, 14.5))

    # an energy window as the outer window: per-kpoint counts, dimension the
    # smallest, and the same frozen decomposition
    windowed = bloch_irreps(sm, setting; window = (5.0, 14.5))
    counts = [sum(length(m.bands) for m in ms) for ms in windowed.multiplets]
    @test counts == [count(e -> 5.0 <= e <= 14.5, sm.eigenvalues[:, i]) for i in windowed.kpoint_indices]
    @test windowed.dimension == minimum(counts) && 12 <= windowed.dimension < 14
    # up to 13.8 eV: the t2g states but the eg bottom (13.89 eV at Γ)
    @test string.(decompose_band_representation(windowed; frozen = (11.0, 13.8))) == ["(1b|T₂g) [3 bands]"]
    @test string.(decompose_band_representation(windowed; frozen = (11.0, 14.5))) == ["(1b|Eg) + (1b|T₂g) [5 bands]"]
    @test isempty(decompose_band_representation(windowed))   # counts differ between kpoints
    @test_throws ArgumentError bloch_irreps(sm, setting; window = (100.0, 200.0))
    @test_throws ArgumentError bloch_irreps(sm, setting; window = (14.5, 5.0))

    # the t2g model built from the dp superset (V d + O p) reproduces the
    # t2g dataset: same feasibility, same converged spread
    nnkp = read_nnkp(prefix(6, "dp") * ".nnkp")
    candidates = suggest_projections(only(t2g), setting)
    @test_throws DimensionMismatch SymmetricModel(sm, nnkp.projections[1:5], candidates)
    sm_t2g = SymmetricModel(sm, nnkp.projections, candidates; frozen_states = mask)
    @test Wannier.n_wannier(sm_t2g) == 3 && Wannier.n_bands(sm_t2g) == 29
    @test all(sm_t2g.frozen_states[10:12, :])
    @test isfeasible(wannier_feasibility(sm_t2g))
    @test covariance_residual(sm_t2g.gauges, sm_t2g) < 1.0e-8
    U = localize(sm_t2g; max_iter = 300, g_tol = 1.0e-8, show_every = 0)
    Ω = spread(Wannier.Model(sm_t2g), reconstruct_gauges(U, sm_t2g.constraint)).Ω
    i = findfirst(i -> spreads.mesh[i] == 6 && spreads.target[i] == "t2g", eachindex(spreads.mesh))
    @test Ω ≈ spreads.omega_sawf_A2[i] atol = 1.0e-5
    # the default drops the frozen window of the superset
    @test !any(SymmetricModel(sm, nnkp.projections, candidates).frozen_states)
end
