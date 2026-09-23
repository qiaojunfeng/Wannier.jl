@testmodule BandRepresentationSi begin
    # Diamond Si valence bands (dataset Si2_wyckoff): an obstructed atomic
    # insulator whose four bands are the band representation induced from
    # A1g at the bond centers 16c. The 8^3 mesh contains every maximal kpoint.
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    export root, win, setting, isym, eigenvalues, stencil, target_projections

    root = dataset"Si2_wyckoff"
    win = read_win(joinpath(root, "k8", "16c", "Si2.win"))
    setting = standard_setting(win)
    isym = read_isym(joinpath(root, "k8", "16c", "Si2.isym"))
    eigenvalues = read_eig(joinpath(root, "k8", "Si2.ieig"))
    nnkp = read_nnkp(joinpath(root, "k8", "16c", "Si2.nnkp"))
    stencil = Wannier.KSpaceStencil(nnkp["recip_lattice"], nnkp["kpoints"], nnkp["kpb_k"], nnkp["kpb_G"])
    Wannier.clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues)
    target_projections(target) = read_nnkp(joinpath(root, "k8", target, "Si2.nnkp"))["projections"]
end

@testitem "standard_setting: BCS setting of diamond Si" setup = [BandRepresentationSi] begin
    using Crystalline
    @test setting.space_group_number == 227
    @test setting.international_symbol == "Fd-3m"
    # spglib puts the atoms on 8b even in origin choice 2; the normalizer moves them to 8a
    @test setting.atom_wyckoff == ["8a", "8a"]
    P, p = setting.transformation, setting.origin_shift
    xs = [P * x + p for x in setting.atom_positions]
    wp_8a = only(filter(w -> w.letter == 'a', wyckoffs(227, Val(3))))
    orbit_8a = [parent(w).cnst for w in orbit(Crystalline.spacegroup(227, Val(3)), wp_8a)]
    @test all(x -> any(y -> all(abs.(x - y - round.(x - y)) .< 1.0e-8), orbit_8a), xs)
    shown = sprint(show, MIME"text/plain"(), setting)
    @test occursin("space group 227 (Fd-3m)", shown) && occursin("8a", shown)

    # the setting does not depend on where the user puts the origin
    for t in ([0.5, 0.5, 0.5], [0.125, 0.3, -0.2], [0.25, 0.25, 0.25])
        shifted = standard_setting(
            win["unit_cell_cart"], [x + t for x in last.(win["atoms_frac"])], first.(win["atoms_frac"])
        )
        @test shifted.atom_wyckoff == ["8a", "8a"]
    end
end

@testitem "maximal_kpoint_irreps: Si valence bands and trial orbitals" setup = [BandRepresentationSi] begin
    bands = maximal_kpoint_irreps(isym, eigenvalues, setting)
    @test bands.klabels == ["Γ", "X", "W", "L"]
    @test isempty(bands.missing_klabels)
    @test bands.time_reversal
    content = Dict(zip(bands.klabels, Dict.(bands.irreps)))
    @test content["Γ"] == Dict("Γ₁⁺" => 1, "Γ₅⁺" => 1)
    @test content["X"] == Dict("X₁" => 1, "X₃" => 1)
    @test content["W"] == Dict("W₁" => 1, "W₂" => 1)
    @test content["L"] == Dict("L₁⁺" => 1, "L₂⁻" => 1, "L₃⁻" => 1)
    L = findfirst(==("L"), bands.klabels)
    @test [m.irreps for m in bands.multiplets[L]] == [["L₂⁻" => 1], ["L₁⁺" => 1], ["L₃⁻" => 1]]
    @test [m.bands for m in bands.multiplets[L]] == [1:1, 2:2, 3:4]
    shown = sprint(show, MIME"text/plain"(), bands)
    @test occursin("L₁⁺+L₂⁻+L₃⁻", shown) && occursin("bands 3:4", shown)

    # the 16c target induces exactly the band content; 16d differs only at L
    # (L₃⁺ instead of L₃⁻), the 8a E target already at Γ
    induced(target) = Dict(zip(bands.klabels, Dict.(maximal_kpoint_irreps(target_projections(target), setting).irreps)))
    @test induced("16c") == content
    d = induced("16d")
    @test all(d[k] == content[k] for k in ("Γ", "X", "W"))
    @test d["L"] == Dict("L₁⁺" => 1, "L₂⁻" => 1, "L₃⁺" => 1)
    @test induced("8a")["Γ"] == Dict("Γ₃⁺" => 1, "Γ₃⁻" => 1)

    # a band window cutting the Γ₅⁺ triplet has no integer irrep content
    @test_throws ArgumentError maximal_kpoint_irreps(isym, eigenvalues, setting; bands = 1:2)
end

@testitem "decompose_band_representation + suggest_projections: Si" setup = [BandRepresentationSi] begin
    bands = maximal_kpoint_irreps(isym, eigenvalues, setting)
    combinations = decompose_band_representation(bands)
    @test length(combinations) == 1
    c = only(combinations)
    term = only(c.terms)
    @test (term.wyckoff, term.site_irrep, term.multiplicity, term.dimension) == ("16c", "A₁g", 1, 4)
    @test sprint(show, c) == "(16c|A₁g) [4 bands]"

    orbitals = suggest_projections(c, setting)
    @test length(orbitals) == 4
    @test all(o.l == 0 for o in orbitals)
    targets = [o.center for o in target_projections("16c")]
    @test all(o -> any(t -> all(abs.(o.center - t - round.(o.center - t)) .< 1.0e-8), targets), orbitals)
    block = format_projections(orbitals)
    @test startswith(block, "begin projections\nf=") && endswith(block, "end projections\n")
    @test count("\n", block) == 6

    # ranking on the full mesh, before any .amn exists
    lattice = win["unit_cell_cart"]
    @test isfeasible(feasibility_report(stencil, isym, orbitals, lattice))
    report_16d = feasibility_report(stencil, isym, target_projections("16d"), lattice)
    @test !isfeasible(report_16d)
    @test all(
        k -> isapprox(abs.(k), [0, 0, 0.5]; atol = 1.0e-8) || isapprox(abs.(k), [0.5, 0.5, 0.5]; atol = 1.0e-8) ||
            isapprox(abs.(k), [0.5, 0, 0]; atol = 1.0e-8) || isapprox(abs.(k), [0, 0.5, 0]; atol = 1.0e-8),
        report_16d.kpoints_ibz[infeasible_kpoints(report_16d)]
    )
end

@testitem "suggest_projections: every s/p/d site irrep of Fd-3m, loud failure otherwise" setup = [BandRepresentationSi] begin
    using Crystalline
    brs = calc_bandreps(227, Val(3); timereversal = true)
    expressible = Dict{String, Vector{String}}()
    for (j, b) in enumerate(brs)
        wp = Crystalline.position(group(b.siteir))
        wyckoff = string(Crystalline.multiplicity(wp), wp.letter)
        term = BandRepresentationTerm(wyckoff, b.siteir.pglabel, Crystalline.label(b.siteir), 1, Crystalline.occupation(b.n), j)
        c = BandRepresentationCombination(227, true, term.dimension, [term])
        try
            orbitals = suggest_projections(c, setting)
            @test length(orbitals) == term.dimension
            push!(get!(expressible, wyckoff, String[]), term.site_irrep)
        catch err
            @test err isa ArgumentError
            @test occursin("cannot be expressed", sprint(showerror, err))
        end
    end
    @test sort(expressible["8a"]) == sort(["A₁", "E", "T₂"])     # A₂, T₁ need l ≥ 3
    @test sort(expressible["16c"]) == sort(["A₁g", "A₂ᵤ", "Eg", "Eᵤ"])
end

@testitem "decompose_band_representation: meshes missing maximal kpoints" setup = [BandRepresentationSi] begin
    odd = read_isym(joinpath(root, "k5", "16c", "Si2.isym"))
    bands = maximal_kpoint_irreps(odd, read_eig(joinpath(root, "k5", "Si2.ieig")), setting)
    @test bands.klabels == ["Γ"]
    @test sort(bands.missing_klabels) == sort(["X", "W", "L"])
    @test_throws ArgumentError decompose_band_representation(bands)
    # with Γ alone both bond-center targets (and more) fit
    loose = @test_logs (:warn,) decompose_band_representation(bands; allow_missing_kpoints = true)
    labels = [string(c) for c in loose]
    @test "(16c|A₁g) [4 bands]" in labels && "(16d|A₁g) [4 bands]" in labels
end

@testitem "band representations: Ge4Ru4 (P2₁3, free Wyckoff parameters)" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    prefix = dataset"Ge4Ru4/Ge4Ru4"
    win = read_win(prefix * ".win")
    setting = standard_setting(win)
    @test setting.space_group_number == 198
    @test all(==("4a"), setting.atom_wyckoff)
    isym = read_isym(prefix * ".isym")
    eigenvalues = read_eig(prefix * ".ieig")
    bands = maximal_kpoint_irreps(isym, eigenvalues, setting; bands = 1:16)
    @test bands.klabels == ["Γ", "X", "R", "M"]
    c = only(decompose_band_representation(bands))
    # BCS names the complex pair of site symmetry 3 ¹E²E (Crystalline: E)
    @test sprint(show, c) == "2×(4a|A₁) + (4a|¹E²E) [16 bands]"
    orbitals = suggest_projections(c, setting)
    # the two A₁ copies sit on the Ge and Ru orbits, not at the zero parameter
    atoms = last.(win["atoms_frac"])
    on_atom(x) = any(a -> all(abs.(x - a - round.(x - a)) .< 1.0e-8), atoms)
    @test all(o -> on_atom(o.center), orbitals)
    @test Set(o.l for o in orbitals) == Set([0, 1])
    nnkp = read_nnkp(prefix * ".nnkp")
    stencil = Wannier.KSpaceStencil(nnkp["recip_lattice"], nnkp["kpoints"], nnkp["kpb_k"], nnkp["kpb_G"])
    Wannier.clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues)
    @test isfeasible(feasibility_report(stencil, isym, orbitals, win["unit_cell_cart"]))
end

@testitem "band representations: BCS site-irrep labels and unsupported data" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    ext = Base.get_extension(Wannier, :WannierCrystallineExt)
    brs = calc_bandreps(191, Val(3); timereversal = true)
    labels = ext._site_irrep_labels(191, brs, true)
    at(w, crystalline) = only(
        labels[j] for (j, b) in enumerate(brs)
            if ext._wyckoff_label(Crystalline.position(group(b.siteir))) == w && Crystalline.label(b.siteir) == crystalline
    )
    # Crystalline swaps B₂g/B₃g at the 3f site of P6/mmm relative to BCS
    @test at("3f", "B₃g") == "B₂g" && at("3f", "B₂g") == "B₃g"
    @test at("1a", "A₁g") == "A₁g"

    # spinful (double-group) data are refused
    prefix = joinpath(dataset"ZrSiS_soc", "ZrSiS")
    setting = standard_setting(read_win(prefix * ".win"))
    @test setting.space_group_number == 129
    @test_throws ArgumentError maximal_kpoint_irreps(read_isym(prefix * ".isym"), read_eig(prefix * ".ieig"), setting)
end

@testitem "decompose_site_orbitals: cubic perovskite (SrVO₃-like)" begin
    using Wannier, WannierIO, Crystalline, Spglib, LinearAlgebra
    positions = [[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]]
    setting = standard_setting(3.84 * Matrix(I, 3, 3), positions, ["V", "Sr", "O", "O", "O"])
    @test setting.space_group_number == 221
    mrs(t) = [[o.m for o in c] for c in t.orbitals]
    content(d) = [(t.site_irrep, t.dimension, t.multiplicity) for t in d.terms]

    d = decompose_site_orbitals(setting, 1, 2)
    @test d isa SiteOrbitalDecomposition
    @test (d.site_symmetry, d.l, d.wyckoff) == ("m-3m", 2, setting.atom_wyckoff[1])
    @test d.center ≈ [0, 0, 0]
    # the crystal-field splitting of the V d shell: eg (dz2, dx2-y2) + t2g (dxz, dyz, dxy)
    @test content(d) == [("Eg", 2, 1), ("T₂g", 3, 1)]
    @test mrs.(d.terms) == [[[1, 4]], [[2, 3, 5]]]
    for t in d.terms, o in only(t.orbitals)
        @test (o.l, o.center) == (2, d.center)
        @test o.zaxis ≈ [0, 0, 1] && o.xaxis ≈ [1, 0, 0]
    end
    @test sprint(show, d) == "SiteOrbitalDecomposition(d at $(d.wyckoff) (m-3m): Eg + T₂g)"
    shown = sprint(show, MIME"text/plain"(), d)
    @test occursin("d = Eg + T₂g", shown) && occursin("dz2, dx2-y2", shown) && occursin("dxz, dyz, dxy", shown)

    @test content(decompose_site_orbitals(setting, 1, 0)) == [("A₁g", 1, 1)]
    @test content(decompose_site_orbitals(setting, 1, 1)) == [("T₁ᵤ", 3, 1)]
    # f: only A₂ᵤ = fxyz is a single harmonic, T₁ᵤ and T₂ᵤ mix harmonics in every local axes
    f = decompose_site_orbitals(setting, 1, 3)
    @test content(f) == [("A₂ᵤ", 1, 1), ("T₁ᵤ", 3, 1), ("T₂ᵤ", 3, 1)]
    @test mrs.(f.terms) == [[[5]], [], []]
    @test occursin("no set of real harmonics", sprint(show, MIME"text/plain"(), f))

    # O at 4/mmm, fourfold axis along its bond: local z follows it
    o = decompose_site_orbitals(setting, 3, 2)
    @test o.site_symmetry == "4/mmm"
    @test content(o) == [("A₁g", 1, 1), ("B₁g", 1, 1), ("B₂g", 1, 1), ("Eg", 2, 1)]
    @test all(t -> abs(first(first(t.orbitals)).zaxis[1]) ≈ 1, o.terms)
    # a Wyckoff label selects its first atom; empty positions are allowed
    @test content(decompose_site_orbitals(setting, setting.atom_wyckoff[1], 2)) == content(d)
    empty = only(setdiff(["3c", "3d"], setting.atom_wyckoff))
    @test decompose_site_orbitals(setting, empty, 2).wyckoff == empty
    # a non-maximal position (mm2) with a doubled irrep
    h = decompose_site_orbitals(setting, "12h", 2)
    @test h.site_symmetry == "mm2"
    @test only(t.multiplicity for t in h.terms if t.site_irrep == "A₁") == 2
    @test sum(length, [t.orbitals for t in h.terms]) == 5

    @test_throws ArgumentError decompose_site_orbitals(setting, 6, 2)
    @test_throws ArgumentError decompose_site_orbitals(setting, "9z", 2)
    @test_throws ArgumentError decompose_site_orbitals(setting, 1, 4)
end

@testitem "decompose_site_orbitals: diamond Si 8a and the 16c bond centers" setup = [BandRepresentationSi] begin
    using LinearAlgebra
    mrs(t) = [[o.m for o in c] for c in t.orbitals]
    content(d) = [(t.site_irrep, t.multiplicity) for t in d.terms]
    p = decompose_site_orbitals(setting, 1, 1)
    @test (p.wyckoff, p.site_symmetry) == ("8a", "-43m")
    @test content(p) == [("T₂", 1)] && mrs.(p.terms) == [[[1, 2, 3]]]
    d = decompose_site_orbitals(setting, 2, 2)
    @test content(d) == [("E", 1), ("T₂", 1)]
    @test mrs.(d.terms) == [[[1, 4]], [[2, 3, 5]]]
    f = decompose_site_orbitals(setting, "8a", 3)
    @test Set(content(f)) == Set([("A₁", 1), ("T₁", 1), ("T₂", 1)])
    @test only(only(t.orbitals) for t in f.terms if t.site_irrep == "A₁")[1].m == 5   # fxyz

    # the bond center, -3m: d = A₁g + 2Eg with the local z along the threefold axis
    c = decompose_site_orbitals(setting, "16c", 2)
    @test c.site_symmetry == "-3m1"
    @test content(c) == [("A₁g", 1), ("Eg", 2)]
    @test mrs.(c.terms) == [[[1]], [[2, 3], [4, 5]]]
    for t in c.terms, orbitals in t.orbitals, o in orbitals
        @test abs(dot(o.zaxis, [1, 1, 1]) / sqrt(3)) ≈ 1
        @test abs(dot(o.zaxis, o.xaxis)) < 1.0e-8
    end
    @test sprint(show, c) == "SiteOrbitalDecomposition(d at 16c (-3m1): A₁g + 2Eg)"
    @test occursin("dxz, dyz | dx2-y2, dxy", sprint(show, MIME"text/plain"(), c))
    # an atom site is centered on the atom
    @test decompose_site_orbitals(setting, 1, 2).center == setting.atom_positions[1]
end

@testitem "projection_options: Ge4Ru4 valence bands 1:24" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    prefix = dataset"Ge4Ru4/Ge4Ru4"
    win = read_win(prefix * ".win")
    setting = standard_setting(win)
    isym = read_isym(prefix * ".isym")
    eigenvalues = read_eig(prefix * ".ieig")
    bands = maximal_kpoint_irreps(isym, eigenvalues, setting; bands = 1:24)
    c = only(decompose_band_representation(bands))
    @test sprint(show, c) == "2×(4a|A₁) + 2×(4a|¹E²E) [24 bands]"

    # every orbital as (species, l, mr); the local z of 4a is its threefold axis
    atoms = win["atoms_frac"]
    species(x) = first(atoms[findfirst(a -> all(abs.(x - a[2] - round.(x - a[2])) .< 1.0e-6), atoms)])
    describe(set) = Set((species(o.center), o.l, o.m) for o in set)
    s(atom) = (atom, 0, 1)
    p(atom, mrs...) = [(atom, 1, m) for m in mrs]
    d(atom, mrs...) = [(atom, 2, m) for m in mrs]
    tool = Set([s("Ge"); s("Ru"); p("Ge", 2, 3); p("Ru", 2, 3)])
    chemical = [
        Set([s("Ge"); p("Ge", 1, 2, 3); d("Ru", 2, 3)]),         # Ru d E pair (dxz, dyz)
        Set([s("Ge"); p("Ge", 1, 2, 3); d("Ru", 4, 5)]),         # Ru d E pair (dx2-y2, dxy)
        Set([s("Ge"); s("Ru"); d("Ru", 2, 3, 4, 5)]),            # both Ru d E pairs
    ]

    options = projection_options(c, setting; max_options = 1000)
    @test length(options) == 225                     # 15 choices for each term
    @test all(length(o) == 24 for o in options)
    described = describe.(options)
    @test allunique(described)
    @test first(described) == tool == describe(suggest_projections(c, setting))
    @test all(in(described), chemical)
    # sorted by the total angular momentum
    ltotal = [sum(o.l for o in set) for set in options]
    @test issorted(ltotal)
    truncated = @test_logs (:warn,) projection_options(c, setting; max_options = 5)
    @test truncated == options[1:5]

    # chemical preferences: Ru d, Ge s and p
    preferred = projection_options(c, setting; orbitals = Dict("Ru" => [2], "Ge" => [0, 1]))
    @test length(preferred) == 9
    @test all(set -> all(o -> (species(o.center) == "Ru") == (o.l == 2), set), preferred)
    @test describe(first(preferred)) == chemical[1]
    @test describe(suggest_projections(c, setting; orbitals = Dict("Ru" => [2], "Ge" => [0, 1]))) == chemical[1]
    @test chemical[2] in describe.(preferred)
    @test Set([s("Ge"); d("Ru", 1, 2, 3, 4, 5)]) in describe.(preferred)
    # an unrestricted species keeps s, p, d; f orbitals must be asked for
    @test any(o -> o.l == 3, suggest_projections(c, setting; orbitals = Dict("Ru" => [3], "Ge" => [3])))

    # feasible on the full mesh, for the 24 isolated bands
    nnkp = read_nnkp(prefix * ".nnkp")
    stencil = Wannier.KSpaceStencil(nnkp["recip_lattice"], nnkp["kpoints"], nnkp["kpb_k"], nnkp["kpb_G"])
    Wannier.clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues)
    isym24 = WannierIO.Isym(
        isym.header, isym.n_symops, isym.spinors, isym.symops, isym.nkpts_ibz, isym.kpoints_ibz, 24,
        [WannierIO.LittleGroupRep{24}(r.ik_ibz, r.isym, r.d[1:24, 1:24]) for r in isym.littlegroup_reps],
        isym.n_wann, isym.orbital_reps,
    )
    @test isfeasible(feasibility_report(stencil, isym24, first(preferred), win["unit_cell_cart"]))
end

@testitem "projection_options: orbital preferences that cannot work" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    prefix = dataset"Ge4Ru4/Ge4Ru4"
    setting = standard_setting(read_win(prefix * ".win"))
    bands = maximal_kpoint_irreps(read_isym(prefix * ".isym"), read_eig(prefix * ".ieig"), setting; bands = 1:24)
    c = only(decompose_band_representation(bands))
    message(orbitals) =
    try
        suggest_projections(c, setting; orbitals)
        ""
    catch err
        err isa ArgumentError ? sprint(showerror, err) : rethrow()
    end
    # s orbitals carry no ¹E²E
    m = message(Dict("Ru" => [0], "Ge" => [0]))
    @test occursin("¹E²E", m) && occursin("cannot be expressed 2 times", m) && occursin("Ru: l ∈ [0]", m)
    # one orbit left for two A₁ copies with a single A₁ option each
    @test occursin("A₁", message(Dict("Ru" => [2], "Ge" => Int[])))
    @test_throws ArgumentError projection_options(c, setting; orbitals = Dict("Ge" => [0, 1]), max_options = 0)
    @test occursin("neither an atom species", message(Dict("Si" => [0])))
    @test occursin("key its orbitals by species", message(Dict("4a" => [0])))
    @test occursin("0:3", message(Dict("Ru" => [4])))
end
