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
