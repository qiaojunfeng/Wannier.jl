@testmodule BandRepresentationSi begin
    # Diamond Si valence bands (dataset Si2_wyckoff): an obstructed atomic
    # insulator whose four bands are the band representation induced from
    # A1g at the bond centers 16c. The 8^3 mesh contains every maximal kpoint.
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    export root, win, setting, isym, eigenvalues, kneighbors, target_projections

    root = dataset"Si2_wyckoff"
    win = read_win(joinpath(root, "k8", "16c", "Si2.win"))
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    isym = read_isym(joinpath(root, "k8", "16c", "Si2.isym"))
    eigenvalues = read_eig(joinpath(root, "k8", "Si2.ieig"))
    nnkp = read_nnkp(joinpath(root, "k8", "16c", "Si2.nnkp"))
    kneighbors = Wannier.KpointNeighbors(nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G)
    Wannier.clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues)
    target_projections(target) = read_nnkp(joinpath(root, "k8", target, "Si2.nnkp")).projections
end

@testitem "standard_setting: BCS setting of diamond Si" setup = [BandRepresentationSi] begin
    using Crystalline, LinearAlgebra
    @test setting.spacegroup_number == 227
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
    # the user's cell, printed as by `Crystal`
    @test occursin(sprint(io -> CrystalBase.show_lattice(io, setting.lattice; indent = "  ")), shown)
    @test occursin("atoms (fractional):", shown)
    @test occursin("  standard setting, x_std = P x + p:", shown) && occursin("atoms (fractional x_std; 8 in this cell):", shown)

    # the conventional cell: the 8a orbit of the BCS tables with the F centering
    conventional = Crystal(setting)
    @test n_atoms(conventional) == 8
    @test conventional.lattice ≈ conventional.lattice[1, 1] * I
    centering = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]
    isint(x) = all(abs.(x - round.(x)) .< 1.0e-8)
    @test all(x -> any(y -> any(t -> isint(x - y - t), centering), orbit_8a), conventional.atom_positions)
    @test allunique([round.(x; digits = 6) for x in conventional.atom_positions])
    # whose own standard setting is itself
    again = standard_setting(conventional)
    @test again.transformation ≈ I && again.atom_wyckoff == fill("8a", 8)
    @test occursin("atoms (fractional x_std; 8 in this cell):", sprint(show, MIME"text/plain"(), again))

    # the setting does not depend on where the user puts the origin
    for t in ([0.5, 0.5, 0.5], [0.125, 0.3, -0.2], [0.25, 0.25, 0.25])
        shifted = standard_setting(
            win["unit_cell_cart"], [x + t for x in last.(win["atoms_frac"])], first.(win["atoms_frac"])
        )
        @test shifted.atom_wyckoff == ["8a", "8a"]
    end
end

@testitem "standard_setting, Crystal(setting): supercells" begin
    using Wannier, WannierIO, Crystalline, Spglib, LinearAlgebra
    positions = [[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]]
    labels = ["V", "Sr", "O", "O", "O"]
    supercell = [(x .+ n) ./ 2 for n in Iterators.product(0:1, 0:1, 0:1) for x in positions]
    setting = standard_setting(2 * 3.84 * Matrix(I, 3, 3), supercell, repeat(labels, 8))
    @test abs(det(setting.transformation)) ≈ 8
    # the 40 atoms collapse onto the 5 of the primitive cubic cell, in order of appearance
    conventional = Crystal(setting)
    @test conventional.lattice ≈ 3.84 * I
    @test conventional.atom_labels == labels
    @test occursin("atoms (fractional x_std; 5 in this cell):", sprint(show, MIME"text/plain"(), setting))

    # a 2×1×1 supercell, whose lattice the threefold rotations do not preserve:
    # the geometry is that of the crystal, Pm-3m
    elongated = vcat([[x[1] / 2, x[2], x[3]] for x in positions], [[x[1] / 2 + 0.5, x[2], x[3]] for x in positions])
    setting = standard_setting(3.84 * Diagonal([2.0, 1, 1]), elongated, repeat(labels, 2))
    @test setting.spacegroup_number == 221
    @test setting.atom_wyckoff == repeat(["1b", "1a", "3c", "3c", "3c"], 2)
    @test Crystal(setting).atom_labels == labels
    @test site_irreps(setting, 1).site_symmetry == "m-3m"
    @test wyckoff_position(setting, elongated[3]) == "3c"
    # while symmetry operations in the user's basis need a primitive cell
    s_orbital = WannierIO.HydrogenOrbital(;
        center = elongated[1], n = 1, l = 0, m = 1, α = 1.0, zaxis = [0, 0, 1.0], xaxis = [1.0, 0, 0],
    )
    err = try
        induced_irreps([s_orbital], setting)
    catch e
        e
    end
    @test err isa ArgumentError && occursin("supercell", err.msg)

    # a 1×1×2 supercell of the primitive diamond cell
    lattice = 5.4305 / 2 * [0 1 1; 1 0 1; 1 1 0] * Diagonal([1.0, 1, 2])
    si = standard_setting(lattice, [[0.0, 0, 0], [0.25, 0.25, 0.125], [0, 0, 0.5], [0.25, 0.25, 0.625]], fill("Si", 4))
    @test (si.spacegroup_number, si.atom_wyckoff) == (227, fill("8a", 4))
    @test n_atoms(Crystal(si)) == 8
end

@testitem "wyckoff_position: special and general positions of Fd-3m" setup = [BandRepresentationSi] begin
    using LinearAlgebra
    @test [wyckoff_position(setting, x) for x in setting.atom_positions] == setting.atom_wyckoff
    # points given in the standard setting (origin choice 2), mapped to the input setting
    P, p = setting.transformation, setting.origin_shift
    to_user(x_std) = inv(P) * (x_std - p)
    for (x_std, label) in (
            ([1, 1, 1] / 8, "8a"), ([3, 3, 3] / 8, "8b"), ([0, 0, 0], "16c"),
            ([1, 1, 1] / 2, "16d"), ([0.3, 0.3, 0.3], "32e"), ([0.3, 1 / 8, 1 / 8], "48f"),
            ([0.3, 0.3, 0.1], "96g"), ([0, 0.3, -0.3], "96h"), ([0.1123, 0.2711, 0.3917], "192i"),
        )
        @test wyckoff_position(setting, to_user(x_std)) == label
    end
    # lattice translations, five-decimal noise and Cartesian input
    x = to_user([0, 0, 0])
    @test wyckoff_position(setting, x + [1, -2, 0]) == "16c"
    @test wyckoff_position(setting, round.(x .+ 0.123456789; digits = 5) .- 0.123456789) == "16c"
    @test wyckoff_position(setting, inv(setting.lattice) * (setting.lattice * x)) == "16c"
    # a point 1e-3 off the bond center needs a looser tolerance
    @test wyckoff_position(setting, x .+ 1.0e-3) == "32e"
    @test wyckoff_position(setting, x .+ 1.0e-3; atol = 1.0e-2) == "16c"
end

@testitem "irreps_mismatch: Si valence bands against the three targets" setup = [BandRepresentationSi] begin
    bands = bloch_irreps(BlochSymmetry(isym), eigenvalues, setting)
    target(name) = induced_irreps(target_projections(name), setting)
    @test isempty(irreps_mismatch(bands, target("16c")))
    @test [m.klabel for m in irreps_mismatch(bands, target("16d"))] == ["L"]   # L₃⁻ against L₃⁺
    @test sprint(show, only(irreps_mismatch(bands, target("16d")))) ==
        "L: L₁⁺(1) + L₂⁻(1) + L₃⁻(2) ≠ L₁⁺(1) + L₃⁺(2) + L₂⁻(1)"
    @test "Γ" in [m.klabel for m in irreps_mismatch(bands, target("8a"))]
    # an odd mesh misses L (and X), so nothing tells 16d from the bands there
    sm5 = read_w90_ibz(joinpath(root, "k5", "16d", "Si2"))
    bands5 = bloch_irreps(sm5, setting)
    @test "L" in bands5.missing_klabels
    @test isempty(irreps_mismatch(bands5, target("16d")))
    # labels of another setting (the origin moved) are not comparable
    shifted = standard_setting(
        win["unit_cell_cart"], [x + [0.125, 0.3, -0.2] for x in last.(win["atoms_frac"])], first.(win["atoms_frac"])
    )
    @test shifted.origin_shift != setting.origin_shift
    @test_throws ArgumentError irreps_mismatch(bands, induced_irreps(target_projections("16c"), shifted))
end

@testitem "induced_irreps: the target of a SymmetricModel" setup = [BandRepresentationSi] begin
    using Wannier.Datasets
    # spinless Si: the constraint's D̃ and centers induce what the .nnkp projections do
    for name in ("16c", "8a", "16d")
        sm = read_w90_ibz(joinpath(root, "k8", name, "Si2"))
        from_sm = induced_irreps(sm, setting)
        from_nnkp = induced_irreps(target_projections(name), setting)
        @test from_sm.klabels == from_nnkp.klabels && from_sm.irreps == from_nnkp.irreps
        @test from_sm.dimension == 4 && !from_sm.spinful && from_sm.time_reversal
        @test isempty(from_sm.multiplets)
        # the bands of the model against its target: 16d differs at L only
        mismatch = [m.klabel for m in irreps_mismatch(bloch_irreps(sm, setting), from_sm)]
        name == "16c" && @test isempty(mismatch)
        name == "16d" && @test mismatch == ["L"]
        name == "8a" && @test "Γ" in mismatch
    end
    @test induced_irreps(read_w90_ibz(joinpath(root, "k8", "16c", "Si2")).constraint.wannier_symmetry, setting).irreps ==
        induced_irreps(target_projections("16c"), setting).irreps

    # spinful Bi2Se3: the Se p ⊗ ½ Kramers pairs, in double-valued irreps
    prefix = joinpath(dataset"Bi2Se3_soc", "k6", "Bi2Se3")
    win = read_win(prefix * ".win")
    bi2se3 = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    sm = read_w90_ibz(prefix)
    from_sm = induced_irreps(sm, bi2se3)
    from_nnkp = induced_irreps(read_nnkp(prefix * ".nnkp").spinor_projections, bi2se3)
    @test from_sm.spinful && from_sm.klabels == from_nnkp.klabels
    @test [Dict(a) for a in from_sm.irreps] == [Dict(a) for a in from_nnkp.irreps]
    @test [m.klabel for m in irreps_mismatch(bloch_irreps(sm, bi2se3), from_sm)] == ["Γ"]
end

@testitem "bloch_irreps: a SymmetricModel labels as its .isym" setup = [BandRepresentationSi] begin
    using Wannier.Datasets
    # spinless Si on a mesh with every maximal kpoint
    sm = read_w90_ibz(joinpath(root, "k8", "16c", "Si2"))
    multiplets(r) = [[(m.bands, m.energy, m.irreps) for m in ms] for ms in r.multiplets]
    from_isym = bloch_irreps(BlochSymmetry(isym), eigenvalues, setting)
    from_sm = bloch_irreps(sm, setting)
    @test from_sm.klabels == from_isym.klabels && from_sm.irreps == from_isym.irreps
    @test multiplets(from_sm) == multiplets(from_isym)
    @test from_sm.kpoint_indices == from_isym.kpoint_indices
    # every proper window cuts a multiplet (Γ splits 1 + 3, X 2 + 2)
    @test_throws ArgumentError bloch_irreps(sm, setting; bands = 1:1)
    @test_throws ArgumentError bloch_irreps(sm, setting; bands = 1:2)
    @test_throws ArgumentError bloch_irreps(sm, setting; bands = 1:(n_bands(sm) + 1))

    # spinful Bi2Se3: double-valued irreps
    prefix = joinpath(dataset"Bi2Se3_soc", "k6", "Bi2Se3")
    win = read_win(prefix * ".win")
    bi2se3 = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    isym_bs = read_isym(prefix * ".isym")
    eig_bs = read_eig(prefix * ".ieig")
    Wannier.clean_littlegroup_reps!(isym_bs.littlegroup_reps, eig_bs)
    from_isym = bloch_irreps(BlochSymmetry(isym_bs), eig_bs, bi2se3)
    from_sm = bloch_irreps(read_w90_ibz(prefix), bi2se3)
    @test from_sm.spinful && from_sm.klabels == from_isym.klabels && from_sm.irreps == from_isym.irreps
    @test multiplets(from_sm) == multiplets(from_isym)
end

@testitem "bloch_irreps, induced_irreps: Si valence bands and trial orbitals" setup = [BandRepresentationSi] begin
    bands = bloch_irreps(BlochSymmetry(isym), eigenvalues, setting)
    @test bands.klabels == ["Γ", "X", "L", "W"]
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
    # labels print with their dimension, which BCS labels do not show
    @test bands.irrep_dimensions["L₃⁻"] == 2 && bands.irrep_dimensions["Γ₅⁺"] == 3
    @test occursin("L₁⁺(1) + L₂⁻(1) + L₃⁻(2)", shown) && occursin("bands 3:4", shown)
    @test occursin("Γ: Γ₁⁺(1) + Γ₅⁺(3)", sprint(show, bands))

    # the 16c target induces exactly the band content; 16d differs only at L
    # (L₃⁺ instead of L₃⁻), the 8a E target already at Γ
    induced(target) = Dict(zip(bands.klabels, Dict.(induced_irreps(target_projections(target), setting).irreps)))
    @test induced("16c") == content
    d = induced("16d")
    @test all(d[k] == content[k] for k in ("Γ", "X", "W"))
    @test d["L"] == Dict("L₁⁺" => 1, "L₂⁻" => 1, "L₃⁺" => 1)
    @test induced("8a")["Γ"] == Dict("Γ₃⁺" => 1, "Γ₃⁻" => 1)

    # a band window cutting the Γ₅⁺ triplet has no integer irrep content
    @test_throws ArgumentError bloch_irreps(BlochSymmetry(isym), eigenvalues, setting; bands = 1:2)
end

@testitem "decompose_band_representation + suggest_projections: Si" setup = [BandRepresentationSi] begin
    bands = bloch_irreps(BlochSymmetry(isym), eigenvalues, setting)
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
    @test isfeasible(wannier_feasibility(kneighbors, BlochSymmetry(isym), orbitals, lattice))
    report_16d = wannier_feasibility(kneighbors, BlochSymmetry(isym), target_projections("16d"), lattice)
    @test !isfeasible(report_16d)
    @test all(
        k -> isapprox(abs.(k), [0, 0, 0.5]; atol = 1.0e-8) || isapprox(abs.(k), [0.5, 0.5, 0.5]; atol = 1.0e-8) ||
            isapprox(abs.(k), [0.5, 0, 0]; atol = 1.0e-8) || isapprox(abs.(k), [0, 0.5, 0]; atol = 1.0e-8),
        report_16d.kpoints_ibz[infeasible_kpoints(report_16d)]
    )
end

@testitem "suggest_projections: every s/p/d site irrep of Fd-3m, loud failure otherwise" setup = [BandRepresentationSi] begin
    using Crystalline
    brs = bandreps(227, Val(3); timereversal = true)
    expressible = Dict{String, Vector{String}}()
    for (j, b) in enumerate(brs)
        wp = Crystalline.position(group(b.siteir))
        wyckoff = string(Crystalline.multiplicity(wp), wp.letter)
        term = BandRepresentationTerm(wyckoff, b.siteir.pglabel, Crystalline.label(b.siteir), 1, Crystalline.occupation(b.n), j)
        c = BandRepresentationCombination(227, true, false, :elementary, term.dimension, [term])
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

@testitem "classify_band_topology: Si valence bands and synthetic contents" setup = [BandRepresentationSi] begin
    bands = bloch_irreps(BlochSymmetry(isym), eigenvalues, setting)
    topology = classify_band_topology(bands)
    @test topology.kind === :band_representation
    @test isempty(topology.missing_klabels)
    # Fd-3m without spin has no symmetry indicators
    @test isempty(topology.indicator_group) && isempty(topology.indicators)
    @test sprint(show, topology) == "BandTopology(band_representation, trivial indicator group)"

    # synthetic content: replace the irreps at L and keep the rest
    with_L(content) = MaximalKpointIrreps(
        bands.setting, bands.time_reversal, bands.spinful, bands.dimension, bands.klabels,
        bands.kpoints, bands.kpoint_indices,
        [k == "L" ? content : a for (k, a) in zip(bands.klabels, bands.irreps)],
        bands.irrep_dimensions, bands.multiplets, bands.missing_klabels, bands.symops,
    )
    # the 16d content at L is again a band representation (the 16d one)
    @test classify_band_topology(with_L(["L₁⁺" => 1, "L₂⁻" => 1, "L₃⁺" => 1])).kind === :band_representation
    # four singlets at L cannot connect to Γ₁⁺ + Γ₅⁺: not a rational combination
    @test classify_band_topology(with_L(["L₁⁺" => 2, "L₂⁻" => 2])).kind === :incompatible
end

@testitem "decompose_band_representation: meshes missing maximal kpoints" setup = [BandRepresentationSi] begin
    odd = read_isym(joinpath(root, "k5", "16c", "Si2.isym"))
    bands = bloch_irreps(BlochSymmetry(odd), read_eig(joinpath(root, "k5", "Si2.ieig")), setting)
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
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    @test setting.spacegroup_number == 198
    @test all(==("4a"), setting.atom_wyckoff)
    isym = read_isym(prefix * ".isym")
    eigenvalues = read_eig(prefix * ".ieig")
    bands = bloch_irreps(BlochSymmetry(isym), eigenvalues, setting; bands = 1:16)
    @test bands.klabels == ["Γ", "R", "M", "X"]
    c = only(decompose_band_representation(bands))
    # the complex pair of site symmetry 3 is E (¹E²E in the BCS tables)
    @test sprint(show, c) == "2×(4a|A) + (4a|E) [16 bands]"
    orbitals = suggest_projections(c, setting)
    # the two A₁ copies sit on the Ge and Ru orbits, not at the zero parameter
    atoms = last.(win["atoms_frac"])
    on_atom(x) = any(a -> all(abs.(x - a - round.(x - a)) .< 1.0e-8), atoms)
    @test all(o -> on_atom(o.center), orbitals)
    @test Set(o.l for o in orbitals) == Set([0, 1])
    nnkp = read_nnkp(prefix * ".nnkp")
    kneighbors = Wannier.KpointNeighbors(nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G)
    Wannier.clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues)
    @test isfeasible(wannier_feasibility(kneighbors, BlochSymmetry(isym), orbitals, win["unit_cell_cart"]))
end

@testitem "band representations: site-irrep labels and unsupported data" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    ext = Base.get_extension(Wannier, :WannierCrystallineExt)
    brs = bandreps(191, Val(3); timereversal = true)
    # the labels are the Mulliken labels of the site irreps of Crystalline
    @test ext._site_irrep_labels(brs) == [Crystalline.label(b.siteir) for b in brs]
    # the four irreps of 222 keep distinct labels
    for (sgnum, w) in ((142, "8b"), (230, "24c"))
        brs = bandreps(sgnum, Val(3); timereversal = true, include_nonmaximal = true)
        labels = ext._site_irrep_labels(brs)
        @test sort(labels[[ext._wyckoff_label(Crystalline.position(group(b.siteir))) == w for b in brs]]) ==
            ["A", "B₁", "B₂", "B₃"]
    end

    # spinful data; this mesh misses most maximal
    # kpoints, so the decomposition is refused unless explicitly allowed
    prefix = joinpath(dataset"ZrSiS_soc", "ZrSiS")
    win = read_win(prefix * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    @test setting.spacegroup_number == 129
    isym, eig = read_isym(prefix * ".isym"), read_eig(prefix * ".ieig")
    # band 80, the last of the file, is half of a multiplet at Γ
    @test_throws ArgumentError bloch_irreps(BlochSymmetry(isym), eig, setting)
    irreps = bloch_irreps(BlochSymmetry(isym), eig, setting; bands = 1:56)
    @test irreps.spinful && irreps.klabels == ["Γ"]
    @test_throws ArgumentError decompose_band_representation(irreps)
end

@testitem "spinful band representations: site coreps and irreps of Crystalline's double groups" begin
    using Wannier, Crystalline, Spglib, LinearAlgebra
    ext = Base.get_extension(Wannier, :WannierCrystallineExt)
    # a crystal of the group, in a Cartesian frame turned by `Q`: three generic
    # orbits of different species (one orbit alone can have more symmetry)
    function setting_for(sgnum, Q)
        sg = Crystalline.spacegroup(sgnum, Val(3))
        A = Q * hcat(Crystalline.directbasis(sgnum, Val(3))...) * Crystalline.primitivebasismatrix(Crystalline.centering(sg))
        positions, labels = Vector{Float64}[], String[]
        for (x0, label) in zip(([0.1123, 0.2711, 0.3917], [0.4319, 0.0577, 0.1733], [0.3391, 0.4127, 0.0811]), ("X", "Y", "Z"))
            points = unique(p -> round.(p; digits = 6), [mod.(rotation(g) * x0 + translation(g), 1) for g in Crystalline.primitivize(sg)])
            append!(positions, points)
            append!(labels, fill(label, length(points)))
        end
        return standard_setting(A, positions, labels)
    end
    # the SU(2) matrices of Crystalline refer to a Cartesian frame, so the
    # names must not depend on how the crystal is oriented
    turned = Matrix(qr([0.3 -0.8 0.5; 0.9 0.1 -0.4; 0.2 0.6 0.7]).Q)
    turned *= sign(det(turned))
    # The band representations induced numerically from the site coreps of
    # the s to f spinor shells are those Crystalline induces from its
    # double-valued site irreps: the same site irreps at every maximal Wyckoff
    # position, each with the same irreps at every maximal kpoint
    for (sgnum, Q) in [(n, I(3)) for n in (2, 47, 75, 129, 143, 164, 166, 191, 194, 216, 227)] ∪ [(n, turned) for n in (129, 194, 227)]
        setting = setting_for(sgnum, Q)
        @test setting.spacegroup_number == sgnum
        brs = bandreps(sgnum, 3; spinful = true, timereversal = true)
        klabels = [klabel(first(lgirs)) for lgirs in Crystalline.irreps(first(brs).n)]
        tabulated = Dict{String, Dict{String, Any}}()
        for b in brs
            content = [
                [Crystalline.label(ir) => m for (ir, m) in zip(lgirs, ms) if m > 0]
                    for (lgirs, ms) in zip(Crystalline.irreps(b.n), Crystalline.multiplicities(b.n))
            ]
            wyckoff = ext._wyckoff_label(Crystalline.position(group(b.siteir)))
            get!(tabulated, wyckoff, Dict{String, Any}())[Crystalline.label(b.siteir)] = content
        end
        for (wyckoff, expected) in tabulated
            s = site_irreps(setting, wyckoff; spinful = true)
            @test sort(s.labels) == sort(collect(keys(expected)))
            for (label, induced) in zip(s.labels, induced_irreps(s, setting))
                @test induced.klabels == klabels
                @test induced.irreps == expected[label]
            end
        end
    end
end

@testitem "spinful band representations: Bi2Se3 (strong Z2)" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    prefix = joinpath(dataset"Bi2Se3_soc", "k6", "Bi2Se3")
    win = read_win(prefix * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    @test setting.spacegroup_number == 166
    bands = bloch_irreps(BlochSymmetry(read_isym(prefix * ".isym")), read_eig(prefix * ".ieig"), setting)
    @test bands.spinful && bands.time_reversal && isempty(bands.missing_klabels)
    @test sort(bands.klabels) == sort(["Γ", "T", "L", "F"])
    # the Se p ⊗ ½ target differs from the bands at Γ only (the Fu–Kane parity pair)
    target = induced_irreps(read_nnkp(prefix * ".nnkp").spinor_projections, setting)
    mismatches = irreps_mismatch(bands, target)
    @test [m.klabel for m in mismatches] == ["Γ"]
    @test only(mismatches) isa IrrepsMismatch && startswith(sprint(show, only(mismatches)), "Γ: ")
    @test [m.klabel for m in irreps_mismatch(target, bands)] == ["Γ"]   # symmetric
    @test isempty(irreps_mismatch(bands, bands))
    # no band representation at all: a strong topological insulator
    @test isempty(decompose_band_representation(bands))
    @test isempty(decompose_band_representation(bands; basis = :projections))
    # the Smith normal form tells why: no integer combination, nonzero indicators
    topology = classify_band_topology(bands)
    @test topology.kind === :stable
    @test topology.indicator_group == [2, 4]
    @test any(!iszero, topology.indicators)
    @test all(0 .<= topology.indicators .< topology.indicator_group)
    @test occursin("stable", sprint(show, topology)) && occursin("ℤ2×ℤ4", sprint(show, topology))
end

@testitem "spinful band representations: CsAu3S2 (fragile quartet, composite block)" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    root = joinpath(dataset"CsAu3S2_soc", "k6")
    load(target) = joinpath(root, target, "CsAu3S2")
    win = read_win(load("frag_S_pz") * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    @test setting.spacegroup_number == 164
    irreps(target) = bloch_irreps(BlochSymmetry(read_isym(load(target) * ".isym")), read_eig(load(target) * ".ieig"), setting)
    differs(bands, target) = [m.klabel for m in irreps_mismatch(bands, target)]
    # the quartet: fragile, no non-negative decomposition; the S p_z pairs miss
    # it at Γ, A, M, L
    quartet = irreps("frag_S_pz")
    @test isempty(quartet.missing_klabels)
    @test isempty(decompose_band_representation(quartet))
    # an integer combination exists (zero indicators), a non-negative one does not
    topology = classify_band_topology(quartet)
    @test topology.kind === :fragile
    @test topology.indicator_group == [2, 4] && all(iszero, topology.indicators)
    S_pz = induced_irreps(read_nnkp(load("frag_S_pz") * ".nnkp").spinor_projections, setting)
    @test sort(differs(quartet, S_pz)) == sort(["Γ", "A", "M", "L"])
    # the 42-band block of Au d and S p: the atomic target matches everywhere
    block = irreps("comp_Au_d_S_p")
    AuS = induced_irreps(read_nnkp(load("comp_Au_d_S_p") * ".nnkp").spinor_projections, setting)
    @test isempty(differs(block, AuS))
    elementary = decompose_band_representation(block)
    @test !isempty(elementary)
    @test classify_band_topology(block).kind === :band_representation
    # every :projections combination is expressible; its orbitals induce it
    # (checked inside) and are w90 spinor projections
    combinations = decompose_band_representation(block; basis = :projections, max_solutions = 5)
    @test !isempty(combinations) && all(c -> c.spinful && c.basis === :projections, combinations)
    orbitals = suggest_projections(first(combinations), setting)
    @test orbitals isa Vector{WannierIO.SpinorHydrogenOrbital} && length(orbitals) == 42
    block_text = format_projections(orbitals)
    @test count("(u,d)[", block_text) == 21
    # the :elementary combination (site coreps) is realized here by spinor
    # projections as well, and induces the block
    from_elementary = suggest_projections(first(elementary), setting)
    @test from_elementary isa Vector{WannierIO.SpinorHydrogenOrbital} && length(from_elementary) == 42
    @test isempty(irreps_mismatch(induced_irreps(from_elementary, setting), block))
end

# Site coreps that are not (site irrep) ⊗ ½ need the relativistic orbitals
# Ω_{j l m_j}: the j = l ± ½ multiplets at a cubic site, pure m_j subsets
# along a rotation axis elsewhere; spinor projections are still preferred
# when they carry a copy.
@testitem "suggest_projections: spinful :elementary coreps via relativistic orbitals" setup = [BandRepresentationSi] begin
    using Wannier.AnalyticModels
    using Crystalline, Spglib, LinearAlgebra
    const Rel = RelativisticHydrogenOrbital
    const Spinor = WannierIO.SpinorHydrogenOrbital

    function suggested(setting, wyckoff)
        s = site_irreps(setting, wyckoff; spinful = true)
        return Dict(
            label => begin
                c = first(decompose_band_representation(irreps))
                orbitals = suggest_projections(c, setting)
                @test length(orbitals) == c.dimension
                # the suggested set induces exactly the corep's band representation
                @test isempty(irreps_mismatch(induced_irreps(orbitals, setting), irreps))
                orbitals
            end for (label, irreps) in zip(s.labels, induced_irreps(s, setting))
        )
    end
    quantum_numbers(orbitals) = sort(unique((o.l, o.j, abs(o.mj)) for o in orbitals))

    # -43m at 8a: E₁ˢ = s ⊗ ½ (spinor projections), E₂ˢ = p₁/₂, Fˢ = p₃/₂, two sites
    si = suggested(setting, "8a")
    @test si["E₁ˢ"] isa Vector{Spinor} && length(si["E₁ˢ"]) == 4
    @test all(o -> o isa Rel, si["E₂ˢ"]) && quantum_numbers(si["E₂ˢ"]) == [(1, 1 // 2, 1 // 2)]
    @test all(o -> o isa Rel, si["Fˢ"]) && quantum_numbers(si["Fˢ"]) == [(1, 3 // 2, 1 // 2), (1, 3 // 2, 3 // 2)]
    # -3m at 16c: E₁ᵤˢ has a spinor-projection copy, p_z ⊗ ½ along the threefold
    # axis, preferred over p₁/₂; Eᵤˢ is the m_j = ±3/2 pair of p₃/₂ on that axis
    bond = suggested(setting, "16c")
    @test bond["E₁gˢ"] isa Vector{Spinor}
    @test bond["E₁ᵤˢ"] isa Vector{Spinor} && all(o -> o.l == 1 && o.m == 1 && o.spin_qaxis == o.zaxis, bond["E₁ᵤˢ"])
    @test all(o -> all(abs.(normalize(o.zaxis)) .≈ 1 / sqrt(3)), bond["E₁ᵤˢ"])   # along a ⟨111⟩ axis
    @test all(o -> o isa Rel, bond["Eᵤˢ"]) && quantum_numbers(bond["Eᵤˢ"]) == [(1, 3 // 2, 3 // 2)]
    @test all(o -> o isa Rel && o.l == 2 && abs(o.mj) == 3 // 2, bond["Egˢ"])

    # 6mm at 1a of the Kane-Mele layer: the m_j = ±3/2 pair of p₃/₂ and the
    # m_j = ±5/2 pair of d₅/₂ along the sixfold axis
    sm = SymmetricModel(KaneMele(; sublattice_potential = 0.0), 6; target = :center, group = :p6mm)
    setting_km = standard_setting(sm.crystal; symops = symmetry_operations(sm))
    km = suggested(setting_km, "1a")
    @test km["E₁ˢ"] isa Vector{Spinor}
    @test quantum_numbers(km["E₃ˢ"]) == [(1, 3 // 2, 3 // 2)] && all(o -> o.zaxis ≈ [0, 0, 1], km["E₃ˢ"])
    @test quantum_numbers(km["E₂ˢ"]) == [(2, 5 // 2, 5 // 2)]
    # a mixed set: the s pair as spinor projections, the d pair relativistic
    s = site_irreps(setting_km, "1a"; spinful = true)
    both = induced_irreps(s, setting_km)
    mixed = Wannier.MaximalKpointIrreps(
        setting_km, true, true, 4, both[1].klabels, both[1].kpoints, Int[],
        [[k => get(Dict(a), k, 0) + get(Dict(b), k, 0) for k in union(first.(a), first.(b))] for (a, b) in zip(both[1].irreps, both[3].irreps)],
        Dict{String, Int}(), Vector{Wannier.IrrepMultiplet}[], String[], both[1].symops,
    )
    c = first(decompose_band_representation(mixed))
    orbitals = suggest_projections(c, setting_km)
    @test count(o -> o isa Spinor, orbitals) == 2 && count(o -> o isa Rel, orbitals) == 2
    @test isempty(irreps_mismatch(induced_irreps(orbitals, setting_km), mixed))
    # orbital preferences apply to the spinful terms too
    @test_throws ArgumentError suggest_projections(c, setting_km; orbitals = Dict("1a" => [0, 1]))
end

@testitem "spinful band representations: Kane-Mele (subgroup constraints)" begin
    using Wannier.AnalyticModels
    using Wannier, Crystalline, Spglib, LinearAlgebra
    function decompositions(λ_v, target, group)
        kane_mele = KaneMele(; sublattice_potential = λ_v)
        sm = SymmetricModel(kane_mele, 6; target, group)
        # the constraint group, not the crystal's, fixes the setting
        setting = standard_setting(sm.crystal; symops = symmetry_operations(sm))
        irreps = bloch_irreps(sm, setting)
        # a 2D model: the kz = π maximal kpoints are not on the N×N×1 mesh
        combinations = @test_logs (:warn,) decompose_band_representation(irreps; allow_missing_kpoints = true)
        return setting.spacegroup_number, [string(c) for c in combinations]
    end
    # C3v × Θ: trivial phase, a Kramers pair on the B sublattice
    @test decompositions(0.5, :B, :p3m1) == (156, ["(1b|E₁ˢ) [2 bands]"])
    # Z2 phase: not on either sublattice (rejected there at K), but the irreps
    # are those of a pair at the empty hexagon center
    @test decompositions(0.1, :B, :p3m1) == (156, ["(1c|E₁ˢ) [2 bands]"])
    # Θ only: a Kramers pair at 1a of P1 in both phases (eigenvalue-invisible)
    @test decompositions(0.5, :B, :p1) == (1, ["(1a|AˢAˢ) [2 bands]"])
    @test decompositions(0.1, :B, :p1) == (1, ["(1a|AˢAˢ) [2 bands]"])
    # C6v × Θ, λ_v = 0: the s-like hexagon-center pair is rejected at Γ, but
    # the irreps are those of the third Kramers pair at the center, which
    # first appears in the d ⊗ ½ shell: the m_j = ±5/2 corep of the sixfold
    # axis, χ(C₆) = 2 cos(5π/6) = −√3 (±1/2 has +√3, ±3/2 has 0)
    @test decompositions(0.0, :center, :p6mm) == (183, ["(1a|E₂ˢ) [2 bands]"])
    sm = SymmetricModel(KaneMele(; sublattice_potential = 0.0), 6; target = :center, group = :p6mm)
    setting = standard_setting(sm.crystal; symops = symmetry_operations(sm))
    s = site_irreps(setting, "1a"; spinful = true)
    @test s.spinful && s.labels == ["E₁ˢ", "E₃ˢ", "E₂ˢ"]
    @test s.dimensions == [2, 2, 2] && s.lowest_l == [0, 1, 2]
    @test sprint(show, s) == "SiteIrreps(1a (6mm), double-valued: E₁ˢ, E₃ˢ, E₂ˢ)"
    @test occursin("lowest l = 2 (d ⊗ ½)", sprint(show, MIME"text/plain"(), s))
    @test !site_irreps(setting, "1a").spinful
    # the bands carry 2c, the s-like target 2a, and they differ at Γ only
    bands = bloch_irreps(sm, setting)
    present(r) = [r.irreps[findfirst(==(k), r.klabels)] for k in bands.klabels]
    induced = induced_irreps(s, setting)
    @test all(r.spinful && r.dimension == 2 for r in induced)
    @test present(induced[3]) == bands.irreps
    @test present(induced[1]) == present(induced_irreps(sm, setting))
    @test present(induced[1])[1] != bands.irreps[1] && present(induced[1])[2:3] == bands.irreps[2:3]
    # the m_j of each pair from its character under C₆ (SU(2) trace √3)
    Ext = Base.get_extension(Wannier, :WannierCrystallineExt)
    ops = Ext._operations(Ext._setting_symops(setting), setting.lattice)
    reps = Ext._site_representations(ops, "1a", [0.0, 0.0, 0.0], true, true)
    _, _, stabilizer = Ext._orbit(ops, [0.0, 0.0, 0.0])
    C6 = findfirst(i -> isapprox(tr(ops[i].S), sqrt(3); atol = 1.0e-8), stabilizer)
    @test real.([e.site_character[C6] for e in reps]) ≈ 2 .* cos.([π / 6, π / 2, 5π / 6])
end

@testitem "decompose_site_orbitals: cubic perovskite (SrVO₃-like)" begin
    using Wannier, WannierIO, Crystalline, Spglib, LinearAlgebra
    positions = [[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]]
    setting = standard_setting(3.84 * Matrix(I, 3, 3), positions, ["V", "Sr", "O", "O", "O"])
    @test setting.spacegroup_number == 221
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

    # fractional coordinates in the user's cell select the position they lie on
    x = setting.atom_positions[3]
    @test content(decompose_site_orbitals(setting, x, 2)) == content(o)
    @test decompose_site_orbitals(setting, x, 2).center == x
    @test decompose_site_orbitals(setting, [0.5, 0.5, 0.5] - x, 2).wyckoff == wyckoff_position(setting, [0.5, 0.5, 0.5] - x)

    @test_throws ArgumentError decompose_site_orbitals(setting, 6, 2)
    @test_throws ArgumentError decompose_site_orbitals(setting, "9z", 2)
    @test_throws ArgumentError decompose_site_orbitals(setting, 1, 4)
    @test_throws ArgumentError decompose_site_orbitals(setting, [0.0, 0.0], 2)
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

@testitem "site_irreps: diamond Si and the cubic perovskite" setup = [BandRepresentationSi] begin
    using LinearAlgebra
    content(s) = Dict(zip(s.labels, zip(s.dimensions, s.lowest_l)))
    s = site_irreps(setting, "8a")
    @test s isa SiteIrreps
    @test (s.spacegroup_number, s.wyckoff, s.site_symmetry) == (227, "8a", "-43m")
    # A₂ of -43m is a site irrep that no s, p, d or f orbital spans
    @test content(s) == Dict(
        "A₁" => (1, 0), "A₂" => (1, 6), "E" => (2, 2), "T₂" => (3, 1), "T₁" => (3, 3)
    )
    @test site_irreps(setting, 1).center == setting.atom_positions[1]
    # double-valued coreps of -43m × Θ: E₁ˢ from s ⊗ ½, E₂ˢ and Fˢ both from
    # p ⊗ ½ (T₂ ⊗ E₁ˢ = E₂ˢ + Fˢ); d ⊗ ½ adds none. Two sites per primitive cell
    d = site_irreps(setting, "8a"; spinful = true)
    @test d.spinful && d.labels == ["E₁ˢ", "E₂ˢ", "Fˢ"]
    @test d.dimensions == [2, 2, 4] && d.lowest_l == [0, 1, 1]
    @test [r.dimension for r in induced_irreps(d, setting)] == [4, 4, 8]
    # -3m × Θ at 16c: E₁gˢ (s), E₁ᵤˢ and the pair Eᵤˢ (p), the pair Egˢ (d)
    c = site_irreps(setting, "16c"; spinful = true)
    @test c.labels == ["E₁gˢ", "E₁ᵤˢ", "Eᵤˢ", "Egˢ"] && c.lowest_l == [0, 1, 1, 2]
    # a fractional point: an atom, a bond center on 16c, and a general point
    @test site_irreps(setting, setting.atom_positions[1]).wyckoff == "8a"
    bond = (setting.atom_positions[1] + setting.atom_positions[2]) / 2
    c = site_irreps(setting, bond)
    @test (c.wyckoff, c.center) == ("16c", bond) && c.labels == site_irreps(setting, "16c").labels
    g = site_irreps(setting, [0.11, 0.23, 0.37])
    @test (g.wyckoff, g.site_symmetry, g.labels) == ("192i", "1", ["A"])
    @test induced_irreps([bond => "A1g"], setting).irreps == induced_irreps(["16c" => "A1g"], setting).irreps
    @test sprint(show, s) == "SiteIrreps(8a (-43m): $(join(s.labels, ", ")))"
    shown = sprint(show, MIME"text/plain"(), s)
    @test occursin("lowest l = 6\n", shown) && occursin("lowest l = 2 (d)", shown)

    # the lowest l agrees with the crystal-field splitting of the l ≤ 3 shells
    for site in ("8a", "16c", "32e", "48f", "96g")
        t = site_irreps(setting, site)
        for (label, l) in zip(t.labels, t.lowest_l)
            shells = [any(u -> u.site_irrep == label, decompose_site_orbitals(setting, site, k).terms) for k in 0:3]
            @test findfirst(shells) == (l <= 3 ? l + 1 : nothing)
        end
    end
    @test_throws ArgumentError site_irreps(setting, 3)
    @test_throws ArgumentError site_irreps(setting, "9z")

    # m-3m, whose highest lowest l is A₁ᵤ at l = 9
    positions = [[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]]
    perovskite = standard_setting(3.84 * Matrix(I, 3, 3), positions, ["V", "Sr", "O", "O", "O"])
    oh = content(site_irreps(perovskite, 1))
    @test [oh[k][2] for k in ("A₁g", "T₁ᵤ", "Eg", "T₂g", "A₂ᵤ", "T₂ᵤ", "T₁g", "Eᵤ", "A₂g", "A₁ᵤ")] ==
        [0, 1, 2, 2, 3, 3, 4, 5, 6, 9]
end

@testitem "induced_irreps: from site irreps and combinations" setup = [BandRepresentationSi] begin
    Γ(r) = Dict(r.irreps[findfirst(==("Γ"), r.klabels)])
    # every site irrep of 8a, A₂ included, which no s, p, d or f orbital carries
    table = induced_irreps(site_irreps(setting, "8a"), setting)
    @test [r.dimension for r in table] == [2, 2, 4, 6, 6]
    @test Γ.(table) == [
        Dict("Γ₁⁺" => 1, "Γ₂⁻" => 1), Dict("Γ₂⁺" => 1, "Γ₁⁻" => 1), Dict("Γ₃⁺" => 1, "Γ₃⁻" => 1),
        Dict("Γ₅⁺" => 1, "Γ₄⁻" => 1), Dict("Γ₄⁺" => 1, "Γ₅⁻" => 1),
    ]
    @test all(r -> !r.spinful && r.time_reversal && isempty(r.kpoint_indices), table)

    # ASCII and printed labels, atom indices and Wyckoff labels; a repeated pair adds
    a2 = induced_irreps(["8a" => "A2"], setting)
    @test a2.irreps == induced_irreps([1 => "A₂"], setting).irreps
    two = induced_irreps(["8a" => "A1", "8a" => "A2"], setting)
    @test two.dimension == 4 && Γ(two) == merge(+, Γ(table[1]), Γ(table[2]))
    @test induced_irreps(["8a" => "E"], setting).irreps == table[3].irreps

    # the same content as the trial orbitals, at their kpoints
    s16c = induced_irreps(target_projections("16c"), setting)
    @test isempty(irreps_mismatch(s16c, induced_irreps(["16c" => "A1g"], setting)))
    @test induced_irreps(["16c" => "A1g"], setting).kpoints ≈ s16c.kpoints
    @test !isempty(irreps_mismatch(s16c, induced_irreps(["16d" => "A1g"], setting)))
    # a non-maximal position
    @test induced_irreps(["32e" => "E"], setting).dimension == 16

    @test_throws ArgumentError induced_irreps(["8a" => "B1"], setting)
    @test_throws ArgumentError induced_irreps(["9z" => "A1"], setting)
    @test_throws ArgumentError induced_irreps(Pair{String, String}[], setting)
    @test_throws ArgumentError induced_irreps(["8a" => 1], setting)

    # the inverse of decompose_band_representation, at the kpoints a mesh misses:
    # the 5³ mesh has only Γ, where 16c and 16d agree; they differ at L
    coarse_isym = read_isym(joinpath(root, "k5", "16c", "Si2.isym"))
    coarse_eigenvalues = read_eig(joinpath(root, "k5", "Si2.ieig"))
    Wannier.clean_littlegroup_reps!(coarse_isym.littlegroup_reps, coarse_eigenvalues)
    coarse = bloch_irreps(BlochSymmetry(coarse_isym), coarse_eigenvalues, setting; bands = 1:4)
    @test coarse.missing_klabels == ["X", "L", "W"]
    candidates = @test_logs (:warn,) decompose_band_representation(coarse; allow_missing_kpoints = true)
    @test Set(only(c.terms).wyckoff for c in candidates) == Set(["16c", "16d"])
    bands = bloch_irreps(BlochSymmetry(isym), eigenvalues, setting; bands = 1:4)
    for c in candidates
        induced = induced_irreps(c, setting)
        @test isempty(irreps_mismatch(induced, coarse))
        @test [m.klabel for m in irreps_mismatch(induced, bands)] == (only(c.terms).wyckoff == "16c" ? [] : ["L"])
    end
    @test induced_irreps(only(decompose_band_representation(bands)), setting).irreps ==
        induced_irreps(["16c" => "A1g"], setting).irreps
end

@testitem "projection_options: Ge4Ru4 valence bands 1:24" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    prefix = dataset"Ge4Ru4/Ge4Ru4"
    win = read_win(prefix * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    isym = read_isym(prefix * ".isym")
    eigenvalues = read_eig(prefix * ".ieig")
    bands = bloch_irreps(BlochSymmetry(isym), eigenvalues, setting; bands = 1:24)
    c = only(decompose_band_representation(bands))
    @test sprint(show, c) == "2×(4a|A) + 2×(4a|E) [24 bands]"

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
    kneighbors = Wannier.KpointNeighbors(nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G)
    Wannier.clean_littlegroup_reps!(isym.littlegroup_reps, eigenvalues)
    bands24 = BlochSymmetry(
        isym.symops, [WannierIO.LittleGroupRep(r.ik_ibz, r.ig, r.d[1:24, 1:24]) for r in isym.littlegroup_reps],
        isym.kpoints_ibz; isym.spinors,
    )
    @test isfeasible(wannier_feasibility(kneighbors, bands24, first(preferred), win["unit_cell_cart"]))
end

@testitem "projection_options: orbital preferences that cannot work" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    prefix = dataset"Ge4Ru4/Ge4Ru4"
    win = read_win(prefix * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    bands = bloch_irreps(BlochSymmetry(read_isym(prefix * ".isym")), read_eig(prefix * ".ieig"), setting; bands = 1:24)
    c = only(decompose_band_representation(bands))
    message(orbitals) =
    try
        suggest_projections(c, setting; orbitals)
        ""
    catch err
        err isa ArgumentError ? sprint(showerror, err) : rethrow()
    end
    # s orbitals carry no E
    m = message(Dict("Ru" => [0], "Ge" => [0]))
    @test occursin("site irrep E ", m) && occursin("cannot be expressed 2 times", m) && occursin("Ru: l ∈ [0]", m)
    # one orbit left for two A copies with a single A option each
    @test occursin("site irrep A ", message(Dict("Ru" => [2], "Ge" => Int[])))
    @test_throws ArgumentError projection_options(c, setting; orbitals = Dict("Ge" => [0, 1]), max_options = 0)
    @test occursin("neither an atom species", message(Dict("Si" => [0])))
    @test occursin("key its orbitals by species", message(Dict("4a" => [0])))
    @test occursin("0:3", message(Dict("Ru" => [4])))
end
