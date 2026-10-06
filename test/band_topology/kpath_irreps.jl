@testmodule KPathIrrepsSi begin
    # Diamond Si valence bands (dataset Si2_wyckoff, 8^3 mesh, 16c target) with
    # the shipped SAWF gauge: the symmetry-closed tight-binding model labeled
    # along Γ–X–W–L–Γ–K, compared with the irreps of the DFT .isym.
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    export root, sm, U_fbz, U_ibz, tb, setting, dft, corners, kpath

    root = dataset"Si2_wyckoff"
    sm = read_w90_ibz(joinpath(root, "k8", "16c", "Si2"))
    U_ibz = WannierIO.read_u_mat(joinpath(root, "gauges", "k8_16c_u_ibz.mat")).U
    U_fbz = reconstruct_gauges(U_ibz, sm.constraint)
    tb = TightBindingModel(sm, U_ibz; centers = :target)
    win = read_win(joinpath(root, "k8", "16c", "Si2.win"))
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    dft = bloch_irreps(sm, setting)
    # BCS corners (conventional reciprocal basis) in the user's basis, k_user = Pᵀ k_std
    corners = [transpose(setting.transformation) * k for k in ([0, 0, 0], [0, 1, 0], [0.5, 1, 0], [0.5, 0.5, 0.5], [0, 0, 0], [0.75, 0.75, 0])]
    kpath = KPath(
        reciprocal_lattice(real_lattice(sm)),
        [Subpath(corners, ["Γ", "X", "W", "L", "Γ", "K"]; divisions = 12)],
    )
end

@testitem "kpath_irreps: Si SAWF model reproduces the DFT irreps at the maximal kpoints" setup = [KPathIrrepsSi] begin
    r = kpath_irreps(tb, setting, kpath)
    @test r isa KPathIrreps
    @test r.time_reversal && r.bands == 1:4
    @test length(r.kpoints) == Wannier.n_kpoints(kpath)
    @test maximum(r.residuals) < 1.0e-10          # closed under the group
    tick_iks = Wannier.ticks(kpath).indices
    @test r.klabels[tick_iks] == ["Γ", "X", "W", "L", "Γ", "Σ"]   # K lies on Σ
    @test r.n_free_parameters[tick_iks] == [0, 0, 0, 0, 0, 1]
    for (label, dft_multiplets) in zip(dft.klabels, dft.multiplets)
        ik = tick_iks[findfirst(==(label), r.klabels[tick_iks])]
        # same multiplets, labels and energies as the DFT bands on the mesh
        @test [(m.bands, m.irreps) for m in r.multiplets[ik]] == [(m.bands, m.irreps) for m in dft_multiplets]
        @test all(isapprox(m.energy, n.energy; atol = 1.0e-6) for (m, n) in zip(r.multiplets[ik], dft_multiplets))
    end
    L = tick_iks[4]
    @test [m.irreps for m in r.multiplets[L]] == [["L₂⁻" => 1], ["L₁⁺" => 1], ["L₃⁻" => 1]]

    # lines: Δ (Γ–X), V (X–W), Q (W–L), Λ (L–Γ), Σ (Γ–K)
    line(i, j) = (tick_iks[i] + 1):(tick_iks[j] - 1)
    @test all(==("Δ"), r.klabels[line(1, 2)]) && all(==("Λ"), r.klabels[line(4, 5)])
    @test all(==("V"), r.klabels[line(2, 3)]) && all(==("Q"), r.klabels[line(3, 4)])
    @test all(==("Σ"), r.klabels[line(5, 6)])
    labels(ik) = [Wannier._irrep_string(m.irreps) for m in r.multiplets[ik]]
    @test all(ik -> labels(ik) == ["Δ₁", "Δ₃", "Δ₅"], line(1, 2))
    @test all(ik -> labels(ik) == ["Λ₁", "Λ₁", "Λ₃"], line(4, 5))
    @test all(ik -> labels(ik) == ["V₁", "V₁"], line(2, 3))
    # compatibility: Γ₁⁺ → Δ₁, Γ₅⁺ → Δ₃+Δ₅ → X₁+X₃; L₂⁻, L₁⁺ → Λ₁, L₃⁻ → Λ₃ → Γ
    @test isempty(r.violations)

    shown = sprint(show, MIME"text/plain"(), r)
    @test r.irrep_dimensions["Δ₅"] == 2
    @test occursin("Γ₁⁺(1) Γ₅⁺(3)", shown) && occursin("Δ₁(1) Δ₃(1) Δ₅(2)", shown) && occursin("compatibility relations: satisfied", shown)
    @test occursin("0 compatibility violations", sprint(show, r))

    # a vector of kpoints, and a band window: the Γ₅⁺ triplet is labeled in full
    v = kpath_irreps(tb, setting, corners[1:4]; bands = 2:2)
    @test v.klabels == ["Γ", "X", "W", "L"]
    @test [m.bands for m in v.multiplets[1]] == [2:4]
    @test [m.bands for m in v.multiplets[4]] == [2:2]
end

@testitem "compatibility_relations: Si labels along the path, bcc against Crystalline" setup = [KPathIrrepsSi] begin
    using LinearAlgebra
    rel = compatibility_relations(setting, "Γ", "Δ")
    @test rel isa CompatibilityRelations
    @test (rel.spacegroup_number, rel.from, rel.to, rel.time_reversal) == (227, "Γ", "Δ", true)
    sub(r, label) = r.subduced[findfirst(==(label), r.irreps)]
    @test sub(rel, "Γ₅⁺") == ["Δ₃" => 1, "Δ₅" => 1] && sub(rel, "Γ₁⁺") == ["Δ₁" => 1]
    # non-symmorphic X: the Δ irreps carry k-dependent phases
    @test sub(compatibility_relations(setting, "X", "Δ"), "X₃") == ["Δ₅" => 1]
    @test compatibility_relations(setting, "GM", "DT").subduced == rel.subduced
    shown = sprint(show, MIME"text/plain"(), rel)
    @test occursin("Γ₅⁺ → Δ₃ + Δ₅", shown) && occursin("3 → 1 + 2", shown)
    @test occursin("Γ₅⁺ → 3Ω₁", sprint(show, MIME"text/plain"(), compatibility_relations(setting, "Γ", "Ω")))
    @test occursin("3 → 3×1", sprint(show, MIME"text/plain"(), compatibility_relations(setting, "Γ", "Ω")))
    # from a line onto the general position
    @test all(==(1), length.(compatibility_relations(setting, "Δ", "Ω").subduced))

    # without `to`, every locus one free parameter up; without `from`, from every special point
    lines = compatibility_relations(setting, "Γ")
    @test [r.to for r in lines] == ["Δ", "Λ", "Σ"]
    @test only(r for r in lines if r.to == "Δ").subduced == rel.subduced
    @test [r.to for r in compatibility_relations(setting, "Δ")] == ["A", "C"]
    table = compatibility_relations(setting)
    @test table isa Vector{CompatibilityRelations}
    @test Set(r.from for r in table) == Set(["Γ", "X", "W", "L"])
    @test Set((r.from, r.to) for r in table) == Set(
        [("Γ", "Δ"), ("Γ", "Λ"), ("Γ", "Σ"), ("X", "Δ"), ("X", "V"), ("X", "Σ"), ("W", "V"), ("W", "Q"), ("L", "Λ"), ("L", "Q")]
    )
    @test all(r -> r.subduced == compatibility_relations(setting, r.from, r.to).subduced, table)

    # every special point of the path against its neighbors on the lines
    r = kpath_irreps(tb, setting, kpath)
    function content(ms)
        c = Dict{String, Int}()
        for m in ms, (l, k) in m.irreps
            c[l] = get(c, l, 0) + k
        end
        return c
    end
    neighbors = [
        (t, nb) for t in Wannier.ticks(kpath).indices for nb in (t - 1, t + 1)
            if checkbounds(Bool, r.kpoints, nb) && r.n_free_parameters[nb] > r.n_free_parameters[t]
    ]
    @test length(neighbors) == 9   # Γ–X–W–L–Γ: K lies on Σ
    for (t, nb) in neighbors
        rel = compatibility_relations(setting, r.klabels[t], r.klabels[nb])
        expected = Dict{String, Int}()
        for (l, k) in content(r.multiplets[t]), (l2, k2) in sub(rel, l)
            expected[l2] = get(expected, l2, 0) + k * k2
        end
        @test expected == content(r.multiplets[nb])
    end

    @test_throws ArgumentError compatibility_relations(setting, "Γ", "Q9")
    # Λ (Γ–L) does not pass through X
    err = try
        compatibility_relations(setting, "X", "Λ")
    catch e
        e
    end
    @test err isa ArgumentError && occursin("the loci through X are", err.msg)

    # bcc Im-3m is symmorphic: at Γ the subduction needs no phases
    using Crystalline
    bcc = standard_setting(3.51 / 2 * [-1 1 1; 1 -1 1; 1 1 -1], [[0.0, 0, 0]], ["Li"])
    Γs, Σs = realify(lgirreps(229, Val(3))["Γ"]), realify(lgirreps(229, Val(3))["Σ"])
    bccΓΣ = compatibility_relations(bcc, "Gamma", "SM")
    @test bccΓΣ.irreps == Crystalline.label.(Γs) && bccΓΣ.irreps_to == Crystalline.label.(Σs)
    @test [[get(Dict(c), l, 0) for l in bccΓΣ.irreps_to] for c in bccΓΣ.subduced] ==
        [[subduction_count(Γi, Σj) for Σj in Σs] for Γi in Γs]
    @test_throws ArgumentError compatibility_relations(bcc, "H", "Σ")
end

@testitem "kpath_irreps: models without a closed symmetry" setup = [KPathIrrepsSi] begin
    using LinearAlgebra, Random
    ws = sm.constraint.wannier_symmetry
    plain = TightBindingModel(Wannier.Model(sm), U_fbz)
    @test isnothing(plain.symmetry)
    @test_throws ArgumentError kpath_irreps(plain, setting, kpath)
    # the SAWF gauge without R-space closure: still symmetric to rounding
    r = kpath_irreps(plain, setting, kpath; symmetry = ws)
    @test maximum(r.residuals) < 1.0e-6 && isempty(r.violations)
    @test all(ms -> all(m -> !isempty(m.irreps), ms), r.multiplets)

    # a gauge rotated away from covariance: approximate characters are not rounded
    Random.seed!(1)
    U_bad = similar(U_fbz)
    for k in axes(U_fbz, 3)
        X = randn(ComplexF64, 4, 4)
        U_bad[:, :, k] = U_fbz[:, :, k] * exp(0.3im * Hermitian(X + X'))
    end
    bad = TightBindingModel(Wannier.Model(sm), U_bad)
    r = @test_logs (:warn, r"left unlabeled") (:warn, r"not closed") kpath_irreps(bad, setting, kpath; symmetry = ws)
    @test maximum(r.residuals) > 1.0e-3
    @test any(ms -> any(m -> isempty(m.irreps), ms), r.multiplets)
    @test occursin("?", sprint(show, MIME"text/plain"(), r))

    # the setting must describe the model's group: Fm-3m has the operations of
    # Fd-3m without the d-glide translations
    other = StandardSetting(
        225, "Fm-3m", setting.transformation, setting.origin_shift, setting.lattice,
        setting.atom_positions, setting.atom_labels, setting.atom_wyckoff, setting.symprec,
    )
    @test_throws ArgumentError kpath_irreps(tb, other, kpath)
end

@testitem "kpath_irreps: Ge4Ru4 (P2₁3) frozen bands and compatibility violations" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    prefix = dataset"Ge4Ru4/Ge4Ru4"
    win = read_win(prefix * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    sm = read_w90_ibz(prefix)
    U_ibz = WannierIO.read_u_mat(joinpath(dataset"Ge4Ru4/gauges", "sawf_schur_converged_u_ibz.mat")).U
    tb = TightBindingModel(sm, U_ibz; centers = :target)
    @test Wannier.n_wannier(tb) == 40 && Wannier.n_bands(sm) == 80
    # 40 Wannier functions from 80 bands: only the frozen bands (1:27 or 1:28)
    # are those of DFT; bands 1:24 end on a gap at every maximal kpoint
    @test all(k -> all(sm.frozen_states[1:27, k]), axes(sm.frozen_states, 2))
    dft = bloch_irreps(sm, setting; bands = 1:24)
    @test dft.klabels == ["Γ", "X", "R", "M"]
    r = kpath_irreps(tb, setting, dft.kpoints; bands = 1:24)
    @test r.klabels == dft.klabels
    @test maximum(r.residuals) < 1.0e-10
    for (ms, dft_ms) in zip(r.multiplets, dft.multiplets)
        @test [(m.bands, m.irreps) for m in ms] == [(m.bands, m.irreps) for m in dft_ms]
        @test all(isapprox(m.energy, n.energy; atol = 1.0e-6) for (m, n) in zip(ms, dft_ms))
    end

    # Γ–X–M–R–Γ on a coarse path: close multiplets (Γ₁ 14.93 eV, Γ₄ 15.03 eV)
    # cross within one step, which the window-by-window check reports ...
    user(k) = transpose(setting.transformation) * k
    corners = user.([[0, 0, 0], [0, 0.5, 0], [0.5, 0.5, 0], [0.5, 0.5, 0.5], [0, 0, 0]])
    kpath = KPath(reciprocal_lattice(real_lattice(sm)), [Subpath(corners, ["Γ", "X", "M", "R", "Γ"]; divisions = 8)])
    coarse = kpath_irreps(tb, setting, kpath)
    @test coarse.klabels[Wannier.ticks(kpath).indices] == ["Γ", "X", "M", "R", "Γ"]
    @test Set(coarse.klabels) == Set(["Γ", "Δ", "X", "Z", "M", "T", "R", "Λ"])
    @test !isempty(coarse.violations)
    v = first(coarse.violations)
    @test v isa CompatibilityViolation && v.kpoint_indices == (1, 2)
    @test Dict(v.expected) != Dict(v.found)
    @test sum(last, v.expected) == sum(last, v.found) == length(v.bands)
    @test occursin("compatibility violations", sprint(show, MIME"text/plain"(), coarse))
    # ... and a neighbor 10⁻³ away resolves: no violation at any special point
    step(k, d) = [k, k + 1.0e-3 * d]
    near = kpath_irreps(tb, setting, step(corners[1], user([0, 1, 0])))
    @test near.klabels == ["Γ", "Δ"] && isempty(near.violations)
    near = kpath_irreps(tb, setting, step(corners[4], user([-1, -1, -1])))
    @test near.klabels == ["R", "Λ"] && isempty(near.violations)
    # neighbors across a KPath discontinuity are not compared
    pair = [corners[1], coarse.kpoints[2]]
    @test !isempty(kpath_irreps(tb, setting, pair).violations)
    split = KPath(kpath.recip_lattice, [Subpath(pair[1:1], ["Γ"]), Subpath(pair[2:2], [""])])
    @test isempty(kpath_irreps(tb, setting, split).violations)
end

@testitem "kpoint_label, kpoint_locus: maximal kpoints, lines and the general position" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    win = read_win(joinpath(dataset"Si2_wyckoff", "k8", "16c", "Si2.win"))
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    # BCS kpoints (conventional reciprocal basis) in the user's basis, k_user = Pᵀ k_std
    user(k_std) = transpose(setting.transformation) * k_std
    for (k_std, label) in (
            ([0, 0, 0], "Γ"), ([0, 1, 0], "X"), ([0.5, 1, 0], "W"), ([0.5, 0.5, 0.5], "L"),
            ([0, 0.3, 0], "Δ"), ([0.2, 0.2, 0.2], "Λ"), ([0.3, 0.3, 0], "Σ"),
            ([0.75, 0.75, 0], "Σ"), ([0.1123, 0.2711, 0.3917], "Ω"),
        )
        @test kpoint_label(setting, user(k_std)) == label
    end
    # a reciprocal lattice vector and a star member do not change the label
    @test kpoint_label(setting, user([0, 1, 0]) + [1, -2, 0]) == "X"
    @test kpoint_label(setting, user([1, 0, 0])) == "X"
    @test kpoint_label(setting, user([0, 0, 0.3])) == "Δ"

    # free parameters: K and U are the end point α = 3/4 of Σ = (α, α, 0)
    locus(k_std) = kpoint_locus(setting, user(k_std))
    for (k_std, label, αβγ) in (
            ([0.75, 0.75, 0], "Σ", [0.75]), ([1, 0.25, 0.25], "Σ", [0.75]), ([0, 0, 0], "Γ", Float64[]),
            ([0.3, 0.3, 0], "Σ", [0.3]), ([-0.3, -0.3, 0], "Σ", [0.3]), ([0, 0.3, 0], "Δ", [0.3]),
            ([0, 0.7, 0], "Δ", [0.7]), ([0.2, 0.2, 0.2], "Λ", [0.2]),
        )
        l = locus(k_std)
        @test l isa KpointLocus && l.label == label && l.free_parameters ≈ αβγ
    end
    # the same parameters for every member of the star, up to reciprocal lattice vectors
    sg = Crystalline.spacegroup(227, Val(3))
    for k_std in ([0.3, 0.3, 0], [0.75, 0.75, 0], [0.1123, 0.2711, 0.3917])
        ref = locus(k_std)
        for g in sg, G in ([0, 0, 0], [1, 1, 1], [-2, 0, 0])
            l = locus(transpose(inv(rotation(g))) * k_std + G)
            @test l.label == ref.label && l.free_parameters ≈ ref.free_parameters
        end
    end
    @test length(locus([0.1123, 0.2711, 0.3917]).free_parameters) == 3
    @test string(locus([0.75, 0.75, 0])) == "Σ(0.75)"
    @test string(locus([0, 0, 0])) == "Γ"
    @test string(KpointLocus("C", [1 / 3, 0.5])) == "C(0.3333,0.5)"
end

@testitem "kpoint_label: k and -k apart without time reversal (P3)" begin
    using Wannier, Crystalline, Spglib
    A = [1.0 -0.5 0; 0 sqrt(3) / 2 0; 0 0 1.6]
    # the orbits of two generic points under the threefold axis, told apart
    # by their labels so that no mirror maps one layer onto the other
    orbit(x, y, z) = [[x, y, z], [-y, x - y, z], [y - x, -x, z]]
    positions = vcat(orbit(0.1123, 0.2711, 0.3917), orbit(0.3301, 0.0537, 0.7213))
    setting = standard_setting(A, positions, [fill("X", 3); fill("Y", 3)])
    @test setting.spacegroup_number == 143
    labels = [kpoint_label(setting, transpose(setting.transformation) * k) for k in ([1, 1, 0] / 3, -[1, 1, 0] / 3)]
    @test sort(labels) == ["K", "KA"]
end
