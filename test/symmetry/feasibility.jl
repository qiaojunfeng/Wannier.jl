@testitem "wannier_feasibility" begin
    using WannierIO
    using Wannier.Datasets

    nnkp = read_nnkp(dataset"Si2_hse/outputs/Si2.nnkp")
    kneighbors = Wannier.KpointNeighbors(
        nnkp.recip_lattice, nnkp.kpoints, nnkp.kpb_k, nnkp.kpb_G
    )
    isym = read_isym(dataset"Si2_hse/Si2.isym")
    eig_ibz = read_eig(dataset"Si2_hse/Si2.ieig")
    Wannier.clean_littlegroup_reps!(isym.littlegroup_reps, eig_ibz)
    centers = [p.center for p in nnkp.projections]
    sc = Wannier.SymmetryConstraint(kneighbors, BlochSymmetry(isym), WannierSymmetry(isym, centers))
    frozen = falses(Wannier.n_bands(sc), Wannier.n_kpoints(sc))

    report = Wannier.wannier_feasibility(sc, frozen)
    @test report isa Wannier.WannierFeasibility
    @test length(report) == Wannier.n_kpoints(sc)
    @test Wannier.isfeasible(report)
    @test all(Wannier.isfeasible(report, iki) for iki in 1:Wannier.n_kpoints(sc))
    @test isempty(Wannier.infeasible_kpoints(report))
    @test report[1] == first(report)
    @test isnothing(report.kpoints_ibz)
    shown = sprint(show, MIME"text/plain"(), report)
    @test occursin("feasible everywhere", shown)
    @test !occursin("✗", join(split(shown, "\n")[3:end]))   # legend line aside
    @test count("\n", shown) == Wannier.n_kpoints(sc) + 1
    # the target s+p set embeds into the 16-band window at every kpoint
    @test all(c.feasible for rows in report for c in rows)
    # target dimension is recovered from the classes present in the target
    @test all(sum(c.dim * c.mw for c in rows) == Wannier.n_wannier(sc) for rows in report)
    # band-space dimension counts every covariant band, including irreps
    # absent from the target (listed with mw = 0)
    @test all(
        sum(c.dim * c.mb for c in rows) == count(sc.projector.covariant_bands[iki])
            for (iki, rows) in enumerate(report)
    )
    # consistent with the Schur blocks actually built
    sb = Wannier.schur_basis(sc, frozen)
    for (iki, rows) in enumerate(report)
        present = filter(c -> c.mw > 0, rows)
        @test sort([(b.dim, b.mf, b.mo, b.mb) for b in sb.blocks[iki]]) ==
            sort([(c.dim, c.mf, c.mw, c.mb) for c in present])
    end

    # an infeasible target: keep only the first Wannier column's worth of
    # centers by pretending the frozen subspace is the whole band space, so
    # m_f > m_w for irreps with more band than target copies
    all_frozen = trues(Wannier.n_bands(sc), Wannier.n_kpoints(sc))
    report_frozen = Wannier.wannier_feasibility(sc, all_frozen; kpoints_ibz = isym.kpoints_ibz)
    @test !all(c.feasible for rows in report_frozen for c in rows)
    @test !Wannier.isfeasible(report_frozen)
    bad = Wannier.infeasible_kpoints(report_frozen)
    @test !isempty(bad) && all(!Wannier.isfeasible(report_frozen, iki) for iki in bad)
    shown = sprint(show, MIME"text/plain"(), report_frozen)
    @test occursin("infeasible at $(length(bad)) kpoint(s)", shown)
    @test occursin("✗", shown)
    @test occursin("(", split(shown, "\n")[3])   # kpoint coordinates printed
    @test_throws ErrorException Wannier.schur_basis(sc, all_frozen)
end

@testitem "wannier_feasibility: BCS labels with a standard setting" begin
    using Wannier, Wannier.Datasets, WannierIO, Crystalline, Spglib
    # at every maximal kpoint the labeled band and Wannier multiplicities are
    # the irreps of bloch_irreps and induced_irreps, coreps included
    function check_maximal(report, sm, setting)
        bloch, induced = bloch_irreps(sm, setting), induced_irreps(sm, setting)
        for (k, iki, irreps) in zip(bloch.klabels, bloch.kpoint_indices, bloch.irreps)
            rows = report[iki]
            @test report.klabels[iki] == k
            @test Dict(c.irrep => c.mb for c in rows if c.mb > 0) == Dict(irreps)
            @test Dict(c.irrep => c.mw for c in rows if c.mw > 0) == Dict(induced.irreps[findfirst(==(k), induced.klabels)])
        end
        return nothing
    end
    # merging unitary irreps into coreps keeps the dimension of every space
    space_dims(rows) = [sum(c.dim * getfield(c, m) for c in rows) for m in (:mf, :mw, :mb)]
    same_dims(report, plain) = all(space_dims(report[i]) == space_dims(plain[i]) for i in eachindex(plain.entries))

    # Si (Fd-3m): every kpoint labeled, verdicts as without a setting
    root = dataset"Si2_wyckoff"
    win = read_win(joinpath(root, "k8", "16c", "Si2.win"))
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    for target in ("16c", "8a", "16d")
        sm = read_w90_ibz(joinpath(root, "k8", target, "Si2"))
        report = wannier_feasibility(sm; setting)
        plain = wannier_feasibility(sm)
        @test isfeasible(report) == isfeasible(plain) && infeasible_kpoints(report) == infeasible_kpoints(plain)
        @test same_dims(report, plain)
        @test report.klabels == [string(kpoint_locus(setting, k)) for k in kpoints(sm)]
        @test all(!isempty(c.irrep) for rows in report for c in rows)
        check_maximal(report, sm, setting)
        if target == "16d"
            # rejected at L: the target's L₃⁺ has no copy in the bands (L₃⁻)
            iL = findfirst(==("L"), report.klabels)
            @test any(c -> !c.feasible && c.irrep == "L₃⁺" && (c.mw, c.mb) == (1, 0), report[iL])
        end
    end
    @test isnothing(wannier_feasibility(read_w90_ibz(joinpath(root, "k8", "16c", "Si2"))).klabels)
    # a crystal is not a standard setting: rejected at the keyword
    @test_throws TypeError wannier_feasibility(read_w90_ibz(joinpath(root, "k8", "16c", "Si2")); setting = Crystal(win))
    shown = sprint(show, MIME"text/plain"(), wannier_feasibility(read_w90_ibz(joinpath(root, "k8", "16d", "Si2")); setting))
    @test occursin("L₃⁺(2) (0,1,0) ✗", shown)

    # Ge4Ru4 (P2₁3): complex irreps paired by time reversal into one corep entry
    root = dataset"Ge4Ru4_bandrep"
    win = read_win(joinpath(root, "k4", "s_dd", "Ge4Ru4.win"))
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    sm = read_w90_ibz(joinpath(root, "k4", "s_dd", "Ge4Ru4"))
    report, plain = wannier_feasibility(sm; setting), wannier_feasibility(sm)
    check_maximal(report, sm, setting)
    @test same_dims(report, plain)
    # Γ: the complex pair ¹E ²E is one corep entry, three entries for four classes
    iΓ = findfirst(==("Γ"), report.klabels)
    @test any(c -> c.irrep == "Γ₂Γ₃" && c.dim == 2, report[iΓ]) && length(report[iΓ]) == length(plain[iΓ]) - 1
    # S: a quaternionic irrep doubled, its multiplicity halved
    iS = findfirst(startswith("S("), report.klabels)
    @test [c.irrep for c in report[iS]] == ["S₁S₁"] && 2 * only(report[iS]).mb == only(plain[iS]).mb
    # Λ: no operation sends Λ to −Λ, so Λ₂ and Λ₃ stay apart
    iΛ = findfirst(startswith("Λ("), report.klabels)
    @test issubset(["Λ₂", "Λ₃"], [c.irrep for c in report[iΛ]])

    # spinful Bi2Se3: kpoints labeled, irreps not (no double-group tables)
    prefix = joinpath(dataset"Bi2Se3_soc", "k6", "Bi2Se3")
    win = read_win(prefix * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    report = wannier_feasibility(read_w90_ibz(prefix); setting)
    @test "Γ" in report.klabels
    @test all(isempty(c.irrep) for rows in report for c in rows)
end
