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
    sc = Wannier.SymmetryConstraint(kneighbors, isym, centers)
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
