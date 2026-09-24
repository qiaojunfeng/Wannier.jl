@testitem "read_w90" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2/Si2")

    @test n_bands(model) == 16
    @test n_wannier(model) == 8
    @test n_kpoints(model) == 9^3
end

@testitem "write_w90" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2/Si2")

    outdir = mktempdir(; cleanup = true)
    outprefix = joinpath(outdir, "silicon")
    write_w90(outprefix, model)

    gauges = read_amn_ortho("$outprefix.amn")
    @test gauges ≈ model.gauges

    eigenvalues = read_eig("$outprefix.eig")
    @test eigenvalues ≈ model.eigenvalues

    mmn = read_mmn("$outprefix.mmn")
    @test mmn.M ≈ model.overlaps
    @test mmn.kpb_k == kpb_k(model)
    @test mmn.kpb_G == kpb_G(model)
end

@testitem "read_w90 with chk" begin
    using Wannier.Datasets
    chk = dataset"Si2/outputs/Si2.chk"
    model = read_w90(dataset"Si2/Si2"; chk)

    @test model isa Wannier.Model
    @test n_wannier(model) == 8
    @test model.gauges == WannierIO.gauge_matrices(read_chk(chk))
    @test !(model.gauges ≈ read_w90(dataset"Si2/Si2").gauges)
    @test_throws ArgumentError read_w90(dataset"Si2/Si2"; chk, ortho_amn = false)
end

@testitem "write chk from Model" begin
    using LinearAlgebra
    using Wannier.Datasets
    model = read_w90(dataset"Si2/Si2"; chk = dataset"Si2/outputs/Si2.chk.fmt")
    tmpfile = tempname(; cleanup = true)
    write_chk(tmpfile, model)

    chk = read_chk(tmpfile)

    # header contains date, always different
    # @test chk.header == chk2.header
    @test isempty(chk.exclude_bands)
    @test real_lattice(model) ≈ chk.lattice
    @test reciprocal_lattice(model) ≈ chk.recip_lattice
    @test kgrid(model) == chk.kgrid
    @test kpoints(model) ≈ chk.kpoints
    @test true == chk.have_disentangled
    @test model.included_states == chk.dis_bands
    # the Hamiltonian rotated by Udis must be diagonal, according to W90 convention
    H = transform_gauge(model.eigenvalues, WannierIO.gauge_matrices_dis(chk))
    # this is too strict, even
    #   norm(H[:, :, ik] - Hdiag[:, :, ik]) ≈ 1e-14
    # is still false
    # @test all(isdiag(H[:, :, ik]) for ik in axes(H, 3))
    @test all(ik -> view(H, :, :, ik) ≈ Hermitian(Diagonal(diag(view(H, :, :, ik)))), axes(H, 3))
    # the unitary matrix should be the same
    @test model.gauges ≈ WannierIO.gauge_matrices(chk)

    M = transform_gauge(model.overlaps, kpb_k(model), model.gauges)
    @test M ≈ chk.M
    Ω = spread(model, model.gauges)
    @test Ω.ΩI ≈ chk.ΩI
    @test Ω.r ≈ chk.r
    @test Ω.ω ≈ chk.ω
end

@testitem "Model from chk" begin
    using Wannier.Datasets
    chk = read_chk(dataset"Si2/outputs/Si2.chk")
    model = Wannier.Model(chk)

    @test chk.lattice ≈ real_lattice(model)
    @test chk.recip_lattice ≈ reciprocal_lattice(model)
    @test chk.kgrid == kgrid(model)
    @test chk.kpoints ≈ kpoints(model)
    @test chk.M ≈ model.overlaps
end

@testitem "disentanglement_states" begin
    # 4 bands × 2 kpoints; the outer window drops the top band at k2
    E = [-5.0 -4.0; 0.0 1.0; 3.0 2.0; 6.0 9.0]
    p = [0.95 0.9; 0.1 0.5; 0.6 0.02; 0.3 0.7]

    win = Dict{String, Any}("dis_win_max" => 8.0, "dis_froz_max" => 0.5)
    frozen, included = Wannier.disentanglement_states(win, E, nothing)
    @test frozen == [true true; true false; false false; false false]
    @test included == [true true; true true; true true; true false]

    # projectability: frozen above dis_proj_max or in the inner window, included
    # above dis_proj_min, all inside the outer window; the projectability is
    # ignored without dis_froz_proj
    win_proj = merge(win, Dict("dis_froz_proj" => true, "dis_proj_min" => 0.25, "dis_proj_max" => 0.85))
    frozen, included = Wannier.disentanglement_states(win_proj, E, p)
    @test frozen == [true true; true false; false false; false false]
    @test included == [true true; true true; true false; true false]
    @test Wannier.disentanglement_states(win, E, p) == Wannier.disentanglement_states(win, E, nothing)

    # a given frozen mask replaces the selection, and stays included
    given = falses(4, 2)
    given[3, 2] = true
    frozen, included = Wannier.disentanglement_states(win_proj, E, p; frozen_states = given)
    @test frozen == given
    @test included[3, 2]

    @test_throws ArgumentError Wannier.disentanglement_states(
        Dict("dis_froz_proj" => true), E, p
    )
    @test_throws ArgumentError Wannier.disentanglement_states(
        Dict("dis_froz_proj" => true, "dis_proj_min" => 0.2), E, p
    )
    @test_throws ArgumentError Wannier.disentanglement_states(
        Dict("dis_froz_proj" => true, "dis_proj_min" => 0.9, "dis_proj_max" => 0.1), E, p
    )
    @test_throws ArgumentError Wannier.disentanglement_states(win_proj, E, 2 .* p)
    @test_throws ArgumentError Wannier.disentanglement_states(win_proj, E, nothing)
end

@testitem "read_w90 with dis_froz_proj" begin
    using Wannier.Datasets

    mktempdir() do directory
        prefix = joinpath(directory, "graphene")
        for extension in ("amn", "mmn", "eig")
            symlink(dataset"graphene_coarse/graphene" * ".$extension", "$prefix.$extension")
        end
        win = read(dataset"graphene_coarse/graphene.win", String)
        write(
            "$prefix.win",
            win * "\ndis_froz_proj = .true.\ndis_proj_min = 0.1\ndis_proj_max = 0.9\n",
        )
        # the DFTK projections are not normalized, which Wannier90 refuses as well
        @test_throws ArgumentError read_w90(prefix)
    end
end

@testitem "multiplet average" begin
    E = [1.0 1.0; 2.0 2.0; 2.0 3.0; 4.0 3.00001]
    v = [1.0 2.0; 2.0 4.0; 4.0 6.0; 8.0 8.0]
    @test Wannier._multiplet_average(v, E) == [1.0 2.0; 3.0 4.0; 3.0 7.0; 8.0 7.0]
end
