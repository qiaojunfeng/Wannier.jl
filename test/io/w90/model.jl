@testitem "read_w90" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2/Si2")

    @test n_bands(model) == 16
    @test n_wannier(model) == 8
    @test n_kpoints(model) == 9^3
    # the kpoints are the exact mesh, not the digits of the win file
    @test all(k -> k .* 9 == round.(k .* 9), model.kneighbors.kpoints)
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

    # round trip: the same records, in the per-kpoint order of wannier90
    mmn = read_mmn("$outprefix.mmn")
    mmn_ref = read_mmn(dataset"Si2/Si2.mmn")
    @test mmn.kpb_k == mmn_ref.kpb_k
    @test mmn.kpb_G == mmn_ref.kpb_G
    @test mmn.M ≈ mmn_ref.M
    cp(dataset"Si2/Si2.win", "$outprefix.win")
    @test read_w90(outprefix).overlaps ≈ model.overlaps
end

@testitem "write_mmn in a given neighbor order" begin
    using Wannier.Datasets
    model = read_w90(dataset"Si2/Si2")
    kneighbors = model.kneighbors
    # a per-kpoint order that is not wannier90's
    order = reduce(hcat, (circshift(1:n_bvectors(kneighbors), ik) for ik in 1:n_kpoints(kneighbors)))
    @test order != Wannier.w90_bvector_order(kneighbors)

    file = tempname(; cleanup = true)
    write_mmn(file, model.overlaps, kneighbors; order)
    mmn = read_mmn(file)
    @test (mmn.kpb_k, mmn.kpb_G) == Wannier.kpb_tables(kneighbors, order)
    @test Wannier.bvector_order(kneighbors, mmn.kpb_k, mmn.kpb_G) == order
    @test Wannier.invpermute_bvectors(mmn.M, order) ≈ model.overlaps
end

@testitem "read_w90 with chk" begin
    using Wannier.Datasets
    chk = dataset"Si2/outputs/Si2.chk"
    model = read_w90(dataset"Si2/Si2"; chk)

    @test model isa Wannier.Model
    @test n_wannier(model) == 8
    @test model.gauges == WannierIO.gauge_matrices(read_chk(chk))
    @test !(model.gauges ≈ read_w90(dataset"Si2/Si2").gauges)
    @test_throws ArgumentError read_w90(dataset"Si2/Si2"; chk, orthonormalize_projections = false)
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

    # the chk file indexes the neighbors in the per-kpoint order of wannier90
    M = transform_gauge(model.overlaps, kpb_k(model), model.gauges)
    @test Wannier.permute_bvectors(M, Wannier.w90_bvector_order(model.kneighbors)) ≈ chk.M
    @test chk.M ≈ read_chk(dataset"Si2/outputs/Si2.chk.fmt").M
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
    @test chk.M ≈ Wannier.permute_bvectors(model.overlaps, Wannier.w90_bvector_order(model.kneighbors))
    # the same global order as the mmn reader
    model_mmn = read_w90(dataset"Si2/Si2")
    @test model.kneighbors.kpb_k == model_mmn.kneighbors.kpb_k
    U = WannierIO.gauge_matrices(chk)
    @test transform_gauge(model_mmn.overlaps, kpb_k(model_mmn), U) ≈ model.overlaps
    @test overlap_hermiticity_residual(model.overlaps, model.kneighbors) < 1.0e-10
end

@testitem "Model from chk: neighbor order" begin
    using Wannier.Datasets
    # a disentangled run whose chk overlaps match the rotated mmn
    chk = read_chk(dataset"Si2_coarse/outputs/Si2.chk")
    model = Wannier.Model(chk)
    model_mmn = read_w90(dataset"Si2_coarse/Si2")
    U = WannierIO.gauge_matrices(chk)
    @test transform_gauge(model_mmn.overlaps, kpb_k(model_mmn), U) ≈ model.overlaps

    # overlaps in another neighbor order (wannier90 development builds of
    # 2024-04 to 2025-11 listed them in one global order) are rejected
    nbvecs, nkpts = n_bvectors(model), n_kpoints(model)
    order = Wannier.w90_bvector_order(model.kneighbors)
    shuffled = deepcopy(chk)
    shuffled.M .= Wannier.permute_bvectors(model.overlaps, repeat(collect(1:nbvecs), 1, nkpts))
    order == repeat(collect(1:nbvecs), 1, nkpts) && error("the test needs a non-trivial order")
    @test overlap_hermiticity_residual(model.overlaps, model.kneighbors) < 1.0e-10
    @test_throws ArgumentError Wannier.Model(shuffled)
end

@testitem "disentanglement_states" begin
    # 4 bands × 2 kpoints; the outer window drops the top band at k2
    E = [-5.0 -4.0; 0.0 1.0; 3.0 2.0; 6.0 9.0]
    p = [0.95 0.9; 0.1 0.5; 0.6 0.02; 0.3 0.7]
    states(win, p; kwargs...) =
        Wannier.disentanglement_states(E, p; Wannier._disentanglement_keywords(win)..., kwargs...)

    win = Dict{String, Any}("dis_win_max" => 8.0, "dis_froz_max" => 0.5)
    frozen, included = states(win, nothing)
    @test frozen == [true true; true false; false false; false false]
    @test included == [true true; true true; true true; true false]

    # projectability: frozen above dis_proj_max or in the inner window, included
    # above dis_proj_min, all inside the outer window; the projectability is
    # ignored without dis_froz_proj
    win_proj = merge(win, Dict("dis_froz_proj" => true, "dis_proj_min" => 0.25, "dis_proj_max" => 0.85))
    frozen, included = states(win_proj, p)
    @test frozen == [true true; true false; false false; false false]
    @test included == [true true; true true; true false; true false]
    @test states(win, p) == states(win, nothing)

    # each threshold also works on its own
    frozen, included = Wannier.disentanglement_states(E, p; dis_win_max = 8.0, dis_proj_max = 0.85)
    @test frozen == [true true; false false; false false; false false]
    @test included == [true true; true true; true true; true false]
    frozen, included = Wannier.disentanglement_states(E, p; dis_win_max = 8.0, dis_proj_min = 0.25)
    @test !any(frozen)
    @test included == [true true; false true; true false; true false]

    # a frozen state freezes its degenerate partners, above and below
    Ed = [0.0 0.0; 1.0 1.0; 1.00005 2.0; 3.0 2.00005]
    frozen, _ = Wannier.disentanglement_states(Ed; dis_froz_max = 1.0, atol_degeneracy = 1.0e-4)
    @test frozen == [true true; true true; true false; false false]
    frozen, _ = Wannier.disentanglement_states(
        Ed; dis_froz_min = 2.00001, dis_froz_max = 3.5, atol_degeneracy = 1.0e-4
    )
    @test frozen == [false false; false false; false true; true true]
    @test_throws ArgumentError Wannier.disentanglement_states(Ed; dis_froz_max = 1.0, atol_degeneracy = 0)

    @test_throws ArgumentError states(Dict("dis_froz_proj" => true), p)
    @test_throws ArgumentError states(Dict("dis_froz_proj" => true, "dis_proj_min" => 0.2), p)
    @test_throws ArgumentError states(
        Dict("dis_froz_proj" => true, "dis_proj_min" => 0.9, "dis_proj_max" => 0.1), p
    )
    @test_throws ArgumentError states(win_proj, 2 .* p)
    @test_throws ArgumentError states(win_proj, nothing)
    @test_throws ArgumentError Wannier.disentanglement_states(E, p; dis_proj_max = 1.5)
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

@testitem "no methods on WannierIO functions over foreign types" begin
    # loading Wannier must not change what these WannierIO calls do
    @test !hasmethod(WannierIO.read_nnkp, Tuple{String, Nothing})
    @test !hasmethod(WannierIO.read_nnkp, Tuple{String, Vector{Float64}})
    @test !hasmethod(
        WannierIO.write_mmn,
        Tuple{String, Array{ComplexF64, 4}, Matrix{Int}, Matrix{Wannier.Vec3{Int}}},
    )
end

@testitem "read_w90 higher_order_n" begin
    using Wannier.Datasets
    dir = mktempdir()
    for ext in ("amn", "eig", "mmn")
        cp(dataset"Si2_valence" * "/Si2_valence.$ext", joinpath(dir, "Si2_valence.$ext"))
    end
    win = read(dataset"Si2_valence/Si2_valence.win", String)
    write(joinpath(dir, "Si2_valence.win"), win * "\nhigher_order_n = 2\n")
    # the first-order mmn does not match the order of the win
    @test_throws ErrorException read_w90(joinpath(dir, "Si2_valence"))
    @test_throws AssertionError read_w90(joinpath(dir, "Si2_valence"); use_mmn_bvectors = false)
end

@testitem "write chk with a band excluded below the outer window" begin
    using Wannier.Datasets
    using LinearAlgebra

    model = read_w90(dataset"graphene_coarse/graphene")
    model.gauges .= read_amn(dataset"graphene_coarse/outputs/graphene.dis.amn").A
    # exclude the lowest band at the first kpoint, with a gauge that does not use it
    included_states = copy(model.included_states)
    frozen_states = copy(model.frozen_states)
    included_states[1, 1] = frozen_states[1, 1] = false
    U = copy(model.gauges)
    # orthonormalize the other rows alone, so that row 1 stays exactly zero
    U[1, :, 1] .= 0
    U[2:end, :, 1] = Wannier.lowdin_orthonormalize(U[2:end, :, 1])
    model = Wannier.Model(model; included_states, frozen_states, gauges = U)

    tmpfile = tempname(; cleanup = true)
    write_chk(tmpfile, model)
    chk = read_chk(tmpfile)
    # wannier90 stores the bands of the outer window first, so the excluded
    # band is the last row of Udis, and the reader permutes it back
    @test chk.dis_bands == included_states
    @test maximum(abs, chk.Udis[end, :, 1]) < 1.0e-12
    @test maximum(abs, WannierIO.gauge_matrices(chk) - U) < 1.0e-12
end
