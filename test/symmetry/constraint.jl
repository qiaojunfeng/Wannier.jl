# Shared setup for the SymmetryConstraint tests: Si2_hse has a 16-band window
# that cuts degenerate multiplets at several IBZ kpoints (nonsymmorphic group
# with time-reversal), which exercises the band-masking path of the projector.
@testitem "SymmetryConstraint tables" setup = [Si2HSE] begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    (; nnkp, kneighbors, centers) = Si2HSE
    isym, sc = Si2HSE.isym, Si2HSE.sc

    @test sc.wannier_symmetry isa WannierSymmetry
    @test sc.wannier_symmetry.centers == centers
    @test symmetry_operations(sc) == isym.symops
    @test isspinor(sc) == isym.spinors == false

    # sizes are read off the tables
    @test Wannier.n_kpoints(sc) == length(isym.kpoints_ibz)
    @test Wannier.n_kpoints_fbz(sc) == length(kneighbors.kpoints)
    @test Wannier.n_bvectors(sc) == Wannier.n_bvectors(kneighbors)
    @test Wannier.n_bands(sc) == size(isym.littlegroup_reps[1].d, 1)
    @test Wannier.n_wannier(sc) == length(centers)
    @test Wannier.kpoints(sc) == sc.kpoint_stars.kpoints_fbz[sc.kpoint_stars.ibz2fbz]
    @test all(Wannier.isequivalent.(Wannier.kpoints(sc), isym.kpoints_ibz))

    # stars partition the FBZ mesh
    @test sort(vcat(sc.kpoint_stars.members...)) == 1:Wannier.n_kpoints_fbz(sc)
    @test all(iki -> sc.kpoint_stars.fbz2ibz[sc.kpoint_stars.ibz2fbz[iki]][1] == iki, 1:Wannier.n_kpoints(sc))

    # table-driven gauge reconstruction reproduces the symop-driven one
    Rs = Wannier.orbital_translations(isym.symops, isym.orbital_reps, centers)
    f2i = IrreducibleKpoints(Wannier.kgrid(kneighbors), isym.symops, kneighbors.kpoints, isym.kpoints_ibz).fbz2ibz
    Ai = read_amn(dataset"Si2_hse/outputs/test/symmetrized.iamn").A
    Af_ref = Wannier.reconstruct_gauges(
        Ai, isym.kpoints_ibz, f2i, isym.symops, isym.orbital_reps, Rs
    )
    @test Wannier.reconstruct_gauges(Ai, sc) ≈ Af_ref

    # table-driven overlap reconstruction reproduces the full-mesh mmn, up to
    # the ~1e-8 b-vector noise of the python reference (see gauge_rotation.jl)
    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    mmn_ref = read_mmn(dataset"Si2_hse/Si2.mmn")
    order = Wannier.bvector_order(kneighbors, mmn_ref.kpb_k, mmn_ref.kpb_G)
    Mf_ref = Wannier.invpermute_bvectors(mmn_ref.M, order)
    Mf = Wannier.reconstruct_overlaps(mmn_i.M, sc)
    @test maximum(maximum(maximum(norm, mkb) for mkb in mk) for mk in Mf - Mf_ref) < 1.0e-7

    # pullback is the adjoint of the expansion: Re⟨G, expand(U)⟩ = Re⟨pullback(G), U⟩
    U = randn(ComplexF64, Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints(sc))
    G = randn(ComplexF64, Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints_fbz(sc))
    Gi = similar(U)
    Wannier.pullback_gauges!(Gi, G, sc)
    ip(a, b) = real(sum(conj.(a) .* b))
    @test isapprox(ip(G, Wannier.reconstruct_gauges(U, sc)), ip(Gi, U); rtol = 1.0e-12)
end

@testitem "reconstruction phase: antiunitary little-group residual" begin
    # Spinless plane waves ψ_k(r) = e^{2πi k·r} (fractional k and r, cubic a = 1)
    # under the nonsymmorphic magnetic group {E, C2z, {m_y|½00}Θ, {m_x|½00}Θ} (the 2D
    # group {E, I, m_yΘ, m_xΘ} with ½00 translations, embedded in 3D): the
    # table entry of kf is antiunitary, so is the residual ĥ, and k_b·T is not an
    # integer, so the sign of the lattice phase decides the result. The reference
    # is the overlap of the explicitly transformed states (the 2D example of the
    # 2026 correctness audit of the IBZ SAWF manuscript, SM Eq. (Mreconstruction)).
    using LinearAlgebra
    using WannierIO: SymOp
    using Wannier: Vec3, Mat3, SMatrix

    m3(d) = Mat3{Int}(Diagonal(collect(d)))
    symop(ig, Wd, v, trev, ig_inv) = SymOp(
        "toy $ig", m3(Wd), Vec3{Float64}(v), m3(Wd), trev, SMatrix{2, 2, ComplexF64}(I), ig, ig_inv
    )
    symops = [
        symop(1, (1, 1, 1), (0, 0, 0), false, 1),        # E
        symop(2, (-1, -1, 1), (0, 0, 0), false, 2),      # C2z, the in-plane inversion
        symop(3, (1, -1, 1), (0.5, 0, 0), true, 3),      # {m_y|½00}Θ, self-inverse up to a lattice vector
        symop(4, (-1, 1, 1), (0.5, 0, 0), true, 4),      # {m_x|½00}Θ
    ]
    # a state (c, q) is c·e^{2πi q·r}; {W|v}: q ↦ Wq with c·e^{-2πi (Wq)·v}; Θ: (c̄, −q)
    function apply(op::SymOp, (c, q))
        op.time_reversal && ((c, q) = (conj(c), -q))
        q2 = op.W * q
        return (c * cispi(-2 * dot(q2, op.v)), q2)
    end
    shift(b, (c, q)) = (c, q - b)
    overlap((c1, q1), (c2, q2)) = (@assert q1 ≈ q2; conj(c1) * c2)

    ki = [1 / 6, 1 / 8, 0.0]; kb = [1 / 3, 0.0, 0.0]; bi = kb - ki
    ig_kf, ig_kbi, ig_kbf = 3, 1, 2                 # g₀(kf), g₀(ki+bi) = E, g₀(kf+bf) = C2z
    kf = -symops[ig_kf].W * ki                       # antiunitary entry: k ↦ −Wk
    bf = -symops[ig_kf].W * bi                       # bi = −S₀⁻¹ bf
    @test kf + bf ≈ symops[ig_kbf].W * kb
    ψ(k) = (1.0 + 0im, k)
    Mf_direct = overlap(apply(symops[ig_kf], ψ(ki)), shift(bf, apply(symops[ig_kbf], ψ(kb))))
    Mi = overlap(ψ(ki), shift(bi, ψ(kb)))
    ih, phase = Wannier._reconstruction_phase(false, symops, ig_kf, ig_kbi, ig_kbf, bf, kb)
    @test ih == 4                                    # ĥ = {m_x|½00}Θ ∈ G_kb, antiunitary
    d_h = overlap(ψ(kb), apply(symops[ih], ψ(kb)))   # ĥψ_kb = ψ_kb d(ĥ)
    @test d_h ≈ cispi(-1 / 3)
    # M^{(kf,bf)} = phase · 𝒦_f[M^{(ki,bi)} · 𝒦_kbi[d(ĥ)]], flags f = 1, kbi = 0
    @test phase * conj(Mi * d_h) ≈ Mf_direct atol = 1.0e-13
    # the lattice translation is T = (1, 0, 0) on the right of ĥ: k_b·T = 1/3; the sign
    # rule for a translation on the left of ĥ would be off by √3 here
    _, _, T = Wannier.compose_symops(false, symops, [ig_kbi, ig_kf, ig_kbf], [true, true, false])
    @test T == [1, 0, 0]
    phase_left = cispi(-2 * (dot(bf, symops[ig_kf].v) - dot(kb, T)))
    @test abs(phase_left * conj(Mi * d_h) - Mf_direct) ≈ sqrt(3) atol = 1.0e-12
end

@testitem "covariance projector" setup = [Si2HSE] begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    (; nnkp, kneighbors, centers) = Si2HSE
    isym, sc = Si2HSE.isym_cleaned, Si2HSE.sc_cleaned
    Ei = Si2HSE.eigenvalues_ibz

    X = randn(ComplexF64, Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints(sc))
    PX = Wannier.project_covariant(X, sc)
    PPX = Wannier.project_covariant(PX, sc)
    # Idempotence and single-average fixedness are limited by the numerical
    # quality of the d matrices (raw Si2_hse carries ~1e-5 noise; cleaning
    # lowers the floor to ~1e-7, limited by the masked broken multiplets).
    @test norm(PPX - PX) < 1.0e-5
    @test norm(Wannier.group_average!(copy(PX), sc) - PX) < 1.0e-5

    # self-adjointness w.r.t. the real inner product (exact property)
    Y = randn(ComplexF64, size(X))
    PY = Wannier.project_covariant(Y, sc)
    ip(a, b) = real(sum(conj.(a) .* b))
    @test abs(ip(Y, PX) - ip(PY, X)) < 1.0e-10

    # covariant gauges carry no weight on symmetry-broken bands
    @test any(iki -> !all(sc.projector.covariant_bands[iki]), 1:Wannier.n_kpoints(sc))  # Si2_hse has some
    for iki in 1:Wannier.n_kpoints(sc)
        @test norm(PX[.!sc.projector.covariant_bands[iki], :, iki]) < 1.0e-8
    end
end

@testitem "SymmetryConstraint display" setup = [Si2HSE] begin
    using WannierIO
    using Wannier.Datasets

    (; nnkp, kneighbors, centers) = Si2HSE
    isym, sc = Si2HSE.isym_cleaned, Si2HSE.sc_cleaned

    shown = sprint(show, MIME"text/plain"(), sc)
    lines = split(shown, '\n')
    @test lines[1] == "SymmetryConstraint{Float64}: 16 bands → 8 WFs, 29 IBZ kpoints (8 × 8 × 8), 8 b-vectors"
    # the nested stencil and Wannier symmetry, as they display on their own
    @test occursin("\n" * sprint(Wannier.show_nested, sc.neighbor_stars.kstencil) * "\n", shown)
    @test occursin("\n" * sprint(Wannier.show_nested, sc.wannier_symmetry) * "\n", shown)

    # one row per IBZ kpoint, whose star sizes add up to the full mesh
    i_header = findfirst(==("  IBZ kpoints:"), lines)
    # followed by the stencil the neighbor stars apply to the full mesh
    i_stencil = findfirst(startswith("  KSpaceStencil"), lines)
    rows = lines[(i_header + 2):(i_stencil - 1)]
    @test length(rows) == Wannier.n_kpoints(sc)
    @test occursin("masked", lines[i_header + 1])
    @test sum(row -> parse(Int, split(row)[5]), rows) == Wannier.n_kpoints_fbz(sc)
    @test occursin(r"^\s+1\s+0\.0\s+0\.0\s+0\.0\s+1\s+96\s+1$", rows[1])
    # the masked column is blank where the window keeps every multiplet
    cut = findall(iki -> !all(sc.projector.covariant_bands[iki]), 1:Wannier.n_kpoints(sc))
    @test !isempty(cut)
    @test all(iki -> (iki in cut) == (length(split(rows[iki])) == 7), eachindex(rows))
    @test lines[end] == "  projector: $(sc.projector.iterations) group-average iterations, " *
        "window cuts multiplets at $(length(cut)) of 29 IBZ kpoints $(cut)"
    @test !endswith(shown, "\n")

    # a limited display keeps the first and last rows of the kpoint table
    limited = split(sprint(show, MIME"text/plain"(), sc; context = :limit => true), '\n')
    @test length(limited) == length(lines) - Wannier.n_kpoints(sc) + 10 + 1 + 5
    @test strip(limited[i_header + 12]) == "⋮"
    @test limited[end] == lines[end]

    @test repr(sc) == "SymmetryConstraint(96 symops, 16 bands, 8 WFs, 29/512 kpoints)"
    # the components display on one line only
    for name in fieldnames(typeof(sc))
        component = getfield(sc, name)
        name == :wannier_symmetry && continue
        @test !occursin('\n', sprint(show, MIME"text/plain"(), component))
    end
    @test repr(sc.kpoint_stars) == "KpointStars(29 IBZ of 512 kpoints)"
    @test repr(sc.neighbor_stars) == "NeighborStars(512 kpoints × 8 b-vectors)"
    @test repr(sc.projector) == "CovarianceProjector(29 IBZ kpoints, 16 bands, $(sc.projector.iterations) iterations)"
    @test repr(sc.kpoint_star_reps) == "KpointStarReps(512 kpoints, 8 × 8)"
    @test repr(sc.neighbor_star_reps) == "NeighborStarReps(512 kpoints × 8 b-vectors)"
end

@testitem "opposite b vectors on a singleton mesh axis" begin
    # Along a singleton mesh axis, +G and -G are equivalent k-point shifts but
    # remain distinct displacement vectors in the finite-difference shell.
    bvecs = [
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
        [1 / 7, 0.0, 0.0],
        [-1 / 7, 0.0, 0.0],
    ]
    minus_b = Wannier._opposite_bvector_indices(bvecs)
    @test minus_b == [2, 1, 4, 3]
    @test minus_b[minus_b] == eachindex(bvecs)
end

# A window that cuts an accidental degeneracy of inequivalent irreps: the
# retained states need not be aligned with the irreps, so every row of d(s)
# fails the unit-norm test although an invariant direction survives.
@testitem "invariant subspace of a cut accidental degeneracy" setup = [Si2HSE] begin
    using LinearAlgebra
    using Wannier.Datasets
    using WannierIO

    # full space: d(s) = diag(1, 1, -1); retained: (e1 ± v)/√2, v = (e2 + e3)/√2
    v = [0, 1, 1] / sqrt(2)
    B = hcat(([1, 0, 0] + v) / sqrt(2), ([1, 0, 0] - v) / sqrt(2))
    ds = ComplexF64.(B' * Diagonal([1, 1, -1]) * B)
    @test ds ≈ fill(0.5, 2, 2)
    entries = [(Matrix{ComplexF64}(I, 2, 2), zeros(ComplexF64, 1, 1), false), (ds, zeros(ComplexF64, 1, 1), false)]
    V = Wannier._invariant_subspace(entries, [1, 2])
    @test size(V) == (2, 1)
    @test abs(abs(dot(V[:, 1], [1, 1] / sqrt(2))) - 1) < 1.0e-12
    @test norm(ds * V - V) < 1.0e-12
    # antiunitary entries act on conj(V); a real invariant vector survives them
    entries_trev = [entries[1], (ds, zeros(ComplexF64, 1, 1), true)]
    @test size(Wannier._invariant_subspace(entries_trev, [1, 2])) == (2, 1)

    # a strict contraction (single irrep cut) leaves the multiplet masked in full
    @test isnothing(Wannier._invariant_subspace([entries[1], (0.5 * ds, zeros(ComplexF64, 1, 1), false)], [1, 2]))
    # a truncated direction with eigenvalue 0.95 is dropped, the exactly
    # invariant one kept: both columns fail the norm test (norm² = 0.95), the
    # gap 0.05 to the kept eigenvalue is resolved
    R = [1 1; 1 -1] / sqrt(2)
    dgap = ComplexF64.(R * Diagonal([1, sqrt(0.9)]) * R')   # Q spectrum {1, 0.95}
    Vg = Wannier._invariant_subspace([entries[1], (dgap, zeros(ComplexF64, 1, 1), false)], [1, 2])
    @test size(Vg) == (2, 1)
    @test abs(abs(dot(Vg[:, 1], [1, 1] / sqrt(2))) - 1) < 1.0e-12
    # an eigenvalue inside the gap window is ambiguous: masked in full, with a warning
    dambiguous = ComplexF64.(R * Diagonal([1, sqrt(1 - 2 * 5.0e-3)]) * R')   # Q spectrum {1, 0.995}
    @test (
        @test_logs (:warn, r"conservative") isnothing(
            Wannier._invariant_subspace([entries[1], (dambiguous, zeros(ComplexF64, 1, 1), false)], [1, 2])
        )
    )

    # both rows are flagged and coupled: one multiplet without eigenvalues
    @test Wannier._coupling_clusters(entries, 2) == [[1, 2]]

    # masking keeps the invariant direction, drops the rest
    U = ComplexF64[1 0; 0 1; 1 1]
    Um = Wannier._mask_bands!(copy(U), BitVector([false, false, true]), [([1, 2], V)])
    @test Um[1:2, :] ≈ V * (V' * U[1:2, :])
    @test Um[3, :] == U[3, :]

    # real data: Si2_hse cuts only irreducible multiplets, so the subspace
    # path is never taken and the band mask is the coordinate mask
    (; kneighbors, sc) = Si2HSE
    Ei = Si2HSE.eigenvalues_ibz
    for sc in (sc, SymmetryConstraint(kneighbors, sc.bloch_symmetry, sc.wannier_symmetry; eig_ibz = Ei))
        @test any(iki -> !all(sc.projector.covariant_bands[iki]), 1:Wannier.n_kpoints(sc))
        @test all(isempty, sc.projector.covariant_subspaces)
    end
end

@testitem "symmetry_overlap and kramers_overlap" begin
    using Wannier.AnalyticModels
    using LinearAlgebra, Random

    ig_trev(sc) = findfirst(op -> op.time_reversal && op.W == I, symmetry_operations(sc))
    blockmin(O, D) = minimum(minimum(svdvals(O[r, c])) for (r, c) in Wannier._orbital_blocks(D))
    solve_sawf(sm) = reconstruct_gauges(
        solve(Problem(sm, MarzariVanderbilt()), OptimLBFGS(; max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0)).solution,
        sm.constraint,
    )
    function mlwf(model)
        Random.seed!(20260916)
        U0 = localize(model, ParallelTransport())
        return localize(Wannier.Model(model; gauges = U0); max_iter = 2000, g_tol = 1.0e-8, f_tol = 0.0, show_every = 0)
    end

    # trivial phase under C3v × Θ: SAWF maps onto its images under every
    # operation, lattice shifts included; the identity gives the identity
    sm = SymmetricModel(KaneMele(; sublattice_potential = 0.5), 12; target = :B, group = :p3m1)
    model = Wannier.Model(sm)
    sc = sm.constraint
    Us = solve_sawf(sm)
    ws = sc.wannier_symmetry
    @test norm(symmetry_overlap(Us, sc, 1) - I) < 1.0e-12
    @test all(i -> blockmin(symmetry_overlap(Us, sc, i), ws.orbital_reps[i].D) > 1 - 1.0e-9, eachindex(ws.symops))
    # the trivial-phase MLWF is a time-reversal pair although its covariance
    # defect is ~√2 (a phase convention)
    Um = mlwf(model)
    @test symmetry_residual(Um, sc).covariance > 1.3
    @test all(>(1 - 1.0e-9), kramers_overlap(Um, sc))

    # Z2 phase under Θ alone: SAWF is a Kramers pair, the MLWF is not
    sm = SymmetricModel(KaneMele(; sublattice_potential = 0.1), 12; target = :A, group = :p1)
    model = Wannier.Model(sm)
    sc = sm.constraint
    @test all(>(1 - 1.0e-9), kramers_overlap(solve_sawf(sm), sc))
    Um = mlwf(model)
    κ = kramers_overlap(Um, sc)
    @test length(κ) == 2 && κ[1] ≈ κ[2]
    @test 0.4 < κ[1] < 0.6
    # spin-1/2: ⟨w_m|θ w_n⟩ is antisymmetric; phase and pair-rotation invariance
    O = symmetry_overlap(Um, sc, ig_trev(sc))
    @test norm(O + transpose(O)) < 1.0e-12
    @test kramers_overlap(im .* Um, sc) ≈ κ
    Λ = Diagonal(cis.([0.3, -1.1]))
    @test kramers_overlap(stack(Um[:, :, k] * Λ for k in axes(Um, 3)), sc) ≈ κ
    @test kramers_overlap(Um, sm) == κ
end

@testitem "hermiticity-pair identity" setup = [Si2HSE] begin
    using WannierIO, LinearAlgebra
    using Wannier.Datasets

    (; nnkp, kneighbors, centers) = Si2HSE
    isym, sc = Si2HSE.isym, Si2HSE.sc

    # table consistency: minus_b is the −b involution, ikpb_fbz points at ki+bi
    bvecs = bvectors(kneighbors; fractional = true)
    @test all(ib -> Wannier.isequivalent(bvecs[sc.neighbor_stars.minus_b[ib]], -bvecs[ib]), 1:Wannier.n_bvectors(sc))
    @test sc.neighbor_stars.minus_b[sc.neighbor_stars.minus_b] == 1:Wannier.n_bvectors(sc)
    for iki in 1:Wannier.n_kpoints(sc), ibi in 1:Wannier.n_bvectors(sc)
        @test Wannier.isequivalent(
            kneighbors.kpoints[sc.neighbor_stars.ikpb_fbz[ibi, iki]], isym.kpoints_ibz[iki] + bvecs[ibi]
        )
    end

    # Hermiticity-pair identity at a covariant gauge: with p = P(q) the
    # Hermiticity pair of q = (iki, ibi),
    #   M̃_q = conj(phase2) · 𝒦_2[ R2† · M̃_p† · L2 ]
    # (the relation `_fg_factorized_core!` uses in its loop C). For the 2-cycle links
    # of P — the only ones the halving derives — the stored overlaps are
    # Hermiticity-consistent and the identity is machine-exact even on this
    # noisy dataset (max ~5e-12; tested at 1e-4 for margin). Along P-chains
    # the two data entries are related only through a little-group rotation
    # and the residual is the data's symmetry noise (up to ~7e-4 here, ~4e-7
    # on clean Ge4Ru4 data); those links are computed directly.
    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    U_i = Wannier.project_covariant(Wannier.lowdin_orthonormalize(Ai), sc)
    nw, nbv, nki = Wannier.n_wannier(sc), Wannier.n_bvectors(sc), Wannier.n_kpoints(sc)
    Mt = zeros(ComplexF64, nw, nw, nbv, nki)
    for iki in 1:nki, ibi in 1:nbv
        ikpb = sc.neighbor_stars.ikpb_fbz[ibi, iki]
        kb = first(sc.kpoint_stars.fbz2ibz[ikpb])
        Ukb = Wannier._kconj(U_i[:, :, kb] * sc.kpoint_star_reps.Lmat[ikpb], sc.kpoint_stars.trev[ikpb])
        Mt[:, :, ibi, iki] = U_i[:, :, iki]' * mmn_i.M[:, :, ibi, iki] * Ukb
    end
    partner(iki, ibi) = (first(sc.kpoint_stars.fbz2ibz[sc.neighbor_stars.ikpb_fbz[ibi, iki]]), sc.neighbor_stars.ibi_of[sc.neighbor_stars.minus_b[ibi], sc.neighbor_stars.ikpb_fbz[ibi, iki]])
    n2cycle = 0
    for iki in 1:nki, ibi in 1:nbv
        kb, ibi2 = partner(iki, ibi)
        partner(kb, ibi2) == (iki, ibi) || continue  # 2-cycle links only
        global n2cycle += 1
        ikpb = sc.neighbor_stars.ikpb_fbz[ibi, iki]
        ib2 = sc.neighbor_stars.minus_b[ibi]
        pred = conj(sc.neighbor_stars.phase[ib2, ikpb]) .* Wannier._kconj(
            Matrix(sc.neighbor_star_reps.Rmat[ib2, ikpb])' * Mt[:, :, ibi2, kb]' * Matrix(sc.kpoint_star_reps.Lmat[ikpb]),
            sc.kpoint_stars.trev[ikpb],
        )
        @test norm(pred - Mt[:, :, ibi, iki]) < 1.0e-4
    end
    # the halving must actually kick in: Si2_hse has 144 2-cycle links of 232
    @test n2cycle > 0.5 * nbv * nki
end

@testitem "KpointStars pins the identity at the representatives" setup = [Si2HSE] begin
    using LinearAlgebra
    using WannierIO, Wannier.Datasets

    (; kneighbors, isym) = Si2HSE
    stars = Wannier.KpointStars(kneighbors.kpoints, isym.kpoints_ibz, isym.symops; kgrid = Wannier.kgrid(kneighbors))

    ig_identity = findfirst(op -> op.W == I && iszero(op.v) && !op.time_reversal, isym.symops)
    @test all(stars.fbz2ibz[ikf] == (iki, ig_identity) for (iki, ikf) in enumerate(stars.ibz2fbz))
    @test stars.kpoints_ibz == kneighbors.kpoints[stars.ibz2fbz]
    @test sort(reduce(vcat, stars.members)) == 1:length(kneighbors.kpoints)
    @test stars.trev == [isym.symops[ig].time_reversal for (_, ig) in stars.fbz2ibz]
end
