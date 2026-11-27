@testitem "schur block parametrization" setup = [Si2HSE] begin
    using WannierIO, LinearAlgebra, Random
    using Wannier.Datasets

    (; nnkp, kneighbors, centers) = Si2HSE
    isym, sc = Si2HSE.isym, Si2HSE.sc

    Ei = read_eig(dataset"Si2_hse/Si2.ieig")
    win = read_win(dataset"Si2_hse/Si2.win")
    Ef = Wannier.reconstruct_eigenvalues(Ei, sc)
    frozen = first(Wannier.disentanglement_states(Ef; dis_froz_max = get(win, "dis_froz_max", -Inf)))
    frozen_ibz = frozen[:, sc.kpoint_stars.ibz2fbz]

    sb = Wannier.schur_basis(sc, frozen_ibz)
    # variable reduction and feasibility (schur_basis errors when infeasible);
    # nx counts REAL variables, the XY reference is complex
    @test 0 < sb.nx < 2 * (Wannier.n_wannier(sc)^2 + Wannier.n_bands(sc) * Wannier.n_wannier(sc)) * Wannier.n_kpoints(sc)

    # anti-unitary metadata: pairing partner links are symmetric, derived
    # blocks carry no variables, block shapes match across a pair, and
    # quaternionic blocks have even multiplicities
    for (iki, blks) in enumerate(sb.blocks), (ic, b) in enumerate(blks)
        if b.akind == Wannier.ANTIUNITARY_PAIRING_SOURCE
            p = blks[b.partner]
            @test p.akind == Wannier.ANTIUNITARY_PAIRING_DERIVED && p.partner == ic
            @test (p.dim, p.mb, p.mo, p.mf) == (b.dim, b.mb, b.mo, b.mf)
        elseif b.akind != Wannier.ANTIUNITARY_PAIRING_DERIVED
            @test b.partner == 0
        end
        if b.akind == Wannier.ANTIUNITARY_WIGNER_QUATERNIONIC
            @test iseven(b.mf) && iseven(b.mo) && iseven(b.mb)
        end
    end
    @test sb.nx == sum(
        b.akind == Wannier.ANTIUNITARY_PAIRING_DERIVED ? 0 :
            (
                b.akind == Wannier.ANTIUNITARY_WIGNER_REAL ||
                b.akind == Wannier.ANTIUNITARY_WIGNER_QUATERNIONIC ? 1 : 2
            ) *
            (b.mo^2 + (b.mb - b.mf) * (b.mo - b.mf))
            for blks in sb.blocks for b in blks
    )

    # assembly of the initial variables: covariant (to the `.isym` data noise),
    # semi-unitary, and consistent with the IBZ-factorized value at the same gauge
    Ai = read_amn(dataset"Si2_hse/Si2.iamn").A
    U0 = Wannier.project_covariant(Ai, sc)
    x0 = Wannier.initial_variables(U0, sb)
    @test eltype(x0) <: Real   # re/im pairs; real/quaternion components
    Ud = zeros(ComplexF64, Wannier.n_bands(sc), Wannier.n_wannier(sc), Wannier.n_kpoints(sc))
    Wannier.assemble_gauge!(Ud, sb, x0)
    @test Wannier.covariance_residual(Ud, sc) < 1.0e-3
    # Representation noise limits covariance, but cannot authorize a linear
    # average that leaves the semiunitary/frozen manifold.
    @test maximum(opnorm(Ud[:, :, k]'Ud[:, :, k] - I) for k in 1:Wannier.n_kpoints(sc)) < 1.0e-9
    for k in 1:Wannier.n_kpoints(sc)
        Uf = Ud[frozen_ibz[:, k], :, k]
        @test norm(Uf * Uf' - I) < 1.0e-9
    end

    mmn_i = read_mmn(dataset"Si2_hse/Si2.immn")
    ws2 = Wannier.IBZFactorizedWorkspace(frozen[:, sc.kpoint_stars.ibz2fbz], sc)
    fg! = function (F, G, x)
        Wannier.assemble_gauge!(ws2.U_ibz, sb, x)
        Ω = Wannier._fg_factorized_core!(F, G === nothing ? nothing : ws2.G_ibz, mmn_i.M, sc, ws2)
        G === nothing || Wannier.pullback_gradient!(G, sb, x, ws2.G_ibz)
        return Ω
    end
    g = zero(x0)
    Ω = fg!(1.0, g, x0)
    @test isfinite(Ω)

    # with the per-block scratch, the Schur maps reproduce the allocating
    # calls and allocate nothing (on one thread; several start tasks)
    blocks = Wannier._schur_block_workspaces(sb)
    U_ws, g_ws = similar(Ud), zero(g)
    assemble_allocated(U, x) = @allocated Wannier.assemble_gauge!(U, sb, x, blocks)
    pullback_allocated(g, x, G) = @allocated Wannier.pullback_gradient!(g, sb, x, G, blocks)
    assemble_allocated(U_ws, x0)
    pullback_allocated(g_ws, x0, ws2.G_ibz)
    if Threads.nthreads() == 1
        @test assemble_allocated(U_ws, x0) == 0
        @test pullback_allocated(g_ws, x0, ws2.G_ibz) == 0
    end
    @test U_ws == Wannier.assemble_gauge!(similar(Ud), sb, x0)
    @test g_ws == Wannier.pullback_gradient!(zero(g), sb, x0, ws2.G_ibz)

    # the manifold keeps its scratch per chunk too: retraction and tangent
    # projection allocate nothing on one thread
    M = Wannier.SchurManifold(sb)
    x_off = x0 .+ 1.0e-3 .* randn(MersenneTwister(7), length(x0))
    retract_allocated(x) = @allocated Wannier.Optim.retract!(M, x)
    project_allocated(g, x) = @allocated Wannier.Optim.project_tangent!(M, g, x)
    retract_allocated(copy(x_off))
    project_allocated(copy(g), x0)
    if Threads.nthreads() == 1
        @test retract_allocated(copy(x_off)) == 0
        @test project_allocated(copy(g), x0) == 0
    end
    x_ret = Wannier.Optim.retract!(M, copy(x_off))
    @test Wannier.Optim.retract!(M, copy(x_ret)) ≈ x_ret atol = 1.0e-12
    pg = Wannier.Optim.project_tangent!(M, copy(g), x0)
    @test Wannier.Optim.project_tangent!(M, copy(pg), x0) ≈ pg atol = 1.0e-12

    # directional FD of the Schur objective (exact chain; tolerance set by
    # FD truncation at this dataset's Im-log conditioning)
    rng = MersenneTwister(1234)
    for _ in 1:2
        dx = randn(rng, length(x0))
        dx ./= norm(dx)
        ε = 1.0e-4
        fd = (fg!(1.0, nothing, x0 .+ ε .* dx) - fg!(1.0, nothing, x0 .- ε .* dx)) / (2ε)
        an = real(sum(conj.(g) .* dx))
        @test isapprox(fd, an; rtol = 1.0e-3)
    end

    # A broken antiunitary action must fail at construction, not silently
    # enable a coset average that invalidates the gauge constraints. The shared
    # constraint is broken on a copy, never in place.
    broken = deepcopy(sc)
    iki = findfirst(entries -> any(e -> e[3], entries), broken.projector.entries)
    for (d, _, trev) in broken.projector.entries[iki]
        trev && (d .*= 0.5)
    end
    @test_throws r"corepresentation classification failed at IBZ kpoint" Wannier.schur_basis(broken, frozen_ibz)
end
