@testmodule OrbitalRepsData begin
    using Wannier, Wannier.Datasets, LinearAlgebra
    using WannierIO: WannierIO
    export prefixes, analytic_and_file, unitarity_error, closure_error

    prefixes = Dict(
        "Ge4Ru4" => joinpath(dataset"Ge4Ru4", "Ge4Ru4"),
        "ZrSiS_soc" => joinpath(dataset"ZrSiS_soc", "ZrSiS"),
        "Fe_soc_sawf" => joinpath(dataset"Fe_soc_sawf", "Fe"),
        "graphene_sawf" => joinpath(dataset"graphene_sawf", "graphene_sawf"),
        "Si2_wyckoff" => joinpath(dataset"Si2_wyckoff", "k6", "16c", "Si2"),
        "Bi2Se3_soc" => joinpath(dataset"Bi2Se3_soc", "k4", "Bi2Se3"),
        "CsAu3S2_soc dp" => joinpath(dataset"CsAu3S2_soc", "k4", "comp_Au_d_S_p", "CsAu3S2"),
    )

    function analytic_and_file(prefix)
        nnkp = WannierIO.read_nnkp("$prefix.nnkp")
        isym = WannierIO.read_isym("$prefix.isym")
        return orbital_reps(nnkp, isym.symops), isym
    end

    unitarity_error(reps) = maximum(opnorm(Matrix(r.D)' * Matrix(r.D) - I) for r in reps)

    # D(g) 𝒦_g[D(h)] = ±D(gh), 𝒦 = conj for antiunitary g (sign: double group)
    function closure_error(symops, reps)
        D = [Matrix(r.D) for r in reps]
        product(g, h) = findfirst(
            f -> f.W == g.W * h.W && f.time_reversal == xor(g.time_reversal, h.time_reversal),
            symops,
        )
        return maximum(Iterators.product(symops, symops)) do (g, h)
            f = product(g, h)
            P = D[g.ig] * (g.time_reversal ? conj(D[h.ig]) : D[h.ig])
            min(norm(P - D[f]), norm(P + D[f]))
        end
    end
end

@testitem "analytic orbital representations reproduce exact .isym files" setup = [OrbitalRepsData] begin
    using LinearAlgebra
    # cubic and tetragonal groups have rotation matrices of exactly printed
    # entries (0, ±1), so the file is exact and the analytic matrices must agree
    # to roundoff
    for name in ("Ge4Ru4", "ZrSiS_soc", "Fe_soc_sawf", "graphene_sawf", "Si2_wyckoff")
        reps, isym = analytic_and_file(prefixes[name])
        @test length(reps) == length(isym.symops)
        @test orbital_reps_mismatch(reps, isym.orbital_reps) < 1.0e-10
        @test unitarity_error(reps) < 1.0e-12
        @test closure_error(isym.symops, reps) < 1.0e-12
        # exact zeros where the file has zeros (downstream code relies on the pattern)
        @test all(iszero.(r.D) == iszero.(f.D) for (r, f) in zip(reps, isym.orbital_reps))
    end
end

@testitem "analytic orbital representations remove the quadrature error of 3-fold axes" setup = [OrbitalRepsData] begin
    for name in ("Bi2Se3_soc", "CsAu3S2_soc dp")
        reps, isym = analytic_and_file(prefixes[name])
        mismatch = orbital_reps_mismatch(reps, isym.orbital_reps)
        @test 1.0e-9 < mismatch < 3.0e-6      # the file carries the printed digits of the geometry
        @test unitarity_error(reps) < 1.0e-12  # the analytic matrices are not
        @test closure_error(isym.symops, reps) < 1.0e-12
        @test unitarity_error(isym.orbital_reps) > 1.0e-9
    end
end

@testitem "orbital_reps: hybrids, f orbitals, rotated local axes and invalid input" setup = [OrbitalRepsData] begin
    using LinearAlgebra
    using WannierIO: WannierIO
    nnkp = WannierIO.read_nnkp(prefixes["Ge4Ru4"] * ".nnkp")
    isym = WannierIO.read_isym(prefixes["Ge4Ru4"] * ".isym")
    lattice = nnkp.lattice
    sites = unique(p.center for p in nnkp.projections)
    ge, ru = sites[1:4], sites[5:8]
    orbital(center, l, m; zaxis = [0, 0, 1], xaxis = [1, 0, 0]) =
        WannierIO.HydrogenOrbital(; center, n = 1, l, m, α = 1.0, zaxis, xaxis)

    # sp3 hybrids on the Ge sites and f orbitals on the Ru sites
    projections = vcat(
        [orbital(c, -3, m) for c in ge for m in 1:4],
        [orbital(c, 3, m) for c in ru for m in 1:7],
    )
    reps = orbital_reps(projections, isym.symops, lattice)
    @test unitarity_error(reps) < 1.0e-12
    @test closure_error(isym.symops, reps) < 1.0e-12
    # the hybrid block equals the s + p block transformed by the hybrid coefficients
    sp = [orbital(c, l, m) for c in ge for (l, m) in ((0, 1), (1, 1), (1, 2), (1, 3))]
    reps_sp = orbital_reps(sp, isym.symops, lattice)
    C = zeros(4, 4)                           # columns: sp3 hybrids, rows: s, pz, px, py
    for m in 1:4, (l, mr, c) in Wannier._hybrid_components(-3, m)
        C[l == 0 ? 1 : 1 + mr, m] = c
    end
    Cfull = kron(I(4), C)
    for (r, rsp) in zip(reps, reps_sp)
        @test isapprox(Matrix(r.D)[1:16, 1:16], Cfull' * Matrix(rsp.D) * Cfull; atol = 1.0e-12)
    end

    # p orbitals in local axes given to 7 digits: Y_m(V x) = Σ_n V[k(m), k(n)] Y_n(x)
    zaxis, xaxis = round.([1, 1, 0] / sqrt(2); digits = 7), [0.0, 0.0, 1.0]
    p_rotated = [orbital(c, 1, m; zaxis, xaxis) for c in ge for m in 1:3]
    p_default = [orbital(c, 1, m) for c in ge for m in 1:3]
    V = Wannier._local_axes(zaxis, xaxis)
    k = (3, 1, 2)                              # mr = 1, 2, 3 ↔ z, x, y
    P = kron(I(4), [V[k[m], k[n]] for n in 1:3, m in 1:3])
    for (rf, rd) in zip(orbital_reps(p_rotated, isym.symops, lattice), orbital_reps(p_default, isym.symops, lattice))
        @test isapprox(Matrix(rf.D), P' * Matrix(rd.D) * P; atol = 1.0e-10)
    end
    @test unitarity_error(orbital_reps(p_rotated, isym.symops, lattice)) < 1.0e-12

    # the convenience form picks the projection block of the nnkp
    @test orbital_reps(nnkp, isym.symops) == orbital_reps(nnkp.projections, isym.symops, lattice)

    # invalid input: unsupported l, a non-symmetric set of centers, orbitals not
    # closed under the site symmetry (a lone px at a site with a 3-fold axis)
    @test_throws ArgumentError orbital_reps([orbital(ge[1], 4, 1)], isym.symops, lattice)
    @test_throws ArgumentError orbital_reps([orbital(c, 0, 1) for c in ge[1:3]], isym.symops, lattice)
    @test_throws ArgumentError orbital_reps([orbital(c, 1, 2) for c in ge], isym.symops, lattice)
    @test_throws DimensionMismatch orbital_reps_mismatch(reps, reps_sp[1:3])
end

@testitem "read_w90_ibz: analytic representations lower the covariance floor" setup = [OrbitalRepsData] begin
    using LinearAlgebra
    using WannierIO: WannierIO
    prefix = prefixes["CsAu3S2_soc dp"]
    isym = WannierIO.read_isym("$prefix.isym")
    sm_file = read_w90_ibz(prefix; orbital_reps = :isym)
    @test sm_file.constraint.wannier_symmetry.orbital_reps == isym.orbital_reps
    sm = read_w90_ibz(prefix)
    reps = sm.constraint.wannier_symmetry.orbital_reps
    @test orbital_reps_mismatch(reps, isym.orbital_reps) < 3.0e-6
    @test unitarity_error(reps) < 1.0e-12
    # the fresh Schur gauge is covariant to the accuracy of the representations
    U_ibz = localize(sm; max_iter = 1, show_every = 0)
    @test covariance_residual(U_ibz, sm) < 1.0e-5
    U_ibz_file = localize(sm_file; max_iter = 1, show_every = 0)
    @test covariance_residual(U_ibz_file, sm_file) > 1.0e-5
    @test_throws ArgumentError read_w90_ibz(prefix; orbital_reps = :file)
end

@testitem "read_w90_ibz: convention mismatch and fallback to the .isym representations" setup = [OrbitalRepsData] begin
    using WannierIO: WannierIO
    prefix = prefixes["Bi2Se3_soc"]
    nnkp = WannierIO.read_nnkp("$prefix.nnkp")
    mktempdir() do directory
        target = joinpath(directory, "Bi2Se3")
        for extension in ("isym", "iamn", "win", "ieig", "immn")
            symlink("$prefix.$extension", "$target.$extension")
        end
        # the same p shell with its real harmonics relabeled cyclically: still a
        # symmetric, closed set, but a different D
        wrong = [
            WannierIO.SpinorHydrogenOrbital(;
                p.center, p.n, p.l, m = p.m % 3 + 1, p.α, p.zaxis, p.xaxis, p.spin, p.spin_qaxis,
            ) for p in nnkp.spinor_projections
        ]
        # the same nnkp with some blocks replaced
        blocks = NamedTuple(f => getfield(nnkp, f) for f in fieldnames(WannierIO.Nnkp))
        with(changes) = WannierIO.Nnkp(; merge(blocks, changes)...)
        WannierIO.write_nnkp("$target.nnkp", with((; spinor_projections = wrong)))
        @test_throws ArgumentError read_w90_ibz(target)
        sm = read_w90_ibz(target; orbital_reps = :isym)
        @test n_wannier(sm) == length(nnkp.spinor_projections)
        # no projection block (e.g. random or automatic projections): warn and use the file
        rm("$target.nnkp")
        WannierIO.write_nnkp(
            "$target.nnkp", with((; spinor_projections = nothing, auto_projections = length(nnkp.spinor_projections)))
        )
        sm = @test_logs (:warn, r"no projections") match_mode = :any read_w90_ibz(
            target; centers = Wannier.projection_centers(nnkp)
        )
        @test sm.constraint.wannier_symmetry.orbital_reps ==
            WannierIO.read_isym("$prefix.isym").orbital_reps
    end
end

@testitem "snap_centers restores Wyckoff coordinates" begin
    using Wannier: Vec3
    atoms = ["Si" => Vec3(0.0, 0.0, 0.0), "Si" => Vec3(0.25, 0.25, 0.25), "Ge" => Vec3(0.41282889, 0.91282889, 0.58717111)]
    centers = [
        [0.41283, 0.91283, 0.58717],   # 5-digit atom position → atom position
        [1.41283, -0.08717, 0.58717],  # same atom in another cell image → keeps the image
        [0.125, 0.125, 0.125],         # bond center 1/8 (exact already)
        [0.33333, 0.66667, 0.0],       # f = 1/3, 2/3 bond centers
        [0.5, 0.0, 0.16667],           # f = 0.5 and 1/6
        [0.375, 0.87543, 0.2],         # 3/8, a generic coordinate is kept, 1/5 is not a blessed denominator
    ]
    snapped = snap_centers(centers, atoms)
    @test snapped[1] ≈ Vec3(0.41282889, 0.91282889, 0.58717111) atol = 1.0e-12
    @test snapped[2] ≈ Vec3(1.41282889, -0.08717111, 0.58717111) atol = 1.0e-12
    @test snapped[3] == Vec3(0.125, 0.125, 0.125)
    @test snapped[4] == Vec3(1 / 3, 2 / 3, 0.0)
    @test snapped[5] == Vec3(0.5, 0.0, 1 / 6)
    @test snapped[6] == Vec3(0.375, 0.87543, 0.2)
    # positions without labels, and denominators are user-selectable
    @test snap_centers([[0.2, 0.0, 0.0]], [Vec3(0.0, 0.0, 0.0)]; denominators = (5,)) == [Vec3(0.2, 0.0, 0.0)]
    @test snap_centers([[0.20001, 0.0, 0.0]], [Vec3(0.0, 0.0, 0.0)]; denominators = (5,)) == [Vec3(0.2, 0.0, 0.0)]
    @test snap_centers([[0.20001, 0.0, 0.0]], [Vec3(0.0, 0.0, 0.0)]) == [Vec3(0.20001, 0.0, 0.0)]
end

@testitem "orbital representations share the SU(2) sign choice of the little-group matrices" begin
    using WannierIO, Wannier.Datasets, LinearAlgebra
    # ZrSiS (P4/nmm) is a group where the sign choice u(R) of the .isym and
    # U(R⁻¹)† of the stored-inverse element differ by a pattern that is not a
    # one-dimensional character, so the two give different factor systems:
    # d, the standardized D and the analytic D must all follow the one of u
    prefix = joinpath(dataset"ZrSiS_soc", "ZrSiS")
    isym = read_isym(prefix * ".isym")
    nnkp = read_nnkp(prefix * ".nnkp")
    ops = isym.symops
    unitary = [i for (i, o) in enumerate(ops) if !o.time_reversal]
    product(a, b) = findfirst(c -> ops[c].W == ops[a].W * ops[b].W, unitary)
    # σ(a, b) with u(a) u(b) = σ u(ab): the factor system of the sign choice u
    σ(a, b) = round(Int, real(tr(ops[a].u * ops[b].u * ops[unitary[product(a, b)]].u')) / 2)
    other = Dict(i => Wannier._spin_rotation(transpose(Wannier._cartesian_rotation(ops[i].W, nnkp.lattice)))' for i in unitary)
    σ_other(a, b) = round(Int, real(tr(other[a] * other[b] * other[unitary[product(a, b)]]')) / 2)
    @test any(σ(a, b) != σ_other(a, b) for a in unitary, b in unitary)
    ikig2rep = tabulate_littlegroup_reps(isym)
    d(a) = Matrix(ikig2rep[1][a].d)      # Γ: no translation phases
    analytic = Wannier.orbital_reps(nnkp, ops)
    for M in (d, a -> Matrix(isym.orbital_reps[a].D), a -> Matrix(analytic[a].D))
        @test all(norm(M(a) * M(b) - σ(a, b) * M(unitary[product(a, b)])) < 1.0e-4 * size(M(a), 1) for a in unitary, b in unitary)
    end
end

@testitem "_projection_combination: subsets, rotated axes, hybrids" begin
    using LinearAlgebra, WannierIO
    orbital(center, l, m; zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0], n = 1, α = 1.0) =
        WannierIO.HydrogenOrbital(; center, n, l, m, α, zaxis, xaxis)
    site, other = [0.0, 0.0, 0.0], [0.5, 0.5, 0.5]
    projections = [[orbital(site, 0, 1)]; [orbital(site, 1, m) for m in 1:3]; [orbital(other, 1, m) for m in 1:3]]
    # a subset selects columns
    C = Wannier._projection_combination(projections, [projections[3], projections[1]])
    @test C ≈ [0 1; 0 0; 1 0; 0 0; 0 0; 0 0; 0 0] atol = 1.0e-12
    # a p shell in rotated local axes is an orthogonal recombination of the shell
    rotated = [orbital(site, 1, m; zaxis = [1.0, 0.0, 0.0], xaxis = [0.0, 1.0, 0.0]) for m in 1:3]
    C = Wannier._projection_combination(projections, rotated)
    @test all(iszero, C[[1, 5, 6, 7], :])
    @test C[2:4, :]' * C[2:4, :] ≈ I atol = 1.0e-10
    # sp3 hybrids (l = -3) combine s and p of one site; four of them are orthonormal
    sp3 = [orbital(site, -3, m) for m in 1:4]
    C = Wannier._projection_combination(projections, sp3)
    @test C[1:4, :]' * C[1:4, :] ≈ I atol = 1.0e-10
    @test all(iszero, C[5:7, :])
    # not in the span: a d orbital, a different center, a different radial function
    @test_throws ArgumentError Wannier._projection_combination(projections, [orbital(site, 2, 1)])
    @test_throws ArgumentError Wannier._projection_combination(projections, [orbital([0.25, 0.0, 0.0], 0, 1)])
    @test_throws ArgumentError Wannier._projection_combination(projections, [orbital(site, 0, 1; n = 2)])
end

@testitem "_projection_combination: AtomicOrbitals of two radial shells" begin
    using LinearAlgebra
    using WannierIO: WannierIO, AtomicOrbital
    site = [0.0, 0.0, 0.0]
    shell(l, radial; species = "Si") = [
        AtomicOrbital(;
            center = site, atom = 1, species, radial, l, label = "m= $m",
            coefficients = reshape(ComplexF64.(1:(2l + 1) .== m), :, 1),
        ) for m in 1:(2l + 1)
    ]
    # 3s, 3p and a second p shell (4p) on one atom
    projections = [shell(0, 1); shell(1, 2); shell(1, 3)]
    # a subset keeps the radial shell apart: 4p is columns 5:7, not 2:4
    C = Wannier._projection_combination(projections, shell(1, 3))
    @test C ≈ [zeros(4, 3); I(3)] atol = 1.0e-12
    # a rotation inside one shell
    px, py = projections[3], projections[4]
    mixed = AtomicOrbital(;
        center = site, atom = 1, species = "Si", radial = 2, l = 1, label = "",
        coefficients = (px.coefficients .+ py.coefficients) ./ sqrt(2),
    )
    C = Wannier._projection_combination(projections, [mixed])
    @test C ≈ [0, 0, 1, 1, 0, 0, 0] ./ sqrt(2) atol = 1.0e-12
    # outside the superset: another radial key, another species, a hydrogen-like orbital
    @test_throws ArgumentError Wannier._projection_combination(projections, shell(1, 4))
    @test_throws ArgumentError Wannier._projection_combination(projections, shell(1, 2; species = "Ge"))
    hydrogen = WannierIO.HydrogenOrbital(; center = site, n = 1, l = 0, m = 1, α = 1.0, zaxis = [0.0, 0, 1], xaxis = [1.0, 0, 0])
    @test_throws ArgumentError Wannier._projection_combination(projections, [hydrogen])
end

# The relativistic orbitals of a shell are complex combinations of its spinor
# projections: one `.amn` of p ⊗ ½ serves p1/2 and p3/2 targets.
@testitem "_projection_combination: spinor projections and relativistic orbitals" begin
    using LinearAlgebra, WannierIO
    site, other = [0.0, 0.0, 0.0], [0.5, 0.5, 0.5]
    spinor(center, l, m, spin; zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0], spin_qaxis = zaxis) =
        WannierIO.SpinorHydrogenOrbital(; center, n = 1, l, m, α = 1.0, zaxis, xaxis, spin, spin_qaxis)
    rel(center, l, j, mj; kw...) = RelativisticHydrogenOrbital(; center, n = 1, l, j, mj, kw...)
    projections = [[spinor(site, 0, 1, s) for s in (1, -1)]; [spinor(site, 1, m, s) for m in 1:3 for s in (1, -1)]; [spinor(other, 1, m, s) for m in 1:3 for s in (1, -1)]]
    coupled = [[rel(site, 1, 1 // 2, mj) for mj in (1 // 2, -1 // 2)]; [rel(site, 1, 3 // 2, mj) for mj in (3 // 2):-1:(-3 // 2)]]
    C = Wannier._projection_combination(projections, coupled)
    @test eltype(C) <: Complex && size(C) == (14, 6)
    @test all(iszero, C[[1, 2, 9, 10, 11, 12, 13, 14], :])
    # the Clebsch-Gordan rotation of the p shell is unitary and is the matrix
    # of `_spinor_coefficients` in the (mr, σ) basis of the projections
    @test C[3:8, :]' * C[3:8, :] ≈ I atol = 1.0e-10
    @test C[3:8, :] ≈ reduce(hcat, [vec(transpose(Wannier._spinor_coefficients(o)[1])) for o in coupled]) atol = 1.0e-10
    # a relativistic s1/2 pair is the s ⊗ ½ pair, a subset selects columns, a
    # spinor along another axis combines up and down
    @test Wannier._projection_combination(projections, [rel(site, 0, 1 // 2, mj) for mj in (1 // 2, -1 // 2)])[1:2, :] ≈ I atol = 1.0e-10
    @test Wannier._projection_combination(projections, [projections[12]])[12, 1] ≈ 1
    Cx = Wannier._projection_combination(projections, [spinor(site, 0, 1, 1; spin_qaxis = [1.0, 0.0, 0.0])])
    @test abs2(Cx[1, 1]) ≈ 0.5 && abs2(Cx[2, 1]) ≈ 0.5
    # the same works from relativistic projections, and across the two sites
    both = Wannier._projection_combination(coupled, [spinor(site, 1, m, s) for m in 1:3 for s in (1, -1)])
    @test both' * both ≈ I atol = 1.0e-10
    @test Wannier._projection_combination(projections, [rel(other, 1, 3 // 2, 1 // 2)])[9:14, 1] |> norm ≈ 1
    # not in the span: a d3/2 orbital, a wrong center, scalar candidates
    @test_throws ArgumentError Wannier._projection_combination(projections, [rel(site, 2, 3 // 2, 1 // 2)])
    @test_throws ArgumentError Wannier._projection_combination(projections, [rel([0.25, 0.0, 0.0], 1, 1 // 2, 1 // 2)])
    @test_throws ArgumentError Wannier._projection_combination(projections, [WannierIO.HydrogenOrbital(; center = site, n = 1, l = 0, m = 1, α = 1.0, zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0])])
end

# Two shells of one site: orbitals that differ only in their radial label are
# distinct trial functions, so D is block diagonal in the shells (before this,
# two s-like spinors on one site gave a non-unitary D).
@testitem "orbital_reps: shells of different radial functions are orthogonal" begin
    using LinearAlgebra
    using Wannier.AnalyticModels
    const AM = Wannier.AnalyticModels

    lattice = AM.qhz_lattice(QiHughesZhang())
    symops = AM.qhz_symops(Symbol("Pm-3m"))
    orbital(n, spin) = WannierIO.SpinorHydrogenOrbital(;
        center = AM.QHZ_ORIGIN, n, l = 0, m = 1, α = 1.0, zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0],
        spin, spin_qaxis = [0.0, 0.0, 1.0],
    )
    two_shells = [orbital(n, spin) for n in (1, 2) for spin in (1, -1)]
    reps = Wannier.orbital_reps(two_shells, symops, lattice)
    T = Matrix(Wannier._TIME_REVERSAL_SPIN)
    for (op, rep) in zip(symops, reps)
        @test rep.D' * rep.D ≈ I
        @test iszero(rep.D[1:2, 3:4]) && iszero(rep.D[3:4, 1:2])
        # both shells are even s-spinors: each block is the `u` of the operation
        u = op.time_reversal ? T * conj(Matrix(op.u)) : Matrix(op.u)
        @test rep.D[1:2, 1:2] ≈ u
        @test rep.D[3:4, 3:4] ≈ u
    end
    # the same two shells with one radial label still throw
    one_shell = [orbital(1, spin) for _ in 1:2 for spin in (1, -1)]
    @test_throws ArgumentError Wannier.orbital_reps(one_shell, symops, lattice)
end

# Spin-orbit eigenstate orbitals: the j = 1/2 doublet of any l transforms with
# the SU(2) matrix of the operation times (−1)^l under inversion and time
# reversal, j = 3/2 is the four-dimensional irrep, and the coupled p shell is
# the Clebsch–Gordan rotation of the product (Y_lm χ) shell.
@testitem "orbital_reps: RelativisticHydrogenOrbital" setup = [OrbitalRepsData] begin
    using LinearAlgebra
    using Wannier.AnalyticModels
    const AM = Wannier.AnalyticModels

    lattice = AM.qhz_lattice(QiHughesZhang())
    symops = AM.qhz_symops(Symbol("Pm-3m"))
    unitary = [ig for (ig, op) in enumerate(symops) if !op.time_reversal]
    origin = [0.0, 0.0, 0.0]
    rel(l, j, mj; kw...) = RelativisticHydrogenOrbital(; center = origin, n = 1, l, j, mj, kw...)
    sp(l, m, spin; zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0]) = WannierIO.SpinorHydrogenOrbital(;
        center = origin, n = 1, l, m, α = 1.0, zaxis, xaxis, spin, spin_qaxis = zaxis,
    )
    sign(op) = det(op.W) * (op.time_reversal ? -1 : 1)

    s12 = [sp(0, 1, 1), sp(0, 1, -1)]
    p12 = [rel(1, 1 // 2, mj) for mj in (1 // 2, -1 // 2)]
    p32 = [rel(1, 3 // 2, mj) for mj in (3 // 2, 1 // 2, -1 // 2, -3 // 2)]
    d32 = [rel(2, 3 // 2, mj) for mj in (3 // 2, 1 // 2, -1 // 2, -3 // 2)]
    f52 = [rel(3, 5 // 2, mj) for mj in (5 // 2):-1:(-5 // 2)]
    D_s12 = orbital_reps(s12, symops, lattice)
    D_p12 = orbital_reps(p12, symops, lattice)
    for D in (D_p12, orbital_reps(p32, symops, lattice), orbital_reps(d32, symops, lattice), orbital_reps(f52, symops, lattice))
        @test unitarity_error(D) < 1.0e-12
        @test closure_error(symops, D) < 1.0e-12
    end
    # p1/2 = (−1)^l s1/2, entrywise (same spin basis, Condon–Shortley phases)
    @test maximum(norm(b.D - sign(op) * a.D) for (op, a, b) in zip(symops, D_s12, D_p12)) < 1.0e-12
    # characters of C4z: j = 1/2 gives 2cos(π/4) = √2, j = 3/2 gives 0, so the
    # product p shell (√2) splits as p1/2 ⊕ p3/2
    ic4 = findfirst(op -> op.W == [0 -1 0; 1 0 0; 0 0 1] && !op.time_reversal, symops)
    @test tr(D_p12[ic4].D) ≈ sqrt(2)
    @test abs(tr(orbital_reps(p32, symops, lattice)[ic4].D)) < 1.0e-12
    @test abs(tr(orbital_reps(d32, symops, lattice)[ic4].D)) < 1.0e-12
    # the coupled p shell is the Clebsch–Gordan rotation C of the product shell
    product = [sp(1, m, spin) for m in 1:3 for spin in (1, -1)]
    D_product = orbital_reps(product, symops, lattice)
    coupled = vcat(p12, p32)
    D_coupled = orbital_reps(coupled, symops, lattice)
    C = reduce(hcat, [vec(transpose(Wannier._spinor_coefficients(o)[1])) for o in coupled])
    @test norm(C' * C - I) < 1.0e-12
    @test maximum(norm(Matrix(d.D) - C' * dp.D * (op.time_reversal ? conj(C) : C)) for (op, d, dp) in zip(symops, D_coupled, D_product)) < 1.0e-12

    # local axes: the pair quantized along [111] is unitarily equivalent (same
    # characters of the unitary operations) and keeps the (−1)^l relation to an
    # s1/2 pair with the same axes
    axes = (zaxis = [1.0, 1.0, 1.0], xaxis = [1.0, -1.0, 0.0])
    p12r = [rel(1, 1 // 2, mj; axes...) for mj in (1 // 2, -1 // 2)]
    s12r = [rel(0, 1 // 2, mj; axes...) for mj in (1 // 2, -1 // 2)]
    D_p12r = orbital_reps(p12r, symops, lattice)
    D_s12r = orbital_reps(s12r, symops, lattice)
    @test unitarity_error(D_p12r) < 1.0e-12
    @test maximum(abs(tr(D_p12r[ig].D) - tr(D_p12[ig].D)) for ig in unitary) < 1.0e-12
    @test maximum(norm(b.D - sign(op) * a.D) for (op, a, b) in zip(symops, D_s12r, D_p12r)) < 1.0e-12
    # a relativistic s1/2 pair is the product s pair of the same quantization axis
    # (up to the phase convention of pw2wannier90's `spinor`): equal characters
    @test maximum(abs(tr(D_s12r[ig].D) - tr(D_s12[ig].D)) for ig in unitary) < 1.0e-12

    # mixed shells: s1/2 (product form) ⊕ p1/2 (relativistic), the basis of the
    # Qi-Hughes-Zhang model, D(Θ) = diag(1, −1) ⊗ (−iσ_y)
    mixed = orbital_reps(vcat(s12, p12), symops, lattice)
    iΘ = findfirst(op -> op.W == I && op.time_reversal, symops)
    @test mixed[iΘ].D ≈ kron([1 0; 0 -1], Matrix(Wannier._TIME_REVERSAL_SPIN))
    @test_throws ArgumentError orbital_reps(vcat(s12, [WannierIO.HydrogenOrbital(; center = origin, n = 1, l = 0, m = 1, α = 1.0, zaxis = [0.0, 0.0, 1.0], xaxis = [1.0, 0.0, 0.0])]), symops, lattice)

    # invalid quantum numbers
    @test_throws ArgumentError rel(1, 5 // 2, 1 // 2)
    @test_throws ArgumentError rel(0, -1 // 2, 1 // 2)
    @test_throws ArgumentError rel(1, 3 // 2, 5 // 2)
    @test_throws ArgumentError rel(1, 3 // 2, 1 // 1)
    @test_throws ArgumentError rel(-1, 1 // 2, 1 // 2)
    @test_throws ArgumentError rel(4, 7 // 2, 1 // 2)
end

# The atom_proj projectors of pw2wannier90 (`prefix.orb`, `WannierIO.AtomicOrbital`)
# carry their coefficients c[mr, s] in the Cartesian real harmonics: the same
# functions written as AtomicOrbitals must give the same representations.
@testitem "orbital_reps: AtomicOrbital" begin
    using LinearAlgebra
    using WannierIO: WannierIO, AtomicOrbital
    using Wannier.AnalyticModels
    AM = Wannier.AnalyticModels

    lattice = AM.qhz_lattice(QiHughesZhang())
    symops = AM.qhz_symops(Symbol("Pm-3m"))
    @test any(op -> op.time_reversal, symops)
    origin = [0.0, 0.0, 0.0]
    z, x = [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]
    atomic(o, c; radial = o.n) = AtomicOrbital(;
        center = o.center, atom = 1, species = "X", radial, l = o.l, label = "", coefficients = c,
    )
    from_spinor(o; kw...) = atomic(o, Wannier._spinor_coefficients(o)[o.l]; kw...)

    # spinless real harmonics, including a rotated d shell
    scalar = [
        WannierIO.HydrogenOrbital(; center = origin, n = 1, l, m, α = 1.0, zaxis = z, xaxis = x)
            for l in 0:2 for m in 1:(2l + 1)
    ]
    as_atomic = [atomic(o, reshape(Wannier._scalar_coefficients(o)[o.l], :, 1)) for o in scalar]
    @test orbital_reps_mismatch(orbital_reps(as_atomic, symops, lattice), orbital_reps(scalar, symops, lattice)) < 1.0e-12

    # spinors: real harmonics times spin, and the complex |l j m_j> spinors of a
    # spin-orbit pseudopotential, under the antiunitary operations too
    spinor = [
        WannierIO.SpinorHydrogenOrbital(; center = origin, n = 1, l = 1, m, α = 1.0, zaxis = z, xaxis = x, spin, spin_qaxis = z)
            for m in 1:3 for spin in (1, -1)
    ]
    @test orbital_reps_mismatch(
        orbital_reps(from_spinor.(spinor), symops, lattice), orbital_reps(spinor, symops, lattice)
    ) < 1.0e-12
    relativistic = [
        RelativisticHydrogenOrbital(; center = origin, n = 1, l = 1, j, mj)
            for j in (1 // 2, 3 // 2) for mj in j:-1:(-j)
    ]
    @test orbital_reps_mismatch(
        orbital_reps(from_spinor.(relativistic), symops, lattice), orbital_reps(relativistic, symops, lattice)
    ) < 1.0e-12

    # shells of one atom with different radial keys do not mix; equal keys do
    s_shell = [
        WannierIO.SpinorHydrogenOrbital(; center = origin, n = 1, l = 0, m = 1, α = 1.0, zaxis = z, xaxis = x, spin, spin_qaxis = z)
            for spin in (1, -1)
    ]
    two_shells = [from_spinor(o; radial) for radial in (1, 2) for o in s_shell]
    for rep in orbital_reps(two_shells, symops, lattice)
        @test iszero(rep.D[1:2, 3:4]) && iszero(rep.D[3:4, 1:2])
    end
    one_key = [from_spinor(o; radial = 1) for _ in 1:2 for o in s_shell]
    @test_throws ArgumentError orbital_reps(one_key, symops, lattice)
    # spinor and spinless projectors cannot be mixed
    @test_throws ArgumentError orbital_reps([as_atomic[1], two_shells[1]], symops, lattice)
end

@testitem "read_w90_ibz: centers and orbital representations from prefix.orb" begin
    using WannierIO: WannierIO, AtomicOrbital
    using Wannier.Datasets
    prefix = joinpath(dataset"Si2_hse", "Si2")
    nnkp = WannierIO.read_nnkp(joinpath(dataset"Si2_hse", "outputs", "Si2.nnkp"))
    win = WannierIO.read_win("$prefix.win")
    mktempdir() do directory
        target = joinpath(directory, "Si2")
        for extension in ("isym", "iamn", "win", "ieig", "immn")
            symlink("$prefix.$extension", "$target.$extension")
        end
        symlink(joinpath(dataset"Si2_hse", "outputs", "Si2.nnkp"), "$target.nnkp")
        reference = read_w90_ibz(target)
        rm("$target.nnkp")
        # atom_proj: wannier90 writes an empty projection block (auto_projections)
        blocks = NamedTuple(f => getfield(nnkp, f) for f in fieldnames(WannierIO.Nnkp))
        WannierIO.write_nnkp(
            "$target.nnkp", WannierIO.Nnkp(;
                merge(blocks, (; projections = WannierIO.HydrogenOrbital[], auto_projections = length(nnkp.projections)))...
            ),
        )
        @test isempty(WannierIO.read_nnkp("$target.nnkp").projections)
        # without .orb there is nothing to build the representations from
        sm = @test_logs (:warn, r"no .orb file") match_mode = :any read_w90_ibz(
            target; centers = reference.constraint.wannier_symmetry.centers
        )
        @test sm.constraint.wannier_symmetry.orbital_reps == WannierIO.read_isym("$prefix.isym").orbital_reps
        # the same s, p projectors as an .orb file, at full precision
        centers = snap_centers(Wannier.projection_centers(nnkp), win["atoms_frac"])
        orbitals = [
            AtomicOrbital(;
                center, atom = center == centers[1] ? 1 : 2, species = "Si", radial = p.n, p.l,
                label = "m=$(p.m)", coefficients = reshape(ComplexF64.(Wannier._scalar_coefficients(p)[p.l]), :, 1),
            ) for (p, center) in zip(nnkp.projections, centers)
        ]
        WannierIO.write_orb("$target.orb", WannierIO.Orb(["test"], false, orbitals))
        sm = read_w90_ibz(target)
        @test sm.constraint.wannier_symmetry.centers ≈ reference.constraint.wannier_symmetry.centers
        @test orbital_reps_mismatch(
            sm.constraint.wannier_symmetry.orbital_reps, reference.constraint.wannier_symmetry.orbital_reps
        ) < 1.0e-12
        @test sm.gauges ≈ reference.gauges
    end
end
