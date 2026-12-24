@testitem "GaAs SOC: pseudo-atomic projectors, l and j bases, projectability" begin
    # Fréchet SAWFs of GaAs with spin–orbit coupling from the Wannier90
    # projections (l basis) and the pseudo-atomic orbitals of atom_proj (j
    # basis); docs/literate/examples/sawf_gaas.jl shows the same quantities
    # with prose. Both must agree with reference/ in the artifact.
    using Wannier.Datasets, LinearAlgebra, DelimitedFiles, TOML, QuantumEspressoIO
    dir = dataset"GaAs_soc"
    reference_dir = joinpath(dir, "reference")
    config = TOML.parsefile(joinpath(reference_dir, "config.toml"))
    solver = (;
        max_iter = config["solver"]["max_iter"], g_tol = config["solver"]["g_tol"],
        f_tol = 0, spread_tol = 0, show_every = 0,
    )
    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    win = read_win(joinpath(dir, "GaAs.win"))

    sm_l = read_w90_ibz(joinpath(dir, "GaAs"))
    sm_j = read_w90_ibz(joinpath(dir, "atom_proj", "GaAs"))
    @test n_kpoints(sm_l) == 29 && n_wannier(sm_l) == n_wannier(sm_j) == 16
    # without nnkp projections the centers and the exact representations come from the .orb
    orb = read_orb(joinpath(dir, "atom_proj", "GaAs.orb"))
    @test sm_j.constraint.wannier_symmetry.centers == [o.center for o in orb.orbitals]
    isym = read_isym(joinpath(dir, "atom_proj", "GaAs.isym"))
    @test orbital_reps_mismatch(sm_j.constraint.wannier_symmetry.orbital_reps, isym.orbital_reps) < 1.0e-12

    sm_j_energy = set_disentanglement_states!(
        read_w90_ibz(joinpath(dir, "atom_proj", "GaAs")); dis_froz_max = win["dis_froz_max"]
    )
    models = (; lbasis = sm_l, atom_proj_energy = sm_j_energy, atom_proj = sm_j)
    gauges = map(sm -> localize(sm, Frechet(); solver...), models)
    spreads = map((sm, U) -> evaluate(sm, Frechet(), U), models, gauges)
    reference = read_table(joinpath(reference_dir, "spreads.csv"))
    for name in keys(models)
        i = findfirst(==(String(name)), reference.method)
        @test isapprox(spreads[name].Ω, reference.omega_F_A2[i]; rtol = 1.0e-8)
        @test extrema(vec(sum(models[name].frozen_states; dims = 1))) == (reference.frozen_min[i], reference.frozen_max[i])
        @test covariance_residual(gauges[name], models[name]) < 1.0e-10
    end
    # one Wannier subspace in two bases with the same window
    @test abs(spreads.lbasis.Ω - spreads.atom_proj_energy.Ω) < 1.0e-9
    Ul, Uj = gauges.lbasis, gauges.atom_proj_energy
    @test maximum(norm(Ul[:, :, k] * Ul[:, :, k]' - Uj[:, :, k] * Uj[:, :, k]') for k in axes(Ul, 3)) < 1.0e-6
    @test abs(sum(spreads.lbasis.ω[3:8]) - sum(spreads.atom_proj_energy.ω[3:8])) < 1.0e-8
    @test maximum(spreads.atom_proj_energy.ω[3:8]) - minimum(spreads.atom_proj_energy.ω[3:8]) > 1.0e-2

    # the on-site Hamiltonian is diagonal in the j basis only; p-shell splittings
    onsite = read_table(joinpath(reference_dir, "onsite.csv"))
    ls = (;
        lbasis = [p.l for p in read_nnkp(joinpath(dir, "GaAs.nnkp")).spinor_projections],
        atom_proj_energy = [o.l for o in orb.orbitals], atom_proj = [o.l for o in orb.orbitals],
    )
    for name in keys(models)
        tb = TightBindingModel(models[name], gauges[name]; centers = :target)
        H0 = tb.operators.hamiltonian.coefficients[:, :, findfirst(iszero, tb.Rspace.vectors)]
        centers = models[name].constraint.wannier_symmetry.centers
        for (atom, τ) in win["atoms_frac"]
            site = findall(c -> norm(c - τ - round.(c - τ)) < 1.0e-6, centers)
            p = filter(n -> ls[name][n] == 1, site)
            ε = eigvals(Hermitian(H0[p, p]))
            block = H0[site, site]
            offdiagonal = norm(block - Diagonal(diag(block)))
            i = findfirst(j -> onsite.method[j] == String(name) && onsite.atom[j] == atom, eachindex(onsite.method))
            @test isapprox(sum(ε[3:6]) / 4 - sum(ε[1:2]) / 2, onsite.splitting_eV[i]; atol = 1.0e-7)
            @test name === :lbasis ? offdiagonal > 0.1 : offdiagonal < 1.0e-10
        end
    end

    # bands along the DFT path
    E_dft = QuantumEspressoIO.read_pw_xml(joinpath(reference_dir, "dft.xml")).eigenvalues
    path = read_table(joinpath(reference_dir, "path.csv"))
    points = Wannier.Vec3.(path.kx, path.ky, path.kz)
    rms = read_table(joinpath(reference_dir, "rms.csv"))
    excluded = length(win["exclude_bands"])
    for name in keys(models)
        E = interpolate(TightBindingModel(models[name], gauges[name]; centers = :target), BandEnergy(), points).band_energy
        for cutoff in ("valence", "conduction")
            i = findfirst(j -> rms.method[j] == String(name) && rms.cutoff[j] == cutoff, eachindex(rms.method))
            r = band_energy_residual(E, E_dft; bands = (excluded + 1):size(E_dft, 1), window = (-Inf, rms.cutoff_eV[i]))
            @test isapprox(1000 * r.rms, rms.rms_meV[i]; rtol = 1.0e-5)
            @test round(Int, r.weight) == rms.states[i]
        end
    end
    @test all(<(10), rms.rms_meV)   # a few meV for every interpolant and cutoff

    # spin of the projectability-disentangled SAWF from the IBZ run (.ispn)
    spin_ref = read_table(joinpath(reference_dir, "spin.csv"))
    spin_value(name) = spin_ref.value[findfirst(==(name), spin_ref.quantity)]
    spin_ibz = BlochOperator(read_spn(joinpath(dir, "GaAs.ispn")))
    @test size(spin_ibz.values) == (40, 40, 3, 29)
    tb = TightBindingModel(
        sm_j, gauges.atom_proj; centers = :target, operators = (; spin = reconstruct_bloch_operator(spin_ibz, sm_j))
    )
    # frozen multiplets on the mesh, matched by energy to the interpolated bands
    kpoints_ibz = sm_j.constraint.kpoint_stars.kpoints_ibz
    mesh = interpolate(tb, (BandEnergy(), SpinExpectation()), kpoints_ibz)
    mismatch = maximum(eachindex(kpoints_ibz)) do iki
        E = sm_j.eigenvalues[:, iki]
        maximum(findall(sm_j.frozen_states[:, iki]); init = 0.0) do n
            dft = findall(m -> abs(E[m] - E[n]) < 1.0e-5, eachindex(E))
            interpolated = findall(m -> abs(mesh.band_energy[m, iki] - E[n]) < 1.0e-5, axes(mesh.band_energy, 1))
            @test length(interpolated) == length(dft)
            S_dft = [sum(real(spin_ibz.values[m, m, α, iki]) for m in dft) for α in 1:3]
            norm(vec(sum(mesh.spin_expectation[:, interpolated, iki]; dims = 2)) - S_dft)
        end
    end
    @test mismatch < 1.0e-8 && spin_value("frozen_spin_mismatch") < 1.0e-8
    # Dresselhaus splitting along Γ-K within splitting_kmax of Γ, against DFT
    lattice = real_lattice(sm_j)
    a = sqrt(2) * norm(lattice[:, 1])
    labels = String.(path.label)
    segment = filter(findlast(==("K"), labels):findlast(==("Γ"), labels)) do i
        norm(inv(lattice') * points[i] * a) <= config["spin"]["splitting_kmax"] + 1.0e-9
    end
    E = interpolate(tb, BandEnergy(), points[segment]).band_energy
    error_cb = maximum(abs, (E[10, :] - E[9, :]) - (E_dft[excluded + 10, segment] - E_dft[excluded + 9, segment]))
    @test isapprox(1000 * error_cb, spin_value("conduction_splitting_error_meV"); rtol = 1.0e-5)
    @test 1000 * error_cb < 2
    # the conduction spin texture on a ring follows the Dresselhaus vector
    r = config["spin"]["ring_radius"]
    θs = range(0, 2π; length = 25)[1:(end - 1)]
    ring_k = [r .* [cos(θ), sin(θ), 0.0] for θ in θs]
    ring = interpolate(tb, (BandEnergy(), SpinExpectation()), [Wannier.Vec3((lattice' * u / a)...) for u in ring_k])
    alignment = minimum(eachindex(ring_k)) do i
        k = ring_k[i]
        g = [k[1] * (k[2]^2 - k[3]^2), k[2] * (k[3]^2 - k[1]^2), k[3] * (k[1]^2 - k[2]^2)]
        norm(g) < 1.0e-3 * r^3 && return 1.0
        s = ring.spin_expectation[:, 9, i]
        abs(dot(s, g)) / (norm(s) * norm(g))
    end
    @test isapprox(alignment, spin_value("texture_min_abs_cosine"); atol = 1.0e-6)
    @test alignment > 0.99
end
