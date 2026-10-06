@testmodule CsSnI3Data begin
    # Band representations of an entangled window: cubic CsSnI3 (Pm-3m), the
    # smallest band representation containing the frozen gap edges (Sn 5s +
    # 5p, 4 WFs) against the 12- and 13-orbital bases, all built from one
    # superset of atomic projections. The tutorial
    # docs/literate/examples/tqc_cssni3.jl shows the same with prose.
    using Wannier, Wannier.Datasets, WannierIO, DelimitedFiles
    import Crystalline, Spglib
    export root, prefix, superset, setting, WINDOW, CANDIDATES, candidate_model, irrep_string
    export read_table, feasibility, spreads, decomposition

    root = dataset"CsSnI3"
    reference_dir = joinpath(root, "reference")
    prefix(mesh, target = "atomic") = joinpath(root, "k$mesh", target, "CsSnI3")
    superset(mesh) = read_w90_ibz(prefix(mesh); orthonormalize_projections = false)
    win = read_win(prefix(4) * ".win")
    setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
    irrep_string(irreps) = join([(m == 1 ? "" : string(m)) * label for (label, m) in irreps], "+")
    const WINDOW = (-6.0, 9.0)
    const CANDIDATES = [
        (name = "Sn_sp", frozen = (3.0, 5.6), dimension = nothing),
        (name = "Ip_Snp", frozen = (-1.0, 5.6), dimension = 12),
        (name = "Sn_sp_Ip", frozen = (-6.0, 5.6), dimension = nothing),
    ]
    function candidate_model(mesh, c)
        sm = superset(mesh)
        bands = bloch_irreps(sm, setting; window = WINDOW)
        combination = only(decompose_band_representation(bands; c.frozen, c.dimension))
        orbitals = suggest_projections(combination, setting)
        projections = read_nnkp(prefix(mesh) * ".nnkp").projections
        model = SymmetricModel(sm, projections, orbitals)
        set_disentanglement_states!(
            model; dis_win_min = WINDOW[1], dis_win_max = WINDOW[2], dis_froz_min = c.frozen[1], dis_froz_max = c.frozen[2],
        )
        return model, combination
    end

    function read_table(path)
        data, header = readdlm(path, ','; header = true)
        return (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    end
    feasibility = read_table(joinpath(reference_dir, "feasibility.csv"))
    spreads = read_table(joinpath(reference_dir, "spreads.csv"))
    decomposition = read_table(joinpath(reference_dir, "decomposition.csv"))
end

@testitem "CsSnI3: irreps of the window and band representations of the frozen windows" setup = [CsSnI3Data] begin
    @test setting.spacegroup_number == 221
    @test setting.atom_wyckoff == ["1a", "1b", "3c", "3c", "3c"]
    sm = superset(4)
    # a fixed band count cuts a multiplet at the top of the window
    @test_throws ArgumentError bloch_irreps(sm, setting)
    bands = bloch_irreps(sm, setting; window = WINDOW)
    @test Set(bands.klabels) == Set(["Γ", "X", "M", "R"])
    counts = Dict(k => sum(length(m.bands) for m in ms) for (k, ms) in zip(bands.klabels, bands.multiplets))
    @test bands.dimension == minimum(values(counts)) && counts["Γ"] == 19
    # the gap: R2- singlet (VBM, band 10) and the R5+ triplet (CBM, Sn 5p)
    iR = findfirst(==("R"), bands.klabels)
    mR = bands.multiplets[iR]
    vbm = findfirst(m -> m.bands == 10:10, mR)
    @test mR[vbm].irreps == ["R₂⁻" => 1] && mR[vbm + 1].irreps == ["R₅⁺" => 1] && mR[vbm + 1].bands == 11:13
    @test 3.7 < mR[vbm].energy < 3.85 && 4.15 < mR[vbm + 1].energy < 4.35
    # at Γ bands 11-13 are Cs 5d, the Sn 5p triplet (Γ4-) lies above them
    iΓ = findfirst(==("Γ"), bands.klabels)
    mΓ = bands.multiplets[iΓ]
    @test [(m.bands, irrep_string(m.irreps)) for m in mΓ if first(m.bands) in 11:13] == [(11:11, "Γ₁⁺"), (12:13, "Γ₃⁺")]

    # the valence bands are I 5p + Sn 5s; the 13 lowest bands are no band representation
    valence = decompose_band_representation(bloch_irreps(sm, setting; bands = 1:10))
    @test string.(valence) == ["(3c|A₂ᵤ) + (3c|Eᵤ) + (1b|A₁g) [10 bands]"]
    @test isempty(decompose_band_representation(bloch_irreps(sm, setting; bands = 1:13)))

    # the smallest band representation containing each frozen window
    expected = Dict(
        "Sn_sp" => "(1b|A₁g) + (1b|T₁ᵤ) [4 bands]",
        "Ip_Snp" => "(3c|A₂ᵤ) + (3c|Eᵤ) + (1b|T₁ᵤ) [12 bands]",
        "Sn_sp_Ip" => "(3c|A₂ᵤ) + (3c|Eᵤ) + (1b|A₁g) + (1b|T₁ᵤ) [13 bands]",
    )
    for c in CANDIDATES
        combos = decompose_band_representation(bands; c.frozen, c.dimension)
        @test string.(combos) == [expected[c.name]]
    end
    # all band representations between the gap edges and 13 orbitals, as the reference
    all_combinations = decompose_band_representation(bands; frozen = (3.0, 5.6), dimension = 4:13, max_solutions = 1000)
    rows = (decomposition.mesh .== 4) .& (decomposition.candidate .== "gap_edges_4_13")
    @test [join(string.(c.terms), " + ") for c in all_combinations] == String.(decomposition.combination[rows])
    @test issorted([c.dimension for c in all_combinations])
    @test count(c -> c.dimension == 4, all_combinations) == 1
    # identical on every mesh
    for mesh in (6, 8, 12), c in CANDIDATES
        combos = decompose_band_representation(bloch_irreps(superset(mesh), setting; window = WINDOW); c.frozen, c.dimension)
        @test string.(combos) == [expected[c.name]]
    end
end

@testitem "CsSnI3: candidate models from the superset, feasibility, cross-check" setup = [CsSnI3Data] begin
    using LinearAlgebra
    sm_sp, combination = candidate_model(4, CANDIDATES[1])
    @test Wannier.n_wannier(sm_sp) == 4 && Wannier.n_bands(sm_sp) == 28
    @test combination.dimension == 4
    @test maximum(vec(sum(sm_sp.frozen_states; dims = 1))) == 4
    @test covariance_residual(sm_sp.gauges, sm_sp) < 1.0e-8
    # the pw2wannier90 files of the same projections give the same start
    sm_p2w = read_w90_ibz(prefix(4, "Sn_sp"))
    set_disentanglement_states!(sm_p2w; dis_win_min = WINDOW[1], dis_win_max = WINDOW[2], dis_froz_min = 3.0, dis_froz_max = 5.6)
    @test sm_p2w.frozen_states == sm_sp.frozen_states
    @test maximum(abs, sm_sp.gauges - sm_p2w.gauges) < 1.0e-6
    @test spread(Wannier.Model(sm_sp)).Ω ≈ spread(Wannier.Model(sm_p2w)).Ω atol = 1.0e-6

    for i in eachindex(feasibility.mesh)
        mesh, name = Int(feasibility.mesh[i]), String(feasibility.candidate[i])
        c = CANDIDATES[findfirst(c -> c.name == name, CANDIDATES)]
        model, _ = candidate_model(mesh, c)
        report = wannier_feasibility(model)
        @test isfeasible(report) == (feasibility.feasible[i] == "true" || feasibility.feasible[i] == true)
        nfrozen = vec(sum(model.frozen_states; dims = 1))
        @test extrema(nfrozen) == (Int(feasibility.frozen_min[i]), Int(feasibility.frozen_max[i]))
    end
end

@testitem "CsSnI3: spreads of the shipped gauges and interpolation of the frozen bands" setup = [CsSnI3Data] begin
    using QuantumEspressoIO: read_pw_xml
    qe = read_pw_xml(joinpath(root, "outputs", "qe_bands.xml"))
    E_dft = qe.eigenvalues[13:end, :]
    sm = superset(4)
    kpath = KPath(
        reciprocal_lattice(real_lattice(sm)), map(Vector{Float64}, qe.kpoints),
        [1, 41, 81, 137, 206, 262, 263, 303], ["Γ", "X", "M", "Γ", "R", "X", "M", "R"],
    )
    # one-to-one match of the frozen DFT states to a block of interpolated bands, as reference/generate.jl
    function frozen_window_error(E_tb, frozen)
        errors = Float64[]
        for ik in axes(E_dft, 2)
            inside = [E_dft[n, ik] for n in axes(E_dft, 1) if frozen[1] <= E_dft[n, ik] <= frozen[2]]
            m = length(inside)
            m == 0 && continue
            tb = sort(E_tb[:, ik])
            best = argmin(j -> sum(abs, view(tb, j:(j + m - 1)) .- inside), 1:(length(tb) - m + 1))
            append!(errors, abs.(view(tb, best:(best + m - 1)) .- inside))
        end
        return sqrt(sum(abs2, errors) / length(errors)), maximum(errors)
    end
    for i in eachindex(spreads.mesh)
        mesh, name = Int(spreads.mesh[i]), String(spreads.candidate[i])
        c = CANDIDATES[findfirst(c -> c.name == name, CANDIDATES)]
        model, _ = candidate_model(mesh, c)
        U_ibz = WannierIO.read_u_mat(joinpath(root, "gauges", "k$(mesh)_$(name)_u_ibz.mat")).U
        @test covariance_residual(U_ibz, model) < 1.0e-6
        sp = spread(model, U_ibz)
        @test sp.Ω ≈ spreads.omega_sawf_A2[i] atol = 1.0e-5
        @test minimum(sp.ω) ≈ spreads.omega_n_min_A2[i] atol = 1.0e-5
        # all centers on their sites
        frac = [inv(real_lattice(model)) * r for r in sp.r]
        @test all(f -> all(x -> isapprox(x, round(2x) / 2; atol = 1.0e-5), f), frac)
        tb = TightBindingModel(model, U_ibz; centers = :target)
        rms, worst = frozen_window_error(band_structure(tb, kpath).band_energy, c.frozen)
        @test 1000 * rms ≈ spreads.bands_rms_meV[i] atol = 0.01
        @test 1000 * worst ≈ spreads.bands_max_meV[i] atol = 0.01
    end
    # the gap-edge basis: the three p functions share one spread, the s one
    # is distinct; the 12- and 13-function bases interpolate the frozen bands
    # to a few meV on 8^3, the 4-function one needs the 12^3 mesh
    rms(mesh, name) = spreads.bands_rms_meV[findfirst(i -> spreads.mesh[i] == mesh && spreads.candidate[i] == name, eachindex(spreads.mesh))]
    @test rms(6, "Sn_sp_Ip") < 1.0 && rms(6, "Ip_Snp") < 1.5
    @test rms(12, "Sn_sp") < rms(8, "Sn_sp") < rms(6, "Sn_sp") < rms(4, "Sn_sp")
    @test rms(12, "Sn_sp") < 15.0 && rms(4, "Sn_sp") > 100.0
end
