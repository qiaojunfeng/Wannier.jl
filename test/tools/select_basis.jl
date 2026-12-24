@testmodule SelectBasisCommand begin
    # The select-basis command on the CsSnI3 superset, 4^3 mesh: the DFT band
    # path is written in the wannier90 band format the command reads.
    using Wannier, Wannier.Datasets, WannierIO
    import Crystalline, Spglib
    using QuantumEspressoIO: read_pw_xml
    export prefix, workdir, write_request, run_command

    root = dataset"CsSnI3"
    prefix = joinpath(root, "k4", "CsSnI3")
    qe = read_pw_xml(joinpath(root, "outputs", "qe_bands.xml"))
    workdir = mktempdir()
    WannierIO.write_w90_band_kpt(joinpath(workdir, "qe_band.kpt"); kpoints = qe.kpoints)
    WannierIO.write_w90_band_dat(
        joinpath(workdir, "qe_band.dat"); x = collect(1.0:length(qe.kpoints)), eigenvalues = qe.eigenvalues,
    )
    # the windows of test/integration/cssni3_select_basis.jl, relative to 3 eV
    # by dimension with hard windows unless a test asks for the defaults of the command
    function write_request(
            name; rms = 0.01, max = 0.08, search = "", extra = "",
            order = "order = \"dimension\"", disentanglement = "projectability_weight = 0",
        )
        file = joinpath(workdir, name)
        write(
            file, """
            [energy]
            reference = 3.0
            target = [0.0, 2.6]
            outer = [-9.0, 6.0]

            [reference_bands]
            prefix = "qe"
            first_band = 13

            [tolerance]
            rms = $rms
            max = $max

            [search]
            $order
            $search

            [disentanglement]
            $disentanglement

            [solver]
            max_iter = 3000
            g_tol = 1e-6
            $extra
            """
        )
        return file
    end
    run_command(args...) = redirect_stdout(() -> Wannier.Tools.main(["select-basis", args...]), devnull)
end

@testitem "Tools.select_basis: report and the files of the selected basis" setup = [SelectBasisCommand] begin
    using TOML, WannierIO
    out = joinpath(workdir, "selected")
    # Sn 5s 5p (columns 7:10) and I 5p + Sn 5p (8:19) as explicit candidates
    request = write_request("explicit.toml"; search = "candidates = [[7, 8, 9, 10], [8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]]")
    @test run_command(prefix, request, "--out-prefix=$out") == 0
    report = TOML.parsefile("$(out)_select_basis.toml")
    @test report["outcome"] == "selected" && report["selected"] == 2
    @test report["smallest_feasible_dimension"] == 4
    @test report["mesh"]["kgrid"] == [4, 4, 4]
    @test report["request"]["target_window"] == [3.0, 5.6]
    @test report["superset"]["n_orbitals"] == 19 && length(report["superset"]["orbitals"]) == 19
    @test !report["superset"]["use_projector_overlaps"]
    @test report["windows"]["n_frozen_max"] == 4
    coarse, selected = report["candidates"]
    @test coarse["status"] == "mesh_too_coarse" && coarse["n_wann"] == 4 && coarse["feasible"]
    @test coarse["residual_rms"] > 0.1 && length(coarse["residual_max_kpoint"]) == 3
    @test selected["status"] == "passed" && selected["residual_rms"] < 0.01
    @test selected["converged"] && length(selected["spreads"]) == 12

    # the outputs are the IBZ files of the 12-function basis
    sm = read_w90_ibz(out)
    @test n_wannier(sm) == 12 && n_bands(sm) == 28
    @test islink("$out.immn") && islink("$out.ieig") && !isfile("$out.orb")
    U = read_u_mat("$(out)_u_ibz.mat").U
    @test size(U) == (28, 12, n_kpoints(sm))
    @test covariance_residual(U, sm) < 1.0e-6
    @test spread(sm, U).Ω ≈ selected["spread"] atol = 1.0e-6
    @test maximum(count(sm.frozen_states; dims = 1)) == 4
    # and the other commands run on them
    tb_prefix = joinpath(workdir, "tb")
    code = redirect_stdout(devnull) do
        Wannier.Tools.main(["tb", out, "$(out)_u_ibz.mat", "--symmetric", "--out-prefix=$tb_prefix"])
    end
    @test code == 0 && isfile("$(tb_prefix)_tb.dat")

    # a rerun that selects nothing removes the model and keeps a report
    strict = write_request("strict.toml"; rms = 1.0e-6, max = 1.0e-6, search = "candidates = [[7, 8, 9, 10]]")
    @test run_command(prefix, strict, "--out-prefix=$out") == 0
    @test TOML.parsefile("$(out)_select_basis.toml")["outcome"] == "mesh_too_coarse"
    @test !any(isfile, out .* ("_u_ibz.mat", ".iamn", ".isym", ".nnkp", ".win")) && !islink("$out.immn")
end

@testitem "Tools.select_basis: the objective" setup = [SelectBasisCommand] begin
    using TOML
    out = joinpath(workdir, "objective")
    candidates = "candidates = [[8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]]"
    # the default is the Fréchet spread
    @test run_command(prefix, write_request("default.toml"; search = candidates), "--out-prefix=$out") == 0
    report = TOML.parsefile("$(out)_select_basis.toml")
    @test report["request"]["objective"] == "frechet" && report["outcome"] == "selected"
    frechet = only(report["candidates"])
    @test frechet["converged"] && frechet["residual_rms"] < 0.01

    # the minimum of the Marzari-Vanderbilt spread is the same one, slightly lower in that spread
    request = write_request("mv.toml"; search = candidates, extra = "objective = \"marzari_vanderbilt\"")
    @test run_command(prefix, request, "--out-prefix=$out") == 0
    report = TOML.parsefile("$(out)_select_basis.toml")
    @test report["request"]["objective"] == "marzari_vanderbilt"
    mv = only(report["candidates"])
    @test mv["spread"] <= frechet["spread"] + 1.0e-6
    @test mv["spread"] ≈ frechet["spread"] rtol = 1.0e-2
end

@testitem "Tools.select_basis: projectability disentanglement" setup = [SelectBasisCommand] begin
    using TOML, Wannier
    out = joinpath(workdir, "projectability")
    candidates = "candidates = [[8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19]]"
    thresholds = "projectability_weight = 0\ndis_proj_min = 0.01\ndis_proj_max = 0.95"
    request = write_request("projectability.toml"; search = candidates, disentanglement = thresholds)
    @test run_command(prefix, request, "--out-prefix=$out") == 0
    report = TOML.parsefile("$(out)_select_basis.toml")
    @test report["request"]["dis_proj_min"] == 0.01 && report["request"]["dis_proj_max"] == 0.95
    candidate = only(report["candidates"])
    @test candidate["converged"] && candidate["residual_rms"] < 0.05

    # the states of a candidate: those of the windows, more of them frozen, fewer included
    sm, projections = Wannier.Tools._read_superset(prefix)
    E = sm.eigenvalues
    (; frozen, included) = Wannier._selection_states(E, (3.0, 5.6), (-6.0, 9.0), 0.0; atol_degeneracy = 1.0e-4)
    setup = (; frozen, included)
    orbitals = projections[8:19]
    @test Wannier._candidate_states(sm, projections, orbitals, setup, nothing, nothing) == (frozen, included)
    refined_frozen, refined_included = Wannier._candidate_states(sm, projections, orbitals, setup, 0.01, 0.95)
    @test all(refined_frozen[frozen]) && all(included[refined_included]) && all(refined_included[refined_frozen])
    @test count(refined_frozen) > count(frozen) && count(refined_included) < count(included)
    @test all(<=(12), count(refined_frozen; dims = 1)) && all(>=(12), count(refined_included; dims = 1))
    @test_throws ArgumentError Wannier._candidate_states(sm, projections, orbitals, setup, 0.5, 0.2)

    # thresholds that leave too few states: the candidate is rejected, not run with the windows
    strict = Wannier._candidate_states(sm, projections, orbitals, setup, 0.9, 0.95)
    @test any(<(12), count(strict[2]; dims = 1))
    @test !isfeasible(wannier_feasibility(sm, orbitals; frozen_ibz = strict[1], included_ibz = strict[2]))
    @test isfeasible(wannier_feasibility(sm, orbitals; frozen_ibz = frozen, included_ibz = included))
    strict_request = write_request(
        "strict.toml"; search = candidates, disentanglement = "projectability_weight = 0\ndis_proj_min = 0.9\ndis_proj_max = 0.95",
    )
    @test run_command(prefix, strict_request, "--out-prefix=$out") == 0
    report = TOML.parsefile("$(out)_select_basis.toml")
    rejected = only(report["candidates"])
    @test rejected["status"] == "infeasible" && !rejected["feasible"] && !isempty(rejected["infeasible_kpoints"])
    @test report["outcome"] != "selected" && !haskey(rejected, "residual_max")

    C = Wannier._projection_combination(projections, orbitals)
    A = stack([sm.gauges[:, :, ik] * C for ik in 1:n_kpoints(sm)])
    weights = Wannier._multiplet_average(subspace_projectability(A), E)
    own = Wannier._candidate_states(sm, projections, orbitals, setup, nothing, nothing, true)
    @test own == Wannier._candidate_states(sm, projections, orbitals, setup, nothing, minimum(weights[frozen]))
    @test all(own[1][frozen]) && own[2] == included
    @test_throws ArgumentError Wannier._candidate_states(sm, projections, orbitals, setup, nothing, 0.95, true)
    own_request = write_request(
        "own.toml"; search = candidates, order = "order = \"projectability\"",
        disentanglement = "projectability_weight = 0\nfreeze_by_projectability = true",
    )
    @test run_command(prefix, own_request, "--out-prefix=$out") == 0
    report = TOML.parsefile("$(out)_select_basis.toml")
    @test report["request"]["freeze_by_projectability"] && report["request"]["order"] == "projectability"
    @test only(report["candidates"])["converged"]

    # soft freezing: the request names the price of a left-out state
    soft_request = write_request("soft.toml"; search = candidates, disentanglement = "projectability_weight = 20.0")
    @test run_command(prefix, soft_request, "--out-prefix=$out") == 0
    soft = TOML.parsefile("$(out)_select_basis.toml")
    @test soft["request"]["projectability_weight"] == 20.0
    @test only(soft["candidates"])["converged"] && only(soft["candidates"])["spread"] > candidate["spread"] - 1.0

    # the defaults of the command: by projectability, soft freezing at 100 Å², at most 4 failures
    default_request = write_request("default.toml"; search = candidates, order = "", disentanglement = "")
    @test run_command(prefix, default_request, "--out-prefix=$out") == 0
    request = TOML.parsefile("$(out)_select_basis.toml")["request"]
    @test request["order"] == "projectability" && request["projectability_weight"] == 100.0
    @test request["max_failures"] == 8 && request["frozen_margin"] == 0.5
end

@testitem "Tools.select_basis: enumeration and invalid requests" setup = [SelectBasisCommand] begin
    using TOML
    out = joinpath(workdir, "enumerated")
    request = write_request("enumerate.toml"; search = "max_dimension = 5\nmax_candidates = 2")
    @test run_command(prefix, request, "--out-prefix=$out") == 0
    report = TOML.parsefile("$(out)_select_basis.toml")
    @test report["outcome"] == "budget_exhausted" && report["unexplored_dimensions"] == collect(6:16)
    @test [c["n_wann"] for c in report["candidates"]] == [4, 5]
    @test report["candidates"][1]["combination"] == "(1b|A₁g) + (1b|T₁ᵤ) [4 bands]"
    @test !isfile("$(out)_u_ibz.mat")

    # invalid requests are reported in one line with exit code 1
    failing(request) = redirect_stderr(() -> run_command(prefix, request, "--out-prefix=$out"), devnull)
    @test failing(joinpath(workdir, "missing.toml")) == 1
    @test failing(write_request("orthogonalized.toml"; extra = "[superset]\northogonalized = true")) == 1
    @test failing(write_request("columns.toml"; search = "candidates = [[7, 8, 9, 40]]")) == 1
    @test failing(write_request("objective.toml"; extra = "objective = \"spread\"")) == 1
    incomplete = joinpath(workdir, "incomplete.toml")
    write(incomplete, "[energy]\nreference = 0.0\n")
    @test failing(incomplete) == 1
end

@testitem "Tools.select_basis with atomic overlaps" setup = [SelectBasisCommand] begin
    using LinearAlgebra, TOML, WannierIO
    seed = joinpath(workdir, "raw")
    out = joinpath(workdir, "atomic")
    for ext in ("iamn", "immn", "ieig", "isym", "nnkp", "win")
        symlink("$prefix.$ext", "$seed.$ext")
    end
    A = read_amn("$seed.iamn").A
    n = size(A, 2)
    # A scalar atomic metric rescales the exported projections but leaves
    # the starting gauge unchanged after normalization in the band space.
    write_sao("$seed.isao", repeat(4.0 * Matrix(I, n, n), 1, 1, size(A, 3)))
    candidates = "candidates = [[$(join(8:19, ", "))]]"
    for (name, option, enabled) in (
            ("auto", "", true), ("required", "use_projector_overlaps = true", true),
            ("disabled", "use_projector_overlaps = false", false),
        )
        extra = "[superset]\nmin_projectability = 0.0\n$option"
        request = write_request("$name.toml"; search = candidates, extra)
        @test run_command(seed, request, "--out-prefix=$out") == 0
        report = TOML.parsefile("$(out)_select_basis.toml")
        @test report["superset"]["use_projector_overlaps"] == enabled
        @test report["outcome"] == "selected"
        @test read_amn("$out.iamn").A ≈ A[:, 8:19, :] / (enabled ? 2 : 1)
        model = read_w90_ibz(out)
        @test all(u -> u' * u ≈ I, eachslice(model.gauges; dims = 3))
    end
    required = joinpath(workdir, "required.toml")
    @test redirect_stderr(() -> run_command(prefix, required, "--out-prefix=$out"), devnull) == 1
    extra = "[superset]\northogonalized = true\nallow_orthogonalized = true"
    request = write_request("already_orthogonalized.toml"; search = candidates, extra)
    @test !Wannier.Tools._read_request(request, seed).use_projector_overlaps
end
