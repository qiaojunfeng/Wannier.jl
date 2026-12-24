@testmodule InPSelection begin
    # select_basis on the InP superset of pseudo-atomic orbitals (In 5s 4d 5p
    # 5d, P 3s 3p 3d from pao, with the .orb and .isao of the projection run),
    # through the request file of the dataset, as the command line runs it.
    using Wannier, Wannier.Datasets, DelimitedFiles, TOML
    import Crystalline, Spglib
    export root, prefix, reference, select

    root = dataset"InP"
    prefix = joinpath(root, "InP")
    data, header = readdlm(joinpath(root, "reference", "selection.csv"), ','; header = true)
    reference = (; (Symbol(name) => data[:, j] for (j, name) in enumerate(vec(header)))...)
    workdir = mktempdir()
    # the request of the dataset with another top of the target window
    function select(target_max)
        request = TOML.parsefile(joinpath(root, "select_basis.toml"))
        request["energy"]["target"] = [-Inf, target_max]
        request["reference_bands"]["prefix"] = joinpath(root, "qe")
        file = joinpath(workdir, "target_$(target_max).toml")
        open(io -> TOML.print(io, request), file, "w")
        out = joinpath(workdir, "target_$(target_max)")
        selection = redirect_stdout(() -> select_basis(prefix, file; out_prefix = out), devnull)
        return selection, out
    end
end

@testitem "InP select_basis: sp3 and the d doublets for the bands up to 2 eV" setup = [InPSelection] begin
    using TOML, WannierIO
    selection, out = select(2.0)
    @test selection.outcome == :selected == Symbol(reference.outcome[1])
    # the In 4d bands and orbitals are detached before the search
    group = only(selection.detached_groups)
    @test group.bands == 1:5 && group.orbitals == 2:6 && group.removed
    chosen = selection.candidates[selection.selected]
    # the first basis localized: sp3 with the E doublets of In 5d and P 3d
    @test count(c -> !isnothing(c.residual), selection.candidates) == 1 == reference.n_localized[1]
    @test n_wannier(chosen) == 12 == reference.n_wann[1]
    @test chosen.combination == reference.combination[1]
    @test chosen.projectability ≈ reference.projectability[1] atol = 1.0e-3
    @test 1000 * chosen.residual.rms ≈ reference.residual_rms_meV[1] atol = 0.2
    @test 1000 * chosen.residual.max ≈ reference.residual_max_meV[1] atol = 1.0
    @test 1000 * chosen.residual.rms < 3 && 1000 * chosen.residual.max < 10
    # sp3 alone is a candidate whose frozen states lie only 73 % inside it
    sp3 = only(filter(c -> n_wannier(c) == 8, selection.candidates))
    @test sp3.status == :not_run && 0.7 < sp3.projectability < 0.75

    # the projectability is measured in the metric of the atomic overlaps
    report = TOML.parsefile("$(out)_select_basis.toml")
    @test report["superset"]["use_projector_overlaps"] && report["superset"]["n_orbitals"] == 23
    @test report["mesh"]["kgrid"] == [8, 8, 8]
    # the files of the selected basis, with its projector list
    sm = read_w90_ibz(out)
    @test n_wannier(sm) == 12
    @test length(WannierIO.read_orb("$out.orb").orbitals) == 12
    U = read_u_mat("$(out)_u_ibz.mat").U
    @test covariance_residual(U, sm) < 1.0e-6
end

@testitem "InP select_basis: a band outside the superset stops the search" setup = [InPSelection] begin
    selection, _ = select(8.0)
    @test selection.outcome == :projector_outside_superset == Symbol(reference.outcome[3])
    @test isempty(selection.candidates) && isnothing(selection.selected)
    @test occursin("band 14 at IBZ kpoint 1", selection.message)
end
