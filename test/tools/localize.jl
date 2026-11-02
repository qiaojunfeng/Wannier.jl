@testmodule UMat begin
    using LinearAlgebra
    import Wannier

    export u_mat_gauges

    # The gauges stored in the wannier90 `prefix_u.mat` (and `prefix_u_dis.mat`)
    # files, U(k) = P(k) Udis(k) U_ml(k), with P(k) listing the bands of the outer
    # window of `model` first, as wannier90 does
    function u_mat_gauges(prefix, model)
        Uml = Wannier.read_u_mat("$(prefix)_u.mat")[1]
        Wannier.isentangled(model) || return Uml, nothing
        Udis = Wannier.read_u_mat("$(prefix)_u_dis.mat")[1]
        n_bands = size(Udis, 1)
        U = map(axes(Udis, 3)) do ik
            p = sortperm(view(model.included_states, :, ik); rev = true)
            Matrix{eltype(Udis)}(I, n_bands, n_bands)[:, p] * Udis[:, :, ik] * Uml[:, :, ik]
        end
        return stack(U), Udis
    end
end

@testitem "Tools.localize writes the gauges as wannier90 u.mat files" setup = [UMat] begin
    using Wannier.Datasets
    using LinearAlgebra

    # isolated: only `u.mat`
    prefix = dataset"Si2_valence/Si2_valence"
    out = joinpath(mktempdir(), "si")
    code = redirect_stdout(devnull) do
        Wannier.Tools.main(["localize", prefix, "--out-prefix=$out", "--max-iter=20"])
    end
    @test code == 0
    @test !isfile("$(out)_u_dis.mat")
    model = read_w90(prefix)
    U, _ = u_mat_gauges(out, model)
    U_ref = redirect_stdout(() -> localize(model; max_iter = 20), devnull)
    # 16 decimals keep the Float64 gauges
    @test maximum(abs, U - U_ref) < 1.0e-12

    # entangled: `u_dis.mat` diagonalizes the Hamiltonian, as wannier90 requires
    prefix = dataset"graphene_coarse/graphene"
    out = joinpath(mktempdir(), "graphene")
    U = redirect_stdout(devnull) do
        localize(prefix; out_prefix = out, max_iter = 20)
    end
    model = read_w90(prefix)
    U_read, Udis = u_mat_gauges(out, model)
    @test maximum(abs, U_read - U) < 1.0e-12
    @test spread(model, U_read).Ω ≈ spread(model, U).Ω
    H = Wannier.transform_gauge(model.eigenvalues, Udis)
    @test all(ik -> isdiag(round.(H[:, :, ik]; digits = 10)), axes(H, 3))
end

@testitem "Tools u_dis.mat lists the bands of the outer window first" setup = [UMat] begin
    using Wannier.Datasets

    model = read_w90(dataset"graphene_coarse/graphene")
    # exclude the lowest band at the first kpoint, with a gauge that does not use it
    included_states = copy(model.included_states)
    frozen_states = copy(model.frozen_states)
    included_states[1, 1] = frozen_states[1, 1] = false
    U = copy(model.gauges)
    # orthonormalize the other rows alone, so that row 1 stays exactly zero
    U[1, :, 1] .= 0
    U[2:end, :, 1] = Wannier.lowdin_orthonormalize(U[2:end, :, 1])
    model = Wannier.Model(model; included_states, frozen_states, gauges = U)
    out = joinpath(mktempdir(), "graphene")
    Wannier.Tools._write_u_mats(out, model, U; digits = 16)

    Udis = read_u_mat("$(out)_u_dis.mat")[1]
    # the excluded band moves to the last row, the others move up by one
    @test maximum(abs, Udis[end, :, 1]) < 1.0e-12
    @test maximum(abs, Udis[1, :, 1]) > 0.1
    U_read, _ = u_mat_gauges(out, model)
    @test maximum(abs, U_read - U) < 1.0e-12
end
