@testitem "SpinModel forwards every model accessor" setup = [CooptEnv] begin
    using Wannier
    @test model isa Wannier.SpinModel{Wannier.Model{Float64}, Float64}
    @test Wannier.channels(model) === (model.up, model.dn)
    for f in Wannier.MODEL_ACCESSORS
        acc = eval(f)
        @test acc(model) == acc(model.up)
    end
    @test Wannier.bvectors(model; fractional = true) ==
        Wannier.bvectors(model.up; fractional = true)
    @test_throws ErrorException Wannier.SpinModel(model.up, model.dn, model.overlaps_updn[:, :, 1:2])

    shown = sprint(show, MIME"text/plain"(), model)
    nested(x) = sprint(io -> Wannier.show_nested(io, x; indent = "    "))
    @test shown == "SpinModel{Wannier.Model{Float64}}: spin up and spin down\n" *
        "  spin up:\n" * nested(model.up) * "\n  spin down:\n" * nested(model.dn)
    @test repr(model) == "SpinModel(up = " * repr(model.up) * ", dn = " * repr(model.dn) * ")"
end
