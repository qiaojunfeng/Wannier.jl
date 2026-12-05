using Test
using WannierCLI
import Wannier

@testset "CLI extension loading" begin
    @test redirect_stdout(devnull) do
        WannierCLI.main(["--help"]) == 0
    end
    @test !any(id -> id.name in ("Crystalline", "Spglib"), keys(Base.loaded_modules))
    @test Base.get_extension(Wannier, :WannierCrystallineExt) === nothing
end

import Crystalline, Spglib
@test Base.get_extension(Wannier, :WannierCrystallineExt) !== nothing
