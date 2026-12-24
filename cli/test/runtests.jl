using Test
using WannierCLI
import Wannier

@testset "CLI extension loading" begin
    @test redirect_stdout(devnull) do
        WannierCLI.main(["--help"]) == 0
    end
    # the help of a command that needs the symmetry extension does not load it
    @test redirect_stdout(devnull) do
        WannierCLI.main(["select-basis", "--help"]) == 0
    end
    @test !any(id -> id.name in ("Crystalline", "Spglib"), keys(Base.loaded_modules))
    @test Base.get_extension(Wannier, :WannierCrystallineExt) === nothing
    # running it does: the request does not exist, which the command reports
    # in one line after the extension is loaded
    @test redirect_stderr(devnull) do
        WannierCLI.main(["select-basis", "missing", "missing.toml"]) == 1
    end
    @test Base.get_extension(Wannier, :WannierCrystallineExt) !== nothing
end

import Crystalline, Spglib
@test Base.get_extension(Wannier, :WannierCrystallineExt) !== nothing
