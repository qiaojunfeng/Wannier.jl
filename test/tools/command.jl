@testmodule CommandLine begin
    import Wannier

    export run_main

    # Run the `wannier` entry point on `args`, returning its exit code and
    # everything it printed to stdout and stderr
    function run_main(args::Vector{String})
        return mktemp() do path, io
            code = redirect_stdio(; stdout = io, stderr = io) do
                Wannier.Tools.main(args)
            end
            close(io)
            return code, read(path, String)
        end
    end
end

@testitem "Tools.main: help and usage errors" setup = [CommandLine] begin
    code, output = run_main(["--help"])
    @test code == 0
    for name in (
            "compute-fermi-energy", "extract-bands", "fermisurf", "interpolate-bands",
            "localize", "mrwf", "reconstruct-fbz-files", "tb2hr",
        )
        @test occursin("wannier $name <prefix>", output)
    end
    @test first(run_main(String[])) == 1

    code, output = run_main(["nope"])
    @test code == 1
    @test occursin("unknown command `nope`", output)

    # the help of a command is its usage, the keyword defaults and the docstring
    code, output = run_main(["fermisurf", "--help"])
    @test code == 0
    @test occursin("[--nk=<Int>] [--dk=<Float64>]", output)
    @test occursin(r"--outprefix\s+wjl", output)
    @test occursin("write it to `outprefix.bxsf`", output)
    # a default that depends on an earlier argument is shown as written
    @test occursin("\"\$(prefix).chk\"", last(run_main(["mrwf", "--help"])))
    # a `Bool` option takes no value
    @test occursin(" [--run-dis] ", last(run_main(["mrwf", "--help"])))

    # an invalid input the tool itself detects is reported the same way
    code, output = run_main(["tb2hr", "same", "same"])
    @test code == 1
    @test occursin("wannier tb2hr: out_prefix must differ from prefix", output)

    for (args, message) in (
            (["fermisurf"], "expected 1 argument, got 0"),
            (["fermisurf", "a", "b"], "expected 1 argument, got 2"),
            (["mrwf", "a"], "expected 2 to 3 arguments, got 1"),
            (["fermisurf", "x", "--nk=abc"], "option --nk expects Int, got \"abc\""),
            (["fermisurf", "x", "--nk"], "option --nk needs a value"),
            (["fermisurf", "x", "--bogus=1"], "unknown option --bogus"),
        )
        status, printed = run_main(args)
        @test status == 1
        @test occursin(message, printed)
        @test occursin("usage: wannier $(first(args))", printed)
    end
end

@testitem "Tools.@command reads the types from the signature" begin
    using Wannier.Tools: @command

    (; arguments, n_required, keywords, signature) = Wannier.Tools.COMMANDS["mrwf"]
    @test arguments == [:prefix => String, :config_file => String, :mmn_cubic => String]
    @test n_required == 2
    @test keywords == [
        :chk => String, :rot_unk => Bool, :run_dis => Bool, :run_optrot => Bool,
        :run_maxloc => Bool,
    ]
    @test signature == Tuple{AbstractString, AbstractString}

    T(type) = Wannier.Tools._argument_type(type, :x)
    @test T(AbstractString) == String
    @test T(Union{Nothing, AbstractString}) == String
    @test T(Bool) == Bool
    @test T(Integer) == Int
    @test T(Real) == Float64
    @test T(Float32) == Float32
    @test T(AbstractVector{<:Integer}) == Vector{Int}

    parse_list(value) = Wannier.Tools._parse_argument(Vector{Int}, value, "--bands")
    @test parse_list("1:4,7") == [1, 2, 3, 4, 7]
    @test parse_list("48,48,1") == [48, 48, 1]
    @test_throws "--bands expects a list like 1:16,20, got \"1:a\"" parse_list("1:a")
    @test_throws "expects a list" parse_list("1:2:3")

    # a signature the command line cannot parse fails where it is defined
    m = Module()
    Core.eval(m, :(using Wannier.Tools: @command))
    @test_throws "needs a type annotation" Core.eval(m, :(@command f(x) = x))
    @test_throws "kwargs" Core.eval(m, :(@command f(x::String; kwargs...) = x))
    @test_throws "cannot be parsed" Core.eval(m, :(@command g(x::Matrix{Float64}) = x))
    @test !haskey(Wannier.Tools.COMMANDS, "g")
end

@testitem "Tools.main runs fermisurf as the Julia call" setup = [CommandLine] begin
    using Wannier.Datasets
    using WannierIO: read_bxsf

    prefix = dataset"Si2_valence/outputs/MDRS/Si2_valence"
    directory = mktempdir()
    cli, api = joinpath(directory, "cli"), joinpath(directory, "api")
    # both option spellings, `--key value` and `--key=value`
    code, _ = run_main(["fermisurf", prefix, "--nk", "4", "--ef=1.5", "--outprefix=$cli"])
    @test code == 0
    redirect_stdout(devnull) do
        Wannier.Tools.fermisurf(read_w90_tb(prefix); nk = 4, ef = 1.5, outprefix = api)
    end
    bxsf_cli, bxsf_api = read_bxsf("$cli.bxsf"), read_bxsf("$api.bxsf")
    @test bxsf_cli.fermi_energy == 1.5
    @test bxsf_cli.E == bxsf_api.E
end

@testitem "Tools.main runs reconstruct-fbz-files" setup = [CommandLine] begin
    using Wannier.Datasets

    mktempdir() do directory
        prefix = joinpath(directory, "Si2")
        for extension in ("isym", "ieig", "immn", "iamn")
            symlink(joinpath(dirname(dataset"Si2_hse/Si2.isym"), "Si2.$extension"), "$prefix.$extension")
        end
        symlink(dataset"Si2_hse/outputs/Si2.nnkp", "$prefix.nnkp")
        out = joinpath(directory, "out")
        @test first(run_main(["reconstruct-fbz-files", prefix, out])) == 0
        @test read_eig("$out.eig") == read_eig(dataset"Si2_hse/Si2.eig")
        @test isfile("$out.amn") && isfile("$out.mmn")
    end
end
