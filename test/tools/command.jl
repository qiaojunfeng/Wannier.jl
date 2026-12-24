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
            "band-kpath", "band-structure", "extract-bands", "fermi-energy", "fermi-surface",
            "ibz2fbz", "localize", "nnkp", "remix-manifolds", "spread", "tb", "tb2hr",
        )
        @test occursin("\n  $name ", output)
        # the arguments are in the help of the command
        @test occursin("usage: wannier $name <prefix>", last(run_main([name, "--help"])))
    end
    @test first(run_main(String[])) == 1
    # listed in the order of a Wannierization, not alphabetically
    @test Wannier.Tools.COMMAND_NAMES[1] == "nnkp"
    @test findfirst(==("localize"), Wannier.Tools.COMMAND_NAMES) <
        findfirst(==("tb"), Wannier.Tools.COMMAND_NAMES)
    @test sort(Wannier.Tools.COMMAND_NAMES) == sort!(collect(keys(Wannier.Tools.COMMANDS)))

    # every command lists a one-line summary, the first paragraph of its
    # docstring, short enough for the list to fit in 80 columns
    for (name, command) in Wannier.Tools.COMMANDS
        summary = Wannier.Tools._summary(command)
        @test 0 < length(summary) <= 60
        @test occursin("  $(rpad(name, 17))$summary", output)
    end

    code, output = run_main(["nope"])
    @test code == 1
    @test occursin("unknown command `nope`", output)

    # the help of a command is its usage, the keyword defaults and the docstring
    code, output = run_main(["fermi-surface", "--help"])
    @test code == 0
    @test occursin("[--kgrid=<Int list>] [--kgrid-spacing=<Float64>]", output)
    @test occursin(r"--out-prefix\s+wjl", output)
    @test occursin("write them to `out_prefix.bxsf`", output)
    # a default that depends on an earlier argument is shown as written
    @test occursin("\"\$(prefix).chk\"", last(run_main(["remix-manifolds", "--help"])))
    # a `Bool` option takes no value
    @test occursin(" [--run-disentanglement] ", last(run_main(["remix-manifolds", "--help"])))
    # a command named apart from its function prints the docstring of that function
    code, output = run_main(["fermi-energy", "--help"])
    @test code == 0
    @test occursin("usage: wannier fermi-energy <prefix> <n_electrons> <kgrid>", output)
    # the summary heads the help, and the rest of the docstring follows the options
    @test startswith(output, "Compute the Fermi energy of a tight-binding model.\n\nusage:")
    @test occursin("Fermi energy in eV of the tight-binding model", output)

    # an invalid input the tool itself detects is reported the same way
    code, output = run_main(["tb2hr", "same", "same"])
    @test code == 1
    @test occursin("wannier tb2hr: out_prefix must differ from prefix", output)

    for (args, message) in (
            (["fermi-surface"], "expected 1 argument, got 0"),
            (["fermi-surface", "a", "b"], "expected 1 argument, got 2"),
            (["remix-manifolds", "a"], "expected 2 to 3 arguments, got 1"),
            (["fermi-surface", "x", "--fermi-energy=abc"], "option --fermi-energy expects Float64, got \"abc\""),
            (["fermi-surface", "x", "--kgrid"], "option --kgrid needs a value"),
            (["fermi-surface", "x", "--bogus=1"], "unknown option --bogus"),
        )
        status, printed = run_main(args)
        @test status == 1
        @test occursin(message, printed)
        @test occursin("usage: wannier $(first(args))", printed)
    end
end

@testitem "Tools.main stops quietly when the reader closes the pipe" begin
    # `wannier --help | head -1`: the reader has gone when the help is written
    pipe = Pipe()
    Base.link_pipe!(pipe)
    close(pipe.out)
    # without the guard, the write raises
    @test_throws Base.IOError redirect_stdout(pipe.in) do
        Wannier.Tools._main(["--help"])
    end
    code = redirect_stdout(pipe.in) do
        Wannier.Tools.main(["--help"])
    end
    @test code == 0
end

@testitem "Tools.@command reads the types from the signature" begin
    using Wannier.Tools: @command

    (; arguments, n_required, keywords, signature) = Wannier.Tools.COMMANDS["remix-manifolds"]
    @test arguments == [:prefix => String, :config_file => String, :mmn_cubic => String]
    @test n_required == 2
    @test keywords == [
        :chk => String, :rotate_unk => Bool, :run_disentanglement => Bool,
        :run_optimal_rotation => Bool, :run_max_localization => Bool,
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

@testitem "Tools.main runs fermi-surface as the Julia call" setup = [CommandLine] begin
    using Wannier.Datasets
    using WannierIO: read_bxsf

    prefix = dataset"Si2_valence/outputs/MDRS/Si2_valence"
    directory = mktempdir()
    cli, api = joinpath(directory, "cli"), joinpath(directory, "api")
    # both option spellings, `--key value` and `--key=value`
    code, _ = run_main(
        ["fermi-surface", prefix, "--kgrid", "4,4,4", "--fermi-energy=1.5", "--out-prefix=$cli"]
    )
    @test code == 0
    bxsf_api = redirect_stdout(devnull) do
        Wannier.Tools.fermi_surface(read_w90_tb(prefix); kgrid = [4, 4, 4], fermi_energy = 1.5, out_prefix = api)
    end
    bxsf_cli = read_bxsf("$cli.bxsf")
    @test bxsf_cli.fermi_energy == 1.5
    @test bxsf_cli.E == read_bxsf("$api.bxsf").E
    # the returned bxsf is the one written, to the precision of the file
    @test bxsf_api.E ≈ bxsf_cli.E
end

@testitem "Tools.main runs ibz2fbz" setup = [CommandLine] begin
    using Wannier.Datasets

    mktempdir() do directory
        prefix = joinpath(directory, "Si2")
        for extension in ("isym", "ieig", "immn", "iamn")
            symlink(joinpath(dirname(dataset"Si2_hse/Si2.isym"), "Si2.$extension"), "$prefix.$extension")
        end
        symlink(dataset"Si2_hse/outputs/Si2.nnkp", "$prefix.nnkp")
        out = joinpath(directory, "out")
        @test first(run_main(["ibz2fbz", prefix, out])) == 0
        @test read_eig("$out.eig") == read_eig(dataset"Si2_hse/Si2.eig")
        @test isfile("$out.amn") && isfile("$out.mmn")
    end
end
