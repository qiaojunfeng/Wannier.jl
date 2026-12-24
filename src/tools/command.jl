#=
The command line of the Tools. `@command` registers one Tools method as a
subcommand of the `wannier` app (`[apps.wannier]` in cli/Project.toml), and
`main` runs it from `ARGS`, also as `julia -m Wannier.Tools`. The argument
and keyword types are read from the method signature, which is therefore the
only place they are written: a subcommand cannot drift from its method.
=#

"""
One subcommand of the `wannier` command line, recorded by [`@command`](@ref)
from the signature of a Tools method.

# Fields
$(FIELDS)
"""
struct Command
    """the Tools function the subcommand calls"""
    f::Function

    """positional arguments in order, as `name => type` with the type each
    command-line string is parsed into"""
    arguments::Vector{Pair{Symbol, DataType}}

    """number of leading positional arguments without a default"""
    n_required::Int

    """keywords as `name => type`, spelled `--name-with-dashes` on the
    command line"""
    keywords::Vector{Pair{Symbol, DataType}}

    """default of each keyword, as written in the source"""
    defaults::Vector{String}

    """argument types of the required positional arguments, for the
    docstring lookup of the method"""
    signature::Type
end

"""subcommand name => [`Command`](@ref), filled by [`@command`](@ref)"""
const COMMANDS = Dict{String, Command}()

"""subcommand names in the order [`@command`](@ref) registered them, the order
`wannier --help` lists them in"""
const COMMAND_NAMES = String[]

_type_name(T::Type) = T === Int ? "Int" : T === Vector{Int} ? "Int list" : string(T)
_command_name(f::Function) = replace(string(nameof(f)), '_' => '-')
_option_name(keyword::Symbol) = "--" * replace(string(keyword), '_' => '-')

"""
    @command function f(prefix::AbstractString, ...; key::T = default, ...) ... end
    @command "name" function f(...) ... end

Define a Tools method and register it as the subcommand `f` of the `wannier`
command line, with underscores of the name written as dashes, or as the
subcommand `name` when one is given. A name is given only where the command
line reads better than the Julia function can be named (`ibz2fbz` for
`reconstruct_fbz_files`, since `ibz2fbz` names an index map in the code).

The first paragraph of the docstring placed above `@command` is a one-line
summary of the command (at most 60 characters), which `wannier --help` lists.

Every positional argument and keyword must carry a type the command line can
parse: a string, a `Bool`, an integer, a real number or a vector of integers
(written `1:16,20`), or one of these in a `Union{Nothing, T}`. A docstring
placed above `@command` documents the method and is printed by
`wannier f --help`.
"""
macro command(args...)
    length(args) in (1, 2) || error("@command expects an optional name and a function definition")
    def = last(args)
    command_name = length(args) == 2 ? first(args) : nothing
    isnothing(command_name) || command_name isa String ||
        error("@command: the name must be a string literal")
    Meta.isexpr(def, (:function, :(=))) || error("@command expects a function definition")
    sig = def.args[1]
    while Meta.isexpr(sig, (:where, :(::)))
        sig = sig.args[1]
    end
    Meta.isexpr(sig, :call) || error("@command expects a function definition")
    f = sig.args[1]
    parameters = filter(a -> Meta.isexpr(a, :parameters), sig.args[2:end])
    positional = filter(a -> !Meta.isexpr(a, :parameters), sig.args[2:end])
    keywords = isempty(parameters) ? [] : only(parameters).args

    arguments = map(_command_argument, positional)
    n_required = count(a -> a.default === nothing, arguments)
    all(a -> a.default === nothing, arguments[1:n_required]) ||
        error("@command: optional positional arguments must come last")
    kwargs = map(_command_argument, keywords)

    pairs_expr(list) = Expr(:vect, (:($(QuoteNode(a.name)) => $(esc(a.type))) for a in list)...)
    defaults = [string(something(a.default, "required")) for a in kwargs]
    return quote
        Base.@__doc__ $(esc(def))
        _register_command!(
            $(esc(f)), $(pairs_expr(arguments)), $n_required,
            $(pairs_expr(kwargs)), $defaults, $command_name,
        )
    end
end

# `x::T` or `x::T = default` of a signature, with `nothing` for no default
function _command_argument(ex)
    default = nothing
    if Meta.isexpr(ex, :kw)
        ex, default = ex.args
    end
    Meta.isexpr(ex, :(::)) && length(ex.args) == 2 ||
        error("@command: argument `$ex` needs a type annotation (and `kwargs...` is not allowed)")
    return (; name = ex.args[1], type = ex.args[2], default)
end

function _register_command!(f, arguments, n_required, keywords, defaults, name)
    name = something(name, _command_name(f))
    haskey(COMMANDS, name) && error("@command: `$name` is already a command")
    parse_type(pair) = first(pair) => _argument_type(last(pair), first(pair))
    signature = Tuple{(last(a) for a in arguments[1:n_required])...}
    COMMANDS[name] = Command(
        f, map(parse_type, arguments), n_required, map(parse_type, keywords),
        defaults, signature,
    )
    push!(COMMAND_NAMES, name)
    return nothing
end

# The type a command-line string is parsed into, for an argument declared `T`
function _argument_type(T::Type, name::Symbol)
    S = Base.nonnothingtype(T)
    S === Bool && return Bool
    String <: S && return String
    S <: Integer && Int <: S && return Int
    S <: Number && Float64 <: S && return Float64
    S <: Number && isconcretetype(S) && return S
    S <: AbstractVector && Vector{Int} <: S && return Vector{Int}
    return error("@command: `$name::$T` cannot be parsed from the command line")
end

_parse_argument(::Type{String}, value, _) = String(value)

# A comma-separated list of integers and ranges, e.g. `1:16,20` or `48,48,1`
function _parse_argument(::Type{Vector{Int}}, value, what)
    list = Int[]
    for item in split(value, ',')
        bounds = map(b -> tryparse(Int, b), split(item, ':'))
        if length(bounds) == 1 && !isnothing(bounds[1])
            push!(list, bounds[1])
        elseif length(bounds) == 2 && !any(isnothing, bounds)
            append!(list, bounds[1]:bounds[2])
        else
            throw(ArgumentError("$what expects a list like 1:16,20, got \"$value\""))
        end
    end
    return list
end
function _parse_argument(T::Type, value, what)
    parsed = tryparse(T, value)
    parsed === nothing && throw(ArgumentError("$what expects $(_type_name(T)), got \"$value\""))
    return parsed
end

# Split `tokens` into the positional arguments and keywords of `command`
function _parse_command_line(command::Command, tokens::AbstractVector{<:AbstractString})
    keyword_types = Dict(command.keywords)
    values = String[]
    kwargs = Pair{Symbol, Any}[]
    i = 1
    while i <= length(tokens)
        token = tokens[i]
        if startswith(token, "--")
            key, value = occursin('=', token) ?
                split(token[3:end], '='; limit = 2) : (token[3:end], nothing)
            keyword = Symbol(replace(key, '-' => '_'))
            T = get(keyword_types, keyword, nothing)
            T === nothing && throw(ArgumentError("unknown option --$key"))
            if value === nothing
                if T === Bool
                    value = "true"
                else
                    i += 1
                    i <= length(tokens) || throw(ArgumentError("option --$key needs a value"))
                    value = tokens[i]
                end
            end
            push!(kwargs, keyword => _parse_argument(T, value, "option --$key"))
        else
            push!(values, token)
        end
        i += 1
    end
    n_max = length(command.arguments)
    n_min = command.n_required
    if !(n_min <= length(values) <= n_max)
        expected = n_min == n_max ? "$n_max" : "$n_min to $n_max"
        throw(
            ArgumentError(
                "expected $expected argument$(n_max == 1 ? "" : "s"), got $(length(values))"
            )
        )
    end
    args = map(zip(command.arguments, values)) do ((name, T), value)
        _parse_argument(T, value, "argument <$name>")
    end
    return args, kwargs
end

function _print_usage(io::IO, name::AbstractString, command::Command)
    print(io, "wannier ", name)
    for (i, (arg, _)) in enumerate(command.arguments)
        print(io, i <= command.n_required ? " <$arg>" : " [<$arg>]")
    end
    for (keyword, T) in command.keywords
        print(io, " [", _option_name(keyword), T === Bool ? "" : "=<$(_type_name(T))>", "]")
    end
    return println(io)
end

function _print_help(io::IO, name::AbstractString, command::Command)
    summary, details = _split_summary(_docstring(command))
    isempty(summary) || println(io, summary, "\n")
    print(io, "usage: ")
    _print_usage(io, name, command)
    if !isempty(command.keywords)
        println(io, "\noptions (default):")
        for ((keyword, _), default) in zip(command.keywords, command.defaults)
            println(io, "  ", rpad(_option_name(keyword), 16), " ", default)
        end
    end
    isempty(details) || println(io, "\n", details)
    return nothing
end

# The first paragraph of a docstring, its one-line summary with the Markdown
# backticks dropped, and the rest
function _split_summary(docstring::AbstractString)
    paragraphs = split(docstring, r"\n\s*\n"; limit = 2)
    summary = replace(join(split(first(paragraphs)), ' '), '`' => "")
    return summary, length(paragraphs) == 2 ? strip(last(paragraphs)) : ""
end

_summary(command::Command) = first(_split_summary(_docstring(command)))

# The Markdown source of the docstring of the method of `command`, read with
# `Base.Docs.meta` since `Base.Docs.doc` lives in the REPL stdlib, which the
# command line skips. The DocStringExtensions abbreviations are left out: the
# usage line replaces the Julia signature they print.
function _docstring(command::Command)
    binding = Base.Docs.Binding(parentmodule(command.f), nameof(command.f))
    # a Tools method of a Wannier function keeps its docstring in Tools
    for mod in unique((@__MODULE__, binding.mod))
        multidoc = get(Base.Docs.meta(mod), binding, nothing)
        multidoc === nothing && continue
        index = findfirst(sig -> command.signature <: sig, multidoc.order)
        index === nothing && continue
        docstr = multidoc.docs[multidoc.order[index]]
        return strip(join(part for part in docstr.text if part isa AbstractString))
    end
    return ""
end

function _print_commands(io::IO)
    println(io, "usage: wannier <command> [<arguments>] [--<option>=<value> ...]")
    println(io, "       wannier <command> --help\n\ncommands:")
    width = maximum(length, COMMAND_NAMES) + 2
    for name in COMMAND_NAMES
        println(io, "  ", rpad(name, width), _summary(COMMANDS[name]))
    end
    return nothing
end

"""
    main(args)

Entry point of the `wannier` command line, `wannier <command> [<arguments>]
[--<option>=<value> ...]`: run the [`@command`](@ref) method `command` on the
parsed `args`, and return the exit code. Options are written `--key=value`
or `--key value`, and a `Bool` option alone (`--run-dis`) means `true`.
`wannier --help` lists the commands, and `wannier <command> --help` prints the
docstring of one.

When the reader of the output stops early (`wannier --help | head`), the
command stops quietly with exit code 0, as programs that die on `SIGPIPE`
do; Julia ignores that signal and raises the write error instead.
"""
function (@main)(args::AbstractVector{<:AbstractString})
    try
        return _main(args)
    catch err
        err isa Base.IOError && err.code == Base.UV_EPIPE || rethrow()
        return 0
    end
end

"""the commands that need the symmetry extension of Wannier.jl (Crystalline
and Spglib), which [`main`](@ref) loads through [`SYMMETRY_LOADER`](@ref)
before it runs one"""
const REQUIRES_SYMMETRY = Set{String}()

"""
A function that loads Crystalline and Spglib, set by the `wannier` app,
which depends on both; `nothing` in a session that loads them itself. The
packages are loaded only for a command of [`REQUIRES_SYMMETRY`](@ref), so
that every other command starts without them.
"""
const SYMMETRY_LOADER = Ref{Any}(nothing)

function _load_symmetry(name::AbstractString)
    extension() = Base.get_extension(Wannier, :WannierCrystallineExt)
    isnothing(extension()) || return nothing
    isnothing(SYMMETRY_LOADER[]) || Base.invokelatest(SYMMETRY_LOADER[])
    isnothing(extension()) && throw(
        ArgumentError("`$name` needs Crystalline and Spglib: run it as `wannier $name`, or load both packages first"),
    )
    return nothing
end

function _main(args::AbstractVector{<:AbstractString})
    if isempty(args)
        _print_commands(stderr)
        return 1
    elseif args[1] in ("-h", "--help")
        _print_commands(stdout)
        return 0
    end
    name = args[1]
    command = get(COMMANDS, name, nothing)
    if command === nothing
        println(stderr, "wannier: unknown command `$name`; see `wannier --help`")
        return 1
    end
    tokens = args[2:end]
    if any(in(("-h", "--help")), tokens)
        _print_help(stdout, name, command)
        return 0
    end
    parsed = try
        _parse_command_line(command, tokens)
    catch err
        err isa ArgumentError || rethrow()
        println(stderr, "wannier $name: ", err.msg)
        print(stderr, "usage: ")
        _print_usage(stderr, name, command)
        return 1
    end
    # an invalid input the tool detects is reported like a usage error; any
    # other exception keeps its stack trace
    try
        name in REQUIRES_SYMMETRY && _load_symmetry(name)
        Base.invokelatest(command.f, first(parsed)...; last(parsed)...)
    catch err
        err isa ArgumentError || rethrow()
        println(stderr, "wannier $name: ", err.msg)
        return 1
    end
    return 0
end
