using TestItemRunner
using Test: Test, @testset

# Optional flags:
#   --all        run full suite (including plot tests and doctests)
#   --plot       include plotting tests under test/plot/
#   --doctest    run doctests
#   --jobs=N     split the test files over N worker processes
# Usage examples:
#   julia --project=test test/runtests.jl
#   julia --project=test test/runtests.jl --all
#   julia --project=test test/runtests.jl --plot --doctest
#   julia --project=test test/runtests.jl spread.jl kstencil.jl
#   julia --project=test test/runtests.jl --jobs=4
#
# Every run records the time of each test file in `TIMES_FILE` (git-ignored);
# `--jobs` balances the workers on these times, so the split follows the
# files as they are, without a list of groups to maintain. A file without a
# recorded time counts as the median of the recorded ones.

const run_all = "--all" in ARGS
const run_plot_tests = run_all || ("--plot" in ARGS)
const run_doctest = run_all || ("--doctest" in ARGS)
const selected_names = filter(arg -> !startswith(arg, "--"), ARGS)
const has_selected_names = !run_all && !isempty(selected_names)

_option(name) = (i = findlast(startswith("--$name="), ARGS); isnothing(i) ? nothing : split(ARGS[i], '='; limit = 2)[2])
const n_jobs = parse(Int, something(_option("jobs"), "1"))
# internal: a worker writes its file times here instead of to `TIMES_FILE`
const times_out = _option("times-out")

const TIMES_FILE = joinpath(@__DIR__, ".testitem_times.tsv")

function is_plot_test(test_item)
    return occursin("/test/plot/", test_item.filename) ||
        occursin("\\test\\plot\\", test_item.filename)
end

# TestItemRunner collects test items from every file under the package root,
# which includes the git worktrees under `.claude/worktrees/`; run only the
# items of this `test/` directory, so that a worktree's copies are not run
# against this checkout.
is_own_test(test_item) = startswith(test_item.filename, joinpath(@__DIR__, ""))

function filter_tests(test_item)
    is_own_test(test_item) || return false
    if has_selected_names
        return any(selected_names) do sel
            if isdir(sel)
                occursin(sel, test_item.filename)
            else
                endswith(test_item.filename, sel)
            end
        end
    end

    # Fast default run excludes plotting tests unless explicitly requested.
    return run_plot_tests || !is_plot_test(test_item)
end

# --- file times -------------------------------------------------------------

function read_times(path)
    times = Dict{String, Float64}()
    isfile(path) || return times
    for line in eachline(path)
        fields = split(line, '\t')
        length(fields) == 2 || continue
        seconds = tryparse(Float64, fields[1])
        isnothing(seconds) || (times[fields[2]] = seconds)
    end
    return times
end

# files that were removed or renamed since their time was recorded are dropped
function write_times(path, times)
    root = dirname(@__DIR__)
    entries = filter(((file, _),) -> isfile(joinpath(root, file)), collect(times))
    open(path, "w") do io
        for (file, seconds) in sort!(entries; by = last, rev = true)
            println(io, round(seconds; digits = 2), '\t', file)
        end
    end
    return nothing
end

# `run_tests` nests one testset per file (named by its path relative to the
# package root) in its "Package" testset; run it inside an outer testset to
# read their times before the summary is printed.
function run_and_time_tests()
    times = Dict{String, Float64}()
    @testset "Wannier" verbose = true begin
        @run_package_tests verbose = true filter = filter_tests
        package = last(Test.get_testset().results)
        for file in package.results
            file isa Test.DefaultTestSet && !isnothing(file.time_end) || continue
            times[file.description] = file.time_end - file.time_start
        end
        if isnothing(times_out)
            write_times(TIMES_FILE, merge(read_times(TIMES_FILE), times))
        else
            write_times(times_out, times)
        end
    end
    return times
end

# --- parallel run -----------------------------------------------------------

# test files of this directory that the filter selects, by their path relative
# to the package root (the key of the recorded times)
function selected_test_files()
    root = dirname(@__DIR__)
    files = String[]
    for (dir, _, names) in walkdir(@__DIR__), name in names
        endswith(name, ".jl") || continue
        path = joinpath(dir, name)
        occursin(r"^\s*@testitem\b"m, read(path, String)) || continue
        filter_tests((; filename = path)) && push!(files, relpath(path, root))
    end
    return sort!(files)
end

# longest-processing-time-first: each file goes to the currently lightest
# worker; within a worker the files run in path order, so that files of one
# subsystem share their compilation
function partition_files(files, times, n)
    known = [times[f] for f in files if haskey(times, f)]
    default = isempty(known) ? 1.0 : sort(known)[length(known) ÷ 2 + 1]
    cost(f) = get(times, f, default)
    bins = [String[] for _ in 1:n]
    loads = zeros(n)
    for f in sort(files; by = cost, rev = true)
        i = argmin(loads)
        push!(bins[i], f)
        loads[i] += cost(f)
    end
    keep = .!isempty.(bins)
    return sort!.(bins[keep]), loads[keep]
end

function run_parallel(n)
    root = dirname(@__DIR__)
    files = selected_test_files()
    times = read_times(TIMES_FILE)
    bins, loads = partition_files(files, times, min(n, length(files)))
    # a worker runs exactly its files (`--all` would drop the selection)
    flags = run_plot_tests ? ["--plot"] : String[]
    julia = `$(Base.julia_cmd()) --project=$(Base.active_project())`
    println("Running $(length(files)) test files on $(length(bins)) workers")
    outs = [tempname() for _ in bins]
    logs = [tempname() for _ in bins]
    failed = falses(length(bins))
    t0 = time()
    @sync for (i, bin) in enumerate(bins)
        @async begin
            paths = [joinpath(root, f) for f in bin]
            cmd = `$julia $(@__FILE__) $flags --times-out=$(outs[i]) $paths`
            # each worker gets its share of the cores, instead of every worker
            # starting a BLAS pool sized for the whole machine
            blas_threads = max(1, Sys.CPU_THREADS ÷ length(bins))
            cmd = addenv(cmd, "OPENBLAS_NUM_THREADS" => string(blas_threads))
            proc = open(logs[i], "w") do io
                run(pipeline(ignorestatus(cmd); stdout = io, stderr = io))
            end
            failed[i] = !success(proc)
            println(
                "\n", "="^30, " worker $i: $(length(bin)) files, ",
                "estimated $(round(Int, loads[i])) s, took $(round(Int, time() - t0)) s",
                failed[i] ? ", FAILED " : " ", "="^30
            )
            print(read(logs[i], String))
        end
    end
    for out in outs
        isfile(out) && merge!(times, read_times(out))
    end
    write_times(TIMES_FILE, times)
    println("\n$(count(failed)) of $(length(bins)) workers failed, $(round(Int, time() - t0)) s")
    return !any(failed)
end

# --- main -------------------------------------------------------------------

# a worker of `run_parallel` runs its files and reports their times only
const is_worker = !isnothing(times_out)

if n_jobs > 1 && !is_worker
    run_parallel(n_jobs) || exit(1)
else
    if has_selected_names
        println("Running specific tests: $(join(selected_names, ", "))")
    elseif run_all
        println("Running full test suite (including plot tests and doctests)...")
    else
        println("Running default test suite (plot tests: $(run_plot_tests ? "enabled" : "disabled"))...")
    end
    run_and_time_tests()
end

if run_doctest
    println("Running doctests...")
    include("doctest.jl")
elseif !is_worker
    println("Skipping doctests (pass --doctest to enable).")
end
