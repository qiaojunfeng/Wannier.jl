using TOML: TOML

"""
    $(SIGNATURES)

Select the smallest Wannier basis of an energy window.

From the IBZ files of `prefix` (`isym`, `iamn`, `immn`, `ieig`, with the
`nnkp` and `win`), whose projections are a superset of trial orbitals,
find the smallest symmetry-compatible basis that reproduces the bands of
the target window of `request_file` within its tolerances, on the mesh of
the files: see [`select_basis`](@ref) for the search. Returns the
[`BasisSelection`](@ref).

The request is a TOML file:

```toml
[energy]
reference = 6.2031            # eV, the zero of the windows below
target = [-inf, 10.0]         # the states to reproduce
outer = [-inf, 14.0]          # the states the Wannier functions may mix
frozen_margin = 0.5           # optional, default 0.5

[reference_bands]
prefix = "bands/qe"           # qe_band.dat and qe_band.kpt, eV as in the ieig
first_band = 1                # optional: the reference band that is band 1 of the files

[tolerance]
rms = 0.010                   # eV
max = 0.050

[superset]                    # optional
semicore = [1, 2, 3, 4]       # columns of the shells that may be detached, or "species:shell" names
shells = { Cu = ["3s", "3p", "3d", "4s", "4p"] }   # shell of each radial key of the orb file
orthogonalized = false        # whether pw2wannier90 orthogonalized the projections
allow_orthogonalized = false
# use_projector_overlaps = true   # omit to detect prefix.isao for raw projections
min_projectability = 0.9

[search]                      # optional
detach = "semicore"           # "none", "semicore", "all"
detach_depth = 10.0           # eV: detach only groups of bands this far below the reference; default 10
max_candidates = 20           # band representations localized per dimension
max_dimension = 12
stop_at_first_pass = false
order = "projectability"      # smallest basis that holds the frozen states first, stop at the first pass; or "dimension"
max_failures = 8              # with that order, stop after this many localized candidates fail
candidates = [[1, 2, 3, 4]]   # explicit bases as superset columns, instead of the enumeration

[disentanglement]             # optional
dis_proj_min = 0.01           # a state below it leaves the included states of a candidate
dis_proj_max = 0.95           # a state from it on is frozen as well
freeze_by_projectability = false   # instead of dis_proj_max: the smallest projectability of the frozen states
projectability_weight = 100.0      # soft freezing: price (Å²) of a left-out state, weighted by projectability; 0 for none

[solver]                      # optional
objective = "frechet"        # or "marzari_vanderbilt"
max_iter = 1000
g_tol = 1e-5
n_restarts = 0
```

The reference bands are the DFT bands on kpoints away from the mesh, e.g. a
band path, in the wannier90 band format. The projections must be the raw
ones: with those orthogonalized by pw2wannier90, a subset of columns is no
longer the orbitals it is named after, and the command refuses them unless
`allow_orthogonalized`.

For raw projections, the command uses `prefix.isao` when available. Set
`use_projector_overlaps = true` to require it or `false` to ignore it.
With projector overlaps, the command scores and exports the atomic Löwdin
projections. It separately orthonormalizes the starting gauge in band space
for localization. Without the file, the default score uses the span in
band space. The report records the resolved choice.

The report `out_prefix_select_basis.toml` holds the outcome, the resolved
request and every candidate with what was measured on it. When a basis is
selected, `out_prefix` is also a complete set of IBZ files of that basis,
on which the other commands run as on any prefix (`wannier tb out_prefix
out_prefix_u_ibz.mat --symmetric`): its gauge `out_prefix_u_ibz.mat`, the
`nnkp` (and `orb`) with its orbitals, the `iamn` recombined from the
superset, the `isym` with its orbital representations, the `win` with its
number of functions and windows, and links to the `immn` and `ieig` of
`prefix`. A search without a selection is not an error: the report says
why, and the files of an earlier selection under `out_prefix` are removed.

# Keyword Arguments
- `out_prefix`: prefix of the output files. Default is `wjl`, so that the
    files of `prefix` are not overwritten.
"""
@command function Wannier.select_basis(
        prefix::AbstractString, request_file::AbstractString;
        out_prefix::AbstractString = "wjl",
    )
    isfile(request_file) || throw(ArgumentError("$request_file does not exist"))
    request = _read_request(request_file, prefix)
    request.orthogonalized && !request.allow_orthogonalized && throw(
        ArgumentError(
            "the projections of $prefix were orthogonalized by pw2wannier90 (atom_proj_ortho), so " *
                "a subset of them is not the orbitals it is named after; export them without, " *
                "or set allow_orthogonalized",
        ),
    )
    request.use_projector_overlaps && request.orthogonalized &&
        throw(ArgumentError("atomic overlaps require raw projections"))
    request.use_projector_overlaps && !isfile("$prefix.isao") &&
        throw(ArgumentError("use_projector_overlaps requires $prefix.isao"))
    sm, projections = _read_superset(prefix)
    projector_overlaps = request.use_projector_overlaps ? read_sao("$prefix.isao").S : nothing
    kpoints, E_ref = _read_reference_bands(request.reference_prefix)
    1 <= request.first_band <= size(E_ref, 1) ||
        throw(ArgumentError("first_band = $(request.first_band) outside the $(size(E_ref, 1)) reference bands"))
    reference_bands = request.first_band:min(size(E_ref, 1), request.first_band + n_bands(sm) - 1)
    common = (;
        projector_overlaps, request.target_window, request.outer_window, request.atol_rms, request.atol_max,
        request.frozen_margin, reference_bands, request.min_superset_projectability,
        request.stop_at_first_pass, request.n_restarts, request.max_iter, request.g_tol,
        objective = _request_objective(request.objective), request.dis_proj_min, request.dis_proj_max,
        request.freeze_by_projectability, request.projectability_weight, request.order, request.max_failures,
    )
    selection = if isnothing(request.candidates)
        win = read_win("$prefix.win")
        setting = standard_setting(Crystal(win["unit_cell_cart"], win["atoms_frac"]))
        select_basis(
            sm, projections, setting, kpoints, E_ref; common..., request.max_candidates,
            request.max_dimension, request.detach,
            detach_below = isfinite(request.target_window[1]) ? request.target_window[1] :
                request.energy_reference - request.detach_depth,
            semicore = _semicore_columns(request.semicore, request.shells, projections),
        )
    else
        for columns in request.candidates
            all(in(eachindex(projections)), columns) ||
                throw(ArgumentError("candidate $columns is not a list of the $(length(projections)) superset columns"))
        end
        select_basis(sm, projections, [projections[columns] for columns in request.candidates], kpoints, E_ref; common...)
    end
    _remove_outputs(out_prefix)
    _write_report("$(out_prefix)_select_basis.toml", selection, request, prefix, sm, projections)
    isnothing(selection.selected) ||
        _write_selected_model(out_prefix, prefix, sm, projections, selection, projector_overlaps)
    println(selection.outcome, ": ", selection.message)
    return selection
end

push!(REQUIRES_SYMMETRY, "select-basis")

# The request of `select_basis`, with its energies made absolute
function _read_request(file::AbstractString, prefix::AbstractString)
    toml = TOML.parsefile(file)
    section(name) = get(toml, name, Dict{String, Any}())
    function required(table, name, key)
        haskey(table, key) || throw(ArgumentError("$file: [$name] needs `$key`"))
        return table[key]
    end
    energy, bands, tolerance = section("energy"), section("reference_bands"), section("tolerance")
    superset, search, solver = section("superset"), section("search"), section("solver")
    orthogonalized = Bool(get(superset, "orthogonalized", false))
    use_projector_overlaps = Bool(get(superset, "use_projector_overlaps", !orthogonalized && isfile("$prefix.isao")))
    reference = Float64(required(energy, "energy", "reference"))
    function window(key)
        w = required(energy, "energy", key)
        w isa AbstractVector && length(w) == 2 || throw(ArgumentError("$file: [energy] $key must be [lo, hi]"))
        return (Float64(w[1]) + reference, Float64(w[2]) + reference)
    end
    detach = Symbol(get(search, "detach", "semicore"))
    disentanglement = section("disentanglement")
    threshold(key) = haskey(disentanglement, key) ? Float64(disentanglement[key]) : nothing
    reference_prefix = String(required(bands, "reference_bands", "prefix"))
    isabspath(reference_prefix) || (reference_prefix = joinpath(dirname(abspath(file)), reference_prefix))
    return (;
        energy_reference = reference,
        target_window = window("target"), outer_window = window("outer"),
        frozen_margin = Float64(get(energy, "frozen_margin", 0.5)),
        reference_prefix, first_band = Int(get(bands, "first_band", 1)),
        atol_rms = Float64(required(tolerance, "tolerance", "rms")),
        atol_max = Float64(required(tolerance, "tolerance", "max")),
        semicore = get(superset, "semicore", Any[]),
        shells = Dict{String, Vector{String}}(k => String.(v) for (k, v) in get(superset, "shells", Dict{String, Any}())),
        orthogonalized, use_projector_overlaps,
        allow_orthogonalized = Bool(get(superset, "allow_orthogonalized", false)),
        min_superset_projectability = Float64(get(superset, "min_projectability", 0.9)),
        detach, detach_depth = Float64(get(search, "detach_depth", 10.0)),
        max_candidates = Int(get(search, "max_candidates", 20)),
        max_dimension = haskey(search, "max_dimension") ? Int(search["max_dimension"]) : nothing,
        stop_at_first_pass = Bool(get(search, "stop_at_first_pass", false)),
        candidates = haskey(search, "candidates") ? [Int.(c) for c in search["candidates"]] : nothing,
        max_iter = Int(get(solver, "max_iter", 1000)), g_tol = Float64(get(solver, "g_tol", 1.0e-5)),
        n_restarts = Int(get(solver, "n_restarts", 0)),
        objective = String(get(solver, "objective", "frechet")),
        dis_proj_min = threshold("dis_proj_min"), dis_proj_max = threshold("dis_proj_max"),
        freeze_by_projectability = Bool(get(disentanglement, "freeze_by_projectability", false)),
        projectability_weight = Float64(get(disentanglement, "projectability_weight", 100.0)),
        order = Symbol(get(search, "order", "projectability")),
        max_failures = Int(get(search, "max_failures", 8)),
    )
end

# The objective a `[solver] objective` entry of the request names
function _request_objective(name::AbstractString)
    name == "marzari_vanderbilt" && return MarzariVanderbilt()
    name == "frechet" && return Frechet()
    throw(ArgumentError("[solver] objective must be \"marzari_vanderbilt\" or \"frechet\", got \"$name\""))
end

# The superset model of the IBZ files of `prefix`, with the raw projections,
# and its ordered orbitals: those of the `.nnkp`, else of the `.orb`
function _read_superset(prefix::AbstractString)
    isfile("$prefix.iamn") || throw(ArgumentError("$prefix.iamn does not exist"))
    # the header line of the projections: bands, kpoints, projections
    n_bands, _, n_projections = parse.(Int, split(open(io -> (readline(io); readline(io)), "$prefix.iamn")))
    n_projections <= n_bands || throw(
        ArgumentError(
            "$prefix.iamn projects $n_bands bands on $n_projections orbitals: a superset needs " *
                "at least as many bands as orbitals, compute more bands",
        ),
    )
    sm = read_w90_ibz(prefix; orthonormalize_projections = false)
    nnkp = read_nnkp("$prefix.nnkp")
    projections = if Wannier._has_nnkp_projections(nnkp)
        something(nnkp.spinor_projections, nnkp.projections)
    else
        orb = Wannier._read_orb_without_nnkp_projections(prefix, nnkp)
        isnothing(orb) && throw(
            ArgumentError("$prefix.nnkp lists no projections and there is no $prefix.orb: the orbitals of the superset are unknown"),
        )
        orb.orbitals
    end
    return sm, projections
end

# Reference kpoints (fractional) and band energies (`n_bands × n_kpoints`,
# eV) of the wannier90 band files `prefix_band.kpt` and `prefix_band.dat`
function _read_reference_bands(prefix::AbstractString)
    for suffix in ("_band.kpt", "_band.dat")
        isfile(prefix * suffix) || throw(ArgumentError("the reference band file $prefix$suffix does not exist"))
    end
    kpt = WannierIO.read_w90_band_kpt("$(prefix)_band.kpt")
    dat = WannierIO.read_w90_band_dat("$(prefix)_band.dat")
    size(dat.eigenvalues, 2) == length(kpt.kpoints) || throw(
        ArgumentError("$(prefix)_band.dat has $(size(dat.eigenvalues, 2)) kpoints, $(prefix)_band.kpt $(length(kpt.kpoints))"),
    )
    return kpt.kpoints, dat.eigenvalues
end

# the name of a superset orbital in the report: site, shell and function
function _orbital_name(o::Wannier.Orbital, shells::AbstractDict)
    site = join((round(x; digits = 5) for x in o.center), ",")
    if o isa WannierIO.AtomicOrbital
        names = get(shells, o.species, String[])
        shell = o.radial <= length(names) ? names[o.radial] : "radial$(o.radial)"
        return "$(o.species)$(o.atom):$shell:$(replace(o.label, " " => ""))"
    end
    label = replace(Wannier._orbital_label(o), " " => "")
    return "($site):$label" * (hasproperty(o, :spin) ? ",s=$(o.spin)" : "")
end

# The semicore columns of a request: integers as they are, "species:shell"
# names through the shell of each radial key of the `.orb` projectors
function _semicore_columns(semicore, shells::AbstractDict, projections)
    columns = Int[]
    for entry in semicore
        if entry isa Integer
            entry in eachindex(projections) ||
                throw(ArgumentError("semicore column $entry outside the $(length(projections)) superset columns"))
            push!(columns, entry)
        else
            species, shell = split(String(entry), ":")
            found = findall(projections) do o
                o isa WannierIO.AtomicOrbital && o.species == species &&
                    o.radial <= length(get(shells, species, String[])) && shells[species][o.radial] == shell
            end
            isempty(found) && throw(
                ArgumentError("semicore shell $entry is not in the superset: [superset] shells must name the radial keys of the orb file"),
            )
            append!(columns, found)
        end
    end
    return sort!(unique!(columns))
end

const _SELECTED_SUFFIXES = (
    "_select_basis.toml", "_u_ibz.mat", ".nnkp", ".orb", ".iamn", ".isym", ".win", ".immn", ".ieig",
)

# an earlier selection under `out_prefix` must not survive a search that selects nothing
function _remove_outputs(out_prefix::AbstractString)
    for suffix in _SELECTED_SUFFIXES
        rm(out_prefix * suffix; force = true)
    end
    return nothing
end

_toml_window(window) = [window[1], window[2]]

function _write_report(file, selection::BasisSelection, request, prefix, sm, projections)
    names = [_orbital_name(o, request.shells) for o in projections]
    E = sm.eigenvalues
    frozen = selection.frozen_states
    report = Dict{String, Any}(
        "outcome" => String(selection.outcome),
        "message" => selection.message,
        "unexplored_dimensions" => selection.unexplored_dimensions,
        "request" => Dict{String, Any}(
            "energy_reference" => request.energy_reference,
            "target_window" => _toml_window(request.target_window),
            "outer_window" => _toml_window(request.outer_window),
            "frozen_margin" => request.frozen_margin,
            "reference_bands" => request.reference_prefix, "first_band" => request.first_band,
            "atol_rms" => request.atol_rms, "atol_max" => request.atol_max,
            "detach" => String(request.detach), "detach_depth" => request.detach_depth, "max_candidates" => request.max_candidates,
            "stop_at_first_pass" => request.stop_at_first_pass, "order" => String(request.order), "max_failures" => request.max_failures,
            "freeze_by_projectability" => request.freeze_by_projectability,
            "max_iter" => request.max_iter, "g_tol" => request.g_tol, "n_restarts" => request.n_restarts,
            "objective" => request.objective,
            ("$key" => getfield(request, key) for key in (:dis_proj_min, :dis_proj_max, :projectability_weight) if !isnothing(getfield(request, key)))...,
            "min_superset_projectability" => request.min_superset_projectability,
        ),
        "superset" => Dict{String, Any}(
            "prefix" => abspath(prefix), "n_orbitals" => length(projections), "orbitals" => names,
            "orthogonalized" => request.orthogonalized,
            "use_projector_overlaps" => request.use_projector_overlaps,
        ),
        "mesh" => Dict{String, Any}("kgrid" => collect(kgrid(sm)), "n_kpoints_ibz" => n_kpoints(sm)),
        "windows" => Dict{String, Any}(
            "n_frozen_max" => maximum(count(frozen; dims = 1)),
            "n_included_min" => minimum(count(selection.included_states; dims = 1)),
            "n_target_states" => count(selection.target_states),
        ),
    )
    isnothing(selection.selected) || (report["selected"] = selection.selected)
    isnothing(selection.smallest_feasible_dimension) ||
        (report["smallest_feasible_dimension"] = selection.smallest_feasible_dimension)
    isnothing(selection.limiting_kpoint) ||
        (report["windows"]["limiting_kpoint"] = collect(kpoints(sm)[selection.limiting_kpoint]))
    # the frozen state the superset spans worst
    if any(frozen)
        weakest, at = findmin(i -> frozen[i] ? selection.superset_projectability[i] : Inf, CartesianIndices(frozen))
        report["superset_projectability"] = Dict{String, Any}(
            "min" => weakest, "band" => at[1], "kpoint" => collect(kpoints(sm)[at[2]]), "energy" => E[at],
        )
    end
    report["detached_groups"] = [
        Dict{String, Any}(
            "bands" => [first(g.bands), last(g.bands)], "gap" => g.gap, "orbitals" => names[g.orbitals],
            "columns" => g.orbitals, "projectability" => g.projectability,
            "irreps_match" => g.irreps_match, "removed" => g.removed,
        ) for g in selection.detached_groups
    ]
    report["candidates"] = map(selection.candidates) do c
        entry = Dict{String, Any}(
            "n_wann" => n_wannier(c), "status" => String(c.status), "combination" => c.combination,
            "orbitals" => [_orbital_name(o, request.shells) for o in c.orbitals],
            "converged" => c.converged, "termination_reason" => String(c.termination_reason),
        )
        isnan(c.projectability) || (entry["projectability"] = c.projectability)
        if !isnothing(c.feasibility)
            entry["feasible"] = isfeasible(c.feasibility)
            entry["infeasible_kpoints"] = [collect(kpoints(sm)[ik]) for ik in infeasible_kpoints(c.feasibility)]
        end
        if !isnothing(c.Ω)
            entry["spread"] = c.Ω.Ω
            entry["spreads"] = c.Ω.ω
            entry["covariance_residual"] = c.covariance_residual
        end
        if !isnothing(c.residual)
            entry["residual_rms"] = c.residual.rms
            entry["residual_max"] = c.residual.max
            entry["n_compared_states"] = c.residual.weight
            entry["first_band"] = collect(extrema(filter(>(0), c.residual.first_band); init = (0, 0)))
            entry["hopping_decay"] = c.hopping_decay
            isnothing(c.residual_max_kpoint) || (entry["residual_max_kpoint"] = collect(c.residual_max_kpoint))
        end
        entry
    end
    open(file, "w") do io
        println(io, WannierIO.default_header(), " select-basis report")
        TOML.print(io, report; sorted = true)
    end
    return nothing
end

# The IBZ files of the selected basis under `out_prefix`: see `select_basis`
function _write_selected_model(out_prefix, prefix, sm, projections, selection::BasisSelection, projector_overlaps)
    candidate = selection.candidates[selection.selected]
    orbitals = candidate.orbitals
    n_wann = length(orbitals)
    header = WannierIO.default_header() * " select-basis, $n_wann of the $(length(projections)) projections of $(basename(prefix))"

    write_u_mat("$(out_prefix)_u_ibz.mat", candidate.gauges, kpoints(sm); header = header * ", gauge U(k) of the irreducible kpoints")

    C = Wannier._projection_combination(projections, orbitals)
    A = read_amn("$prefix.iamn").A
    write_amn("$out_prefix.iamn", Wannier._candidate_projections(A, projector_overlaps, C); header)

    isym = read_isym("$prefix.isym")
    reps = orbital_reps(orbitals, isym.symops, real_lattice(sm))
    WannierIO.write_isym(
        "$out_prefix.isym",
        WannierIO.Isym(
            isym.header, isym.n_symops, isym.spinors, isym.symops, isym.n_kpts_ibz, isym.kpoints_ibz,
            isym.n_bands, isym.littlegroup_reps, n_wann, reps,
        ),
    )

    nnkp = read_nnkp("$prefix.nnkp")
    fields = Dict{Symbol, Any}(f => getfield(nnkp, f) for f in fieldnames(typeof(nnkp)))
    if all(o -> o isa WannierIO.HydrogenOrbital, orbitals)
        fields[:projections] = Vector{WannierIO.HydrogenOrbital}(orbitals)
    elseif all(o -> o isa WannierIO.SpinorHydrogenOrbital, orbitals)
        fields[:spinor_projections] = Vector{WannierIO.SpinorHydrogenOrbital}(orbitals)
    elseif all(o -> o isa WannierIO.AtomicOrbital, orbitals)
        fields[:auto_projections] = n_wann
        WannierIO.write_orb(
            "$out_prefix.orb",
            WannierIO.Orb([header], Wannier.isspinor(sm), Vector{WannierIO.AtomicOrbital}(orbitals)),
        )
    else
        throw(ArgumentError("the selected orbitals are of mixed types and fit neither the nnkp nor an orb file"))
    end
    write_nnkp("$out_prefix.nnkp", WannierIO.Nnkp(; fields...))

    # the windows of the selection, as energies: the masks are their states
    E = sm.eigenvalues
    win = read_win("$prefix.win")
    for key in ("dis_proj_min", "dis_proj_max", "dis_froz_proj", "projections", :dis_proj_min, :dis_proj_max, :dis_froz_proj, :projections)
        haskey(win, key) && delete!(win, key)
    end
    set(key, value) = win[first(keys(win)) isa Symbol ? Symbol(key) : key] = value
    set("num_wann", n_wann)
    set("dis_win_min", minimum(E[selection.included_states]) - 1.0e-6)
    set("dis_win_max", maximum(E[selection.included_states]) + 1.0e-6)
    set("dis_froz_min", minimum(E[selection.frozen_states]) - 1.0e-6)
    set("dis_froz_max", maximum(E[selection.frozen_states]) + 1.0e-6)
    write_win("$out_prefix.win", win)

    # relative links, between the resolved paths: a directory that is itself
    # a link (the temporary directory of macOS) would break a path with `..`
    for suffix in (".immn", ".ieig")
        symlink(relpath(realpath(prefix * suffix), realpath(dirname(abspath(out_prefix * suffix)))), out_prefix * suffix)
    end
    return nothing
end
