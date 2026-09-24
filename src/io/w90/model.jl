export read_w90, write_w90

"""
    disentanglement_states(win, eigenvalues, projectability; frozen_states = nothing)
        -> (frozen_states, included_states)

Select the frozen and included states of disentanglement from the Wannier90
parameters `win`, as `wannier90.x` does.

With the default energy selection, the included states lie inside the outer
window `dis_win_min`/`dis_win_max` and the frozen states inside the inner
window `dis_froz_min`/`dis_froz_max`. With `dis_froz_proj = true` the
selection is by projectability, which needs both `dis_proj_min` and
`dis_proj_max`: inside the outer window, a state is frozen when its
projectability is at least `dis_proj_max` or it lies in the inner window, and
included when it is frozen or its projectability is at least `dis_proj_min`,
so states can be excluded in the middle of a band manifold.

`projectability` is the `n_bands × n_kpoints` total projectability
``\\sum_n |A_{mn\\mathbf{k}}|^2`` of the raw projections, only read with
`dis_froz_proj`. A given `frozen_states` mask replaces the frozen selection.

!!! note

    The automatic thresholds of Wannier90 (`dis_proj_auto`, used when
    `dis_froz_proj` is set without `dis_proj_min`/`dis_proj_max`) are not
    supported.
"""
function disentanglement_states(
        win::AbstractDict, eigenvalues::AbstractMatrix, projectability;
        frozen_states::Union{Nothing, AbstractMatrix{Bool}} = nothing,
    )
    window = get_included_states(
        eigenvalues, get(win, "dis_win_max", Inf), get(win, "dis_win_min", -Inf)
    )
    dis_froz_max = get(win, "dis_froz_max", nothing)
    frozen_energy = if isnothing(dis_froz_max)
        falses(size(eigenvalues))
    else
        get_frozen_states(eigenvalues, dis_froz_max, get(win, "dis_froz_min", -Inf))
    end
    if !get(win, "dis_froz_proj", false)
        frozen = isnothing(frozen_states) ? frozen_energy : BitMatrix(frozen_states)
        return frozen, window
    end

    dis_proj_min = get(win, "dis_proj_min", nothing)
    dis_proj_max = get(win, "dis_proj_max", nothing)
    isnothing(dis_proj_min) && isnothing(dis_proj_max) && throw(
        ArgumentError(
            "dis_froz_proj without dis_proj_min/dis_proj_max selects the thresholds " *
                "automatically (dis_proj_auto), which is not supported; set both",
        ),
    )
    (isnothing(dis_proj_min) || isnothing(dis_proj_max)) &&
        throw(ArgumentError("dis_froz_proj needs both dis_proj_min and dis_proj_max"))
    0 <= dis_proj_min <= dis_proj_max <= 1 || throw(
        ArgumentError("need 0 ≤ dis_proj_min ≤ dis_proj_max ≤ 1, got $dis_proj_min, $dis_proj_max")
    )
    isnothing(projectability) &&
        throw(ArgumentError("dis_froz_proj needs the projectability of the states"))
    size(projectability) == size(eigenvalues) ||
        throw(DimensionMismatch("projectability and eigenvalues have different sizes"))
    # as Wannier90, which needs normalized projections, e.g. pseudo-atomic ones
    all(p -> -1.0e-6 <= p <= 1 + 1.0e-6, projectability) || throw(
        ArgumentError(
            "projectability outside [0, 1] (range $(extrema(projectability))): " *
                "dis_froz_proj needs normalized projections",
        ),
    )

    frozen = if isnothing(frozen_states)
        window .& ((projectability .>= dis_proj_max) .| frozen_energy)
    else
        BitMatrix(frozen_states)
    end
    included = window .& (frozen .| (projectability .>= dis_proj_min))
    return BitMatrix(frozen), BitMatrix(included)
end

"""
    $(SIGNATURES)

Read `win` and `mmn` files, and read `amn`/`eig` files if they exist.

The gauges come from `amn`, or from the `chk` file when `chk` is given, in
which case `amn` is not read.

# Keyword arguments
- chk: path of a wannier90 `chk` (or `chk.fmt`) file to take the gauges from,
    e.g. the result of a previous wannier90 run, `chk = "\$prefix.chk"`.
- ortho_amn: Lowdin orthonormalization after reading `amn` matrices.
    Should be `true` for most cases, since usually the input `amn` matrices are
    not guaranteed to be unitary or semi-unitary. Only applies without `chk`.
- use_mmn_bvecs: use the b-vectors in `mmn` file instead of regenerating them.
- kstencil_algo: algorithm to generate `KSpaceStencil` if `use_mmn_bvecs` is `false`.
    Default is `generate_kspace_stencil`.
"""
function read_w90(
        prefix::AbstractString;
        chk::Union{Nothing, AbstractString} = nothing,
        ortho_amn::Bool = true,
        use_mmn_bvecs::Bool = true,
        kstencil_algo::KSpaceStencilAlgorithm = default_kstencil_algo(),
    )
    isnothing(chk) || ortho_amn ||
        throw(ArgumentError("ortho_amn only applies to gauges read from amn, not with chk"))
    win = read_win(prefix * ".win")
    nbands = win["num_bands"]
    nwann = win["num_wann"]
    lattice = win["unit_cell_cart"]
    recip_lattice = reciprocal_lattice(lattice)
    nkpts = length(win["kpoints"])

    isfile(prefix * ".mmn") || error("$(prefix).mmn file does not exist")
    mmn = read_mmn(prefix * ".mmn")
    overlaps = mmn.M
    kpb_k = mmn.kpb_k
    kpb_G = mmn.kpb_G
    nbvecs = size(overlaps, 3)
    # check consistency for mmn
    @assert size(overlaps, 4) == nkpts "different n_kpoints in mmn and win files"
    @assert size(overlaps, 1) == nbands && size(overlaps, 2) == nbands "different n_bands in mmn and win files"

    if use_mmn_bvecs
        kstencil = KSpaceStencil(recip_lattice, win["kpoints"], kpb_k, kpb_G)
    else
        atol = get(win, "kmesh_tol", default_w90_kmesh_tol())
        kstencil = generate_kspace_stencil(
            recip_lattice, win["mp_grid"], win["kpoints"], kstencil_algo; atol
        )
        @assert n_bvectors(kstencil) == nbvecs "different n_bvectors in mmn and win files"
        @assert kstencil.kpb_k == kpb_k "auto generated kpb_k are different from mmn file"
        @assert kstencil.kpb_G == kpb_G "auto generated kpb_G are different from mmn file"
        # overlaps = zeros_overlap(ComplexF64, nbands, nbvecs, nkpts)
        # @warn "$prefix.mmn file does not exist, set M to zeros"
    end

    if !isnothing(chk)
        gauges = WannierIO.gauge_matrices(read_chk(chk))
        @assert size(gauges, 3) == nkpts "different n_kpoints in chk and win files"
        @assert size(gauges, 1) == nbands && size(gauges, 2) == nwann "different n_bands or n_wannier in chk and win files"
    elseif isfile(prefix * ".amn")
        if ortho_amn
            gauges = read_amn_ortho("$prefix.amn")
        else
            gauges = read_amn("$prefix.amn").A
        end
        @assert size(gauges, 3) == nkpts "different n_kpoints in amn and win files"
        @assert size(gauges, 1) == nbands && size(gauges, 2) == nwann "different n_bands or n_wannier in amn and win files"
    else
        gauges = zeros_gauge(ComplexF64, nbands, nwann, nkpts)
        @warn "$prefix.amn file does not exist, set U to zeros"
    end

    disentangle = nbands != nwann
    if isfile(prefix * ".eig")
        eigenvalues = read_eig(prefix * ".eig")
        @assert size(eigenvalues, 2) == nkpts "different n_kpoints in eig and win files"
        @assert size(eigenvalues, 1) == nbands "different n_bands in eig and win files"
    else
        @assert !disentangle "eig file is required for disentanglement"
        eigenvalues = zeros(Float64, nbands, nkpts)
        @warn "$prefix.eig file does not exist, set eigenvalues to zeros"
    end

    if disentangle
        # Wannier90 measures the projectability on the raw amn, before orthonormalization
        projectability = if get(win, "dis_froz_proj", false)
            isfile(prefix * ".amn") ||
                error("$prefix.amn file is required for dis_froz_proj")
            total_projectability(read_amn(prefix * ".amn").A)
        end
        frozen_states, included_states = disentanglement_states(
            win, eigenvalues, projectability
        )
    else
        frozen_states = falses(nbands, nkpts)
        included_states = trues(nbands, nkpts)
    end

    return Model(
        Crystal(lattice, win["atoms_frac"]),
        kstencil,
        overlaps,
        gauges,
        eigenvalues,
        frozen_states,
        included_states,
    )
end

"""
    $(SIGNATURES)

Write `Model` into `eig`, `mmn`, `amn` files.

# Keyword arguments
- `binary`: write `eig`, `mmn`, and `amn` in Fortran binary format
"""
function write_w90(prefix::AbstractString, model::Model; binary::Bool = false)
    outname(suffix) = "$prefix.$suffix"

    write_eig(outname("eig"), model.eigenvalues; binary)
    write_mmn(outname("mmn"), model.overlaps, model.kstencil; binary)
    write_amn(outname("amn"), model.gauges; binary)
    return nothing
end

"""
    KPath(model::Model; n_points_first_segment = 100)

Standard high-symmetry k-point path of the crystal structure of `model`,
see [`KPath(::Crystal)`](@ref). Requires `using Spglib, Brillouin`.
"""
CrystalBase.KPath(model::Model; kwargs...) = KPath(model.crystal; kwargs...)
