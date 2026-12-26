export read_w90, write_w90

"""
The [`disentanglement_states`](@ref) keywords of the Wannier90 parameters
`win`. The projectability thresholds only apply with `dis_froz_proj`, which
needs both of them: the automatic thresholds of Wannier90 (`dis_proj_auto`,
used when `dis_froz_proj` is set without `dis_proj_min`/`dis_proj_max`) are
not supported.
"""
function _disentanglement_keywords(win::AbstractDict)
    energies = ("dis_win_min", "dis_win_max", "dis_froz_min", "dis_froz_max")
    keywords = (; (Symbol(key) => win[key] for key in energies if haskey(win, key))...)
    get(win, "dis_froz_proj", false) || return keywords
    has_min, has_max = haskey(win, "dis_proj_min"), haskey(win, "dis_proj_max")
    has_min || has_max || throw(
        ArgumentError(
            "dis_froz_proj without dis_proj_min/dis_proj_max selects the thresholds " *
                "automatically (dis_proj_auto), which is not supported; set both",
        ),
    )
    has_min && has_max ||
        throw(ArgumentError("dis_froz_proj needs both dis_proj_min and dis_proj_max"))
    return (; keywords..., dis_proj_min = win["dis_proj_min"], dis_proj_max = win["dis_proj_max"])
end

"""
    $(SIGNATURES)

Read `win` and `mmn` files, and read `amn`/`eig` files if they exist.

The gauges come from `amn`, or from the `chk` file when `chk` is given, in
which case `amn` is not read.

# Keyword arguments
- chk: path of a wannier90 `chk` (or `chk.fmt`) file to take the gauges from,
    e.g. the result of a previous wannier90 run, `chk = "\$prefix.chk"`.
- orthonormalize_projections: Lowdin orthonormalization after reading `amn` matrices.
    Should be `true` for most cases, since usually the input `amn` matrices are
    not guaranteed to be unitary or semi-unitary. Only applies without `chk`.
    With `false`, `model.gauges` is the raw `amn` and generally not
    semi-unitary, so quantities evaluated on it, such as [`spread`](@ref), are
    meaningless; it serves only as a starting point for [`localize`](@ref),
    whose layouts orthonormalize it.
- use_mmn_bvectors: use the b-vectors in `mmn` file instead of regenerating them.
    Either way the finite-difference order is the `higher_order_n` of the
    `win` (default 1), and the weights are those of
    `kspace_stencil(...; order = higher_order_n)`.
- kstencil_algorithm: algorithm of [`kspace_stencil`](@ref) when
    `use_mmn_bvectors` is `false`. Default is `FirstOrderKSpaceStencil()`.

The kpoints are those of the `win` file restored to the exact `mp_grid` mesh
by [`snap_kpoints`](@ref), so that the digits they were printed with do not
enter the Fourier phases (wannier90 uses them as printed, which differs at
the ``10^{-7}`` eV level for eight decimals).
"""
function read_w90(
        prefix::AbstractString;
        chk::Union{Nothing, AbstractString} = nothing,
        orthonormalize_projections::Bool = true,
        use_mmn_bvectors::Bool = true,
        kstencil_algorithm::KSpaceStencilAlgorithm = default_kstencil_algo(),
    )
    isnothing(chk) || orthonormalize_projections ||
        throw(
        ArgumentError(
            "orthonormalize_projections only applies to gauges read from amn, not with chk"
        ),
    )
    win = read_win(prefix * ".win")
    n_bands = win["num_bands"]
    n_wann = win["num_wann"]
    lattice = win["unit_cell_cart"]
    recip_lattice = reciprocal_lattice(lattice)
    # the file digits of the kpoints would enter every phase e^{-2πi k·R}
    kpoints = snap_kpoints(win["kpoints"], win["mp_grid"])
    n_kpts = length(kpoints)

    isfile(prefix * ".mmn") || error("$(prefix).mmn file does not exist")
    mmn = read_mmn(prefix * ".mmn")
    n_bvecs = size(mmn.M, 3)
    # check consistency for mmn
    @assert size(mmn.M, 4) == n_kpts "different n_kpoints in mmn and win files"
    @assert size(mmn.M, 1) == n_bands && size(mmn.M, 2) == n_bands "different n_bands in mmn and win files"

    order = _w90_higher_order(win)
    if use_mmn_bvectors
        kneighbors = KpointNeighbors(recip_lattice, kpoints, mmn.kpb_k, mmn.kpb_G)
        _, multiple = _split_multiples(kneighbors.kstencil.bvectors)
        maximum(multiple) == order || error(
            "the mmn b-vectors are a stencil of order $(maximum(multiple)), the win has higher_order_n = $order"
        )
    else
        kstencil = kspace_stencil(
            recip_lattice, win["mp_grid"], kpoints, kstencil_algorithm;
            atol = get(win, "kmesh_tol", nothing),
            max_shells = get(win, "search_shells", nothing), order,
            gamma_only = get(win, "gamma_only", false),
        )
        @assert n_bvectors(kstencil) == n_bvecs "different n_bvectors in mmn and win files"
        kneighbors = KpointNeighbors(kstencil, kpoints)
    end
    # the file lists the neighbors of each kpoint in its own order; throws if
    # a generated stencil misses one of them
    overlaps = invpermute_bvectors(mmn.M, bvector_order(kneighbors, mmn.kpb_k, mmn.kpb_G))

    if !isnothing(chk)
        gauges = WannierIO.gauge_matrices(read_chk(chk))
        @assert size(gauges, 3) == n_kpts "different n_kpoints in chk and win files"
        @assert size(gauges, 1) == n_bands && size(gauges, 2) == n_wann "different n_bands or n_wannier in chk and win files"
    elseif isfile(prefix * ".amn")
        if orthonormalize_projections
            gauges = read_amn_ortho("$prefix.amn")
        else
            gauges = read_amn("$prefix.amn").A
        end
        @assert size(gauges, 3) == n_kpts "different n_kpoints in amn and win files"
        @assert size(gauges, 1) == n_bands && size(gauges, 2) == n_wann "different n_bands or n_wannier in amn and win files"
    else
        gauges = zeros_gauge(ComplexF64, n_bands, n_wann, n_kpts)
        @warn "$prefix.amn file does not exist, set U to zeros"
    end

    disentangle = n_bands != n_wann
    if isfile(prefix * ".eig")
        eigenvalues = read_eig(prefix * ".eig")
        @assert size(eigenvalues, 2) == n_kpts "different n_kpoints in eig and win files"
        @assert size(eigenvalues, 1) == n_bands "different n_bands in eig and win files"
    else
        @assert !disentangle "eig file is required for disentanglement"
        eigenvalues = zeros(Float64, n_bands, n_kpts)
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
            eigenvalues, projectability; _disentanglement_keywords(win)...
        )
    else
        # isolated: every state is frozen (the Model constructor enforces it)
        frozen_states = trues(n_bands, n_kpts)
        included_states = trues(n_bands, n_kpts)
    end

    return Model(
        Crystal(lattice, win["atoms_frac"]),
        kneighbors,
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

The `mmn` file lists the neighbors in the per-kpoint order of wannier90, see
[`write_mmn`](@ref).

# Keyword arguments
- `binary`: write `eig`, `mmn`, and `amn` in Fortran binary format
"""
function write_w90(prefix::AbstractString, model::Model; binary::Bool = false)
    outname(suffix) = "$prefix.$suffix"

    write_eig(outname("eig"), model.eigenvalues; binary)
    write_mmn(outname("mmn"), model.overlaps, model.kneighbors; binary)
    write_amn(outname("amn"), model.gauges; binary)
    return nothing
end

"""
    KPath(model::Model; n_points_first_segment = 100)

Standard high-symmetry k-point path of the crystal structure of `model`,
see [`KPath(::Crystal)`](@ref). Requires `using Spglib` and `import Brillouin`;
not `using Brillouin`, which exports its own `KPath`.
"""
CrystalBase.KPath(model::Model; kwargs...) = KPath(model.crystal; kwargs...)
