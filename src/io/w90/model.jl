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
            eigenvalues, projectability; _disentanglement_keywords(win)...
        )
    else
        # isolated: every state is frozen (the Model constructor enforces it)
        frozen_states = trues(nbands, nkpts)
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
