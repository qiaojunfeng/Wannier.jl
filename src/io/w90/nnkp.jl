export write_nnkp

"""
    KSpaceStencil(nnkp)
    KSpaceStencil(nnkp, bweights)

The stencil of a wannier90 `nnkp` file parsed by [`read_nnkp`](@ref), e.g.
`KSpaceStencil(read_nnkp("si.nnkp"))`. The b-vectors and their order are those
of the first kpoint.

A `nnkp` file stores no b-vector weights: by default they are computed with
[`compute_bweights`](@ref). Pass `bweights` when that is impossible, e.g. the
6 cubic neighbors of [`write_nnkp_cubic`](@ref) are not a complete stencil and
[`parallel_transport`](@ref) does not need weights, so `zeros(6)` will do.
"""
function KSpaceStencil(nnkp::AbstractDict)
    return KSpaceStencil(nnkp["recip_lattice"], nnkp["kpoints"], nnkp["kpb_k"], nnkp["kpb_G"])
end

function KSpaceStencil(nnkp::AbstractDict, bweights::AbstractVector)
    recip_lattice, kpoints = nnkp["recip_lattice"], nnkp["kpoints"]
    bvectors = get_bvectors(recip_lattice, kpoints, nnkp["kpb_k"], nnkp["kpb_G"])
    return KSpaceStencil(recip_lattice, vec3(guess_kgrid(kpoints)), kpoints, bvectors, bweights)
end

"""
    $(SIGNATURES)

Write nnkp that can be used by `pw2wannier90`.

# Arguments
- `filename`: the filename to write to
- `kstencil`: a [`KSpaceStencil`](@ref) object

!!! tip

    Some important tags in `nnkp` file (can be passed as keyword arguments):
    - `n_wann`: the number of WFs, needed by `pw2wannier90`
    - `exclude_bands`: the bands (often semicore states) to exclude, needed by
        `pw2wannier90`

    For other keyword arguments, see [`WannierIO.write_nnkp`](@ref).

The neighbors are listed in the per-kpoint order `order`, by default that of
wannier90 ([`w90_bvector_order`](@ref)).
"""
function write_nnkp(
        filename::AbstractString, kstencil::KSpaceStencil;
        order::AbstractMatrix{Int} = w90_bvector_order(kstencil), kwargs...,
    )
    kpb_k, kpb_G = kpb_tables(kstencil, order)
    params = OrderedDict{String, Any}(
        "lattice" => real_lattice(kstencil),
        "recip_lattice" => reciprocal_lattice(kstencil),
        "kpoints" => kstencil.kpoints,
        "kpb_k" => kpb_k,
        "kpb_G" => kpb_G,
    )
    for (k, v) in kwargs
        params[string(k)] = v
    end
    return WannierIO.write_nnkp(filename, params)
end

"""
    $(SIGNATURES)

Check if the kpoint stencil (bvectors) contain 6 cubic neighbors.

[`parallel_transport`](@ref) requires the 6 nearest neighbors.

# Arguments
- `kpoints`: the kpoints in fractional coordinates
- `kpb_k`: indices of kpoint (in `kpoints`) that is translational equivalent to k+b
- `kpb_G`: translation vector that maps k to k+b
"""
function has_cubic_neighbors(
        kpoints::AbstractVector,
        kpb_k::AbstractMatrix,
        kpb_G::AbstractMatrix;
        kgrid::AbstractVector = guess_kgrid(kpoints),
        atol::AbstractFloat = 1.0e-6,
    )
    dkx, dky, dkz = 1 ./ kgrid
    # In fractional coordinates
    bvectors_cubic = [
        [dkx, 0.0, 0.0],
        [0.0, dky, 0.0],
        [0.0, 0.0, dkz],
        [-dkx, 0.0, 0.0],
        [0.0, -dky, 0.0],
        [0.0, 0.0, -dkz],
    ]

    # Only need to check the first kpoint
    idx = 1
    bvectors = kpoints[kpb_k[:, idx]] .+ kpb_G[:, idx] .- Ref(kpoints[idx])

    for b in bvectors_cubic
        if isnothing(findfirst(isapprox(b; atol), bvectors))
            return false
        end
    end
    return true
end

function has_cubic_neighbors(kstencil::KSpaceStencil; atol::AbstractFloat = 1.0e-6)
    return has_cubic_neighbors(
        kstencil.kpoints, kstencil.kpb_k, kstencil.kpb_G; kstencil.kgrid, atol
    )
end

function has_cubic_neighbors(filename::AbstractString; atol::AbstractFloat = 1.0e-6)
    nnkp = read_nnkp(filename)
    return has_cubic_neighbors(nnkp["kpoints"], nnkp["kpb_k"], nnkp["kpb_G"]; atol)
end

"""
    $(SIGNATURES)

Write a nnkp file with 6 cubic neighbors. Useful for [`parallel_transport`](@ref).

!!! note

    `nnkp` file also contains the `exclude_bands` parameters, which will affect
    the `mmn` file computed by `pw2wannier90.x`.

# Arguments
- `filename`: the filename of the new `nnkp` file
- `win`: the Wannier90 parameters, e.g. returned by [`read_win`](@ref)
"""
function write_nnkp_cubic(filename::AbstractString, win::Union{NamedTuple, AbstractDict})
    recip_latt = reciprocal_lattice(win["unit_cell_cart"])
    kstencil = generate_kspace_stencil(
        recip_latt, win["mp_grid"], win["kpoints"], Wannier.CubicNearestKSpaceStencil()
    )
    return write_nnkp(
        filename,
        kstencil;
        exclude_bands = get(win, "exclude_bands", nothing),
        # Need a fake projections block such that pw2wannier90.x can run
        projections = WannierIO.HydrogenOrbital[],
    )
end

function write_nnkp_cubic(filename::AbstractString, win::AbstractString)
    return write_nnkp_cubic(filename, read_win(win))
end
