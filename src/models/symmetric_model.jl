export SymmetricModel

# -----------------------------------------------------------------------------
# `SymmetricModel`: the input of symmetry-constrained (SAWF) localization. It
# bundles everything the IBZ-constrained problem needs; its layouts,
# evaluations and objectives live in src/localization/symmetric/.
# -----------------------------------------------------------------------------

# `SymmetricModel` is the IBZ counterpart of `Model`: the same Bloch data, on the
# IBZ kpoints only, plus the constraint that relates them to the full mesh. The
# spin *product* `SpinModel` sits outside it (`SpinModel{SymmetricModel}`, one
# constraint per channel, per-channel layouts composed by `ProductLayout`),
# never the other way round — see the header of src/models/spin_model.jl for the
# composition rule and its physics caveat.
"""
    SymmetricModel(model::Model, constraint)

Input of symmetry-constrained (SAWF) localization: the Bloch data of a
[`Model`](@ref) at the IBZ kpoints only, together with the
[`SymmetryConstraint`](@ref) that relates them to the full mesh.

The `constraint` takes the place of the `kneighbors` of a [`Model`](@ref): it
holds the kpoints of the IBZ and of the full mesh (`constraint.kpoint_stars`)
and the [`KSpaceStencil`](@ref) of the full mesh
(`constraint.neighbor_stars.kstencil`). Every array field is indexed by the IBZ
kpoints `kpoints(sm)`, in the order of `constraint.kpoint_stars.ibz2fbz`, and
the b-vectors follow the global order of the stencil. The accessors ([`n_kpoints`](@ref),
[`kpoints`](@ref), ...) describe the IBZ as well; `kgrid`, `n_bvectors` and
`bweights` describe the mesh and its b shell. There is no `kpb_k`/`kpb_G`: the
neighbor `k + b` of an IBZ kpoint is in general outside the IBZ, and the
kernels reach it through the `neighbor_stars` of the constraint.

`SymmetricModel(model, constraint)` restricts a full-mesh `model` to the IBZ;
[`Model(::SymmetricModel)`](@ref) reconstructs the full mesh, e.g. for
interpolation or a comparison with an unconstrained Wannierization.

Works with [`localize`](@ref) / [`Problem`](@ref) + [`solve`](@ref) like any
other model; the optimization variables are the gauges at the IBZ kpoints, and
the result is the optimized covariant IBZ gauge (expand it to the full mesh
with [`reconstruct_gauges`](@ref)).

# Fields
$(FIELDS)
"""
struct SymmetricModel{T <: Real}
    """crystal structure, see [`Crystal`](@ref)"""
    crystal::Crystal{T}

    """the symmetry tables relating the IBZ to the full mesh, with the kpoints
    and the stencil, see [`SymmetryConstraint`](@ref)"""
    constraint::SymmetryConstraint{T}

    """overlap matrices ``M_{\\bm{k},\\bm{b}}`` at the IBZ kpoints (the `.immn`
    data), `n_bands × n_bands × n_bvectors × n_kpoints`"""
    overlaps::Array{Complex{T}, 4}

    """initial gauge at the IBZ kpoints, `n_bands × n_wannier × n_kpoints`"""
    gauges::Array{Complex{T}, 3}

    """energy eigenvalues at the IBZ kpoints, `n_bands × n_kpoints`, in eV"""
    eigenvalues::Matrix{T}

    """mask of frozen states at the IBZ kpoints, see [`Model`](@ref)"""
    frozen_states::BitMatrix

    """mask of the states that may enter the disentangled subspace at the IBZ
    kpoints, see [`Model`](@ref)"""
    included_states::BitMatrix

    function SymmetricModel{T}(
            crystal::Crystal, constraint::SymmetryConstraint{T},
            overlaps::AbstractArray{<:Complex, 4}, gauges::AbstractArray{<:Complex, 3},
            eigenvalues::AbstractMatrix{<:Real}, frozen_states::AbstractMatrix{Bool},
            included_states::AbstractMatrix{Bool},
        ) where {T <: Real}
        sc = constraint
        nb, nw, nki, nbv = n_bands(sc), n_wannier(sc), n_kpoints(sc), n_bvectors(sc)
        size(overlaps) == (nb, nb, nbv, nki) || throw(
            DimensionMismatch("overlaps must have size ($nb, $nb, $nbv, $nki), got $(size(overlaps))")
        )
        size(gauges) == (nb, nw, nki) || throw(
            DimensionMismatch("gauges must have size ($nb, $nw, $nki), got $(size(gauges))")
        )
        for (name, A) in (
                ("eigenvalues", eigenvalues), ("frozen_states", frozen_states),
                ("included_states", included_states),
            )
            size(A) == (nb, nki) ||
                throw(DimensionMismatch("$name must have size ($nb, $nki), got $(size(A))"))
        end
        check_frozen_states(frozen_states, nw)
        check_included_states(included_states, frozen_states, nw)
        _check_included_multiplets(included_states, sc)
        # as the Model constructor: every state of an isolated manifold is frozen
        frozen = nb == nw ? trues(size(frozen_states)) : BitMatrix(frozen_states)
        return new{T}(
            Crystal{T}(crystal), sc, Array{Complex{T}, 4}(overlaps),
            Array{Complex{T}, 3}(gauges), Matrix{T}(eigenvalues), frozen,
            BitMatrix(included_states),
        )
    end
end

"""
    SymmetricModel(crystal, constraint, overlaps, gauges, eigenvalues, frozen_states,
                   included_states)

A `SymmetricModel` from its IBZ arrays, see [`SymmetricModel`](@ref). The
arguments mirror those of [`Model`](@ref), with `constraint` in place of
`kneighbors`.
"""
SymmetricModel(
    crystal::Crystal, constraint::SymmetryConstraint{T},
    overlaps::AbstractArray{<:Complex, 4}, gauges::AbstractArray{<:Complex, 3},
    eigenvalues::AbstractMatrix{<:Real}, frozen_states::AbstractMatrix{Bool},
    included_states::AbstractMatrix{Bool},
) where {T} = SymmetricModel{T}(
    crystal, constraint, overlaps, gauges, eigenvalues, frozen_states, included_states
)

"""
    SymmetricModel(sm::SymmetricModel; crystal, constraint, overlaps, gauges, eigenvalues,
                   frozen_states, included_states)

A copy of `sm` with the given fields replaced; every keyword defaults to the
field of `sm`, and the result is validated as by the field-wise constructor.
`SymmetricModel(sm; gauges = U_ibz)` starts a localization from the covariant
IBZ gauge `U_ibz`, e.g. a quartic minimization from the spread minimizer.
"""
function SymmetricModel(
        sm::SymmetricModel;
        crystal::Crystal = sm.crystal,
        constraint::SymmetryConstraint = sm.constraint,
        overlaps::AbstractArray{<:Complex, 4} = sm.overlaps,
        gauges::AbstractArray{<:Complex, 3} = sm.gauges,
        eigenvalues::AbstractMatrix{<:Real} = sm.eigenvalues,
        frozen_states::AbstractMatrix{Bool} = sm.frozen_states,
        included_states::AbstractMatrix{Bool} = sm.included_states,
    )
    return SymmetricModel(
        crystal, constraint, overlaps, gauges, eigenvalues, frozen_states, included_states
    )
end

# restriction of a full-mesh model to the IBZ: the constraint pins the operation of
# each star representative to the identity, so the IBZ data are index slices
function SymmetricModel(model::Model, constraint::SymmetryConstraint)
    sc = constraint
    n_kpoints(model) == n_kpoints_fbz(sc) ||
        error("model must live on the full mesh of the symmetry constraint")
    isapprox(kpoints(model), sc.kpoint_stars.kpoints_fbz) ||
        error("model and symmetry constraint have different kpoints")
    isapprox(model.kneighbors.kstencil, sc.neighbor_stars.kstencil) || throw(
        ArgumentError("the stencil is not the one the symmetry constraint was built on")
    )
    iks = sc.kpoint_stars.ibz2fbz
    return SymmetricModel(
        model.crystal, sc, model.overlaps[:, :, :, iks], model.gauges[:, :, iks],
        model.eigenvalues[:, iks], model.frozen_states[:, iks],
        model.included_states[:, iks],
    )
end

"""
    Model(sm::SymmetricModel)

The full-mesh [`Model`](@ref) of `sm`: overlaps from
[`reconstruct_overlaps`](@ref), gauges from [`reconstruct_gauges`](@ref), and
eigenvalues and masks copied along each star. The inverse of
`SymmetricModel(model, sm.constraint)` for a model whose data are symmetric.
"""
function Model(sm::SymmetricModel)
    sc = sm.constraint
    iki = [first(pair) for pair in sc.kpoint_stars.fbz2ibz]
    kneighbors = KpointNeighbors(sc.neighbor_stars.kstencil, sc.kpoint_stars.kpoints_fbz)
    return Model(
        sm.crystal, kneighbors,
        reconstruct_overlaps(sm.overlaps, sc), reconstruct_gauges(sm.gauges, sc),
        reconstruct_eigenvalues(sm.eigenvalues, sc),
        sm.frozen_states[:, iki], sm.included_states[:, iki],
    )
end

# The covariance projector mixes bands within each little-group multiplet, so
# the included states must be a union of multiplets at every IBZ kpoint:
# otherwise projecting a gauge refills the rows of the excluded states.
function _check_included_multiplets(included_ibz::AbstractMatrix{Bool}, sc::SymmetryConstraint)
    all(included_ibz) && return nothing
    for iki in 1:n_kpoints(sc)
        inc = included_ibz[:, iki]
        exc = .!inc
        any(exc) || continue
        for (d, _, _) in sc.projector.entries[iki]
            norm(d[inc, exc]) < 1.0e-5 * max(1, norm(d)) || throw(
                ArgumentError(
                    "included states cut a degenerate multiplet at IBZ kpoint $iki; " *
                        "move the window or projectability boundary off the degeneracy",
                ),
            )
        end
    end
    return nothing
end

n_atoms(sm::SymmetricModel) = n_atoms(sm.crystal)
n_kpoints(sm::SymmetricModel) = n_kpoints(sm.constraint)
n_kpoints_fbz(sm::SymmetricModel) = n_kpoints_fbz(sm.constraint)
n_bvectors(sm::SymmetricModel) = n_bvectors(sm.constraint)
n_bands(sm::SymmetricModel) = n_bands(sm.constraint)
n_wannier(sm::SymmetricModel) = n_wannier(sm.constraint)
symmetry_operations(sm::SymmetricModel) = symmetry_operations(sm.constraint)
n_symmetry_operations(sm::SymmetricModel) = n_symmetry_operations(sm.constraint)
isspinor(sm::SymmetricModel) = isspinor(sm.constraint)
kpoints(sm::SymmetricModel) = kpoints(sm.constraint)
kgrid(sm::SymmetricModel) = kgrid(sm.constraint.neighbor_stars.kstencil)
bvectors(sm::SymmetricModel; fractional::Bool = false) =
    bvectors(sm.constraint.neighbor_stars.kstencil; fractional)
bweights(sm::SymmetricModel) = bweights(sm.constraint.neighbor_stars.kstencil)
isentangled(sm::SymmetricModel) = n_bands(sm) > n_wannier(sm)
isisolated(sm::SymmetricModel) = n_bands(sm) == n_wannier(sm)
real_lattice(sm::SymmetricModel) = sm.crystal.lattice
reciprocal_lattice(sm::SymmetricModel) =
    reciprocal_lattice(sm.constraint.neighbor_stars.kstencil)

"""
    KPath(sm::SymmetricModel; n_points_first_segment = 100)

Standard high-symmetry k-point path of the crystal structure of `sm`, see
[`KPath(::Crystal)`](@ref). Requires `using Spglib` and `import Brillouin`;
not `using Brillouin`, which exports its own `KPath`.
"""
CrystalBase.KPath(sm::SymmetricModel; kwargs...) = KPath(sm.crystal; kwargs...)

_same_system(up::SymmetricModel, dn::SymmetricModel) =
    isapprox(up.crystal, dn.crystal) &&
    isapprox(up.constraint.neighbor_stars.kstencil, dn.constraint.neighbor_stars.kstencil) &&
    isapprox(up.constraint.kpoint_stars.kpoints_fbz, dn.constraint.kpoint_stars.kpoints_fbz) &&
    up.constraint.kpoint_stars.ibz2fbz == dn.constraint.kpoint_stars.ibz2fbz

"""
    set_disentanglement_states!(sm::SymmetricModel; kwargs...)

As [`set_disentanglement_states!(::Model)`](@ref), at the IBZ kpoints. The
projectability of `sm.gauges` is averaged over each degenerate multiplet, whose
states are related by symmetry, and the included states must not cut a
multiplet.
"""
function set_disentanglement_states!(sm::SymmetricModel; kwargs...)
    projectability = _multiplet_average(total_projectability(sm.gauges), sm.eigenvalues)
    frozen, included = disentanglement_states(sm.eigenvalues, projectability; kwargs...)
    nw = n_wannier(sm)
    check_frozen_states(frozen, nw)
    check_included_states(included, frozen, nw)
    _check_included_multiplets(included, sm.constraint)
    isisolated(sm) && fill!(frozen, true)
    sm.frozen_states .= frozen
    sm.included_states .= included
    return sm
end

"""
    SymmetricModel(sm::SymmetricModel, projections, candidates;
                   frozen_states = falses(size(sm.frozen_states)), included_states = sm.included_states)

The model of the trial orbitals `candidates`, built from a model `sm` whose
initial gauge was computed with the trial orbitals `projections` (its
`.nnkp` ones): every candidate must be a linear combination of the
projections at its center with the same radial function (a subset, a
rotation of local axes, a hybrid, for spinors a
[`RelativisticHydrogenOrbital`](@ref) of the shell, ...), and the new initial gauge is the
same combination of the columns of `sm.gauges`, projected onto the covariant
subspace of the candidates' Wannier symmetry and Löwdin-orthonormalized.
The bands, overlaps and eigenvalues are those of `sm`, and so are the
included states; the frozen states are not carried over, since the frozen
window of `sm` need not fit the new number of Wannier functions: set them
with [`set_disentanglement_states!`](@ref).

One `.iamn` of a superset of atomic orbitals thus serves every candidate
basis that [`decompose_band_representation`](@ref) and
[`suggest_projections`](@ref) propose for a band window, without a new
`pw2wannier90.x` run per candidate. Read the superset with
`orthonormalize_projections = false` to combine the raw projections; the
combination of Löwdin-orthonormalized columns is a different, still
covariant, starting point. Pass `projector_overlaps` with raw projections
to apply atomic Löwdin orthonormalization to the candidate before the
band-space gauge is constructed.
"""
function SymmetricModel(
        sm::SymmetricModel, projections::AbstractVector{<:WannierIO.Orbital},
        candidates::AbstractVector{<:WannierIO.Orbital};
        projector_overlaps = nothing,
        frozen_states::AbstractMatrix{Bool} = falses(size(sm.frozen_states)),
        included_states::AbstractMatrix{Bool} = sm.included_states,
    )
    length(projections) == n_wannier(sm) || throw(
        DimensionMismatch("$(length(projections)) projections for a model with $(n_wannier(sm)) Wannier functions"),
    )
    sc = sm.constraint
    C = _projection_combination(projections, candidates)
    kneighbors = KpointNeighbors(sc.neighbor_stars.kstencil, sc.kpoint_stars.kpoints_fbz)
    symops = symmetry_operations(sc)
    reps = orbital_reps(candidates, symops, real_lattice(sm))
    centers = snap_centers([p.center for p in candidates], sm.crystal.atom_positions)
    wannier_symmetry = WannierSymmetry(symops, reps, centers; spinors = isspinor(sc))
    constraint = SymmetryConstraint(kneighbors, sc.bloch_symmetry, wannier_symmetry)
    gauges = _candidate_projections(sm.gauges, projector_overlaps, C)
    gauges = lowdin_orthonormalize(project_covariant(gauges, constraint))
    return SymmetricModel(
        sm.crystal, constraint, sm.overlaps, gauges, sm.eigenvalues, frozen_states, included_states,
    )
end

"""
    wannier_feasibility(sm::SymmetricModel; setting::Union{Nothing, StandardSetting} = nothing, rtol = 1e-3)
    wannier_feasibility(sm::SymmetricModel, projections; frozen_ibz = sm.frozen_states,
                        setting::Union{Nothing, StandardSetting} = nothing, rtol = 1e-3)

Pointwise feasibility counts `m_f ≤ m_w ≤ m_b` on the bands and frozen
subspace of `sm`; see
[`wannier_feasibility(::SymmetryConstraint, ::AbstractMatrix{Bool})`](@ref).
The first form tests the Wannier representation of the model's own
constraint. The second tests that of the trial orbitals `projections`
(`HydrogenOrbital`s or `SpinorHydrogenOrbital`s) instead, before any `.amn`
is computed with them, e.g. to rank the candidates of
[`projection_options`](@ref): the bands are those of `sm`, with the
little-group matrices it was built from (cleaned by [`read_w90_ibz`](@ref)),
and by default its frozen window. With a standard `setting`
([`standard_setting`](@ref)) the kpoints and irreps carry BCS labels.
"""
wannier_feasibility(sm::SymmetricModel; kwargs...) = wannier_feasibility(
    sm.constraint, sm.frozen_states; kpoints_ibz = kpoints(sm), kwargs...,
)

function wannier_feasibility(
        sm::SymmetricModel,
        projections::AbstractVector{<:WannierIO.Orbital};
        frozen_ibz::AbstractMatrix{Bool} = sm.frozen_states, kwargs...,
    )
    sc = sm.constraint
    kneighbors = KpointNeighbors(sc.neighbor_stars.kstencil, sc.kpoint_stars.kpoints_fbz)
    return wannier_feasibility(
        kneighbors, sc.bloch_symmetry, projections, real_lattice(sm); frozen_ibz, kwargs...
    )
end

"""
    covariance_residual(U_ibz, sm::SymmetricModel)
    reconstruction_residual(U_fbz, U_ibz, sm::SymmetricModel)
    symmetry_residual(U_fbz, sm::SymmetricModel)
    symmetry_overlap(U_fbz, sm::SymmetricModel, ig)
    kramers_overlap(U_fbz, sm::SymmetricModel)

Forward to the [`SymmetryConstraint`](@ref) methods with `sm.constraint`.
"""
covariance_residual(U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel) =
    covariance_residual(U_ibz, sm.constraint)
reconstruction_residual(
    U_fbz::AbstractArray{<:Complex, 3}, U_ibz::AbstractArray{<:Complex, 3}, sm::SymmetricModel,
) = reconstruction_residual(U_fbz, U_ibz, sm.constraint)
symmetry_residual(U_fbz::AbstractArray{<:Complex, 3}, sm::SymmetricModel) =
    symmetry_residual(U_fbz, sm.constraint)
symmetry_overlap(U_fbz::AbstractArray{<:Complex, 3}, sm::SymmetricModel, ig::Integer) =
    symmetry_overlap(U_fbz, sm.constraint, ig)
kramers_overlap(U_fbz::AbstractArray{<:Complex, 3}, sm::SymmetricModel) =
    kramers_overlap(U_fbz, sm.constraint)

"""
    overlap_hermiticity_residual(sm::SymmetricModel) -> Real

[`overlap_hermiticity_residual`](@ref) of the full-mesh overlaps reconstructed
from the IBZ (`Model(sm)`), on the bands the covariance projector keeps at
each kpoint. Multiplets that the band window cuts violate the identity
legitimately and are left out, so the residual measures the noise of the
IBZ overlaps and of the little-group representations that reconstruct them.
"""
function overlap_hermiticity_residual(sm::SymmetricModel)
    model = Model(sm)
    (; covariant_bands) = sm.constraint.projector
    bands = [covariant_bands[first(p)] for p in sm.constraint.kpoint_stars.fbz2ibz]
    return overlap_hermiticity_residual(model; bands)
end

function Base.show(io::IO, ::MIME"text/plain", sm::SymmetricModel{T}) where {T}
    println(
        io, "SymmetricModel{", T, "}: ", formula_prefix(sm.crystal), n_bands(sm), " bands → ",
        n_wannier(sm), " WFs, ", n_kpoints(sm), " IBZ kpoints (", join(kgrid(sm), " × "),
        "), ", n_bvectors(sm), " b-vectors",
    )
    show_nested(io, sm.crystal)
    println(io)
    _show_constraint_body(io, sm.constraint)
    return nothing
end

function Base.show(io::IO, sm::SymmetricModel)
    return print(
        io, "SymmetricModel(", formula_prefix(sm.crystal), n_bands(sm), " bands, ",
        n_wannier(sm), " WFs, ", n_kpoints(sm), "/", n_kpoints_fbz(sm), " kpoints)",
    )
end

# starting IBZ gauge: the model's gauge projected onto the covariant subspace
_initial_U_ibz(sm::SymmetricModel) = project_covariant(sm.gauges, sm.constraint)

# restriction to a subgroup of the operations: the full-mesh data of `sm` under
# fewer constraints (`SymmetryConstraint(sc, operations)`, src/symmetry/subgroup.jl)
"""
    SymmetricModel(sm::SymmetricModel, operations; atol_degeneracy = 1e-4)

The model `sm` constrained by the subgroup `operations` of its symmetry
operations only (see [`SymmetryConstraint(sc, operations)`](@ref)): the same
Bloch states and Wannier representation, more irreducible kpoints and fewer
constraints. Its starting gauge is that of `sm` reconstructed on the full
mesh, covariant under the whole group and hence under the subgroup; a
quantity of the gauge (spread, quartic energy) evaluates to the same value
through either model.
"""
function SymmetricModel(sm::SymmetricModel, operations::AbstractVector{<:Integer}; atol_degeneracy::Real = 1.0e-4)
    model = Model(sm)
    sc = sm.constraint
    igs = sort(unique(Int.(operations)))
    sc_H = SymmetryConstraint(sc, igs; eigenvalues = model.eigenvalues, atol_degeneracy)
    # the ket of every sliced overlap is a state of the group's full-mesh band
    # gauge; the subgroup reconstructs its own, which differ by V (header of
    # src/symmetry/subgroup.jl)
    V = _subgroup_band_rotations(sc, sc_H, igs)
    (; ibz2fbz) = sc_H.kpoint_stars
    kpb_fbz = sc.neighbor_stars.kpb_fbz
    M = similar(model.overlaps, size(model.overlaps, 1), size(model.overlaps, 2), size(model.overlaps, 3), length(ibz2fbz))
    for (jki, ikf) in enumerate(ibz2fbz), ibf in axes(M, 3)
        mul!(view(M, :, :, ibf, jki), view(model.overlaps, :, :, ibf, ikf), V[kpb_fbz[ibf, ikf]])
    end
    # The two members of a Hermiticity 2-cycle of the subgroup are sliced from
    # two different group reconstructions and agree only to the symmetry noise
    # of the data; the factorized kernels derive one from the other
    # (`_derived_links`), so make the pair exactly consistent: the derived
    # member is the adjoint of its partner's reconstruction on the reverse link.
    Mf = reconstruct_overlaps(M, sc_H)
    derived = _derived_links(sc_H)
    (; ikpb_fbz, minus_b) = sc_H.neighbor_stars
    for jki in axes(M, 4), ibf in axes(M, 3)
        derived[ibf, jki] || continue
        M[:, :, ibf, jki] .= view(Mf, :, :, minus_b[ibf], ikpb_fbz[ibf, jki])'
    end
    return SymmetricModel(
        model.crystal, sc_H, M, model.gauges[:, :, ibz2fbz], model.eigenvalues[:, ibz2fbz],
        model.frozen_states[:, ibz2fbz], model.included_states[:, ibz2fbz],
    )
end
