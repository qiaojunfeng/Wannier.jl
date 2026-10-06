export StandardSetting

# -----------------------------------------------------------------------------
# The standard setting of a crystal: the transformation from the user's cell to
# the ITA conventional setting of its space group, in which Wyckoff letters and
# BCS irrep labels are defined. The type and the crystal it implies live here,
# below every layer that labels with it (`wannier_feasibility`,
# `band_topology/`); `standard_setting`, which finds it with Spglib and
# Crystalline, is a stub of band_topology/ filled by the extension.
#
# Setting convention, shared by every function below and by the extension:
# the *standard setting* is the ITA conventional setting used by BCS and
# Crystalline (origin choice 2 where two exist), reached from the *input
# setting* (the `.win` lattice, fractional coordinates `x`) by
#     x_std = P x + p,   (a_s b_s c_s) = (a b c) P⁻¹,   k_user = Pᵀ k_std,
# with `P = transformation` and `p = origin_shift` of [`StandardSetting`](@ref).
# Wyckoff letters and irrep labels are only meaningful relative to this
# setting: the Euclidean normalizer of the space group relabels both (e.g.
# Fd-3m: x → x + (½,½,½) swaps 8a↔8b, 16c↔16d and the L parities), so
# `standard_setting` fixes the setting by putting the atoms on the lowest
# Wyckoff letters. "Frame" is reserved for Bloch frames; the orientation
# of a trial orbital is its local axes (`zaxis`, `xaxis`).
# -----------------------------------------------------------------------------

"""
    StandardSetting

The transformation from the user's cell (the input setting) to the
standard (BCS/ITA conventional) setting of its space group, returned by
[`standard_setting`](@ref). Fractional coordinates transform as
`x_std = transformation * x + origin_shift`, kpoints as
`k_user = transpose(transformation) * k_std`. This is spglib's convention
(`transformation_matrix`, `origin_shift`); the International Tables
(Vol. A, Chap. 1.5) describe the same change of setting by the inverse pair,
`transformation = inv(P_ITA)` and `origin_shift = -inv(P_ITA) * p_ITA`.
`Crystal(setting)` builds the conventional cell of the standard setting.

# Fields
$(FIELDS)
"""
struct StandardSetting
    """the space-group number"""
    spacegroup_number::Int

    """the international symbol of the space group"""
    international_symbol::String

    """`P` of the map `x_std = P x + p` above"""
    transformation::Mat3{Float64}

    """`p` of the map `x_std = P x + p` above"""
    origin_shift::Vec3{Float64}

    """the user's lattice vectors as columns (Å)"""
    lattice::Mat3{Float64}

    """the user's atom positions (fractional)"""
    atom_positions::Vector{Vec3{Float64}}

    """the user's atom labels, one per atom, as in `Crystal`"""
    atom_labels::Vector{String}

    """the Wyckoff position of every atom in the standard setting, e.g.
    `"8a"`"""
    atom_wyckoff::Vector{String}

    """the spglib tolerance used"""
    symprec::Float64
end

"""The lattice vectors of the standard setting as columns (Å), `(a b c) P⁻¹`, in the user's Cartesian frame."""
_standard_lattice(s::StandardSetting) = s.lattice / s.transformation

"""
The atoms of the conventional cell of the standard setting `x_std = P x + p`
as `(positions, labels)`, standard fractional coordinates in `[0, 1)`: the
images of the user's atoms under the lattice translations of the user's
cell, the centering copies included, in atom order. A user's supercell maps
several atoms onto one standard position, kept once. `atol` is fractional.
"""
function _conventional_atoms(P, p, atom_positions, atom_labels; atol)
    wrap(x) = Vec3(mod.(x .+ 1.0e-10, 1) .- 1.0e-10)
    same(x, y) = all(d -> abs(d - round(d)) < atol, x - y)
    # the user's lattice translations modulo the standard cell: the centering
    translations = Vec3{Float64}[]
    for n in Iterators.product(-3:3, -3:3, -3:3)
        t = wrap(P * Vec3{Float64}(n...))
        any(u -> same(u, t), translations) || push!(translations, t)
    end
    sort!(translations; by = t -> (norm(t), t))
    positions, labels = Vec3{Float64}[], String[]
    for (x, label) in zip(atom_positions, atom_labels), t in translations
        y = wrap(P * x + p + t)
        any(z -> same(z, y), positions) && continue
        push!(positions, y)
        push!(labels, label)
    end
    n = length(atom_positions) / abs(det(P))
    isapprox(length(positions), n; atol = 1.0e-6) || error(
        "the conventional cell has $(length(positions)) atoms, its volume implies $n"
    )
    return positions, labels
end

function _conventional_atoms(s::StandardSetting)
    atol = s.symprec / minimum(norm, eachcol(_standard_lattice(s)))
    return _conventional_atoms(s.transformation, s.origin_shift, s.atom_positions, s.atom_labels; atol)
end

"""
    Crystal(setting::StandardSetting) -> Crystal

The crystal in the standard setting of [`standard_setting`](@ref): the
conventional cell `(a b c) P⁻¹` of the space group, in the user's Cartesian
frame (not rotated to the ITA orientation), with every atom of it, the
centering copies included, in standard fractional coordinates. Its Wyckoff
positions and coordinates are those of the BCS tables, e.g. the 8 atoms of
diamond Si on 8a at (⅛, ⅛, ⅛) and its partners from a 2-atom primitive cell.
The atom labels are those of the user's atoms, so they must be valid element
labels, as in `Crystal`.
"""
function CrystalBase.Crystal(s::StandardSetting)
    positions, labels = _conventional_atoms(s)
    return Crystal(_standard_lattice(s), positions, labels)
end

function Base.show(io::IO, ::MIME"text/plain", s::StandardSetting)
    println(io, "StandardSetting: space group ", s.spacegroup_number, " (", s.international_symbol, ")")
    CrystalBase.show_lattice(io, s.lattice; indent = "  ")
    print(io, "  atoms (fractional):")
    for (label, x) in zip(s.atom_labels, s.atom_positions)
        @printf(io, "\n    %-4s %8.5f %8.5f %8.5f", label, x...)
    end
    println(io, "\n  standard setting, x_std = P x + p:")
    for i in 1:3
        @printf(io, "    P[%d,:] = %8.4f %8.4f %8.4f    p[%d] = %8.4f\n", i, s.transformation[i, :]..., i, s.origin_shift[i])
    end
    CrystalBase.show_lattice(io, _standard_lattice(s); indent = "    ")
    n_atoms = length(s.atom_positions)
    n_conventional = round(Int, n_atoms / abs(det(s.transformation)))
    print(io, "    atoms (fractional)")
    n_conventional == n_atoms || print(io, ", one image per atom; Crystal(setting) has ", n_conventional)
    print(io, ":")
    for (label, x, w) in zip(s.atom_labels, s.atom_positions, s.atom_wyckoff)
        x_std = mod.(s.transformation * x + s.origin_shift .+ 1.0e-10, 1) .- 1.0e-10
        @printf(io, "\n      %-4s %8.5f %8.5f %8.5f  %s", label, x_std..., w)
    end
    return nothing
end
