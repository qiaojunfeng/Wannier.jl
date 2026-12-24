# -----------------------------------------------------------------------------
# Tight-binding models as Wannierization inputs.
#
# A `TightBindingModel` holds Wannier operators in a localized orthonormal
# basis; this file turns one into a full-mesh `Model` (eigenvalues, overlaps,
# projections) so that the localization machinery can be applied to analytic
# or numerical (`tb.dat`/`hr.dat`) tight-binding Hamiltonians.
#
# Conventions (Wannier90 Bloch sums, no orbital-position phases):
#   |χ_αk⟩ = N^{-1/2} Σ_R e^{ik·R} |Rα⟩,           H(k) = Σ_R e^{ik·R} H(R),
#   |ψ_nk⟩ = Σ_α C_{αn}(k) |χ_αk⟩,                  C(k + G) = C(k),
#   M^{(k,b)} = ⟨u_{mk}|u_{n,k+b}⟩ = C(k)† ⟨χ_k| e^{-ib·r} |χ_{k+b}⟩ C(k+b),
# where for a basis of orthonormal orbitals that are eigenstates of the position
# operator restricted to the basis, ⟨χ_αk| e^{-ib·r} |χ_{β,k+b}⟩ = δ_αβ e^{-ib·τ_α}
# (`position = :centers`). With position matrix elements r(R) available
# (`position = :operator`) the exponential of the Hermitian operator
# r̂(k) = Σ_R e^{ik·R} r(R) is used instead; both reduce to the same expression
# for on-site position operators and both keep the exact periodic gauge.
# -----------------------------------------------------------------------------

export bloch_hamiltonians

"""
    bloch_hamiltonians(tb::TightBindingModel, kpoints)

`H(k) = Σ_R e^{ik·R} H(R)` for the fractional `kpoints`, as an
`n × n × n_kpoints` array.
"""
function bloch_hamiltonians(tb::TightBindingModel, kpoints::AbstractVector)
    kpts = [Vec3{Float64}(k) for k in kpoints]
    return _evaluate_wannier_operator(tb.operators.hamiltonian, tb.Rspace, kpts, 1:length(kpts))
end

"""
Occupied-band coefficients `C(k)` (`n_orbitals × n_bands`) and eigenvalues on
`kpoints` for the band indices `bands`, from an eigensolver with ascending
eigenvalues. Errors when the selected bands are not separated from the rest
by at least `min_gap` at some kpoint.
"""
function _tb_bloch_states(tb::TightBindingModel, bands::AbstractUnitRange, kpoints::AbstractVector; min_gap = 1.0e-8)
    Hk = bloch_hamiltonians(tb, kpoints)
    n = size(Hk, 1)
    checkbounds(Bool, 1:n, bands) || throw(ArgumentError("bands $bands outside 1:$n"))
    C = Vector{Matrix{ComplexF64}}(undef, length(kpoints))
    E = zeros(Float64, length(bands), length(kpoints))
    for ik in eachindex(kpoints)
        F = eigen(Hermitian(Hk[:, :, ik]))
        C[ik] = F.vectors[:, bands]
        E[:, ik] .= F.values[bands]
        below = first(bands) > 1 ? F.values[first(bands)] - F.values[first(bands) - 1] : Inf
        above = last(bands) < n ? F.values[last(bands) + 1] - F.values[last(bands)] : Inf
        min(below, above) > min_gap ||
            error("bands $bands are not isolated at kpoint $ik (gap $(min(below, above)))")
    end
    return C, E
end

"""
Orbital-space matrix of `e^{-ib·r}` between Bloch sums at `k` and `k + b`
(`b` fractional). `:centers` gives `diag(e^{-2πi b·τ})`; `:operator` uses the
exponential of the position operator `r̂(k) = Σ_R e^{ik·R} r(R)`.
"""
function _tb_shift_matrix(tb::TightBindingModel, position::Symbol, k::AbstractVector, b::AbstractVector)
    if position == :centers
        return Diagonal([exp(-2π * im * dot(b, τ)) for τ in tb.centers])
    elseif position == :operator
        haskey(tb.operators, :position) ||
            throw(ArgumentError("position = :operator requires a :position operator in the model"))
        recip = reciprocal_lattice(tb.crystal.lattice)
        bcart = recip * Vec3{Float64}(b)
        rk = _evaluate_wannier_operator(tb.operators.position, tb.Rspace, [Vec3{Float64}(k)], 1:1)
        rb = Hermitian(sum(bcart[i] * rk[:, :, i, 1] for i in 1:3))
        F = eigen(rb)
        return F.vectors * Diagonal(exp.(-im .* F.values)) * F.vectors'
    end
    throw(ArgumentError("position must be :centers or :operator, got $position"))
end

"""
Trial-function coefficients in the orbital basis at `k`: a vector of orbital
indices selects basis orbitals (`|0α⟩`, no k dependence); a function
`k -> n_orbitals × n_wannier` matrix gives general (k-dependent) trial states.
"""
_tb_trial_matrix(projections::AbstractVector{<:Integer}, n::Integer, k) = Matrix{ComplexF64}(I, n, n)[:, projections]
_tb_trial_matrix(projections::Function, n::Integer, k) = Matrix{ComplexF64}(projections(k))

"""
    Model(tb::TightBindingModel, kgrid; bands, projections, position = :centers)

Full-mesh Wannierization input for the tight-binding model `tb` on the
Γ-centered `kgrid = [n1, n2, n3]` mesh: eigenvalues and eigenvectors of
`H(k)` for the band indices `bands` (default: all), neighbor overlaps from the
position operator (see `_tb_shift_matrix`), and the Löwdin-orthonormalized
projections onto `projections` (orbital indices, default all, or a function
of `k`) as the initial gauge.
"""
function Model(
        tb::TightBindingModel,
        kgrid::AbstractVector{<:Integer};
        bands::AbstractUnitRange = 1:n_wannier(tb),
        projections::Union{AbstractVector{<:Integer}, Function} = 1:length(bands),
        position::Symbol = :centers,
    )
    lattice = tb.crystal.lattice
    kpts = uniform_kpoints(kgrid)
    kstencil = kspace_stencil(reciprocal_lattice(lattice), kgrid, kpts)
    kneighbors = KpointNeighbors(kstencil, kpts)
    C, E = _tb_bloch_states(tb, bands, kpts)
    n = n_wannier(tb)
    # overlaps with the stencil's b-vectors, the same at every kpoint
    bvecs = bvectors(kneighbors; fractional = true)
    n_bvecs = length(bvecs)
    n_bands = length(bands)
    M = zeros(ComplexF64, n_bands, n_bands, n_bvecs, length(kpts))
    for (ik, k) in enumerate(kpts), ib in 1:n_bvecs
        ikpb = kneighbors.kpb_k[ib, ik]
        b = bvecs[ib]
        M[:, :, ib, ik] .= C[ik]' * _tb_shift_matrix(tb, position, k, b) * C[ikpb]
    end
    T0 = _tb_trial_matrix(projections, n, kpts[1])
    A = zeros(ComplexF64, n_bands, size(T0, 2), length(kpts))
    for (ik, k) in enumerate(kpts)
        A[:, :, ik] .= C[ik]' * _tb_trial_matrix(projections, n, k)
    end
    frozen = falses(n_bands, length(kpts))
    return Model(tb.crystal, kneighbors, M, lowdin_orthonormalize(A), E, frozen)
end
