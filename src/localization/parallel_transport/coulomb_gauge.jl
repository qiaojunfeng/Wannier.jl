# Algorithm B of the coarse-mesh notes: the discrete Coulomb gauge. Notation
# follows Sec. 5 of the notes: `A_e = −i log O_e` is the Hermitian generator of
# the bond rotation `O_e` (Eq. bond), `d` the mesh gradient `(dΘ)_e = Θ(k+b) − Θ(k)`
# and `d†` its adjoint, so that `d†d = L` is the (positive) mesh Laplacian and
# `−d†A = div A`.

export coulomb_gauge

"""
Hermitian generators `A_e = −i log O_e` of the bond rotations of `U` for the
bonds `k → k + ê_d`, as an array `A[:, :, i, j, k, d]` indexed by the mesh
position of the bond's tail and the direction `d` (zero for a direction with a
single mesh point). The principal branch of the logarithm is taken
([`eig_log`](@ref)). Returns `(A, θmax)` with `θmax` the largest eigenphase.
"""
function bond_generators(model::Model{T}, U::AbstractArray{Complex{T}, 3}) where {T <: Real}
    n = Tuple(kgrid(model))
    _, xyz_k = get_kpoint_mappings(kpoints(model), collect(n))
    n_wann = size(U, 2)
    A = zeros(Complex{T}, n_wann, n_wann, n..., 3)
    θmax = zero(T)
    for d in 1:3
        n[d] > 1 || continue
        dk = [c == d ? 1 / n[d] : 0.0 for c in 1:3]
        for idx in CartesianIndices(n)
            jdx = CartesianIndex(ntuple(c -> c == d ? mod1(idx[d] + 1, n[d]) : idx[c], 3))
            O = overlap_obstruction(U, model.overlaps, model.kneighbors, xyz_k[idx], xyz_k[jdx], dk)
            V, logd = eig_log(O)
            θ = imag.(logd)
            θmax = max(θmax, maximum(abs, θ))
            Ad = V * Diagonal(θ) * V'
            A[:, :, idx, d] = (Ad + Ad') / 2
        end
    end
    return A, θmax
end

"""
    connection_norm(model, U) -> Σ_e ‖A_e‖²_F

Sum over all bonds of the squared Frobenius norm of the bond generators
([`bond_generators`](@ref)); the small-rotation expansion of the gauge-dependent
part of the spread, and the functional the discrete Coulomb gauge minimizes
over gauge changes to linear order.
"""
connection_norm(model::Model, U::AbstractArray) = sum(abs2, bond_generators(model, U)[1])

# Discrete Fourier transform along the mesh dimensions 3:5 of `X[:, :, i, j, k]`
# (forward, or the inverse with the 1/N normalization); the meshes are small, so a
# dense DFT matrix per dimension is used and no FFT dependency is needed.
function _mesh_dft(X::AbstractArray{Complex{T}, 5}, inverse::Bool) where {T <: Real}
    Y = copy(X)
    for dim in 3:5
        nd = size(Y, dim)
        nd > 1 || continue
        s = inverse ? 1 : -1
        F = [exp(s * 2π * im * (a - 1) * (b - 1) / nd) for a in 1:nd, b in 1:nd]
        inverse && (F ./= nd)
        perm = [setdiff(1:5, dim); dim]
        Z = reshape(permutedims(Y, perm), :, nd) * transpose(F)
        Y = permutedims(reshape(Z, size(Y)[perm]...), invperm(perm))
    end
    return Y
end

"""
    coulomb_gauge(model, U = model.gauges; iterations = 1) -> U′

Discrete Coulomb gauge (Algorithm B of the coarse-mesh notes). For every bond
the Hermitian generator `A_e = −i log O_e` of the bond rotation is computed
with the principal logarithm, which requires a *resolved* input gauge (a
warning is issued if any eigenphase exceeds 2.5 rad, e.g. for a projection
gauge of a Z₂ insulator or a torn transport gauge). The gauge change
`U(k) → U(k) exp(iΘ(k))` with Hermitian `Θ` maps `A_e → A_e + Θ(k+b) − Θ(k)`
to first order; the commutator term `(i/2)[A_e, Θ(k) + Θ(k+b)]` is dropped,
so the `n_wann²` matrix entries decouple and the least-squares condition
`d†(A + dΘ) = 0` on `Σ_e ‖A_e‖²` is one periodic lattice Poisson problem
`L Θ = div A` per entry, solved exactly by the discrete Fourier transform of
the mesh (the constant mode, a global rotation, is set to zero). The
correction is repeated `iterations` times, recomputing `A_e` each time; the
value of `Σ_e ‖A_e‖²` before and after each step is logged.

For a single band the linearization is exact and one step gives the exact
discrete Coulomb gauge `div A = 0`. For several bands the dropped commutator
makes each step a linearized correction, not a descent on `Ω`; one or two
steps from a resolved transport gauge are meant to prepare the start of a
maximal localization. The construction is covariant under a constant
unitary rotation of `U` (the same for every k-point).
"""
function coulomb_gauge(
        model::Model{T}, U::AbstractArray{Complex{T}, 3} = model.gauges; iterations::Integer = 1,
    ) where {T <: Real}
    n = Tuple(kgrid(model))
    _, xyz_k = get_kpoint_mappings(kpoints(model), collect(n))
    n_wann = size(U, 2)
    U = copy(U)
    λ = zeros(T, n...)
    for m in CartesianIndices(n), d in 1:3
        n[d] > 1 || continue
        λ[m] += 2 * (1 - cos(2π * (m[d] - 1) / n[d]))
    end
    for it in 1:iterations
        A, θmax = bond_generators(model, U)
        θmax > 2.5 && @warn "coulomb_gauge: a bond rotation has an eigenphase of $(round(θmax; digits = 2)) rad; \
            the input gauge is not resolved by the mesh and the principal logarithm is not reliable"
        before = sum(abs2, A)
        # div A(k) = Σ_d [A(k, d) − A(k − ê_d, d)]
        divA = zeros(Complex{T}, n_wann, n_wann, n...)
        for d in 1:3
            n[d] > 1 || continue
            for idx in CartesianIndices(n)
                jdx = CartesianIndex(ntuple(c -> c == d ? mod1(idx[d] - 1, n[d]) : idx[c], 3))
                divA[:, :, idx] .+= view(A, :, :, idx, d) .- view(A, :, :, jdx, d)
            end
        end
        Θ̂ = _mesh_dft(divA, false)
        for m in CartesianIndices(n)
            Θ̂[:, :, m] .*= iszero(λ[m]) ? 0 : 1 / λ[m]
        end
        Θ = _mesh_dft(Θ̂, true)
        for idx in CartesianIndices(n)
            H = Hermitian((Θ[:, :, idx] + Θ[:, :, idx]') / 2)
            ik = xyz_k[idx]
            view(U, :, :, ik) .= view(U, :, :, ik) * exp(im * Matrix(H))
        end
        after = connection_norm(model, U)
        @debug "coulomb_gauge step $it: Σ‖A‖² $(round(before; digits = 4)) → $(round(after; digits = 4))"
    end
    return U
end
