export hopping_decay

"""
    hopping_decay(tb::TightBindingModel; outer_fraction = 0.8) -> Real

How far the Hamiltonian of `tb` has decayed at the edge of its R-space
domain: the largest Frobenius norm of ``H(\\mathbf{R})`` among the R-vectors
of the outer shell, ``|\\mathbf{R}| ≥`` `outer_fraction` ``× \\max|\\mathbf{R}|``,
divided by the largest over the whole domain.

The domain of a model built from a uniform mesh is the Wigner--Seitz
supercell of that mesh, so the ratio says whether the mesh is dense enough
for these Wannier functions: Fourier interpolation is accurate when the
hoppings have died out before the supercell boundary (a ratio much smaller
than 1), and aliased when they have not.
"""
function hopping_decay(tb::TightBindingModel; outer_fraction::Real = 0.8)
    0 < outer_fraction <= 1 || throw(ArgumentError("outer_fraction must be in (0, 1]"))
    H = tb.operators.hamiltonian.coefficients
    distances = norm.(tb.Rspace.vectors_cart)
    hoppings = [norm(view(H, :, :, iR)) for iR in eachindex(distances)]
    largest = maximum(hoppings)
    iszero(largest) && return zero(largest)
    outer = distances .>= outer_fraction * maximum(distances)
    return maximum(hoppings[outer]) / largest
end
