export read_w90_tb, write_w90_tb

function _read_optional_wsvec(prefix::AbstractString)
    path = prefix * "_wsvec.dat"
    return isfile(path) ? read_w90_wsvec_dat(path) : nothing
end

"""
    read_w90_tb(prefix; fractional_centers=nothing, crystal=nothing, symmetry=nothing)

Read `prefix_tb.dat` and its optional `prefix_wsvec.dat` directly into an
[`TightBindingModel`](@ref). The model contains both `:hamiltonian` and
`:berry_connection` primitive operators. If `fractional_centers` is omitted,
the centers are inferred from the diagonal `R = 0` position matrix elements.
`crystal` optionally supplies the atoms; its lattice must match the file.
"""
function read_w90_tb(
        prefix::AbstractString;
        fractional_centers::Union{Nothing, AbstractVector} = nothing,
        crystal::Union{Nothing, Crystal} = nothing,
        symmetry = nothing,
    )
    tbdat = read_w90_tb_dat(prefix * "_tb.dat")
    return TightBindingModel(
        tbdat;
        fractional_centers,
        wsvec = _read_optional_wsvec(prefix),
        crystal,
        symmetry,
    )
end

"""
    write_w90_tb(prefix, tb; write_wsvec=true)

Write the Hamiltonian and Berry-connection primitives of an
[`TightBindingModel`](@ref) to `prefix_tb.dat`. The packed real-space domain
is written with unit degeneracies. By default a matching non-MDRS
`prefix_wsvec.dat` records that already-expanded domain.
"""
function write_w90_tb(
        prefix::AbstractString,
        tb::TightBindingModel;
        write_wsvec::Bool = true,
    )
    haskey(tb.operators, :hamiltonian) ||
        throw(ArgumentError("the interpolation tb has no :hamiltonian operator"))
    haskey(tb.operators, :berry_connection) || throw(
        ArgumentError("the interpolation tb has no :berry_connection operator"),
    )
    hamiltonian = tb.operators.hamiltonian
    position = tb.operators.berry_connection
    component_shape(hamiltonian) == () ||
        throw(ArgumentError("the :hamiltonian operator must be scalar"))
    component_shape(position) == (3,) ||
        throw(ArgumentError("the :berry_connection operator must have three components"))

    T = eltype(real_lattice(tb))
    complex_type = Complex{T}
    hamiltonian_coefficients = Array{complex_type}(hamiltonian.coefficients)
    position_coefficients = Array{complex_type}(position.coefficients)
    vectors = tb.real_space.vectors
    degeneracies = ones(Int, length(vectors))
    tbdat = WannierIO.TbDat(
        "Written by Wannier.jl",
        real_lattice(tb),
        vectors,
        degeneracies,
        hamiltonian_coefficients,
        Array(view(position_coefficients, :, :, 1, :)),
        Array(view(position_coefficients, :, :, 2, :)),
        Array(view(position_coefficients, :, :, 3, :)),
    )
    WannierIO.write_w90_tb_dat(prefix * "_tb.dat", tbdat)
    if write_wsvec
        wsvec = WannierIO.WsvecDat(
            "Written by Wannier.jl", vectors, n_wannier(tb)
        )
        WannierIO.write_w90_wsvec_dat(prefix * "_wsvec.dat", wsvec)
    end
    return nothing
end
