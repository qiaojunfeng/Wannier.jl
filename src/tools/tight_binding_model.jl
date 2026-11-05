export tight_binding_model

"""
    $(SIGNATURES)

Build the tight-binding model of a gauge, as `_tb.dat`.

Build the tight-binding model of the wannier90 files of `prefix` in the gauge
of `gauge_file`, a `u.mat` written by the `localize` command, with its
Hamiltonian and Berry connection, and write it to `out_prefix_tb.dat` and
`out_prefix_wsvec.dat`. Returns the [`TightBindingModel`](@ref).

With `symmetric`, use the IBZ files of `prefix` and a gauge of the
irreducible kpoints (`localize --symmetric`), and build the model by the
symmetric IBZ construction, see `TightBindingModel(::SymmetricModel)`.

The command is `wannier tb`, after the `_tb.dat` it writes.

# Keyword Arguments
- `symmetric`: use the IBZ files and a gauge of the irreducible kpoints.
- `out_prefix`: prefix of the output files. Default is `wjl`, so that the
    wannier90 files of `prefix` are not overwritten.
"""
@command "tb" function tight_binding_model(
        prefix::AbstractString,
        gauge_file::AbstractString;
        symmetric::Bool = false,
        out_prefix::AbstractString = "wjl",
    )
    model = _read_model(prefix, symmetric)
    U = _read_gauge(gauge_file, model, symmetric)
    tb = TightBindingModel(model, U; operators = (; berry_connection = BerryConnection()))
    write_w90_tb(out_prefix, tb)
    return tb
end
