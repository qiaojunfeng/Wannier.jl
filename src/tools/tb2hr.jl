export tb2hr

"""
    $(SIGNATURES)

Convert a `_tb.dat` to the Hamiltonian-only `_hr.dat`.

Convert the tight-binding model in `prefix_tb.dat` (and `prefix_wsvec.dat`
when present) to `out_prefix_hr.dat`, for codes that read only the
Hamiltonian. The MDRS replicas of `prefix_wsvec.dat` are already expanded
into the R-vectors of the `hr.dat`, so the `out_prefix_wsvec.dat` written
alongside it is trivial, see [`write_w90_hr`](@ref).

`out_prefix` must differ from `prefix`: that trivial `wsvec` would overwrite
the `prefix_wsvec.dat` which `prefix_tb.dat` still needs.
"""
@command function tb2hr(prefix::AbstractString, out_prefix::AbstractString)
    abspath(out_prefix) == abspath(prefix) && throw(
        ArgumentError("out_prefix must differ from prefix, or $(prefix)_wsvec.dat is overwritten"),
    )
    tb = read_w90_tb(prefix)
    write_w90_hr(out_prefix, tb)
    return tb
end
