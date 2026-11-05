"""
    $(SIGNATURES)

Print the spread and centers of the Wannier functions.

Print and return the spread and the centers of the Wannier functions of the
wannier90 files of `prefix`, in the gauge of `gauge_file`, a `u.mat` written
by the `localize` command, or in the initial gauge of the `amn` when it is
not given.

# Keyword Arguments
- `symmetric`: use the IBZ files of `prefix`, and a gauge of the irreducible
    kpoints (`localize --symmetric`).
"""
@command function Wannier.spread(
        prefix::AbstractString,
        gauge_file::Union{Nothing, AbstractString} = nothing;
        symmetric::Bool = false,
    )
    model = _read_model(prefix, symmetric)
    Ω = if isnothing(gauge_file)
        spread(model)
    else
        spread(model, _read_gauge(gauge_file, model, symmetric))
    end
    show(stdout, MIME"text/plain"(), Ω)
    println()
    return Ω
end
