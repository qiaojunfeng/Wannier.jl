"""
    $(SIGNATURES)

Print a table with one numbered row per entry of the `columns`.

Each element of `columns` holds the already formatted fields of one column, one
string per row; `header` holds one label per column. A column is as wide as its
widest field, or its label when that is wider, and the label is centered over
it. Rows are numbered in a leading column labelled `index_header`.
"""
function show_indexed_table(
        io::IO, header::AbstractVector, columns::AbstractVector;
        indent = "  ", index_header = ""
    )
    n = maximum(length, columns; init = 0)
    widths = map((h, c) -> max(maximum(textwidth, c; init = 0), textwidth(h)), header, columns)
    width_index = max(3, ndigits(n), textwidth(index_header))
    centered = map(header, widths) do h, w
        rpad(lpad(h, textwidth(h) + (w - textwidth(h)) ÷ 2), w)
    end
    println(io, rstrip(string(indent, lpad(index_header, width_index), "  ", join(centered, "  "))))
    for i in 1:n
        fields = map((c, w) -> lpad(c[i], w), columns, widths)
        println(io, rstrip(string(indent, lpad(i, width_index), "  ", join(fields, "  "))))
    end
    return
end

"""
    $(SIGNATURES)

Format a vector of 3-vectors as one field per vector, its three components
joined by two spaces.

All components are formatted in one pass by `CrystalBase._fmt_aligned`, so
decimal points line up both within a field and down the column.
"""
function fmt_vec3_column(vectors::AbstractVector)
    T = eltype(eltype(vectors))
    flat = CrystalBase._fmt_aligned(reduce(vcat, vectors; init = T[]))
    fields = reshape(flat, 3, length(vectors))
    return [join(view(fields, :, i), "  ") for i in axes(fields, 2)]
end

"""
    $(SIGNATURES)

Print `label = value` lines with the labels padded to a common width and the
values formatted by `CrystalBase._fmt_aligned`, so their decimal points line up.

No newline follows the last line, as `show` methods end without one.
"""
function show_labelled_values(io::IO, labels::AbstractVector, values::AbstractVector; indent = "   ")
    width = maximum(textwidth, labels; init = 0)
    fields = CrystalBase._fmt_aligned(values)
    lines = map((l, v) -> rstrip(string(indent, rpad(l, width), " = ", v)), labels, fields)
    print(io, join(lines, "\n"))
    return
end

"""
    $(SIGNATURES)

Print the `text/plain` display of `x` with every line prefixed by `indent`,
to nest one display inside another, e.g. the crystal of a `Model`.

No newline follows the last line, as `show` methods end without one.
"""
function show_nested(io::IO, x; indent = "  ")
    text = sprint(show, MIME"text/plain"(), x; context = io)
    print(io, join((rstrip(indent * line) for line in split(text, '\n')), "\n"))
    return
end

# The chemical formula of `crystal` followed by ", " for the one-line summary
# of a model display, or nothing for a crystal without atoms (e.g. the lattice
# of a `_tb.dat`).
formula_prefix(crystal::Crystal) = n_atoms(crystal) == 0 ? "" : formula(crystal) * ", "

"""
    $(SIGNATURES)

Shorten a table printed by [`show_indexed_table`](@ref) to its header, its
first `head` and last `tail` rows, with a `⋮` row between them, when it has
more than `head + tail` rows; otherwise return it unchanged.

The `⋮` sits in the index column, so the kept rows keep their own numbers.
"""
function truncate_table_rows(table::AbstractString; head::Integer = 10, tail::Integer = 5)
    lines = split(rstrip(table, '\n'), '\n')
    n_rows = length(lines) - 1
    n_rows > head + tail || return table
    index = match(r"^\s*\d+", lines[end]).match
    gap = lpad("⋮", textwidth(index))
    kept = [lines[1:(1 + head)]; gap; lines[(end - tail + 1):end]]
    return join(kept, '\n') * '\n'
end
