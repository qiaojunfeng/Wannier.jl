# Why do we need this folder?

For some functions, e.g., `read_nnkp`, they are already defined in `WannierIO.jl`;
however, in `Wannier.jl`, we have a constructor (`KpointNeighbors(read_nnkp(file))`)
which builds a `KpointNeighbors` struct from the parsed file, also computing the
weights of bvectors. This makes the code more user-friendly.

Methods added here must dispatch on a type owned by this package (`Model`,
`KpointNeighbors`, ...): a method of a `WannierIO` function on `WannierIO` or
`Base` types alone would change `WannierIO`'s behavior whenever `Wannier` is
loaded.

Thus, the functions in the `io/w90` folder only contains wrapper functions
which accept or return structs defined in this package.
All the actual parsing codes are strictly in `WannierIO.jl`.
