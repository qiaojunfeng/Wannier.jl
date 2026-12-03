# Threading of the localization kernels, over kpoints, links (k, b) and
# column blocks of the large matrix products.
#
# Every threaded loop goes through `_foreach_chunk`, so that chunking, BLAS
# control and exception handling live in one place. The split of the kpoints
# over threads depends on the thread count; no result may depend on it, so a
# kernel either writes only its own kpoints, or stores one partial per kpoint
# (or per a split fixed independently of the thread count) and sums the
# partials in order on the calling task.

"""
    _EvenChunks(n, n_chunks)

The `n_chunks` contiguous ranges of `1:n` whose lengths differ by at most
one, the longer ones first, as a vector computed on access: building and
iterating it allocates nothing.
"""
struct _EvenChunks <: AbstractVector{UnitRange{Int}}
    n::Int
    n_chunks::Int
end

Base.size(chunks::_EvenChunks) = (chunks.n_chunks,)

function Base.getindex(chunks::_EvenChunks, ic::Int)
    @boundscheck checkbounds(chunks, ic)
    q, extra = divrem(chunks.n, chunks.n_chunks)
    start = (ic - 1) * q + min(ic - 1, extra) + 1
    return start:(start + q - (ic > extra))
end

"""
    _even_chunks(n, n_chunks) -> _EvenChunks

Split `1:n` into `min(n, n_chunks)` contiguous ranges whose lengths differ by
at most one, the longer ones first.
"""
_even_chunks(n::Integer, n_chunks::Integer) = _EvenChunks(n, max(min(n, n_chunks), 0))

"""
    _kpoint_chunks(n_kpts) -> _EvenChunks

The split of `1:n_kpts` that `_foreach_chunk` runs: one contiguous
range per thread of the default pool, or one per kpoint on a mesh smaller than
the thread count. It depends on `Threads.nthreads()`, which is fixed for the
process, so workspaces size their per-chunk scratch from it.
"""
_kpoint_chunks(n_kpts::Integer) = _even_chunks(n_kpts, Threads.nthreads(:default))

"""
    _foreach_chunk(f, chunks)

Call `f(ic, chunks[ic])` for every chunk, on the threads of the default pool.

- With one thread, or at most one chunk, the chunks run in order on the
  calling task and BLAS is left alone, so `julia -t 1` behaves as without
  threading.
- Otherwise BLAS runs on one thread for the duration
  (`_with_single_threaded_blas`), and chunk `ic` runs on thread `ic`
  (`@threads :static`); inside another threaded loop, where `:static` is not
  allowed, each chunk is spawned instead. Scratch is therefore indexed by
  chunk, never by `threadid()`.
- An exception thrown in a chunk reaches the caller as itself, not wrapped in
  a `TaskFailedException`; when several chunks fail, which one is reported is
  not specified.

The BLAS thread count is global: concurrent localizations in one process
share it.
"""
function _foreach_chunk(f, chunks::AbstractVector{<:AbstractUnitRange})
    if Threads.nthreads(:default) == 1 || length(chunks) <= 1
        for (ic, chunk) in enumerate(chunks)
            f(ic, chunk)
        end
        return nothing
    end
    _with_single_threaded_blas() do
        try
            if _in_threaded_loop()
                @sync for ic in eachindex(chunks)
                    Threads.@spawn f(ic, chunks[ic])
                end
            else
                Threads.@threads :static for ic in eachindex(chunks)
                    f(ic, chunks[ic])
                end
            end
        catch err
            throw(_task_exception(err))
        end
    end
    return nothing
end

"""
    _spread_copy(T, A) -> Array{T}
    _spread_zeros(T, dims...) -> Array{T}

Copies of `A` and zero arrays whose memory pages are spread over the NUMA
domains of all threads. Linux places a page on the domain of the thread that
first writes it, so an array filled by the main thread alone sits on one
domain, whose memory channels then serve every thread. Here each thread
writes an equal share of the elements.
"""
function _spread_copy(::Type{T}, A::AbstractArray) where {T}
    B = Array{T}(undef, size(A))
    _foreach_share(length(B)) do r
        copyto!(B, first(r), A, first(r), length(r))
    end
    return B
end

function _spread_zeros(::Type{T}, dims::Integer...) where {T}
    B = Array{T}(undef, dims)
    _foreach_share(length(B)) do r
        fill!(view(B, r), zero(T))
    end
    return B
end

function _foreach_share(f, n::Integer)
    @sync for r in _even_chunks(n, Threads.nthreads(:default))
        Threads.@spawn f(r)
    end
    return nothing
end

"""
    _link_chunks(n_kpts, n_bvecs) -> _EvenChunks

The split of the `n_kpts · n_bvecs` links `(k, b)` that `_foreach_chunk`
runs, the link index `l` running over the b-vectors fastest (`_link`). There
are more links than kpoints, so a mesh with fewer kpoints than threads still
keeps every thread busy.
"""
_link_chunks(n_kpts::Integer, n_bvecs::Integer) = _even_chunks(n_kpts * n_bvecs, Threads.nthreads(:default))

"""
    _link(l, n_bvecs) -> (ik, ib)

The kpoint and b-vector of link `l = (ik − 1) n_bvecs + ib`.
"""
function _link(l::Integer, n_bvecs::Integer)
    ik, ib = divrem(l - 1, n_bvecs)
    return ik + 1, ib + 1
end

# ---- Blocks: the products inside one kpoint ---------------------------------
#
# A product with many columns is split into column blocks of about
# `_BLOCK_COLUMNS` that run as tasks, so that a mesh with fewer kpoints than
# threads still keeps every thread busy, with BLAS on one thread and any BLAS
# library. The split depends on the matrix size alone, never on the thread
# count, so the result does not depend on the thread count either.

const _BLOCK_COLUMNS = Ref(128)

_column_blocks(n::Integer) = _even_chunks(n, cld(n, _BLOCK_COLUMNS[]))

# Run `f(item)` for every item, as tasks with several threads and in order
# with one.
function _foreach_task(f, items)
    if Threads.nthreads(:default) == 1
        foreach(f, items)
        return nothing
    end
    _with_single_threaded_blas() do
        try
            @sync for item in items
                Threads.@spawn f(item)
            end
        catch err
            throw(_task_exception(err))
        end
    end
    return nothing
end

_columns(B::AbstractMatrix, J) = view(B, :, J)
_columns(B::Adjoint, J) = view(parent(B), J, :)'

"""
    _blocked_mul!(C, A, B, α = true, β = false) -> C

`mul!(C, A, B, α, β)`, by column blocks of `C` run as tasks when `C` has more
than `_BLOCK_COLUMNS` columns.
"""
function _blocked_mul!(C, A, B, α = true, β = false)
    blocks = _column_blocks(size(C, 2))
    length(blocks) <= 1 && return mul!(C, A, B, α, β)
    _foreach_task(blocks) do J
        mul!(view(C, :, J), A, _columns(B, J), α, β)
    end
    return C
end

"""
    _blocked_gram!(S, X) -> S

The Gram matrix `S = X'X`, by tiles of its upper triangle run as tasks when
`X` has more than `_BLOCK_COLUMNS` columns: `herk` on the diagonal tiles and
`gemm` off them, the work of one `herk` (`mul!(S, X', X)`); a split into
column blocks would double it.
"""
function _blocked_gram!(S, X)
    blocks = _column_blocks(size(X, 2))
    nb = length(blocks)
    nb <= 1 && return mul!(S, X', X)
    # tile t of the upper triangle, column-major: (i, j) with i ≤ j
    _foreach_task(1:(nb * (nb + 1) ÷ 2)) do t
        j = floor(Int, (sqrt(8t - 7) + 1) / 2)
        i = t - j * (j - 1) ÷ 2
        I, J = blocks[i], blocks[j]
        if i == j
            mul!(view(S, J, J), view(X, :, J)', view(X, :, J))   # herk
        else
            mul!(view(S, I, J), view(X, :, I)', view(X, :, J))
        end
    end
    n = size(S, 1)
    @inbounds for j in 1:n, i in (j + 1):n
        S[i, j] = conj(S[j, i])
    end
    return S
end

"""
    _with_single_threaded_blas(f)

Return `f()`, run with BLAS on one thread when the default pool has several
threads, and the BLAS thread count restored after; with one Julia thread, or
BLAS already on one, `f()` runs as is.

`_foreach_chunk` calls it around every threaded loop. A solver calls it
around the whole optimization, so that the loops inside find BLAS on one
thread already: switching the count before and after every loop, and the
BLAS threads it wakes in between, made a localization with 48 pinned
threads up to 2.8× slower.
"""
function _with_single_threaded_blas(f)
    Threads.nthreads(:default) == 1 && return f()
    blas_threads = BLAS.get_num_threads()
    blas_threads == 1 && return f()
    BLAS.set_num_threads(1)
    try
        return f()
    finally
        BLAS.set_num_threads(blas_threads)
    end
end

# `@threads :static` throws when nested in another threaded loop; Julia keeps
# that count in `jl_in_threaded_region` (internal, guarded by a test).
_in_threaded_loop() = ccall(:jl_in_threaded_region, Cint, ()) != 0

# The exception a failed task threw, out of the `CompositeException` of
# `@threads` / `@sync` and its `TaskFailedException`s.
function _task_exception(err)
    while err isa CompositeException || err isa TaskFailedException
        err = err isa TaskFailedException ? err.task.exception : first(err.exceptions)
    end
    return err
end
