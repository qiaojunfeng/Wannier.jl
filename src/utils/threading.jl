# Kpoint threading of the localization kernels (plans/kpoint-threading.md).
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
    _with_single_threaded_blas(f)

Return `f()`, run with BLAS on one thread when the default pool has several
threads, and the BLAS thread count restored after; with one Julia thread, or
BLAS already on one, `f()` runs as is.

`_foreach_chunk` calls it around every threaded loop. A solver calls it
around the whole optimization, so that the loops inside find BLAS on one
thread already: switching the count before and after every loop, and the
BLAS threads it wakes in between, made a localization with 48 pinned
threads up to 2.8× slower (plans/kpoint-threading.md, open item 4).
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
