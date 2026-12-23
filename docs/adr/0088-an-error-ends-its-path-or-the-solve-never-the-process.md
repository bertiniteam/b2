# ADR-0088: An error ends its path or the solve, never the process

**Status:** Accepted
**Date:** 2026-12-23

## Context

An exception thrown while a path was tracked did one of two bad things, depending on the thread count
(#552, #553).  On one thread it left `solve()` and every other path was lost, although an overflow is
one path's trouble.  On several threads it left a worker thread, which ends the process: a Python
observer with a bug took down the interpreter.  Under MPI the other ranks waited for ever.

## Decision

**A numerical error ends its path.**  `IsNumericalError` (`common/numerical_error.hpp`) lists the
exceptions that say arithmetic went wrong: overflow, underflow, range, domain, and Boost.Math's
evaluation and rounding errors, and b2's own `NumericalError`.  The path ends as `SuccessCode::NumericalError`, with the exception's
message in its metadata, its record and the solve report, and the solve goes on.

**Any other error ends the solve.**  An observer's exception, a bug or a lack of memory says nothing
about the path.  Paths in flight finish, no more begin, finished paths are kept and classified as
after an interrupt, and `solve()` throws the original exception.  The path it happened on reads
`ExternallyTerminated`, so a later solve of the same ask tracks it again.

**The thread count does not matter.**  Exceptions stay on the worker thread, as an
`std::exception_ptr`; `WorkerThreadPool` skips only tasks submitted *after* the failed one.  So every
path before the failing one has finished, and the error thrown is the one a serial loop meets first,
even if a later path failed sooner in time.

**Under MPI every rank throws.**  A worker sends an outcome for every task, a result or an error's
message, and the manager tells every rank after the round.  The rank with the error throws it; the
others throw a `bertini::Error` with the message, the path and the rank.

**A Python exception is taken off its thread.**  `error_already_set` carries nothing: the exception
lives in the thread's Python state, which a worker's loses when it lets go of the GIL.  The observer
wrapper throws a `PythonError` that owns the exception, and its translator puts it back on the
calling thread, traceback included.

## Consequences

- Do not catch `std::runtime_error` or `std::exception` as numerical.  Most errors are misuse or bugs,
  and calling those a failed path hides them.  Code that detects a numerical problem returns a success
  code, or throws `bertini::NumericalError` (ADR-0089).
- A C++ observer of a tracker or endgame that throws one of the listed types is taken for the path's
  own arithmetic; they cannot be told apart.  Python observers have no such exception: a Python
  `OverflowError` stops the solve.
- A pool task must always produce one outcome.  `RunPathsThreaded` and the MPI worker count them, and a
  missing one makes them wait for ever.
- `ExecuteOnePath` empties the path's slots first and always takes its recorder and time limit off the
  tracker (ADR-0071).  A new thing put on the tracker for one path is taken off in `LeaveTrackerAsFound`.
- `Observable::DispatchEvent` ends the dispatch when an observer throws.  Without that, everything
  added or removed later is queued for good, and a removed observer is still called.
- This does not change how a solve is *stopped* (ADR-0060): that is still a request checked between
  steps, and nothing is thrown to do it.
