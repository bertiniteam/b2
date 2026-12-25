# ADR-0111: One name per precision operation

**Status:** Accepted
**Date:** 2026-12-25

## Context

Issue #119 (2018): five spellings set an object's precision -- free `Precision(x, n)`, member
`Precision(n)`, the SLP's lowercase `precision(n)`, `ChangePrecision(n)` on the tracker and its
parts, and two identical `SetPrecision(container, n)` -- and the same names meant different things
in different classes.  `Precision(x, n)` rounded a multiprecision number, only relabelled a
multiprecision interval, and threw for a double; `MultiplePrecisionTracker::SetPrecision` stored a
number for the next track while the free `SetPrecision` rounded at once; `EnsureAtUniformPrecision`
rounded in one namespace and only queried in another; the tracker had `CurrentPrecision()` and a
duplicate `GetCurrentPrecision()`.  Python had a `.precision` property on numbers, a `.precision()`
method on the slice, `current_precision()` on trackers, and a `bertini.precision(A, n)` that
returned a copy (ADR-0054) where `x.precision = n` changed `x`.  The scope guards were snake_case
structs, and code saved and restored the precision by hand in a dozen places, which an exception
skipped.  Building a solver with `precision=` set the global default as a side effect.

## Decision

**One name, one meaning.**  `Precision()` reads; `void Precision(n)` sets, and always changes what
the object holds right away (rounds a number, converts a tracker's state).  Anything that does
something else gets a different name.  This holds for the free functions (numbers, Eigen objects,
sequences) and for the members of every class: the blocks, the patch, the slice, the SLP, the
trackers, the predictor, the corrector, the LU solver.  Setters return nothing.

- **Copies have their own name.**  `AtPrecision(x, n)` / `bertini.at_precision(x, n)` return a
  rounded copy; plain `Precision` / `bertini.precision` is always in place.  In Python,
  `bertini.precision(a, n)` assigns the rounded copy back (`a[...] = ...`): eigenpy marshals by
  copy, and an assignment keeps each value's precision.  A copy of an array is the array itself
  copied, so a solution keeps its provenance.
- **Aligning to a point is not setting.**  `SyncPrecision(point)` keeps its name (ADR-0057), and
  the blocks' `is_block` contract requires it.
- **The precision new numbers get is a pair too**: `DefaultPrecision()` / `DefaultPrecision(n)`
  (the global default and this thread's), `ThreadPrecision()` / `ThreadPrecision(n)` (this thread's).
- **Trackers** read with `Precision()` and convert with `Precision(n)`; raising the precision and
  refining there is `RaisePrecisionAndRefine(n)`, named for what it does, returning the refinement's
  `SuccessCode`.  Python: `tracker.precision`, a property, though `current_point()` and the other
  path-state getters stay methods.
- **Distinct meanings, distinct names**: `MaxPrecision(x)` (the largest among entries;
  `bertini.max_precision(x)`) and `MaxPrecisionAllowed()` (the ceiling;
  `bertini.max_precision_allowed()`).  The endgames' `EnsureAtPrecision` and
  `EnsureAtUniformPrecision` are one hook each, with one result: afterwards the values are at the
  precision; an adaptive endgame rounds, a fixed one can only check.
- **Python**: an object's precision is a property; module-level functions stay functions.

**A multiprecision interval has two precision operations** (measured before deciding).  A ball has
no precision of its own: its working precision is the precision of the arithmetic done with it.
`Precision(iv, n)` rounds the ball outward to n digits, so the new ball contains the old, and sets
the working precision: what setting a number's precision does.  `WorkingPrecision(iv, n)` sets the
working precision only and leaves the ball exactly as it was.  Both refuse 0 digits (a stored 0 is
still read as the thread's precision, which keeps zero-filled numpy slots valid).  The holders of
exact coefficients (the blocks, the patch), the SLP's literals and path time, Krawczyk's boxes and
the interval results a System coerces all use `WorkingPrecision`, so an interval evaluation still
never rounds a stored value (#567).  Rounding there instead was measured: sound, no `certify`
verdict changed, but patched boxes about 35% wider, and a narrow box tagged at a lower precision
became a wide one.

**Scope guards** are CapWords classes, and each promises one thing: on leaving the scope, however
it is left, the precision is what it was on entering.  `ScopedThreadPrecision(n)` works at n for the
scope, and a debug build checks on exit (not while an exception unwinds) that nothing inside
changed the thread's precision without putting it back; `ScopedThreadPrecision` with no argument
only restores, and the scope may change the precision freely.  `ScopedDefaultPrecision` does the
same for the global default and this thread's.  `ScopedUniformThreadPrecision`,
`ScopedThreadPrecisionOptions` and `ScopedPrecisionOptions` complete the set.  A guard governs
numbers made inside it, not numbers that exist, and a thread guard governs its own thread only.

**Entry points leave the ambient precision as they found it**: `TrackPath`, an endgame's `Run`, a
zero-dim solve, `certify`, refinement, evaluation.  A solver's `precision=` is the solver's: building
one no longer sets the default.  Which step-level functions may change it is #657.

**A solution comes back at the precision of its endpoint** (#656), in user coordinates as in
internal ones: `DehomogenizePoint` works at the precision that contains the point.  Solutions can
then differ in precision; a caller who wants them alike asks:
`bertini.precision(points, bertini.max_precision(points))`.

## Consequences

- Do not add a precision setter that does something other than change the object's values now:
  name it for what it does.  Do not make `Precision(x, n)` return a copy, or `AtPrecision` change
  its argument.
- Do not relabel an interval with `Precision`, or round one with `WorkingPrecision`; a holder of
  exact coefficients uses `WorkingPrecision`.
- Inside a class with a member `Precision`, call the free functions as `bertini::Precision`: the
  member hides them, and code inside debug-only asserts is where that goes unseen.
- Do not save and restore a precision by hand; use a guard.  Name the guard (an unnamed one is
  destroyed at once).
- Do not make a solver's `precision=` set the default precision again, or a solve's results depend
  on the ambient precision.
- `max_precision` still names both the largest precision (`bertini.max_precision`) and ceilings
  (`certify(max_precision=)`, `AdaptiveMultiplePrecisionConfig::maximum_precision`); #658 renames
  the ceilings.
- Supersedes ADR-0054's functional (copy-returning) `bertini.precision(A, n)`; amends ADR-0057
  (the polynomial block aligns itself too, and `SyncPrecision` is in the block contract) and
  ADR-0075 (an interval's precision setters refuse 0, and `Precision` rounds outward).
