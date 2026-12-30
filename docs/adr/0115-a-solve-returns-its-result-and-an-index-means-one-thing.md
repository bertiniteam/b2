# ADR-0115: A solve returns its result, the solver holds none, and an index means one thing

**Status:** Accepted
**Date:** 2026-12-30

## Context

A zero-dimensional solver kept the results of its last solve as members, and callers read them from the solver afterwards: `solver.Solve(); solver.FiniteSolutions();`.  Three things followed from that.

- One solver could not serve many solves.  A parameter homotopy is built once and solved many times, and each solve's results would be overwritten by the next.  Anything that read "the solver's results" later read whichever solve ran last.
- Results could not outlive, or be passed around without, the machine that made them: its trackers, endgame, compiled programs and thread state.  A design in which large results live on disk was not possible while the solver was where results were.
- In Python the same data had several spellings: methods on the solver (`finite_solutions()`, `all_solutions()`, `path_metadata()`), category lists on a snapshot (`result.answer.finite`), and `result.solutions`.  They did not agree on what an index was.  `all_solutions()` and `path_metadata()` were indexed by path, the category lists by position in a filtered list, and a position in one was used in the other without error.  `SolutionMetaData.solution_index`, removed earlier in 5.0, was one instance: it always equaled the path index and was never a position in a filtered list.

## Decision

**The solver solves, and holds no result once a solve has returned.**  `HomotopySolver::Solve()` and `RunParallel(group)` return a `ZeroDimResult<ComplexT>` by value.  `AnyAlgorithm::Run()` returns `std::unique_ptr<AnyResult>`, and `AnyZeroDimResult` is the part of a zero-dimensional result that does not depend on the number type.  The solver owns the result while the solve runs and hands it over when the solve returns.  A solve that was asked to stop returns its result, marked as stopped early.

**A solve that did not return leaves a partial result.**  If an error ends a solve, the result as far as it got stays on the solver: `HasPartialResult()` and `PartialResult()`.  In Python, `solver.partial_result` holds it after an error or after Ctrl-C, and is `None` otherwise.  The next solve drops it.  It is a state and is named as one, with no verb.

**A result answers for itself.**  It holds the target system as it was tracked, the tolerances a point is matched to a solution with, and a copy of the observers asked for on each path as they were when the solve began.  A path view reads only the result.  The classic output writers take the result as an argument, and the completion event carries it.

**In Python there is one type, `ZeroDimResult`, read with square brackets.**  `solve`, `bertini.solve`, `solver.partial_result` and the completion event's `result()` all give one.  It holds two collections:

- `result.solutions`, the distinct finite solutions.  Entry `k` has `.index == k`.
- `result.paths`, every path.  Entry `i` has `.index == i`, the index of its start point.

A view (`result.solutions.real`, `.nonreal`, `.singular`, `.nonsingular`; `result.paths.infinite`, `.failed`, `.nonsolutions`, `.not_selected`) or a slice holds the same objects, fewer of them, and each keeps its own `.index`.  A view never renumbers.  Facts about the solve are attributes, and the method forms are removed.

**An endpoint and a solution are different things.**  An endpoint is what one path computed.  A solution is a distinct point that one or more paths ended at.  `path.solution` and `solution.paths` link them, and metadata belongs to a path.

**How a path ended is decided in one place.**  `PathEnding` (`Solution`, `Nonsolution`, `Infinite`, `Failed`, `NotSelected`) and `HowPathEnded` classify a path; `SummarizeSolve` counts with them and the Python views are built from them.  The report's counts of solutions are counts of distinct solutions.  A path the solve was told not to track has the outcome `SuccessCode::NotSelected`, so `NeverStarted` means only that a stop prevented the path from starting.

## Consequences

- Do not put a result accessor back on a solver, in C++ or in Python, and do not keep a "last result" on it for convenience.  The only result a solver holds after `Solve` is the partial result of a solve that threw.
- Do not give a result a reference to its solver.  A result must be usable after its solver is gone, and must not keep one alive.
- Every solve begins with a fresh result (`BeginResult`).  A path's result must not depend on what a reused solver ran before it (ADR-0071).
- Do not add a second spelling for something a result already gives, and do not add a method form beside an attribute.
- Do not hand out a loose index.  An index is read from the object it belongs to (`solution.index`, `path.index`), and a filtered collection keeps its entries' indices.  Do not reuse the name `solution_index`: it shipped in 4.0.0 equal to the path index, and code written for it would read another number without an error.
- Do not classify a path's ending anywhere but `HowPathEnded`.  The report and the views agree because they share it.
- Do not make `result.paths.endpoints` skip the paths that reached no endpoint.  The column lines up with the paths, and `None` marks a path that has none.
- A path the endgame judges to be going to infinity usually has no endpoint.  Whether such endpoints are kept is left for the endgame work; they exist reliably only at security level 1, which is not the default.
- The move itself changed no computed number: no reference solve, digest or fixture moved, and `BehaviorNumber` is unchanged.  The report's `num_real` and `num_singular` count distinct solutions where they counted endpoints, and `num_diverged` is `num_infinite`.
- New code that needs a solve's results takes a result, not a solver.  The observers, the progress display and the records read the result or the events.
