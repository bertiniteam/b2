# ADR-0091: Recording is opt-in, and costs the same however much is recorded

**Status:** Accepted
**Date:** 2026-12-23

## Context

ADR-0047 made records ordinary program output: every solve wrote them, on by default, for the
casual `solve`, the bare solver classes and the command line alike.  Two things went wrong.

People solving small systems to try something out paid for records they did not want, in time
and in a `bertini_output` directory wherever they happened to be.

And the time grew.  Measured on 2026-12-23 with 400 different 2-variable systems solved in one
thread, against the same solves run bare, recording added about 8 ms to each of the first 50
solves in a directory and about 95 ms to each of the last 50.  (After this change it adds about
1 ms to either.)  Every solve read the whole of `history/` to see whether its ask was
there, then rebuilt `INDEX.txt` twice, and each rebuild read every earlier run's results file
and parsed its system definition.  A sweep of N solves did work proportional to N squared
(#385).

Separately, the readable copy of a system wrote shared subexpressions out in full at every
use, so a nested product's text could double with every level.

## Decision

**Recording is off until something turns it on**, by one rule for every face: `BERTINI_RECORDS_DIR`
naming a directory, `bertini.recording(True)`, `bertini.records_dir(path)`, `directory=` on
`bertini.solve`, or `RecordTo` / `record_to` on a solver.  Unset, empty and `none` all mean off.
In Python an explicit `recording(False)` outlasts every later way of naming a directory for
`solve` and for ambient recording, until `recording(True)`; `record_to` on a solver object is
an instruction to that solver and still records.

**A new ask does a fixed amount of work in the directory.**
- Creating a run's results file, with an exclusive create, already says whether anybody asked
  this before.  Only when the file was there is the history consulted, and
  `RecordsDirectory::HasRun` reads only what the history gained since it last looked.
- `INDEX.txt` is written when somebody asks (`refresh_index`), never by a solve.
- Systems and configs are looked up by the one filename they could have, and rendered only
  when absent.
- The readable expressions in a system definition stop at 2000 characters.  The canonical
  encoding beside them is always whole.

## Consequences

- **A killed run resumes only if it was being recorded.**  This is the price of the default,
  and the CLI says so when it starts without records.
- **Do not turn recording back on by default for one face**, such as the CLI, "because resuming
  is useful there".  One rule is what lets a user know whether a directory is being written.
- **Do not call `RefreshIndex()` or `Scan()` from a solve.**  Both read everything recorded.
  `a_new_solve_does_not_read_the_history_or_build_the_index` plants a history file nothing can
  parse, so a solve that reads it throws; it checks the property without a clock.
- A corrupt history file is therefore noticed by readers and by re-asks, not by new solves.
- `save()` still works with recording off.  The points of an unrecorded solve carry their own
  coordinates in the declaration, since there is no run to refer to.
- Supersedes the on-by-default decision, and the solve-time index, in ADR-0045, ADR-0046 and
  ADR-0047.  The rest of those ADRs stands.
