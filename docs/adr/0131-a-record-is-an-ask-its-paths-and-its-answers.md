# ADR-0131: A record is an ask, its paths and its answers

**Status:** Accepted; amended 2027-01-01 (nothing that can be made again from the ask is filed)
**Date:** 2027-01-01

## Context

The record format `b2rec/1` (ADR-0045) kept a run in one file under `results/`: a header, a flat record for each path, and the outcome of the crossing check.  The grouping of endpoints into solutions was not kept, so every recall compared every pair of endpoints again, and the history gained a `result` line after every solve that listed every finite endpoint.  A solve of a family's parameter homotopy filed the systems of every member; a sweep of fifty members from one solver left more than a hundred definitions.  Start points were filed in path order, so a solve of a million targets from one start point filed a million copies of it.  A recalled path's metadata said less than a computed one's.  The records could be read without bertini2, but only by someone who knew the format from its spec.

The format `b2rec/2` has three parts: the two files of a run and the path row, the parameter homotopy in the record, and the answers.  This ADR states what the whole of it decides.

The words are silviana's, and the spec and the Python documentation carry them to the word:

| Word | Means |
|---|---|
| Ask | What is asked: the operation, everything its work runs with, and the seed. |
| Run | The computation of one ask. |
| Record | What is kept of a run on disk: the ask, the paths, the answers. |
| Result | What a run gives back in memory. |
| Session | One process.  It can hold many runs and many recalls. |
| Solve | A run whose operation is a zero-dimensional solve. |

## Decision

- **A run is two files**, under `runs/<2 hex>/`: the run's file, `<run id>.jsonl`, which holds the ask and the answers and is the one a person opens, and the paths file, `<run id>.paths.jsonl`, one row for each finished path.  The folder is `bertini_records` by default and the class `records::RecordsDirectory`: both are named for the records.  A directory of another format is refused with a sentence naming the versions that read it.
- **The ask says what each path runs with.**  Before the first path runs, the run's file holds the header (the ask, the producer, the variables, and `lines_described_in`, which names the directory's `LINES.json`), gamma, the distinct sets of parameter values, the distinct homotopies and the path table: each path's start point, homotopy and random stream key.  Any path can be tracked again alone from the record (`retrack`).
- **The parameter homotopy is filed once** under `definitions/parameter_homotopies/`, with no values, and no member has a file: a member is its values, in the run's file.  No system is filed for a solve of a parameter homotopy.
- **A path's row holds what the path computed by itself**, its metadata stage by stage, field for field, and a recalled path equals the computed one in every field.
- **The answers hold what was asked for and what is costly to work out**: the crossing check's outcome, a header line (the thresholds the verdicts used, the counts of paths by how they ended, whether the solve is complete, and how many rows of the paths file they answer), and one line for each target with its solutions in the user's coordinates (index, point, multiplicity, real, singular, condition number, accuracy, paths and representative) and its paths that gave no solution.  They are appended when every path has finished and the checks have run; a run's file with no answers is a run that did not finish, and the last answers count.  A solve that recalls every path of a run whose answers are current and were found with its thresholds takes the grouping from them and compares no pair of endpoints.
- **What is cheap to compute from what is stored is not stored**: what an endpoint says about itself and the endpoint in the user's coordinates are worked out from the row again.
- **The answers can be read without bertini2**: plain JSON, one object to a line, exact numbers (`%.17g` doubles with `nan`, `inf`, `-inf`; multiprecision numbers at their full digits), and `LINES.json`, which the header names, says in words what every kind of line and every field is.  That description is written once for a directory, when it is made, and not in every run's header: it is the same for every run, and was 5.5 KB of each header.  A run's file copied out of its directory names its format in `schema`, and the format's spec describes it.
- **Start points are said once.**  The distinct start points are filed each once under `definitions/start_points/`, and the path table points into them.  When every start point is, digit for digit, a solution of one earlier run whose answers are in the directory, the run files no points: its path table names that run and each path's solution index there (`solutions_of_a_run`), and `retrack` reads them from that run's answers, refusing, with the run's id, when its file is gone.
- **Runs are the atoms.**  A declared `result` names a run's solutions (`solutions_of_run`, or `{run, solution}`) and copies no coordinate; no solver declares one, since the answers hold the solutions.
- **A record has no levels**: there is one record of a run, not a small one and a full one.
- **Only the paths file, the path table and the answers grow with the number of paths.**  Files are counted by runs, and nothing in the history grows with the number of paths of a run.
- **Nothing that can be made again from the ask is filed** (amended 2027-01-01).  A zero-dimensional solve of a system (`ZeroDimSolver`) builds its start system, gamma and patch from streams of the solve's seed (ADR-0130's amendment), so its record files the target, once however often it is solved, and the settings, and neither the homotopy, nor the target as it tracked it, nor the start points: the ask holds the target, the kind of start system (`start_system`), the settings and the seed, and `homotopy`, the digest of what they build, to check a rebuild against.  The run's header says the kind of start system in words and has no `tracked_target`; its path table says the start points are the start system's (`start_points_came_from` `{"kind": "start_system"}`).  A reader takes an endpoint to the user's coordinates with the target's own variable structure, homogenized: the patch is not needed to dehomogenize.  Before this amendment each solve of a system of 27 paths filed a homotopy of 17 KB and a tracked target of 7 KB beside a target of 745 bytes; ten solves of a system of 27 paths filed 21 systems and 10 sets of start points, 389 KB under `definitions/`, and now file one system and the settings.  A homotopy the caller built and gave a solve is still filed, with its target: no seed makes it again.

## Consequences

- Do not put a second file of answers beside a run's two files, or a writer of answers the caller must call: the solve appends them.
- Do not file a member of a family, or a system for a solve of a parameter homotopy.
- Do not store what is cheap to work out from the row (what an endpoint says about itself, the endpoint in the user's coordinates), and do not drop what is costly (the grouping, the crossing check) to save bytes.
- Do not take the grouping from answers that answer fewer rows than the paths file has, or that were found with other thresholds; do not compare pairs of endpoints in a solve that may read them.
- Do not write a number of a record with a bare stream, or in a form that does not read back to the same bits.
- Do not give a record levels or options that leave parts of it out.
- Do not let anything but the paths file, the path table and the answers grow with the number of paths, and do not put per-path lines into the history.
- Do not file start points the answers of a run in the directory already hold, and do not name them there unless each point given is the point of its solution exactly.
- Do not add a field to a kind of line without saying what it means in `records::WhatEachLineOfARunsFileSays`, and do not put that description back into each run's header: it is written once for the directory, in `LINES.json`.
- What a stage passed through (the steps of a track, the samples of an endgame) is an observer's matter: do not put it into a path's metadata or its row.  bertiniteam/b2#707 is where an observer may come to write what it hears into a record.
- `docs/records/b2rec-2.md` is the spec; ADRs 0045, 0046, 0047 and 0066 point at it.
- Do not file what the ask makes again: not a `ZeroDimSolver`'s homotopy, not the target as it tracked it, not its start points.  A decomposition runs thousands of solves, and each would file its whole system again.
