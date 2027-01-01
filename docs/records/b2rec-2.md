# The structured records directory: record format `b2rec/2`

*The long-term contract for bertini2's durable records (ADR-0045).  This document plus a directory is a complete, interpretable artifact, with no software required.  A copy of the essentials travels inside every directory as its `README.txt`.*

## The words

| Word | Means |
|---|---|
| Ask | What is asked: the operation, everything its work runs with, and the seed. |
| Run | The computation of one ask. |
| Record | What is kept of a run on disk: the ask, the paths, the answers. |
| Result | What a run gives back in memory. |
| Session | One process.  It can hold many runs and many recalls. |
| Solve | A run whose operation is a zero-dimensional solve. |

One ask, one run: the ask includes the seed, so bertini2 computes the same thing from it every time, and two computations of one ask are one run with one id, the ask's digest.  A run can be carried out over several sessions, as when a killed run resumes.  A session that reads a run's record instead of computing is a recall.  A run exists whether or not it is recorded, which is why every result has a run id.

A record has three parts: **the ask**, **the paths** and **the answers**.  The ask says everything the run's work runs with, and for a solve, what each path runs with.  The paths are one row for each path, what that path computed by itself.  The answers hold what was asked for and what is costly to work out from the paths: the grouping of the endpoints into solutions and the outcome of the crossing check.  What is cheap to compute from what is stored is not stored.  The answers can be read without bertini2: plain JSON, in the user's coordinates, with a header that says what every field is.  A record has no levels.  Only the paths file, the path table and the answers grow with the number of paths; files are counted by runs.

## Layout

```
<records directory>/
  README.txt      what this is + this spec's essentials, self-contained; its first line names the format
  INDEX.txt       one line per run: when, what, how many paths done (only on request)
  history/        WHAT WAS ASKED, WHEN: run headers, declared results,
                  annotations -- JSONL, one file per writing session, date-named;
                  every line small, referring into the other stores by id
  runs/           WHAT WAS COMPUTED: two append-only JSONL files per run,
                  runs/<2 hex of run id>/<run id>.jsonl        the run's file: the ask and the answers
                  runs/<2 hex of run id>/<run id>.paths.jsonl  the paths file: a row for each path
  definitions/    WHAT THINGS ARE: content-addressed inputs, grouped by kind:
                  definitions/<kind>/<2 hex>/<kind>-<full digest>.<ext>
```

`history/`, `runs/` and `definitions/` are the **source of truth**: three stores, separated by concern.  `README.txt` and `INDEX.txt` are derived, rebuildable views.  `INDEX.txt` is written only when somebody asks for it (`bertini.records.refresh_index()`, or `RecordsDirectory::RefreshIndex()`), never by a solve, and may be absent or out of date; its first line says when it was written.  The directory is fully self-contained: deleting it can never break anything anywhere, and the sole consequence is forgetting (worst case: recomputing).

### A directory of another format is refused

A directory written in another record format is refused when it is opened, for writing and for reading, in C++ (`RecordsDirectory`, which throws `InvalidArgument`) and in Python (`bertini.InvalidArgument`), with a sentence that names the versions of bertini2 that read it.  A `b2rec/1` directory is read by bertini2 3.x and 4.x.  A directory says its format in the first lines of its `README.txt` (`record schema b2rec/2`); a `b2rec/1` directory whose README was deleted still has its `results/` folder.  A directory that holds nothing saying its format is new.  Telling costs the same however much the directory holds (ADR-0091).

## Definitions (`definitions/`)

One file per definition, filed as `definitions/<kind>/<first 2 hex of digest>/<kind singular>[-<role>]-<full 64-hex digest>.<ext>`, e.g. `definitions/systems/03/system-03958a...7f.json` or `definitions/givens/34/given-cli_input-3468cd...9b.txt`.  The id always sits between the LAST `-` and the extension; the optional role label (givens carry `cli_input` or `start_points`) is presentation, never identity.

- The **kind** folder is for the browsing human; bertini writes `systems/`, `configs/`, `start_points/`, `parameter_homotopies/` and `givens/`, and the vocabulary is open (any lowercase name).  The kind is **presentation, not identity**: records reference bare ids, and an id resolves to the unique file whose name carries it, whatever kind it lives under.
- The **filename carries the full digest**, so recovering a definition's id never requires string concatenation, plus the kind and an honest extension (`.json` for JSON, `.txt` for text), so a file copied out of the store stays identified.
- The **two-hex shard** folder exists purely so no directory grows unbounded (a hundred-thousand-target sweep must not melt `systems/`).
- Every definition is **self-verifying**, per kind:
  - **`systems/`** are JSON documents `{"schema", "digest", "system", "encoding"}`, one `json.load` away.  The `system` value is the structured parts view: fields for `variable_groups`, `hom_variable_groups`, `homogenizing_variables`, `path_variable`, `parameters` (each parameter's name with its value as `[real, imaginary]` decimal strings, or `null` for one that has no value), `named_subexpressions`, `functions` (expression strings, cut off with ` ...` past 2000 characters), and `is_patched`/`num_patches`.  The `encoding` is the system's canonical form (`b2sysenc/<n>`): exact and complete (every block, the patch and gamma survive), and it is the *preimage* of `System::ContentDigest()`, so the definition id **equals** the system's identity digest and `jq -r .encoding <file> | sha256sum` reproduces it.  Classic (Bertini 1) syntax appears nowhere in the records: it is an input format for replicating results in that software (`bertini.classic.input_file` produces it on demand), not an output format, and it cannot express the block structure.
  - **`configs/`** are JSON with the digest embedded; the digest contract is over the `b2cfgenc/<n>` canonical text the JSON is derived from.
  - **`start_points/`** hold the distinct points a run's paths start from, each once (two points are the same when every coordinate is equal exactly, digits included), in the solver's own coordinates: `{"number_type": "double"|"multiple", "points": [[[re,im,digits],...],...]}`.  The run's path table gives each path its point by its place here, so a solve of a million targets from one start point files one point.  A run files them whether the start system made them or the user gave them, unless they are the solutions of an earlier run whose answers are in the directory (below); the id is the SHA-256 of the bytes, so runs from the same points share one file.
  - **`parameter_homotopies/`** hold a family's parameter homotopy with no values, filed once by its digest, whatever members its solves go to: `{"schema":"b2phenc/1", "digest", "family_digest", "is_projectivized", "gamma":"none"|"random"|"stated", "family":{...parts view...}, "encoding"}`.  The `encoding` holds the three systems with no values (the family as given, the prepared family with the homotopy's patch, the homotopy) and is the preimage of `digest`, the homotopy's `ParameterizedHomotopyDigest()`.  No start, no target and no value of gamma is in it, a stated one included: each run's file says them.  A recorded solve of a parameter homotopy files this definition and no system.
  - **`givens/`** are stored byte-exact (a CLI input file is *your* file); the id is the SHA-256 of the bytes, so plain `sha256sum` reproduces it.

Definitions are written atomically (write-temp, rename) and idempotently (equal content = equal path, so concurrent writers race benignly; no locks exist or are needed).

## History (`history/`)

The narrative: what was asked, when.  History contains **no per-path lines**: the computed paths live in `runs/`, referred to by the run header.  Files are named `YYYYMMDD_HHMMSS-pid<pid>[suffix].jsonl`, **one writer per file, ever** (the name is claimed with exclusive create).  A writing session is one process: every solve a process records into a directory lands in the same file, however many solves there are.  Each line is one JSON object with a `kind`.  A reader MUST tolerate a torn final line (a crash mid-append) and MUST treat a torn interior line as corruption.  A reader MUST preserve records whose `kind` it does not recognize (the operation vocabulary is open; in-progress algorithms mint new kinds without coordination).

### Record kinds

Run headers carry `"schema": "b2rec/2"`; other records are scoped by their run.

- **`run`**: one solve, continuation or other operation:
  `{"kind":"run", "schema":"b2rec/2", "when":"YYYY-MM-DD HH:MM", "run":<run id>, "op":<operation name>, "ask":{...}, "target_digest":<the solved system's content digest> or "family_digest":<the family's digest with no values>, "producer":{"name","version","commit"}, "num_paths":N, "run_file":"runs/<2 hex>/<run id>.jsonl", "paths_file":"runs/<2 hex>/<run id>.paths.jsonl", ...op-specific fields...}`.
  `target_digest` is also the id of the solved system's `definitions/systems/` file; dereferencing it is the reader's job.  `producer` says which software wrote the record (commit is `unknown` for builds outside a git checkout); it is descriptive only.  What decides recall is the ask's `computed_by`, `<library version>/<behavior number>`: a build recalls only answers it would have computed itself.
  The `ask` is what was asked, then what tells two runs of it apart; the run id is a hash of the ask (its compact JSON text, in slot order).  First come the slots of *what is asked*, the part the caller stated, from which with the master seed the solve derives its seed (ADR-0130): `op`, `tracker`, `endgame`; then, for a solve of a family's parameter homotopy, `parameter_homotopy` (the digest of its definition in `parameter_homotopies/`), `gamma` (`none`, `random`, or the stated number's canonical text) and `start_values` and `target_values` (the digests of the values' canonical texts, `b2valenc/<n>`), or for a solve that gives each path its own values `values_of_each_path` (one digest over the distinct starts and targets and each path's place among them); for any other solve `target` and `homotopy` (content digests of the system asked about and the homotopy tracked); then `config`, and `settings_per_path` when some path was given settings.  Then come `computed_by`, `gamma_value` (for a parameter homotopy with a gamma: the number the solve used, drawn or stated, as its canonical text), `start` (what the start points are: the run and indices they were taken from, else a digest of the points), `random_stream_keys` (the digest of the paths' keys, when keys were assigned) and `seed`.  Nothing about the build is in what is asked: a new release gives a solve the same random numbers, and `computed_by` keeps a record of another build from being recalled.

  ```
  "ask": {"op":"zerodim", "tracker":"adaptive", "endgame":"powerseries",
          "parameter_homotopy":"9f1c...", "gamma":"random", "start_values":"51ab...", "target_values":"e20d...",
          "config":"77c3...", "computed_by":"5.0.0/23", "gamma_value":"lit 1024 6.0e-1 8.0e-1",
          "start":"c4d9...", "seed":2816174401}
  ```

  For a solve that is not of a parameter homotopy, BOTH the target system and the homotopy actually tracked are archived in `definitions/systems/` under their digests: the homotopy's exact coefficients (gamma, start-system constants, blend structure) are what the paths followed, and for user-built homotopies the archived encoding is the only complete record of them; its run line has `target_digest` (the id of the solved system's definition) and `tracked_target`, the digest of the target as the solver used it (squared, homogenized, patched), which judges the endpoints.  A solve of a parameter homotopy files no system: its run line has `family_digest`, the family's `ParameterizedSystemDigest()`, in place of `target_digest`, and the run's file says its values.  The `seed` is the run's own seed: every solve derives one from the master seed and what it is asked, and from nothing else (ADR-0130), so the recorded value reproduces the run standalone, and the same ask under the same master seed is the same run.  `start_points` is the id of the `start_points/` definition the paths start from, or, when they are an earlier run's solutions, `start_points_are_solutions_of` names that run.  Nothing in the history grows with the number of paths of a run.  With the run's file, the ask's definitions and its `seed` these are everything needed to track any path again (`bertini.records.retrack`), and all of it is on disk before the first path is tracked.
  A solve that gave some of its paths settings of their own has one more slot in its ask, `settings_per_path`: the digest of those settings' canonical text, which is stored in `definitions/configs/` under that digest as `{"schema", "digest", "settings_per_path": [{"paths": [...], "configs": {Name: {field: value}}}]}`.  A solve that gave none has no such slot.
- **`recall`**: a re-ask answered from the store (the narrative stays complete: a recalled ask WAS asked):
  `{"kind":"recall", "run":<run id>, "when":..., "num_recalled":k, "num_computed":m, "producer":{...}}`.
  A path is computed once: its row is written at computation and never again, and "recalled" is a property of a session's relationship to the store, so it is narrated here and not marked on paths.  A fresh solve narrates through its run header alone; every later identical ask appends one recall line (a partial resume reads `num_recalled: 9, num_computed: 15`).  `producer` says which build asked.
- **`result`**: a declared deliverable, which names a run's solutions and copies no coordinate:
  `{"kind":"result", "name":<string>, "description":<string>, "when":..., "solutions_of_run":<run id>}` for every solution a run's answers hold, or `"points":[{"run":..,"solution":k},...]` for some of them, by their index in the answers, or `"points":[{"run":..,"index":i},...]` for the endpoints of paths, or `"value":<any JSON>`.
  A point saved from a solve that was not recorded has no run to refer to and carries its coordinates instead: `{"status":.., "endpoint_user":[[re,im,digits],...]}`.  Re-declaring a name replaces it (newest wins).  No solver declares a result of its own: the answers hold the solutions.  `bertini.solve` declares `solutions [run <id>]` as `solutions_of_run`.  `history/` is everything; only declared results are "what I cared about".
- **`annotation`**: metadata attached to a point: `{"kind":"annotation", "point":{"run":..,"index":..}, "key":<string>, "value":<JSON>}`.
- **`given`**: externally supplied data entering the provenance graph: `{"kind":"given", "source":<definition id>, ...}`.  Start points (`role: start_points`) are filed as exact text, `[real, imaginary, digits]` per coordinate.  Provenance ends at the boundary of what was computed here.

## Runs (`runs/`)

A run's record is two append-only JSONL files in `runs/<2 hex of run id>/`, sharded like `definitions/` so no directory grows unbounded: **the run's file**, `<run id>.jsonl`, and **the paths file**, `<run id>.paths.jsonl`.  Each is made with exclusive create, so of concurrent writers exactly one writes its first line; one writer per run in practice (the solve's manager rank).  The same torn-line rules as history hold for both: a reader tolerates a torn last line in either file.

### The run's file

Line 1 is the **header**, which says what the file is, so a wandering file says what run and ask it answers:

`{"kind":"header", "schema":"b2rec/2", "run":<run id>, "ask":{...}, "producer":{...}, "variables":[...], "variables_user":[...], "tracked_target":<digest>, "lines":{...}}`

- `lines` says in words what every kind of line in the file, and every field of each, means, and what a row of the paths file holds: an object with a member for each kind, `{"is": <sentence>, "fields": {<field>: <sentence>, ...}}`, and `numbers`, how numbers are written.  A file copied anywhere explains itself.
- `variables` are the names of the solver's coordinates, in order (a homogenized point has more coordinates than the user's variables); `variables_user` are the user's, in the order of a point in the user's coordinates.
- `tracked_target`, for a solve that is not of a family's parameter homotopy, is the digest of the system the endpoints are judged against, whose variable structure takes an endpoint to the user's coordinates.  A solve of a parameter homotopy has a member for each target, which its homotopies say, and no `tracked_target`; its endpoints are taken to the user's coordinates with the variables of the family as its homotopy prepared it, which every member shares.

Then, in one write with the header and before the first path runs, come the lines that say what each path runs with (`records/what_each_path_runs_with.hpp`), so that any path can be tracked again from the record alone.  A solve of a family's parameter homotopy writes all four kinds, in this order; any other solve writes only the path table.

- **`gamma`**: gamma as stated, and its value when it has one (stated, or drawn for the solve from its seed): `{"kind":"gamma", "as_stated":"random", "value":"lit 1024 6.0e-1 8.0e-1", "value_exact":["0.6","0.8"]}`.  `value` is the number's canonical text, which b2 reads back exactly; `value_exact` its real and imaginary parts as exact text (below).  For `Gamma::None()`: `{"kind":"gamma", "as_stated":"none"}`.
- **`parameter_values`**: one line for each distinct set of values some path starts or ends at, in order of their places: `{"kind":"parameter_values", "place":0, "digest":<SHA-256 of the values' canonical text>, "values":{"symbols":{"b":["0","0"], "s":["4","0"]}, "slices":[]}}`.  `symbols` gives each parameter symbol, by name, its value as `[real, imaginary]`; `slices` has an object for each slice-valued parameter, `{"name":"L"}` or `{"place":0}` when it has no name, `"rows":[...]` when it stands for some rows of a slice, `"variables":[...]`, `"is_homogeneous":bool` and `"coefficients"`, the augmented coefficient matrix as a list of rows of `[real, imaginary]` entries.  A number is exact text: an exact decimal (`"-0.375"`, `"12"`) when it has one, else a fraction (`"1/3"`), which is how Python's `fractions.Fraction` reads a string; every coefficient of a slice is a binary number and so has an exact decimal.  b2 reads the values back from this line (`ParameterValues::FromJson`) with the same digest.  A start gives every parameter a value; a target set holds every parameter's value at the target, what the target named and the start's value for what it did not.
- **`homotopy`**: one line for each distinct pair of start values and target values some path has, in order of their places: `{"kind":"homotopy", "place":0, "start_values":0, "target_values":1, "adaptive_precision_bounds":{...}}`, the sets by their places above, with the adaptive-precision bounds worked out for that homotopy (at adaptive precision only).
- **`path_table`**: for each path, its start point (its place among the run's distinct start points, or, when they are an earlier run's solutions, its solution's index there), its homotopy (a solve of a parameter homotopy only) and its random stream key (only when keys were assigned).  `{"kind":"path_table", "num_paths":N, "start_points":<definition id>, "start_points_came_from":{...}, "columns":["start_point","homotopy"], ...}`, with `start_points` only when the run filed its points.  When every column is, for every path, either one number or the path's index, the line says so in `every_path` and is the whole table: a solve of one start and one target has `"every_path":{"start_point":"index","homotopy":0}`.  Otherwise it has `"num_pieces":M`, and M lines follow, `{"kind":"path_table_piece", "first_path":p, "rows":[[0,2],[1,2],...]}`, each of at most 4096 rows in path order, a row the entries of `columns`.  `start_points_came_from` says where the start points came from: `{"kind":"start_label"}` (the start system's point of the path's index), `{"kind":"given_ref", "given":<definition id>}` (the points the user gave, filed as that definition), `{"kind":"point_refs", "refs":[...]}` with one reference for each path, `{"kind":"point_ref", "run":<id>, "index":i}` (an earlier run's endpoint) or `{"kind":"given_ref", "given":<id>, "index":i}`, or `{"kind":"solutions_of_a_run", "run":<id>}` (below).

**Where a run's start points are.**  When every start point of a solve is a solution of one earlier run, and that run's answers are in the directory, the run files no points: its path table says `{"kind":"solutions_of_a_run", "run":<id>}`, and its `start_point` column gives each path the index of its solution there, a solution's `index` in that run's answers (the index a start set taken from a result's solutions carries, `StartSet::indices`).  Each point given must be, digit for digit, the point the answers hold; the doubles of a run in double precision given as multiprecision numbers carry `"digits":d`, the precision they were given at, each made from its double at that default precision.  Whether the earlier run's file is there is one lookup by the one name it can have (ADR-0091).  The ask's `start` slot is the same either way.  Tracking such a run again reads its start points from the earlier run's answers, and refuses, naming the run, when that file is gone.

A run's file that lacks any of these lines is not a run this format writes.  These lines are the ask.  Then come **the answers**, written when every path has finished and the checks have run.  The kinds of line are an open vocabulary; a zero-dimensional solve writes these:

- **`midpath`**: the run's crossing check at the endgame boundary:
  `{"kind":"midpath", "run":<run id>, "passed":bool, "num_crossings_detected":n, "num_resolve_attempts":n, "crossed_path_indices":[i,...], "crossing_detected":[i,...], "num_times_tracked_again":[[i,n],...], "crossing_unresolved":[i,...]}`.
  Written once per recording solve whose check ran, pass or fail, so that silence means the check did not happen (a solve cut short skips it) rather than a clean result.  `crossed_path_indices` is what the FIRST check flagged, before any re-tracking.  `crossing_detected` lists every path some check found at the same point as another, `num_times_tracked_again` how often each path that was tracked again was, and `crossing_unresolved` the paths the last check still found: such a path still reads `"status":"success"`, because it tracked without incident, and what the solver cannot vouch for is that it ended on the branch it set out along.  A solve that recalls every path of a run with a midpath line reads the check's outcome from it, and compares no pair of paths.
- **`answers`**: the header of the answers, after the midpath line:
  `{"kind":"answers", "run":<run id>, "thresholds":{"final_tolerance", "same_point_tolerance_multiplier", "condition_number_threshold", "endpoint_finite_threshold", "real_threshold"}, "num_paths":N, "num_path_rows":R, "paths_by_ending":{"solution":a, "nonsolution":b, "infinite":c, "failed":d}, "num_solutions":S, "is_complete":bool, "num_targets":T}`.
  `thresholds` are what the verdicts used: the tolerance the endpoints were computed to and the postprocessing settings, as exact text.  `paths_by_ending` counts the paths by how they ended, as `HowPathEnded` decides.  `is_complete` is `algorithm::IsComplete`: no path failed, none was left untracked, and no crossing was left unresolved.  `num_path_rows` is how many rows the paths file had when the answers were written: rows appended later are not answered by them.
- **`target`**: one line for each target, `T` of them right after the `answers` line, the targets in order of their first path:
  `{"kind":"target", "place":t, "parameter_values":p, "solutions":[...], "paths_with_no_solution":{"infinite":[...], "failed":[...], "nonsolution":[[...],...]}}`.
  `parameter_values` is the place of the target's values among the run's `parameter_values` lines, which stand once, higher in the file; a solve of a system with no parameters has one target and no `parameter_values`.  Each solution is `{"index":k, "point":[[re,im,digits],...], "multiplicity":m, "is_real":bool, "is_singular":bool, "condition_number_user_coords":<exact text>, "accuracy_estimate_user_coords":<exact text>, "paths":[...], "representative":i}`: `index` is its place among the run's solutions (in path order of their representatives, across all targets), which a later run names it by; `point` is in the user's coordinates (the header's `variables_user`), the endpoint of the representative path; `paths` are the paths that ended there, in path order, and `representative` the one whose endpoint is the point.  A path that gave no solution is listed by how it ended; the paths at one nonsolution are a group, its first path its representative.  Only endings that have paths are present.
  Numbers are exact, as in the paths file: a double as `%.17g` text (`nan`, `inf`, `-inf`), a multiprecision number at its full digits, a complex number as `[real, imaginary, digits]`.

A run's file with no answers is a run that did not finish.  When paths are tracked again after answers were written (another recall policy, a path whose budget was raised), new answers are appended and the last ones count; answers that a kill left without all their target lines count as none.  A solve that recalls every path of a run whose last answers answer every row and were found with its thresholds takes the grouping into solutions from them, every path's `SolutionMetaData` and the result's representatives, and compares no pair of endpoints; what each endpoint says about itself is computed again from its row, since that is cheap.  Otherwise the endpoints are grouped, and the answers written.  Since the thresholds are part of the ask's settings, a solve with other thresholds is another run.

### The paths file

Line 1 names the fields of a row:

`{"kind":"fields", "schema":"b2rec/2", "run":<run id>, "rows":"path"|"refine", "fields":["path_index", "status", ...]}`

Every other line is one **row**: a JSON array of the values alone, in the order the first line names them.  A row is appended as its path finishes, so a partially computed run reads honestly: what is here is done.  A path tracked again appends a new row, and the last row for an index is the one that counts.  A path that was never begun (a solve stopped before reaching it) and a path the solve was told not to track have no row.

**A path's row** (`"rows":"path"`) holds what the path computed by itself, stage by stage, and nothing that needs the other paths or is cheap to work out from the row:

- `path_index`: the path's index, the position of its start point.
- `status`: the coarse verdict, from the endgame's success code: `success`, `diverged` (the path went to infinity: a clean `GoingToInfinity` verdict or a deliberate security truncation near infinity, `SecurityMaxNormReached`, an ANSWER and not a failure) or `failed` (the tracker gave up).
- `boundary_point`: the point at the endgame boundary, in the solver's coordinates.
- `endpoint`: the endpoint in the solver's coordinates (labels: the header's `variables`), empty when the path has none.
- `time_seconds`, `error_message`: the path's wall-clock time, and the text of the arithmetic error that ended it (`NumericalError`), empty otherwise.
- `pre_endgame.<field>`: every field of the track to the endgame boundary (`TrackMetaData`): `success_code` (its fixed name) and `success_code_number`, `num_successful_steps`, `num_failed_steps`, `precision_changed`, `time_of_first_prec_increase`, `max_precision_used`, `final_precision` (the precision at the boundary), `last_used_stepsize` (the step size at the boundary), `latest_time_used`, `latest_path_point` (where a track that did not succeed stopped, empty otherwise), `time_seconds`, `wall_clock_limit_seconds` (the per-path budget it ran under, 0 for none, which a later run compares its own patience against before reusing an abandonment).
- `endgame.<field>`: every field of the endgame (`EndgameMetaData`): `success_code` and `success_code_number`, `condition_number_internal_coords`, `condition_number_user_coords`, `singular_values_user_coords`, `singular_values_internal_coords`, `newton_residual`, `function_residual`, `accuracy_estimate_internal_coords`, `accuracy_estimate_user_coords`, `cycle_number` (`null` when the endgame estimated none), `precision_digits`, `accuracy_digits`, `samples` and `sample_times` (the endgame's last samples of the approach, oldest first, for every path that reached the endgame), `latest_time_used`, `latest_path_point`, `num_successful_steps`, `num_failed_steps`, `precision_changed`, `time_of_first_prec_increase`, `max_precision_used`, `time_seconds`.

The stage's fields are those of the path's metadata as `b2meta/2` writes it (`records/path_metadata_json.hpp`), by one encoder.  Not in the row: what the midpath check found and the grouping into solutions (they are in the answers), and what the endpoint says about itself and the endpoint in the user's coordinates, which a reader works out from the row as a solve does (`bertini.recorded_endpoints(run, status=None)` takes each endpoint to the user's coordinates with the system the header names).  A path read back from its row equals the path that was computed in every field, its times in seconds included.

Every value is exact: a double as `%.17g` decimal text (which reads back to the same double; a negative zero is `-0`), a NaN, which is what a value that was not computed holds, as `"nan"` whatever its sign and payload, read back as the one quiet NaN of the platform, an infinity as `"inf"` or `"-inf"`, a multiprecision number as full-precision decimal text, a complex number as `[real, imaginary, digits]`, a real number that carries its precision as `[value, digits]`, a point as a list of complex numbers, and a success code by its fixed name beside its number.

**A refinement's row** (`"rows":"refine"`), the only row of a run whose `op` is `refine`: `path_index` (0), `status`, `success_code` and `success_code_number`, `endpoint`, `endpoint_user`, `step_norms` (the size of every step, in order; its decay is the order of convergence), `accuracy_estimate_user_coords`, `precision_digits`, `function_residual`.  A refined point is cited like any other, as `{run, 0}`.  The run's ask is `{"op":"refine", "method":"newton"|"gauss_newton", "computed_by":..., "system":<digest>, "start":<digest of the start point>, "time":..., "tolerance":..., "max_iterations":...}`, with no seed, because nothing is drawn.  `method` is `newton` for a square system and `gauss_newton` (least-squares steps) for one with more functions than variables.

**Write ordering**: a run's two files, each with its first line, are made BEFORE the history run header that refers to them, and each row is written before anything refers to that path, so a reference in this format never dangles; at worst an orphaned file awaits a reference that never came.

### Provenance

Walk a point's ancestry by following the start points back, as the runs' path tables say them, until a `start_label` or a `given`; a start point that is an earlier run's solution leads to that solution's representative path, which the earlier run's answers name.  Ids are content-derived, so records from different directories and sessions merge by file concatenation; matching points ACROSS lineages is never automatic (float results are not bit-reproducible), and an adopted match is its own recorded assertion, not a `point_ref`.

## Examples

Two small solves in double precision, their files as written, with the header's `lines` and `producer`, long digests, the value of a drawn gamma and all but the start of a row cut to `...`.

**A solve of a system with no parameters**: `bertini.solve` of x² + y² − 1, x − y.  The run's file:

```
{"kind":"header","schema":"b2rec/2","run":"73fe1ec74fba3da7","ask":{"op":"zerodim","tracker":"double","endgame":"powerseries","target":"63d3...","homotopy":"58cf...","config":"1290...","computed_by":"5.0.0.dev1/23","seed":42},"producer":...,"variables":["HOM_VAR_0","x","y"],"variables_user":["x","y"],"tracked_target":"8ff1...","lines":...}
{"kind":"path_table","num_paths":2,"start_points":"2200...","start_points_came_from":{"kind":"start_label"},"columns":["start_point"],"every_path":{"start_point":"index"}}
{"kind":"midpath","run":"73fe1ec74fba3da7","passed":true,"num_crossings_detected":0,"num_resolve_attempts":0,"crossed_path_indices":[],"crossing_detected":[],"num_times_tracked_again":[],"crossing_unresolved":[]}
{"kind":"answers","run":"73fe1ec74fba3da7","thresholds":{"final_tolerance":"9.9999999999999994e-12","same_point_tolerance_multiplier":"10","condition_number_threshold":"100000000","endpoint_finite_threshold":"100000","real_threshold":"1e-08"},"num_paths":2,"num_path_rows":2,"paths_by_ending":{"solution":2,"nonsolution":0,"infinite":0,"failed":0},"num_solutions":2,"is_complete":true,"num_targets":1}
{"kind":"target","place":0,"solutions":[{"index":0,"point":[["0.70710678118656445","9.4148673913591124e-14",16],["0.70710678118659509","-5.3793189897226435e-14",16]],"multiplicity":1,"is_real":true,"is_singular":false,"condition_number_user_coords":"1.4142135623731595","accuracy_estimate_user_coords":"6.4102059645165824e-12","paths":[0],"representative":0},{"index":1,"point":[["-0.7071067811865448","2.2158325479318243e-15",16],["-0.70710678118654846","4.8850718709918537e-15",16]],"multiplicity":1,"is_real":true,"is_singular":false,"condition_number_user_coords":"1.4142135623730931","accuracy_estimate_user_coords":"2.9126664451453507e-13","paths":[1],"representative":1}],"paths_with_no_solution":{}}
```

Its paths file, the line of fields and the start of a row:

```
{"kind":"fields","schema":"b2rec/2","run":"73fe1ec74fba3da7","rows":"path","fields":["path_index","status","boundary_point","endpoint","time_seconds","error_message","pre_endgame.success_code","pre_endgame.success_code_number","pre_endgame.num_successful_steps",...]}
[1,"success",[["1.0246300614826571","1.4974234345765471",16],["-0.86314478492518143","-0.98229354911818501",16],["-0.65625589774586712","-1.1908984355428289",16]],[["0.63922117649770915","1.6836224447404655",16],...],"0.001394071","","Success",0,9,...]
```

**A solve of a family's parameter homotopy with a target for each path**: x² − s, y − x − b from its two solutions at s = 4, b = 0 to s = 9 and to s = 16, four paths.  The run's file:

```
{"kind":"header","schema":"b2rec/2","run":"82f653b7aff0a90d","ask":{"op":"zerodim","tracker":"double","endgame":"powerseries","parameter_homotopy":"fdc2...","gamma":"random","values_of_each_path":"c00b...","config":"1290...","computed_by":"5.0.0.dev1/23","gamma_value":"lit 1000 3.2769...e-01 9.4478...e-01","start":"bf02...","seed":3813208448},"producer":...,"variables":["HOM_VAR_0","x","y"],"variables_user":["x","y"],"lines":...}
{"kind":"gamma","as_stated":"random","value":"lit 1000 3.2769...e-01 9.4478...e-01","value_exact":["0.3276...","0.9447..."]}
{"kind":"parameter_values","place":0,"digest":"735a...","values":{"symbols":{"b":["0","0"],"s":["4","0"]},"slices":[]}}
{"kind":"parameter_values","place":1,"digest":"7639...","values":{"symbols":{"b":["0","0"],"s":["9","0"]},"slices":[]}}
{"kind":"parameter_values","place":2,"digest":"8aa2...","values":{"symbols":{"b":["0","0"],"s":["16","0"]},"slices":[]}}
{"kind":"homotopy","place":0,"start_values":0,"target_values":1}
{"kind":"homotopy","place":1,"start_values":0,"target_values":2}
{"kind":"path_table","num_paths":4,"start_points":"d959...","start_points_came_from":{"kind":"given_ref","given":"d959..."},"columns":["start_point","homotopy"],"num_pieces":1}
{"kind":"path_table_piece","first_path":0,"rows":[[0,0],[1,0],[0,1],[1,1]]}
{"kind":"midpath","run":"82f653b7aff0a90d","passed":true,"num_crossings_detected":0,"num_resolve_attempts":0,"crossed_path_indices":[],"crossing_detected":[],"num_times_tracked_again":[],"crossing_unresolved":[]}
{"kind":"answers","run":"82f653b7aff0a90d","thresholds":{"final_tolerance":"9.9999999999999994e-12","same_point_tolerance_multiplier":"10","condition_number_threshold":"100000000","endpoint_finite_threshold":"100000","real_threshold":"1e-08"},"num_paths":4,"num_path_rows":4,"paths_by_ending":{"solution":4,"nonsolution":0,"infinite":0,"failed":0},"num_solutions":4,"is_complete":true,"num_targets":2}
{"kind":"target","place":0,"parameter_values":1,"solutions":[{"index":0,"point":[["2.9999999999999867","-3.6266194673722355e-14",16],["2.9999999999999867","-3.6266194673722355e-14",16]],"multiplicity":1,"is_real":true,"is_singular":false,"condition_number_user_coords":"6.1712927295532989","accuracy_estimate_user_coords":"2.4902134574887328e-12","paths":[0],"representative":0},{"index":1,"point":[["-2.9999999999999871","4.0732777615476623e-14",16],["-2.9999999999999871","4.0732777615476623e-14",16]],"multiplicity":1,"is_real":true,"is_singular":false,"condition_number_user_coords":"6.1712927295533007","accuracy_estimate_user_coords":"2.483496004517093e-12","paths":[1],"representative":1}],"paths_with_no_solution":{}}
{"kind":"target","place":1,"parameter_values":2,"solutions":[{"index":2,"point":[["4.0000000000000169","-4.2497689402101072e-14",16],["4.0000000000000169","-4.2497689402101072e-14",16]],"multiplicity":1,"is_real":true,"is_singular":false,"condition_number_user_coords":"8.1269526483955623","accuracy_estimate_user_coords":"2.8765716178694986e-12","paths":[2],"representative":2},{"index":3,"point":[["-4.0000000000000213","4.0954300643880104e-14",16],["-4.0000000000000213","4.0954300643880104e-14",16]],"multiplicity":1,"is_real":true,"is_singular":false,"condition_number_user_coords":"8.1269526483955712","accuracy_estimate_user_coords":"2.8786243244509288e-12","paths":[3],"representative":3}],"paths_with_no_solution":{}}
```

The two start points are filed once, and the path table sends paths 0 and 2 from the first and paths 1 and 3 from the second.  Its paths file has the same fields as the first solve's, and a row for each of the four paths.  A later solve from this run's solutions would file no points: its path table would say `{"kind":"solutions_of_a_run","run":"82f653b7aff0a90d"}`, and each path's solution index.

## Versioning

`b2rec/2` names this format.  Any change to record shapes or file conventions bumps the version, and a directory of another version is refused.  `b2rec/1` kept a run in one file, `results/<2 hex>/<run id>.jsonl`, with a flat record for each path, and is read by bertini2 3.x and 4.x.  The companion identity encodings carry their own versions: `b2sysenc/<n>` (system canonical encoding, ADR-0042), `b2cfgenc/<n>` (config encoding, ADR-0043), `b2rand/<n>` (seed-rooted draw derivation, ADR-0044), `b2meta/<n>` (a path's metadata as JSON).
