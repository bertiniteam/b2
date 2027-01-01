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

As this document stands, a record holds the ask and the paths; the answers are still to be written into it.

## Layout

```
<records directory>/
  README.txt      what this is + this spec's essentials, self-contained; its first line names the format
  INDEX.txt       one line per run: when, what, how many paths done (only on request)
  history/        WHAT WAS ASKED, WHEN: run headers, declared results,
                  annotations -- JSONL, one file per writing session, date-named;
                  every line small, referring into the other stores by id
  runs/           WHAT WAS COMPUTED: two append-only JSONL files per run,
                  runs/<2 hex of run id>/<run id>.jsonl        the run's file
                  runs/<2 hex of run id>/<run id>.paths.jsonl  the paths file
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
  - **`start_points/`** hold the points a run's paths start from, in path-index order and in the solver's own coordinates: `{"number_type": "double"|"multiple", "points": [[[re,im,digits],...],...]}`.  Every run files them, whether the start system made them or the user gave them; the id is the SHA-256 of the bytes, so runs from the same points share one file.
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

  For a solve that is not of a parameter homotopy, BOTH the target system and the homotopy actually tracked are archived in `definitions/systems/` under their digests: the homotopy's exact coefficients (gamma, start-system constants, blend structure) are what the paths followed, and for user-built homotopies the archived encoding is the only complete record of them; its run line has `target_digest` (the id of the solved system's definition) and `tracked_target`, the digest of the target as the solver used it (squared, homogenized, patched), which judges the endpoints.  A solve of a parameter homotopy files no system: its run line has `family_digest`, the family's `ParameterizedSystemDigest()`, in place of `target_digest`, and the run's file says its values.  The `seed` is the run's own seed: every solve derives one from the master seed and what it is asked, and from nothing else (ADR-0130), so the recorded value reproduces the run standalone, and the same ask under the same master seed is the same run.  `start_points` is the id of the `start_points/` definition the paths start from.  With the run's file, the ask's definitions and its `seed` these are everything needed to track any path again (`bertini.records.retrack`), and all of it is on disk before the first path is tracked.
  A solve that gave some of its paths settings of their own has one more slot in its ask, `settings_per_path`: the digest of those settings' canonical text, which is stored in `definitions/configs/` under that digest as `{"schema", "digest", "settings_per_path": [{"paths": [...], "configs": {Name: {field: value}}}]}`.  A solve that gave none has no such slot.
- **`recall`**: a re-ask answered from the store (the narrative stays complete: a recalled ask WAS asked):
  `{"kind":"recall", "run":<run id>, "when":..., "num_recalled":k, "num_computed":m, "producer":{...}}`.
  A path is computed once: its row is written at computation and never again, and "recalled" is a property of a session's relationship to the store, so it is narrated here and not marked on paths.  A fresh solve narrates through its run header alone; every later identical ask appends one recall line (a partial resume reads `num_recalled: 9, num_computed: 15`).  `producer` says which build asked.
- **`result`**: a declared deliverable:
  `{"kind":"result", "name":<string>, "description":<string>, "when":..., "points":[{"run":..,"index":..},...], "value":<any JSON, optional>}`.
  A point saved from a solve that was not recorded has no run to refer to and carries its coordinates instead: `{"status":.., "endpoint_user":[[re,im,digits],...]}`.  Re-declaring a name replaces it (newest wins).  `history/` is everything; only declared results are "what I cared about".
- **`annotation`**: metadata attached to a point: `{"kind":"annotation", "point":{"run":..,"index":..}, "key":<string>, "value":<JSON>}`.
- **`given`**: externally supplied data entering the provenance graph: `{"kind":"given", "source":<definition id>, ...}`.  Start points (`role: start_points`) are filed as exact text, `[real, imaginary, digits]` per coordinate.  Provenance ends at the boundary of what was computed here.

## Runs (`runs/`)

A run's record is two append-only JSONL files in `runs/<2 hex of run id>/`, sharded like `definitions/` so no directory grows unbounded: **the run's file**, `<run id>.jsonl`, and **the paths file**, `<run id>.paths.jsonl`.  Each is made with exclusive create, so of concurrent writers exactly one writes its first line; one writer per run in practice (the solve's manager rank).  The same torn-line rules as history hold for both: a reader tolerates a torn last line in either file.

### The run's file

Line 1 is the **header**, which says what the file is, so a wandering file says what run and ask it answers:

`{"kind":"header", "schema":"b2rec/2", "run":<run id>, "ask":{...}, "producer":{...}, "variables":[...], "variables_user":[...], "tracked_target":<digest>}`

- `variables` are the names of the solver's coordinates, in order (a homogenized point has more coordinates than the user's variables); `variables_user` are the user's, in the order of a point in the user's coordinates.
- `tracked_target`, for a solve that is not of a family's parameter homotopy, is the digest of the system the endpoints are judged against, whose variable structure takes an endpoint to the user's coordinates.  A solve of a parameter homotopy has a member for each target, which its homotopies say, and no `tracked_target`; its endpoints are taken to the user's coordinates with the variables of the family as its homotopy prepared it, which every member shares.

Then, in one write with the header and before the first path runs, come the lines that say what each path runs with (`records/what_each_path_runs_with.hpp`), so that any path can be tracked again from the record alone.  A solve of a family's parameter homotopy writes all four kinds, in this order; any other solve writes only the path table.

- **`gamma`**: gamma as stated, and its value when it has one (stated, or drawn for the solve from its seed): `{"kind":"gamma", "as_stated":"random", "value":"lit 1024 6.0e-1 8.0e-1", "value_exact":["0.6","0.8"]}`.  `value` is the number's canonical text, which b2 reads back exactly; `value_exact` its real and imaginary parts as exact text (below).  For `Gamma::None()`: `{"kind":"gamma", "as_stated":"none"}`.
- **`parameter_values`**: one line for each distinct set of values some path starts or ends at, in order of their places: `{"kind":"parameter_values", "place":0, "digest":<SHA-256 of the values' canonical text>, "values":{"symbols":{"b":["0","0"], "s":["4","0"]}, "slices":[]}}`.  `symbols` gives each parameter symbol, by name, its value as `[real, imaginary]`; `slices` has an object for each slice-valued parameter, `{"name":"L"}` or `{"place":0}` when it has no name, `"rows":[...]` when it stands for some rows of a slice, `"variables":[...]`, `"is_homogeneous":bool` and `"coefficients"`, the augmented coefficient matrix as a list of rows of `[real, imaginary]` entries.  A number is exact text: an exact decimal (`"-0.375"`, `"12"`) when it has one, else a fraction (`"1/3"`), which is how Python's `fractions.Fraction` reads a string; every coefficient of a slice is a binary number and so has an exact decimal.  b2 reads the values back from this line (`ParameterValues::FromJson`) with the same digest.  A start gives every parameter a value; a target set holds every parameter's value at the target, what the target named and the start's value for what it did not.
- **`homotopy`**: one line for each distinct pair of start values and target values some path has, in order of their places: `{"kind":"homotopy", "place":0, "start_values":0, "target_values":1, "adaptive_precision_bounds":{...}}`, the sets by their places above, with the adaptive-precision bounds worked out for that homotopy (at adaptive precision only).
- **`path_table`**: for each path, its start point (its place among the run's start points), its homotopy (a solve of a parameter homotopy only) and its random stream key (only when keys were assigned).  `{"kind":"path_table", "num_paths":N, "start_points":<definition id>, "start_points_came_from":{...}, "columns":["start_point","homotopy"], ...}`.  When every column is, for every path, either one number or the path's index, the line says so in `every_path` and is the whole table: a solve of one start and one target has `"every_path":{"start_point":"index","homotopy":0}`.  Otherwise it has `"num_pieces":M`, and M lines follow, `{"kind":"path_table_piece", "first_path":p, "rows":[[0,2],[1,2],...]}`, each of at most 4096 rows in path order, a row the entries of `columns`.  `start_points_came_from` says where the start points came from: `{"kind":"start_label"}` (the start system's point of the path's index), `{"kind":"given_ref", "given":<definition id>}` (the points the user gave, the path's index among them), or `{"kind":"point_refs", "refs":[...]}` with one reference for each path, `{"kind":"point_ref", "run":<id>, "index":i}` (an earlier run's endpoint) or `{"kind":"given_ref", "given":<id>, "index":i}`.

A run's file that lacks any of these lines is not a run this format writes.  Then come the outcomes of the run's checks.  The kinds of line are an open vocabulary; a zero-dimensional solve writes one:

- **`midpath`**: the run's crossing check at the endgame boundary:
  `{"kind":"midpath", "run":<run id>, "passed":bool, "num_crossings_detected":n, "num_resolve_attempts":n, "crossed_path_indices":[i,...], "crossing_detected":[i,...], "num_times_tracked_again":[[i,n],...], "crossing_unresolved":[i,...]}`.
  Written once per recording solve whose check ran, pass or fail, so that silence means the check did not happen (a solve cut short skips it) rather than a clean result.  `crossed_path_indices` is what the FIRST check flagged, before any re-tracking.  `crossing_detected` lists every path some check found at the same point as another, `num_times_tracked_again` how often each path that was tracked again was, and `crossing_unresolved` the paths the last check still found: such a path still reads `"status":"success"`, because it tracked without incident, and what the solver cannot vouch for is that it ended on the branch it set out along.  A solve that recalls every path of a run with a midpath line reads the check's outcome from it, and compares no pair of paths.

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

The stage's fields are those of the path's metadata as `b2meta/2` writes it (`records/path_metadata_json.hpp`), by one encoder.  Not in the row: what the midpath check found (it is in the run's file), and what the endpoint says about itself, the grouping into solutions and the endpoint in the user's coordinates, which a reader works out from the row as a solve does (`bertini.recorded_endpoints` takes an endpoint to the user's coordinates with the system the header names).  A path read back from its row equals the path that was computed in every field, its times in seconds included.

Every value is exact: a double as `%.17g` decimal text (which reads back to the same double; a negative zero is `-0`), a NaN, which is what a value that was not computed holds, as `"nan"` whatever its sign and payload, read back as the one quiet NaN of the platform, an infinity as `"inf"` or `"-inf"`, a multiprecision number as full-precision decimal text, a complex number as `[real, imaginary, digits]`, a real number that carries its precision as `[value, digits]`, a point as a list of complex numbers, and a success code by its fixed name beside its number.

**A refinement's row** (`"rows":"refine"`), the only row of a run whose `op` is `refine`: `path_index` (0), `status`, `success_code` and `success_code_number`, `endpoint`, `endpoint_user`, `step_norms` (the size of every step, in order; its decay is the order of convergence), `accuracy_estimate_user_coords`, `precision_digits`, `function_residual`.  A refined point is cited like any other, as `{run, 0}`.  The run's ask is `{"op":"refine", "method":"newton"|"gauss_newton", "computed_by":..., "system":<digest>, "start":<digest of the start point>, "time":..., "tolerance":..., "max_iterations":...}`, with no seed, because nothing is drawn.  `method` is `newton` for a square system and `gauss_newton` (least-squares steps) for one with more functions than variables.

**Write ordering**: a run's two files, each with its first line, are made BEFORE the history run header that refers to them, and each row is written before anything refers to that path, so a reference in this format never dangles; at worst an orphaned file awaits a reference that never came.

### Provenance

Walk a point's ancestry by following the start points back, as the runs' path tables say them, until a `start_label` or a `given`.  Ids are content-derived, so records from different directories and sessions merge by file concatenation; matching points ACROSS lineages is never automatic (float results are not bit-reproducible), and an adopted match is its own recorded assertion, not a `point_ref`.

## Versioning

`b2rec/2` names this format.  Any change to record shapes or file conventions bumps the version, and a directory of another version is refused.  `b2rec/1` kept a run in one file, `results/<2 hex>/<run id>.jsonl`, with a flat record for each path, and is read by bertini2 3.x and 4.x.  The companion identity encodings carry their own versions: `b2sysenc/<n>` (system canonical encoding, ADR-0042), `b2cfgenc/<n>` (config encoding, ADR-0043), `b2rand/<n>` (seed-rooted draw derivation, ADR-0044), `b2meta/<n>` (a path's metadata as JSON).
