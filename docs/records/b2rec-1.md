# The structured records directory: record format `b2rec/1`

*The 30-year contract for bertini2's durable records (the structured-records-directory
arc; ADR-0045).  This document plus a directory is a complete, interpretable artifact —
no software required.  A copy of the essentials travels inside every directory as its
`README.txt`.*

## Layout

```
<records directory>/
  README.txt      what this is + this spec's essentials, self-contained
  INDEX.txt       one line per run: when, what, how many paths done (only on request)
  history/        WHAT WAS ASKED, WHEN: run headers, declared results,
                  annotations -- JSONL, one file per writing session, date-named;
                  every line small, referring into the other stores by id
  results/        WHAT WAS COMPUTED: one append-only JSONL file per run,
                  results/<2 hex of run id>/<run id>.jsonl -- a self-description
                  header line, then one line per completed path (endpoint AND
                  its per-path metadata together)
  definitions/    WHAT THINGS ARE: content-addressed inputs, grouped by kind:
                  definitions/<kind>/<2 hex>/<kind>-<full digest>.<ext>
```

`history/`, `results/`, and `definitions/` are the **source of truth** -- three stores,
separated by concern; `README.txt` and `INDEX.txt` are derived, rebuildable views.
`INDEX.txt` is written only when somebody asks for it (`bertini.records.refresh_index()`, or
`RecordsDirectory::RefreshIndex()`), never by a solve, and may be absent or out of date; its
first line says when it was written.  The directory is fully self-contained: deleting it can never break anything anywhere; the
sole consequence is forgetting (worst case: recomputing).

## Definitions (`definitions/`)

One file per definition, filed as
`definitions/<kind>/<first 2 hex of digest>/<kind singular>[-<role>]-<full 64-hex digest>.<ext>`,
e.g. `definitions/systems/03/system-03958a...7f.json` or
`definitions/givens/34/given-cli_input-3468cd...9b.txt`.  The id always sits between
the LAST `-` and the extension; the optional role label (givens carry `cli_input` or
`start_points`) is presentation, never identity.

- The **kind** folder is for the browsing human; bertini writes `systems/`, `configs/`,
  `start_points/` and `givens/`, and the vocabulary is open (any lowercase name).  The kind is
  **presentation, not identity**: records reference bare ids, and an id resolves to the
  unique file whose name carries it, whatever kind it lives under.
- The **filename carries the full digest** -- recovering a definition's id never
  requires string concatenation -- plus the kind and an honest extension (`.json` for
  JSON, `.txt` for text), so a file copied out of the store stays identified.
- The **two-hex shard** folder exists purely so no directory grows unbounded (a
  hundred-thousand-target sweep must not melt `systems/`).
- Every definition is **self-verifying**, per kind:
  - **`systems/`** are JSON documents `{"schema", "digest", "system", "encoding"}`
    -- one `json.load` away.  The `system` value is the structured parts view:
    fields for `variable_groups`, `hom_variable_groups`, `homogenizing_variables`,
    `path_variable`, `parameters` (each parameter's name with its value as `[real, imaginary]`
    decimal strings, or `null` for one that has no value), `named_subexpressions`, `functions` (expression strings, cut off with
    ` ...` past 2000 characters), and `is_patched`/`num_patches`.  The `encoding` is the system's canonical form
    (`b2sysenc/<n>`): exact and complete (every block -- slices, randomization,
    blends -- patch, and gamma survives), and it is the *preimage* of
    `System::ContentDigest()`, so the definition id **equals** the system's identity
    digest and `jq -r .encoding <file> | sha256sum` reproduces it.  Classic (Bertini
    1) syntax appears nowhere in the records: it is an input/compatibility format
    for replicating results in that software (`bertini.classic.input_file` produces it
    on demand), not an output format -- and it cannot express the block structure.
  - **`configs/`** are JSON with the digest embedded; the digest contract is over the
    `b2cfgenc/<n>` canonical text the JSON is derived from.
  - **`start_points/`** hold the points a run's paths start from, in path-index order and in
    the solver's own coordinates: `{"number_type": "double"|"multiple", "points":
    [[[re,im,digits],...],...]}`.  Every run files them, whether the start system made them or
    the user gave them; the id is the SHA-256 of the bytes, so runs from the same points share
    one file.
  - **`givens/`** are stored byte-exact (fidelity: a CLI input file is *your* file);
    the id is the SHA-256 of the bytes, so plain `sha256sum` reproduces it.

Definitions are written atomically (write-temp, rename) and idempotently (equal content
= equal path, so concurrent writers race benignly; no locks exist or are needed).

## History (`history/`)

The narrative: what was asked, when.  History contains **no per-path lines** -- the
computed paths live in `results/`, referred to by the run header.  Files are named
`YYYYMMDD_HHMMSS-pid<pid>[suffix].jsonl` — **one writer per file, ever** (the name is
claimed with exclusive create).  A writing session is one process: every solve a process
records into a directory lands in the same file, however many solves there are.  Each line is one JSON object with a `kind`.  A reader
MUST tolerate a torn final line (a crash mid-append) and MUST treat a torn interior
line as corruption.  A reader MUST preserve records whose `kind` it does not recognize
(the operation vocabulary is open; in-progress algorithms mint new kinds without
coordination).

### Record kinds

Every record carries `"schema": "b2rec/1"` on its run headers; other records are
scoped by their run.

- **`run`** — one solve/continuation/operation instance:
  `{"kind":"run", "schema":"b2rec/1", "when":"YYYY-MM-DD HH:MM", "run":<run id>,
    "op":<operation name, default "solve">, "ask":{...},
    "target_digest":<the solved system's content digest -- also the id of its
                     definitions/systems/ file; dereferencing is the reader's job>,
    "producer":{"name","version","commit"}, "num_paths":N,
    "results_file":"results/<2 hex>/<run id>.jsonl", ...op-specific fields...}`
  `producer` says which software wrote the record (commit is `unknown` for builds
  outside a git checkout); it is descriptive only.  What decides recall is the ask's
  `computed_by`, `<library version>/<behavior number>`: a build recalls only answers it would
  have computed itself.
  The `ask` is what was requested (target digest + homotopy digest + config digest(s)
  + seed); the run id is a hash of the ask.  BOTH the target system and the homotopy
  actually tracked are archived in `definitions/systems/` under their digests -- the
  homotopy's exact coefficients (gamma, start-system constants, blend structure) are
  what the paths followed, and for user-built homotopies the archived encoding is the
  only complete record of them.  The `seed` is the run's own seed: every solve derives
  one from the master seed, what it is asked and how many times it was asked
  (ADR-0130), so the recorded value reproduces the run standalone -- it is never a
  session master that silently under-determines a mid-session run.  When the start
  points carried random stream keys, the ask has a `random_stream_keys` slot (their
  digest) and the run line lists the keys under the same name.  `start_points` is
  the id of the `start_points/` definition the paths start from, and `tracked_target` the
  digest of the target as the solver used it (squared, homogenized, patched), which judges the
  endpoints.  With the ask's `homotopy`, `config` and `seed` these are everything needed to
  track the run again (`bertini.records.retrack`), and all of it is on disk before the first
  path is tracked.
  A solve that gave some of its paths settings of their own has one more slot in its ask,
  `settings_per_path`: the digest of those settings' canonical text, which is stored in
  `definitions/configs/` under that digest as
  `{"schema", "digest", "settings_per_path": [{"paths": [...], "configs": {Name: {field: value}}}]}`.
  A solve that gave none has no such slot.
- **`recall`** — a re-ask answered from the store (the narrative stays complete: a
  recalled ask WAS asked):
  `{"kind":"recall", "run":<run id>, "when":..., "num_recalled":k, "num_computed":m,
    "producer":{...}}`
  A point is computed exactly ONCE, ever -- its path line in `results/` is written at
  computation and never again; "recalled" is a property of a SESSION's relationship to
  the store, so it is narrated here, not marked on points.  A fresh solve narrates via
  its run header alone; every later identical ask appends one recall line (a partial
  resume reads honestly: `num_recalled: 9, num_computed: 15` -- the kill-and-rerun
  story).  `producer` says which build asked -- on a shared filesystem, who recalled
  from where.
- **`result`** — a declared deliverable (the signal/noise line):
  `{"kind":"result", "name":<string>, "description":<string>, "when":...,
    "points":[{"run":..,"index":..},...], "value":<any JSON, optional>}`
  A point saved from a solve that was not recorded has no run to refer to and carries its
  coordinates instead: `{"status":.., "endpoint_user":[[re,im,digits],...]}`.
  Re-declaring a name replaces it (newest wins).  `history/` is everything; only
  declared results are "what I cared about".
- **`annotation`** — metadata attached to a point:
  `{"kind":"annotation", "point":{"run":..,"index":..}, "key":<string>, "value":<JSON>}`
- **`given`** — externally supplied data entering the provenance graph:
  `{"kind":"given", "source":<definition id>, ...}`.  Start points (`role: start_points`) are
  filed as exact text, `[real, imaginary, digits]` per coordinate, and their definition id is
  their identity in the ask.  Provenance bottoms out honestly
  at the boundary of what was computed here.

## Results (`results/`)

The payload store: one append-only JSONL file per run at
`results/<2 hex of run id>/<run id>.jsonl`, sharded like `definitions/` so no directory
grows unbounded.  One writer per run in practice (the solve's manager rank); a
concurrent identical ask appends identical lines, which last-wins reading tolerates.
Same torn-line rules as history.  Line 1 is the file's **self-description**:

- **`results_header`** — `{"kind":"results_header", "schema":"b2rec/1",
  "run":<run id>, "ask":{...}}` -- a wandering results file says what run and ask it
  answers, just as a wandering definition self-verifies.

Then one line per completed path, appended as paths finish (a partially-computed run
reads honestly: what is here is done):

- **`path`** — one continued path:
  `{"kind":"path", "run":<run id>, "index":i,
    "status":"success"|"diverged"|"failed",
    "endpoint":[[re,im],...] | null, "start":<provenance>, ...per-path metadata...}`
  `status` is the coarse verdict: `diverged` means the path went to infinity — a clean
  `GoingToInfinity` verdict or a deliberate security truncation near infinity
  (`SecurityMaxNormReached`) — an ANSWER, not a failure; `failed` means the tracker
  gave up.  Every tracked path is recorded, whatever its outcome, so a run can be
  audited path-by-path.  The per-path metadata travels WITH the point (the data and
  its facts are one thing): the exact codes as
  `pre_endgame_success_code`/`endgame_success_code` (integers) and
  `*_success_code_name` (fixed canonical names — the durable rendering), cycle number,
  precision, timings, the endgame's last samples of the approach (`endgame_samples`, points in
  internal coordinates, and `endgame_sample_times`, oldest first; for every path that reached
  the endgame), and the step tally (`num_successful_steps`, `num_failed_steps`,
  over the whole path).  A path that did not succeed also says where it got to:
  `latest_path_point`, the tracker's last point, beside `final_time_used`, the matching time --
  an abandoned path is recorded with its reason and its position, never silently
  missing.  A path that ran under a per-path wall-clock budget carries it as
  `wall_clock_limit_seconds`, so a later run can tell whether it is asking more patience
  of an abandoned path than the run that abandoned it (the budget is not part of the
  ask; how such a record is reused is the reader's recall policy).  A path that an arithmetic
  error ended (`NumericalError`) carries the error's text as `error_message`.  Coordinates are
  decimal strings at full computed precision
  (`[real, imaginary]` pairs, one per variable, in the target's variable order).
  `endpoint` is the INTERNAL point (labels: the run header's `variables`);
  successful/diverged paths also carry `endpoint_user`, the dehomogenized point in the
  USER's coordinates (labels: `variables_user`) -- the ones audits should read.
  `start` is `{"kind":"start_label","index":i}` (a canonical start-system
  label — provenance bottoms out), `{"kind":"point_ref","run":<id>,"index":i}` (a
  chain link into an ancestor run's endpoint), or `{"kind":"given_ref","given":<definition
  id>,"index":i}` (a point the user supplied).
  A path the endgame-boundary crossing check could not vouch for carries
  `crossing_unresolved: true`; the field is written only when true, so its absence means
  what it meant before the field existed — nothing is known against this path.  Such a
  path still reads `"status":"success"`, because it tracked without incident; what the
  solver cannot vouch for is that it ended on the branch it set out along.

- **`refine`** — one refined point, the only payload of a run whose `op` is `refine`:
  `{"kind":"refine", "run":<run id>, "index":0, "status":"success"|"failed",
    "success_code":int, "success_code_name":<string>, "endpoint":[...], "endpoint_user":[...],
    "step_norms":[<decimal string>,...], "accuracy_estimate_user_coords":<decimal string>,
    "precision_digits":n, "function_residual":<decimal string>, "start":<provenance>}`
  `step_norms` holds the size of every step, in order; its decay is the order of
  convergence.  Fields that also occur in a `path` record mean what they mean there, and a
  refined point is cited like any other, as `{run, 0}`.  The run's ask is `{"op":"refine",
  "method":"newton"|"gauss_newton", "computed_by":..., "system":<digest>, "start":<digest of the start point>, "time":...,
  "tolerance":..., "max_iterations":...}`, with no seed, because nothing is drawn.  `method`
  is `newton` for a square system and `gauss_newton` (least-squares steps) for one with more
  functions than variables.

- **`midpath`** — one run's endgame-boundary crossing check:
  `{"kind":"midpath", "run":<run id>, "passed":bool,
    "num_crossings_detected":n, "num_resolve_attempts":n,
    "crossed_path_indices":[i,...]}`
  Written once per recording solve whose check ran, pass or fail, so that silence means
  the check did not happen (a solve cut short skips it) rather than a clean result.
  `crossed_path_indices` is what the FIRST check flagged, before any re-tracking; which
  paths it finally gave up on is each path record's `crossing_unresolved`.

A verdict that arrives after the path it concerns — the crossing check is the one so far —
is appended as a **second `path` record for that index**, rather than by holding the first
one back until every verdict is in: emitting as paths finish is what makes a killed run's
store worth reading.  Readers take the LAST record per `(run, index)`, which is the same
rule that makes a crossed-path re-track supersede the track it replaced.

The payload vocabulary is open like the record vocabulary: future operations may
append other payload kinds (e.g. component-membership verdicts) to their run's file.

**Write ordering**: a run's results file (with its header) is created BEFORE the
history run header that refers to it, and each path line is written before anything
refers to that path -- a reference in this format never dangles; at worst an orphaned
payload awaits a reference that never came (harmless, ignorable).

### Provenance

Walk a point's ancestry by following path records' `start` references backward until a
`start_label` or `given`.  Ids are content-derived, so records from different
directories/sessions merge by file concatenation; matching points ACROSS lineages is
never automatic (float results are not bit-reproducible) — an adopted match is its own
recorded assertion, not a `point_ref`.

## Versioning

`b2rec/1` names this format.  Any change to record shapes or file conventions bumps
the version; readers encountering a newer version should read what they understand and
preserve the rest.  The companion identity encodings carry their own versions:
`b2sysenc/<n>` (system canonical encoding, ADR-0042), `b2cfgenc/<n>` (config encoding,
ADR-0043), `b2rand/<n>` (seed-rooted draw derivation, ADR-0044).
