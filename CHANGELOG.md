
# bertini2 Changelog

All notable changes to this project will be documented in this file.

The format is based on [CHANGELOG.md][CHANGELOG.md]
and this project adheres to [Semantic Versioning][Semantic Versioning].

<!--
_______________________________________________________________________________

## [1.0.0] - 2026-04-02

Preparation for pypi release with github workflow

### Added

- github workflow for pypi and github release

### Changed

- `publish-to-test-pypi.yml` for handling the comments

### Changed

* merged the pull request for github ci release by @hkmoon in https://github.com/hkmoon/b2/pull/1
* windows release preparation
  * `size_t` is translated into `unsigned long` in linux, mac while `unsigned long long` in windows 10: `core/include/bertini2/eigen_extensions.hpp` and `core/test/classes/start_system_test.cpp` are modified
  * use `clang` of LLVM in Windows since MSVC has different compiling way for `template`
  * use `--no-isolation` for `scikit-build` in Windows
* For linux wheel naming convention, we cannot use x86_64, x86_i386 anymore for pypi repository. https://peps.python.org/pep-0600/
  * use `auditwheel` for it

### New Contributors
* @hkmoon made their first contribution in https://github.com/hkmoon/b2/pull/1

_______________________________________________________________________________

-->

<!--
_______________________________________________________________________________
TEMPLATE

## [major.minor.patch] - yyyy-mm-dd

A message that notes the main changes in the update.

### Added

### Changed

### Deprecated

### Fixed

### Removed

### Security

### New Contributors

_______________________________________________________________________________

-->


_______________________________________________________________________________

## [5.0.0] - unreleased

A major version, because code written for 4.0 has to change and can behave differently: a solve returns its result and the solver holds none, so everything about a solve is read from what `solve` returns, through `result.solutions` and `result.paths`; a `HomotopySolver` is made from its homotopy and given its start points at each solve; a records directory written by 4.0 is refused (the format is `b2rec/2`) and the default folder is `bertini_records`; a solve's seed is derived from the master seed and what the solve is asked, so under the same seed a solve gives other numbers than 4.0 gave; recording is off until you turn it on, so a killed run resumes only if it was being recorded; `newton_refine` measures its tolerance relative to the size of the point, and so do the test for whether a solution is real and `is_distinct_up_to`; `final_tolerance` bounds the error of the solution you receive; and `bertini.sin` and the other elementary functions always build expressions, so code that used them on numbers uses numpy's.  Also, the arm64 macOS wheels move to macOS 15, and b2 needs Python 3.12 and numpy 2.5 or later.

### Added

- **`ZeroDimResult`, read with square brackets** (ADR-0115).  `result.solutions` holds the distinct finite solutions and `result.paths` every path.  Each is indexed, iterated and has a length, and has views: `result.solutions.real`, `.nonreal`, `.singular`, `.nonsingular`; `result.paths.infinite`, `.failed`, `.nonsolutions`, `.not_selected`.  A view holds the same objects, fewer of them, and each keeps its own `.index`, so an index always means one thing.  The result itself has no length, no entries and no iteration, so what is counted or walked is always said: `len(result.solutions)`, `result.paths[k]`.  The tutorial "Reading the result of a solve" goes through one result from end to end.
- A solution and the paths that ended at it name each other: `solution.paths` (more than one for a multiple root, the representative first), `solution.multiplicity`, `solution.is_real`, `solution.is_singular`, and `path.solution`.  A path has `index`, `endpoint`, `endpoint_internal_coordinates`, `metadata`, `tracks`, `was_tracked`, `observers` and `attempts`.  `result.paths.endpoints` and `result.paths.metadata` are whole columns, and `numpy.array(result.solutions)` is the solutions as an array.
- Each stage of a path has its own step counts, precision facts and time (ADR-0126): `path.metadata.pre_endgame` and `path.metadata.endgame` each have `num_successful_steps`, `num_failed_steps`, `precision_changed`, `time_of_first_prec_increase`, `max_precision_used` and `latest_time_used`, and `path.metadata` still has the path's totals under those names, with `latest_path_point`.  `path.metadata.midpath` has `crossing_detected` and `num_times_tracked_again`, beside `crossing_unresolved`.
- `path.tracks` has `pre_endgame` and `endgame`, and each has `endpoint`, `endpoint_internal_coordinates` and `metadata`.  The point at the endgame boundary is `path.tracks.pre_endgame.endpoint`, and its code, precision and step size are in `path.tracks.pre_endgame.metadata`.
- **`bertini.postprocess_endgame(result, settings=None)` finds the solutions of a result again under other thresholds, without tracking again** (ADR-0126).  It returns a new result; `settings={'post_processing': {...}}` gives a dict of fields that change the result's own thresholds, which `result.post_processing` reports.  In C++ `algorithm::PostProcessEndgame(result_zd, thresholds)` does it in place, a caller who wants to keep a result copying it first, and `algorithm::PostProcessMidpath` is one check of the tracks at the endgame boundary.  `PostProcessEndgame` has two parts, each a C++ function of its own: `algorithm::PostProcessEndpoint(path, endpoint, target, thresholds)` judges one path's endpoint finite or not and real or not, and needs no other path; `algorithm::PostProcessEndpointsIntoSolutions(result_zd, thresholds)` groups the finite endpoints into solutions and decides multiplicity and singular.
- **`result.is_complete` says whether every path of the solve was run and none failed, and no crossing of two paths was left unresolved.**  A path at infinity and a nonsolution do not count against it; a failed path, a path never started because the solve was stopped, a path the solve was told not to track and an unresolved crossing do.  In C++ it is `ZeroDimResult::IsComplete()`, and `algorithm::IsComplete(metadata, midpath)` is the one definition, which the report reads too.
- `bertini.Point`: the kind of point an endpoint and a solution are, with `point.group(g)` for the coordinates of one variable group.  `Solution` is a `Point`.
- Facts about a solve as attributes of its result: `num_paths`, `num_paths_recalled`, `num_paths_never_started`, `was_stopped_early`, `run_id`, `directory`, `report`, `midpath_check`, `target_system`, `default_point_match_tolerance`, `same_point_tolerance`.
- `result.corresponding_system`, the system every endpoint of a result is in the coordinates of: the target, for a result whose paths had one, and otherwise the family with no values, so it is there when `target_system` raises.
- `system.user_variable_ordering()` (C++ `System::UserVariableOrdering()`): the variables of the user's coordinates, in the order a point in them comes in, which is `variable_ordering()` without the homogenizing variables.  `result.corresponding_system.user_variable_ordering()` names the coordinates of every point a result hands out in the user's coordinates.
- `system.path_variable()`, the variable a homotopy is tracked in.
- `solver.partial_result`: what a solve had computed when it did not return, after an error or Ctrl-C, and `None` otherwise.  In C++, `HasPartialResult()` and `PartialResult()`.
- The completion event carries the result: `event.result()` in Python, `AlgorithmComplete::Result()` in C++.  `PathsRecalled` is a new event that says how many paths a solve recalled from the records, before it tracks any.
- C++ `PathEnding` and `HowPathEnded` say how a path ended, and `ZeroDimResult::EndedAtSolution` and `PathsEndingAtSolution` link paths and solutions.  `SolveReport` has `num_paths_not_selected`, and `num_nonsolutions` is readable from Python.
- **A system can have parameters** (ADR-0112).  A parameter is a `Variable` that the functions may mention and that is not solved for: `system.add_parameter(s)` gives it the role, as `add_path_variable(t)` gives the path variable its role, and a variable has one role in a system.  A system with parameters is a family of systems, and `family.specialize(s='3/4')` returns the member with that value: the parameters stay parameters, the copy shares the family's compiled program, and specializing may be partial or repeated.  `set_parameter_values` does the same in place, `parameter_values()` reads the values, `has_every_parameter_value()` says whether the system can be evaluated (evaluating one that cannot raises, naming the parameter), and `system.parameters.s` reaches a parameter by name as an object.  A value follows `to_symbolic`'s rules: an `int`, a `Fraction` or an exact string is held exactly at every precision, a multiprecision number is the binary number it holds, and a float is refused.  In C++: `AddParameter`, `AddParameters`, `Parameters`, `Specialize`, `SetParameterValues`, `HasEveryParameterValue`, `ParameterValue`, and the class `ParameterValues`.
- Two members of a family are two systems, and say that they are one family.  `content_digest()` includes the parameter values, so the records, recall and `is_same` tell members apart; `parameterized_system_digest()` leaves the values out and is the same for every member; `is_same_family(other)` compares it.  A member holds no reference to the family it came from.
- The straight-line program takes parameter values as inputs, in a third bank beside the variables and the path variable.  A value is not part of a program's content, so every member of a family shares one compiled program, and what depends only on constants and parameters is computed once per set of values.
- `ExactNumber` (C++, `system/exact_number.hpp`): an integer, a rational, a multiprecision literal, pi or e, held exactly, with its value at any precision and its enclosure for the interval types.  It is what a parameter's value is and what a compiled program keeps for each constant.
- Classic input: `parameter p;` with no defining line declares a parameter of the system, which is how Bertini 1 writes the parameters of a parameter homotopy.  `to_classic_input` writes a family's parameters that way, and refuses a system whose parameters have values, since classic text has no place for one.
- The parts view of a system in the records lists each parameter with its value.
- **A family has a parameter homotopy** (ADR-0114): the homotopy between two members of a family, built once and given its start and target each time it is used.  `slice_homotopy = bertini.parameter_homotopy(sliced, gamma='none')` makes it; `one_path = slice_homotopy.specialize(start={L: witness_slice}, target={L: another_slice})` is a copy with its start and target, which shares the compiled program; `one_path.system` is the `System` a tracker is given.  The start gives every parameter a value.  The target names what moves: what it does not name, and what it names with the value it has at the start, is held, and a row of a slice that is held is evaluated as itself, with no gamma.  `one_path.moving_parameters()` says which symbols and which rows move, and a start and target between which nothing moves are refused.  A parameter that no function mentions is refused when the homotopy is made.  With `gamma='random'` the gamma is a value given with the start and target, `specialize(..., gamma=g)`.  `projectivize=True` is the default and raises when it cannot be done.  In C++: `MakeParameterHomotopyProjectivized`, `MakeParameterHomotopyAsGiven`, the class `ParameterHomotopy` (`SetStartAndTarget`, `SetGamma`, `Specialize`, `AsSystem`, `MovingParameters`).  Its paths finish in either endgame: a slice that moves holds its weights, t and 1 - t, as expressions in the path variable, which the Cauchy endgame substitutes to go around its circles (ADR-0129, #694).
- **Rows of a system's slice are named by indexing it** (ADR-0114): `L[-1]`, `L[1:]`, `L[[0, 2]]`, in C++ `L.Rows({1})`.  The handle takes a `Slice` of that many linear forms, in a parameter homotopy's target and in `sliced.specialize({L[-1]: another_linear})`.
- **A homotopy solver serves many solves** (ADR-0123).  `solver = bertini.HomotopySolver(homotopy)` is built once, and each `solver.solve(start_points, ...)` is given where its paths start.  The homotopy may be a family's parameter homotopy, a `straight_line_homotopy` record, or a system you built (with `target=`).  For a parameter homotopy each solve gives the values at its target, `target_parameters={s: 9}`, and at its start when the start points are given bare, `start_parameters={s: 4}`; a result of a member of the family knows the values it was solved at.  A sweep is three lines: solve a generic member with `bertini.solve`, build the solver from `bertini.parameter_homotopy(family, gamma='none')`, and `solver.solve(generic, target_parameters={s: value})` for each value.  The homotopy is compiled once; its patch is drawn once, when it is built; a random gamma is drawn for each solve from a stream keyed by the solve's seed, so the same solve asked again draws the same gamma.  `settings={'endgame': {...}}` gives a solve configs of its own, for that solve only.  In C++: `HomotopySolver(parameter_homotopy)`, `Solve(start_set, target_values)`, `Solve(points, start_values, target_values)`, `Solve(earlier_result, target_values)`, and `RunParallel(group, ...)` for each, the manager's start and values being the solve's.
- **A solve can give each path its own start and target** (ADR-0128): `solver.solve(points, start_parameters=[{s: 4}, {s: 9}], target_parameters=[{s: 9}, {s: 16}])`.  A list has one entry for each start point, and a dict beside a list is the same for every path, so `solver.solve(generic, target_parameters=[{s: 9}, {s: 16}])` sends each solution of `generic` to its own target.  Paths with the same target values end on one member of the family and their endpoints are grouped into its solutions.  Two targets are never mixed: endpoints of paths with different targets are different solutions however close they are.  Targets are the same when their values are equal as given, exactly.  `path.parameters`, `path.start_parameters` and `solution.parameters` say what each goes with, on every result.  `result.has_one_target` and `result.has_one_start` say whether the paths agree; where they do not, `result.parameters`, `result.target_system`, `result.start_parameters`, `result.moved_parameters`, `result.start_system_digest` and `result.adaptive_precision_bounds` raise `InvalidOperation` and name what to ask.  At adaptive precision the bounds left `'auto'` are worked out once for each pair of start and target values.  Every path's values are tried before any path is tracked, and a refusal names the path.  A path of such a solve is the path of a solve of its own start and target, on any number of threads.  The solve runs on threads (`communicator=` is refused), and it is recorded and recalled as any solve is.  In C++ `Solve(start, start_values, target_values)` with `ParameterValuesPerPath`, `HasOneTarget()`, `HasOneStart()`, `Paths()[k].Parameters()`, `Paths()[k].StartParameters()`, `Solutions()[k].Parameters()`, and `HaveTheSameValues(a, b)` for two `ParameterValues`.
- **A tutorial on sweeping a family in one solve** ("Sweeping a family in one solve", under Formulating and solving).  It solves one member of the equilibria of three Kuramoto oscillators, then takes its solutions to every member of a grid of natural frequencies in one solve with a target for each path, reads the answers member by member with the values each solution carries, saves them as JSON, and draws the number of real equilibria over the plane of two frequencies from a solve of 117,600 paths.
- **A tutorial on slices as parameters** ("A slice is a parameter of its system", under Manipulating solutions): a slice added to a system, the members of a sliced family, a slice with no value yet, the family's parameter homotopy moving a whole slice and one linear form of it, and parallel slices.  Three pages gain a section: the adaptive-precision bounds in "Precision models", finding the solution a point is in "Reading the result of a solve", and a family in Bertini 1's classic format in "Parameter homotopy".
- **Some paths of a solve can run with settings of their own: `solver.solve(..., settings_per_path=[(settings, which)])`** (ADR-0127).  Each pair gives settings, in the form `settings=` takes, and the paths they are for: a list of path indices, or a function of a path's index.  `solver.solve(settings_per_path=[({'stepping': {'max_step_size': '1/100'}}, [3, 5]), ({'zero_dim': {'endgame': 'cauchy'}}, lambda i: i % 2 == 1)])` tracks paths 3 and 5 with smaller steps and finishes the odd paths with the Cauchy endgame.  A config given as a dict of fields is the solver's own, as it is for that solve, with those fields changed.  A path can be given `stepping`, `newton`, `tracker`, `tolerances`, `during_endgame`, the endgames' `endgame`, `security`, `power_series` and `cauchy`, and which endgame finishes it.  A path given settings is the same path on any number of threads and on a group of processes, and the other paths are as they would be without it.  What a solve does to its paths together, the midpath check and the grouping of endpoints into solutions, reads the solver's settings.  Two pairs may not give one path the same config, an index no path has is refused, and the step budget is checked for each path with its own stepping, all before any path starts.  They are part of what the solve is asked: the ask has a `settings_per_path` slot when some path is given settings, the settings are recorded, and `bertini.records.retrack` tracks the run again with them.  On a group of processes every rank gives the same, and the solve is refused on every rank if one differs.  In C++ `algorithm::SettingsPerPath`, a list of `SettingsForSomePaths` (path indices and optional whole configs), is the last argument of every `Solve` and `RunParallel`.
- **`during_endgame`: the tracker's settings from the endgame boundary on** (ADR-0127, #408).  A solver's stepping, Newton and tracker settings are for the whole path.  `solver.set_settings({'during_endgame': {'stepping': {'max_step_size': '1/100'}, 'newton': {'max_num_newton_iterations': 3}, 'predictor': Predictor.Euler}})` replaces each of the three when a path reaches the boundary, for the rest of that path; a member left `None` means "as before the endgame".  A member given as a dict of fields changes a copy of the solver's own config of that name.  The members are set under the config's name only: `solver.set(predictor=...)` is the tracker's predictor.  Part of the run's identity.  In C++ `algorithm::SettingsDuringEndgame`, three optionals, set with `solver.Set` like any config.
- **The endgame can be off: `endgame='none'`** (ADR-0125).  Each path is tracked from the endgame boundary to t = 0 and its point there sharpened with Newton's method, a step at a time, until a step is under `final_tolerance` in the user's coordinates, as the endgames measure convergence; after `max_num_refinements` steps the path ends as `FailedToConverge`.  Use it only when you know that every endpoint is nonsingular, as you may in a sweep between generic members of a family: that knowledge is the only thing that justifies it, and nothing checks it.  It saves the endgame's samples; at a singular endpoint nothing watches, and the path ends as the tracker ends it.  It has no cycle number, so `path.metadata.endgame.cycle_number` is `None`.  A setting like the other endgames (`zero_dim.endgame`, the constructors' `endgame=`, a solve's `settings=`), with observers of its own (`bertini.endgame.observers.amp_none` and its double and multiple kin, through `solver.observer_types`) and a class for use alone (`bertini.endgame.AMPNoEndgame`, `FixedDoubleNoEndgame`, `FixedMultipleNoEndgame`).  Python's `None` is not the endgame off and raises a `TypeError`.  Classic `endgamenum: 0`, b2's own value.  In C++ `algorithm::Endgame::None` and `endgame::NoEndgame<PrecT>`.
- **A solve whose steps cannot reach is refused when it starts** (ADR-0125).  When `max_num_steps * max_step_size` is less than the distance from the start time to the endgame boundary, or, with the endgame off, from the boundary to the target time, every path would spend its budget and fail; the solve raises a `ValueError` naming the leg and the steps it needs, before any path starts.  In C++ `tracking::IsStepBudgetInsufficient(stepping, distance)`, and the solve throws `InvalidArgument`.
- **A test that the square system of a homogenized system's witness set is written in the user's coordinates** (#614): it parses back, evaluates as the system with the slice added and never homogenized, and its Jacobian in user coordinates is square.  The fix came with the slices as parameters (ADR-0113).
- **A result says where its paths started** (ADR-0123).  `result.parameters` are the values its solutions go with; `result.start_parameters`, `result.moved_parameters` (which prints as "moving: s"), `result.gamma` (`'none'` or the number, which for a random gamma is the one drawn) and `result.start_system_digest` say what the homotopy was between.  `result.paths[k].start` names the point path `k` started at, and `generic.solutions[result.paths[k].start]` is that solution of the earlier result.  For a homotopy you built as a system, which has its start and gamma in its coefficients, those attributes raise rather than guess.  In C++: `Parameters()`, `StartParameters()`, `MovedParameters()`, `GammaUsed()`, `StartSystemDigest()`, `KnowsItsStart()`, `KnowsItsGamma()`, `Path(i).Start()`.
- **Every result has the id of its ask, recorded or not**: `result.run_id`, the first 16 hex digits of the SHA-256 of what the solve was asked.  A recorded solve's run has that id; whether it was recorded is `result.directory is not None` (C++ `WasRecorded()`).
- **An adaptive-precision bound is a number you chose or `'auto'`** (ADR-0116).  Each of `AMPConfig`'s five bounds is `'auto'` by default, worked out from the homotopy, with its values in place, when each solve starts; `solver.set(coefficient_bound=1000)` chooses one.  `result.adaptive_precision_bounds` gives the five numbers a solve used.  The coefficient bound of a homotopy is estimated at t = 1, 3/4, 1/2, 1/4 and 0, the largest kept.  A homotopy that is not polynomial must be given its two evaluation bounds.
- **Every slice of a system is a parameter of it** (ADR-0113).  `sliced = F.clone().add(witness_slice, name='L')` adds a slice, and that slice is its first value.  `L = sliced.slices.L` is a `bertini.SliceValuedParameter`: the place in the system where a slice goes.  It knows its variables and its number of linear forms, its values are slices, and `L.value` is the `Slice` it holds now.  `sliced.specialize({L: another_slice})` is the member with that slice, and two members that differ in the slice are one family.  A slice needs no name; without one it is `sliced.slices[0]`.  `system.parameters` holds the parameter symbols, and `system.slices` the slices.  Linear rows added with `add_linear` or `add_linear_forms` are equations of the problem, with coefficients that stay, and are not slices.  In C++: `System::AddSlice`, `Slices`, `SliceNamed`, `SliceValue`, `HasSliceValue`, the class `SliceValuedParameter`, and `ParameterValues::Set(slice_of_the_system, slice)`.
- **A slice can be added before it has a value** (ADR-0113): `sliced = F.clone().add_slice(dimension=2, name='L')`, in C++ `System::AddSliceOfDimension(2, "L")`.  It is a number of linear forms over the system's variables with no coefficients, as a parameter symbol may be added before it has a value; `specialize` gives it a slice, and until then the system refuses to be evaluated.  It is the family of the system built with a slice from the start.
- **`&` puts two slices, or two systems, together** (ADR-0113): `top & bottom` is the slice with the linear forms of both, and for systems the system with the functions of both (`concatenate`).  With a slice's indexing, `s[:k] & linear & s[k+1:]` replaces one linear form.
- **`Slice.translated(v)`** (C++ `Slice::Translated`): a new slice with the same directions, moved by a vector.  Parallel slices for a trace test are `s.translated(v)` and `s.translated(2*v)`.
- **A block can be given a name** (ADR-0113): `name=` on `System.add(slice)`, `add_slice`, `add_linear`, `add_linear_forms`, `add_products_of_linears` and `add_slices_as_products`, and `has_block_named`.  A block has a name only when given one.  A system refuses a name that another of its blocks or one of its variables has.  The polynomial block, which holds the functions, has none.  A printed system says a block's name, and that it is a slice, above the block's rows.
- `Slice.variables()` gives the variables a slice is over.
- `System.substitute_path_variable(w, t_of_w)` (C++ `System::SubstitutePathVariable`): the same homotopy with its path variable replaced by an expression in a new one, H(x, t(w)), in every block that holds it (#542, ADR-0098).  The Cauchy endgame tracks its circles on H(x, c + e^w), where a circle is a straight segment in w; the same substitution gives radial moves and logarithmic spirals (#600).
- A tracker reports its time on the path, and its tangent (#542, ADR-0098).  A tracker that tracks in log-polar time w = log(t - c) says so (`log_polar_center()`), and `time_on_path()` gives t = c + e^w where `current_time()` gives w; the `Initializing` event gives `start_time_on_path()` and `end_time_on_path()`.  `current_tangent()` is dx/ds at the current point, s the tracker's own variable, computed when asked; asking changes nothing the tracker computes.  `PathDataCollector` records the time on the path, the tracker's own time and the center (`tracker_times()`, `log_polar_centers()`, which say what variable the step size is in), and with `tangents=True` the tangents, for drawing a path between steps by dense output.
- The Cauchy endgame announces each arc of its circles: `CircleArcStarted`, with `ring()`, `arc()`, `num_arcs()`, `radius()` and `center()` (#542).
- **Observers on each path of a solve** (#530, #507, ADR-0095).  `solver.observe_paths(ObserverType, name='steps')` asks the solver for an observer on each path: it makes a fresh one for every path, attaches it to whatever tracker and endgame run that path, and stores it with the path, so a serial, a threaded and an MPI solve give the same observers holding the same data.  `paths=` chooses which paths, `store=False` is for an observer you do not read afterwards, and `on_path_complete=` hands you each finished path and then releases its observer, so a big solve holds only the paths in progress.  After the solve the observer of path `i` is `result.paths[i].observers.steps`.  In C++, `auto key = solver.ObservePaths<T>("steps")` and `result_zd.Paths()[i].Get(key)`.  In an MPI solve a stored observer travels back to rank 0 with its path's result; one that cannot be sent is refused before any path runs.
- A path of a result holds its observers, `result.paths[i].observers.<name>`, and `result.paths[i].attempts` holds each attempt of a path that was tracked again after a crossing.  An observer that is not there is never given as an empty one: asking for it raises `InvalidOperation`, which says whether the path was not selected, the observer was not stored, the path was not tracked (recalled from records, or never started), or the observer was released.
- `observer_types` and `event_types` on a solver, a tracker and an endgame give the observer classes and the event classes that go with that object, so nobody chooses `observers.amp_cauchy` by hand, and a misspelled or renamed class is an error on that line.  A name the tracker and the endgame both have, such as `CustomObserver`, is reached through `.tracker` or `.endgame`.
- Every event a tracker or an endgame emits has a name in Python (#361, #530).  No endgame event had one, and neither did the tracker's `Initializing`, `NewStep`, `SuccessfulPredict`, `SuccessfulCorrect`, `SingularStartPoint` or its matrix-solve and higher-precision events, so each reached a Python observer as a bare `AnyEvent` that it could not tell from any other.  An endgame event gives its endgame with `event.endgame()`; `ComputedSamplePoint` and `CircleAdvanced` give their point and time; the tracker's `Initializing` gives its start time, end time and start point.  Endgames gain `latest_time()`.
- `bertini.EventLog`: everything one path did, from its tracker and its endgame, in order, to read afterwards.  With `solver.observe_paths(bertini.EventLog, name='log', paths=[17])` and `solver.set_paths_to_track([17])` it is the tool for one path that misbehaves: `print(result.paths[17].observers.log)`.
- `PathDataCollector(coordinates='user')` records a path's points in your coordinates.  The default, `'internal'`, is what the tracker has.
- In C++, `Observable::ForwardEventsTo(target)`: a copy made to do part of the original's own work, such as a tracker an endgame copies to track a path's circles, sends its events to the original's observers.
- In an MPI solve, the manager rank's observers hear `AlgorithmStarted`, `PathComplete` as each path's result arrives, and `AlgorithmComplete`.  They heard nothing.
- FLINT 3 (which carries Arb, arbitrary-precision ball arithmetic) is a dependency of the library, the groundwork for interval evaluation and certification (#412).  Wheels bundle it; a source build needs `libflint` (Homebrew `flint`, conda-forge `libflint`, apt `libflint-dev`).  `bertini.info.flint_version()` reports the linked version.
- Multiprecision interval types, `real_iv_mp` and `complex_iv_mp` (`interval_mp.hpp`, #412, ADR-0075): thin C++ wrappers over Arb's real balls and complex boxes, each operation one FLINT call, so every result encloses the exact result over every point of its operands.  Arithmetic among themselves and with integers, `mpz_int` and `mpq_rational`, in-place forms (`AddInPlace`, `SubtractInPlace`, `MultiplyInPlace`, `DivideInPlace`, `NegateInPlace`), integer and interval powers, and the elementary functions; a box across a branch cut comes back wide or not finite, never wrong.  Points (integers, doubles, `real_mp`, `complex_mp`) are held exactly and rationals and decimal strings enclosed; the queries `contains`, `contains_interior`, `overlaps`, `is_finite`, `is_exact`, `mid`, `rad`, `lower` and `upper` return exact values.  Precision follows `real_mp`'s rule, and zero-filled memory is an exact zero.  `==` means certainly equal (the same single point); there is no ordering, so Eigen's pivoting decompositions do not compile on interval matrices while products do.  Boost.Serialization is exact.  C++ only for now.
- A system evaluates over intervals (#412, ADR-0082): `System::Eval`, `Jacobian` and `TimeDerivative` (and their in-place forms) take a vector of `complex_iv_mp` boxes and return boxes that contain the values and the Jacobian at every point of the input, at the precision of the input.  The straight-line program evaluates over the interval types through one FLINT call per instruction; integer constants are exact, rationals, pi and e are enclosed, and a float literal is the point it is stored as.  Polynomial systems (homogenized or not) and systems squared by `Randomize` evaluate, the latter with the randomization matrix held exactly; a system with a patch evaluates too, and so do the linear-forms, products-of-linears and blend blocks (#567), each holder of stored coefficients using them exactly as stored, never rounded to the precision of the box.  `SLPProgram::HasTranscendentalOperation()` says whether a compiled program goes beyond the field operations.  `IsInterval<T>` (`num_traits.hpp`) says whether a number type is an interval.
- The interval types in Python (#412): `bertini.real_iv_mp` and `bertini.complex_iv_mp` (also in the new `bertini.interval`), with exact construction from integers, `real_mp`, `complex_mp` and floats, enclosing construction from decimal strings and `rational_mp`, arithmetic among themselves and with integers and rationals, `mid`, `rad`, `lower`, `upper`, `contains`, `contains_interior`, `overlaps`, `is_finite`, `is_exact`, exact pickling, and interval versions of `sqrt`, `exp`, `log`, `sin`, `cos`, `tan` and `abs`.  Both are numpy dtypes: a box is a plain array, `+ - * /`, `@`, `np.sum`, `np.abs` and `np.isfinite` enclose, integers and multiprecision points cast to intervals safely, a float does not cast at all (it goes through the constructor or `box`), and nothing casts an interval back to a number.  `System.eval`, `eval_jacobian` and `eval_time_derivative` take an array (or list) of intervals.  `bertini.interval.box(center, radius)` makes the box around a point or an array of points, `mid`, `rad`, `is_finite`, `contains`, `contains_interior` and `overlaps` work entry by entry on arrays, and `bertini.interval.precision(x)` reads the precision of an interval or an array (for setting it, see the precision entry under Changed).  An interval has no ordering, no truth value, no hash and no conversion to `float`, `complex` or `int`; each raises `TypeError`.  `==` is certain equality (both the same single point), also against an int, a `real_mp` or `complex_mp`, and between a real and a complex interval; against a float it raises.  A Python int of any size constructs exactly.  Wrong arguments are refused in a sentence, not with a list of C++ signatures.  New tutorial: "Evaluating a system over a box".
- Certification in double precision (#412, ADR-0075, ADR-0094).  `bertini.certify` now tries double precision first: Newton's method in double, a box around the result, and the Krawczyk test in double interval arithmetic.  Most regular roots of polynomial and rational systems are certified there, without multiple precision; a root that needs more (one near another, or nearly singular), and a system that uses `exp`, `log`, `sqrt`, a trigonometric function or a power whose exponent is not an integer, goes on to multiple precision as before.  The certificate is the same object either way, its `box` and `enclosure` arrays of `complex_iv_mp`, and its `precision` reads 16 when it was reached in double; `is_certified_real` and `is_certified_not_real` are decided in double too where double decides.  In C++: `real_iv_dbl` and `complex_iv_dbl` (`interval_dbl.hpp`), double intervals over FLINT's `di_t`, which rounds in software (each endpoint is computed in round-to-nearest and moved outward by a few units in the last place; no rounding mode is switched and no compiler flag is needed); `System::Eval`, `Jacobian` and `TimeDerivative` over `complex_iv_dbl`, for systems of sums, products, quotients and integer powers (`System::HasTranscendentalOperation` says which systems are not); `algorithm::Krawczyk` over `complex_iv_dbl`; and `algorithm::KrawczykInDouble`, which tests a multiprecision box in double arithmetic and answers about that box.  There are no double interval types in Python.  `certify` and `certify_same_root` take `initial_precision`, the number of digits to start at: 17 or more skips double precision and starts there, for a tighter enclosure or a root double precision will not certify.  `bertini.DOUBLE_PRECISION_DIGITS` is the precision of a double, 16 digits, as a constant: what such a certificate reports, and the most `initial_precision` can be and still start in double.
- A system that is never evaluated over intervals holds nothing for them (#412).  The register banks of a straight-line program for an interval number type, and the interval copies of their coefficients that the patch and the linear-forms, products-of-linears and randomization blocks keep, are made by the first evaluation over that type; they were made when the system was built.
- The Krawczyk test (#412, ADR-0094): `algorithm::Krawczyk` in C++ and `bertini.interval.krawczyk` in Python prove, from one interval evaluation, that a box holds exactly one root of a square system (a regular root), or that it holds none; anything else is reported as undecided.  The statements are Theorem 3.6 and Lemma 6.1 of Breiding, Rose and Timme, "Certifying zeros of polynomial systems using interval arithmetic" (arXiv:2011.05000).  The result carries the Krawczyk operator's box, which holds every root of the box tested, and the contraction bound.  The center and the matrix default to the midpoint and the inverse of the Jacobian there, and can be supplied.  Works at any precision, on polynomial and rational systems, on systems using `exp`, `sin`, `cos` and `tan`, and on systems squared by randomization; a singular root is certified through its deflated system.  A system may also use functions with a branch cut (`log`, `sqrt`, the inverse trigonometric functions, a power whose exponent is not written as an integer): the interval evaluation watches what each is applied to, and a box over which that reaches the function's cut is not tested, because an enclosure across a cut cannot support the theorem; the verdict is undecided and the result says why (`undecided_due_to_branch_cut`, `is_undecided_due_to_branch_cut` in Python; #575).  A homogenized system with its patch is certified in its homogeneous coordinates.  `bertini.certify(system, point)` (also `system.certify(point)`) is the everyday entry point: it refines the point with Newton, chooses the box, and raises the precision until the test certifies or `max_precision` is reached, returning a certificate with `is_certified`, `is_certified_real`, `is_certified_not_real`, the certified `box` and the much smaller `enclosure` of the root; given a result's `solutions` it returns one certificate per solution.  `bertini.certify_same_root(system, a, b)` proves that two points lead to the same root or to two different ones, and `bertini.distinct_certified_roots` gives a proved lower bound on the number of roots.  The two steps of a test that cost the cube of the number of variables are single FLINT calls: the product of the matrix with the enclosure of the Jacobian (`MatrixProduct`, an interval matrix product) and the approximate inverse the matrix is made from (`ApproximateInverse`, floating point, since the matrix need not be exact).  `certify` sizes the box around a point by measuring the point in multiple precision, so a root with coordinates beyond the range of a double (10^400, say) is certified too.  New tutorial: "Certifying a solution".
- Exception types of b2's own (#591, ADR-0093): `InvalidArgument`, `InvalidOperation`, `UnsuitableSystem`, `ParseError`, `NotSupported`, `InternalError` and `NumericalError`, all derived from `Error`, so a caller can tell a wrong argument from a system that does not fit the method and from a bug in b2.  In Python they are `bertini.Error` and so on; each is still a `RuntimeError`, and also the builtin exception one would expect, such as `ValueError` for `InvalidArgument`.  **C++ code that catches `std::invalid_argument` or `std::logic_error` from b2 has to catch the new type;** `std::runtime_error` still catches everything but an index outside its range.
- `SuccessCode.NumericalError` and `error_message` in a path's metadata, for a path that an error in its own arithmetic ended (#552).  The solve report counts the messages (`result.report.numerical_errors`) and prints them, and the path's record keeps its message.
- `newton_refine` refines against an overdetermined system as it is, by Gauss-Newton (#544, ADR-0102).  A system with more functions than variables, such as a deflated one, no longer has to be squared by a random matrix first: each step is the least-squares solution of `J dx = F`, by a column-pivoted QR, and the result's `least_squares` says so.  A square system is refined by Newton's steps as before, bit for bit.  Refinement decides no rank: the decay of `step_norms` says whether the point is singular, and a step through a pivot at or below 100 epsilon times the largest (the LU's margin) stops it with `MatrixSolveFailure`.  Either means: deflate.
- `newton_refine` returns a `NewtonRefineResult`, which keeps the size of every step, the precision, and the function residual at the refined point, and still unpacks as `(point, code, achieved, iterations)`.  With recording on, a refinement is recorded, and provenance passes through it (#503, ADR-0089).
- `bertini.records.retrack(run)` tracks a recorded run again from its records alone, in any later session, digit for digit (#385, ADR-0088).  `paths=[...]` tracks only some of its paths, `observers=[...]` watches them, and `observe_paths={name: what}` gives each path an observer of its own, as a solver's `observe_paths` does.  To make this possible a run's record says, before its first path is tracked, what each path runs with: its start point, exactly (#555), its homotopy and its random stream key.  `retrack` of a run of a parameter homotopy makes the homotopy again from its definition (a random gamma is drawn again from the recorded seed, a stated one read from the run's file), gives each path its values, its key and its settings from the run's file, and gives the run's bits, for one target and for a target for each path; its result says its start values and its gamma.  In C++, `SetPathsToTrack`, `algorithm::SolveAsRecorded` and `records::LoadStartPoints`.
- The random state can be got and set (#518, ADR-0077).  `RandomState` holds everything the calling thread's next draws depend on: the global seed and whether one was chosen, and the thread's `b2rand/1` draw stream.  `GetRandomState()` returns it and `SetRandomState(state)` sets it, so the draws after setting a state are the draws that followed getting it, and a computation written out between its stages continues with the numbers an uninterrupted run would have drawn.  States compare with `==`, and their fields are public.  `ToText()` and `RandomState::FromText(text)` write and read it as versioned plaintext (`b2randstate/1`), refusing any other text with `std::invalid_argument`; Boost.Serialization archives carry that text, so a state can go in an MPI message.  In Python: `bertini.random.RandomState`, `get_random_state()` and `set_random_state(state)`; a state pickles as its text, and a refused text raises `ValueError`.  Per-path and per-worker streams are reseeded from the seed at each use, so they are not part of the state.
- A path's metadata can be written as exact JSON and read back (#521).  `records::ZeroDimMetaDataToJson` and `records::ZeroDimMetaDataFromJson<ComplexT>` (`records/path_metadata_json.hpp`) write and read every field of `ZeroDimMetaData`, both precisions, in the format `b2meta/2`, nested by stage (ADR-0126; `b2meta/1` is refused), with the encodings of the track records: doubles as exact decimals, multiprecision values at their own precision, success codes by name.  The metadata read back equals the written one in every field, `time_seconds` included.  A text of another format or numeric type, or one lacking a field, is refused with `std::invalid_argument`.  In Python the metadata types gain `to_json()` and `from_json(text)`, and pickle and copy through them, so a path's metadata crosses processes whole.
- A page on running multiple precision faster from Python on Linux (#548), under "Performance and benchmarking".  `import bertini` loads MPFR after Python has started, and MPFR's thread-local block (872 bytes) is larger than glibc's default reserve of static thread-local storage for late-loaded libraries (512 bytes), so every MPFR operation reads its per-thread state through the dynamic loader.  Starting Python with `GLIBC_TUNABLES=glibc.rtld.optional_static_tls=65536` made a multiple-precision tracking step 9.3% faster on the measured system.  It is a workaround, documented until #548 is fixed; the `bertini2` executable loads MPFR at startup and is not affected.
- The condition of a solution in your own coordinates (#653, ADR-0110).  `path.metadata.endgame.singular_values_user_coords` are the singular values of your functions' Jacobian with respect to your own variables, at the solution as you receive it (`System::JacobianInUserCoordinates`; a projective variable group is taken at unit length, with one more row fixing its scale), and `condition_number_user_coords` (also on `endgame`) is the first over the last.  The ratio says how distorted that Jacobian is, not how near the root is to singular (one equation always reads 1), so the values themselves are published, for any measure you choose: their smallest alone bounds the error per unit of residual, in your units.  Both are absent at infinity, where your coordinates do not exist: NaN and empty.  `solution.is_singular` still uses `condition_number_internal_coords`.  Python's `==` on configs and metadata treats two NaNs in one field as the same value.
- **The Nebula showpiece** (`python/docs/source/showpieces/nebula/`): one solve, every path, every step, exposed onto a single additive buffer like a long exposure.  Brightness is time: each segment between two tracked samples deposits the time the tracker spent crossing it, spread along its length, so the picture is of the path and not of the stepper.  The teaching frame, a Noonburg-style network (729 paths, 717 solutions), counts path time and colours by `log|t|`.  The hero is the equilibria of the **Kuramoto model** of seven coupled oscillators (4096 paths, 126 equilibria, 72 real, every path resolved in double precision in about six seconds, as adaptive precision finds), seen on the real segment of one coordinate: it counts light per decade of `|t|`, colours each sample by how far it is from real space, and gives the paths that end at real equilibria their own exposure, so they show as gold strands landing on the real axis.  The frequencies are exact rationals with no subset summing to zero.  The generator carries a system registry (cyclic-n, Noonburg, Katsura, Kuramoto, multisite phosphorylation, Stewart-Gough, dense random), a `--scout` contact sheet that renders every candidate projection from a single solve, a `--selftest` that checks the exposure conserves energy in path time and in log time, and `--render-only`, which renders from saved solves without solving.
- **The Homotopy Basins showpiece** (`python/docs/source/showpieces/homotopy_basins/`): one zero-dimensional solve per pixel.  The picture is a window of the complex `c`-plane of the family `x^d - d x - c`; at each pixel the `d` paths of the total-degree homotopy are tracked in double precision from the roots of unity, and the pixel is colored by which path ended at which root, through `s(c) = sum_k zeta^k x_k`, where `x_k` is the endpoint of the path from `zeta^k`: hue is the phase of `s`, the black bands are contour lines of `|s|`, and white is the tracker's step count.  The page shows the `d = 9` frame a second time with `log|s|` as the brightness, to show what the bands are contour lines of.  The boundaries between the regions are the arcs of `c` for which the homotopy passes through a singular system; the page derives them, one from each branch point of the family, all going to infinity toward `-gamma`.  There are two frames, `d = 5` and `d = 9`, each also drawn as a map with axes, the branch points and `gamma` marked.  In the `d = 9` frame 0.22% of the pixels have two paths ending at one root while every path reports success; the map outlines them, and the page says where they are and why.  The generator saves the tracked numbers, and `--render-only` draws from them without tracking again.
- **A switcher in the sidebar of every page of the documentation**, the Python docs, the C++ reference and the CLI page alike: links to the three, and the version, which opens into a list of every published version.  Choosing a version goes to the same page in that version if it has one, and otherwise to that version's front page.  The list is read from the site's `versions.json` when the page is opened, so a page lists the releases published after it; `versions.json` names each version's components, and a version without a CLI page (every release up to 4.0.0) is not offered with one.  The switcher's script and stylesheet are in `doc_resources/switcher/`; in the C++ reference it goes in Doxygen's own header, which `tools/docs_site/doxygen_header_with_switcher.py` asks of the Doxygen that builds.  Releases up to 4.0.0 are not rebuilt and have no switcher (ADR-0117).
- `bertini2.org`, `/stable/` and each version's own address lead to that version's Python documentation, not to a page of three cards.
- The page of the `bertini2` command says what it does and does not do: it reads Bertini 1's input files but does not do everything Bertini 1 does, and may never do all of it.  It runs only zero-dimensional solves, with a start system chosen from the variable groups; user-defined and parameter homotopies are not available from it; and a setting it does not know stops the run before anything is solved, with a message that names it (#680, ADR-0120).  The page also covers installing (the wheel's command uses threads, not MPI), the options, the output files, threads and MPI, seeds, and records.
- The package's metadata names its documentation, `https://bertini2.org`, so PyPI links to it.
- The front page of the Python documentation opens with the four showpieces, each image a link to its page.
- Each entry of the Python documentation's bibliography says where it is cited: a line naming every page that cites it, in reading order, each linked to its first citation there and followed by a count when it cites the entry more than once (`python/docs/source/_ext/cited_in.py`).
- The licenses section of the welcome page names the additional terms of Bertini 2's license, and every library a wheel contains, what Bertini 2 uses it for, and its license: GMP, MPFR, MPC, FLINT, Boost, Eigen, eigenpy and mimalloc, and on Windows the GCC, winpthreads and Microsoft C++ runtimes; and the Python packages a wheel installs beside it.
- The logo of the Python documentation is white in dark mode, where the black one was hard to read on dark grey.
- The welcome page's picture of homotopy continuation is the one drawn from a real solve (the tutorial "The classic continuation cartoon, from real data"), in place of the hand-drawn one.
- `AMPTracker.start_precision` (#550): the precision, in digits, at which each track starts, or `None` to start at the start point's precision.  A multiprecision point made in Python is at the default precision, 20 digits unless changed, and the tracker lowers its precision only past a margin, so a track begun there could stay at 20 digits where double precision would do: on a 164-variable path, 62 s instead of 1.6 s.  `tracker.start_precision = bertini.DOUBLE_PRECISION_DIGITS` starts in double, as the zero-dimensional solve does for its main tracks (C++ `AMPTracker::SetStartPrecision`, and now `StartPrecision`, which also refuses a precision below double).
- Patches from Python (#672).  `System.get_patch()` returns a copy of a homogenized system's patch as a `bertini.Patch` (it had no converter, so the call failed), and `System.set_patch(patch)` replaces it with a copy of one on the same variable groups, refusing in a sentence that names both groups' sizes.  A `Patch` says its `variable_group_sizes`, gives its `coefficients` (one array of `complex_mp` per group, each at the precision it is stored at), evaluates its equations at a point (`eval`), compares exactly (`==`, its working precision playing no part) and pickles exactly; `Patch(coefficients)` builds one from chosen coefficients rather than drawn ones.
- Points measured in one core call each (#670): `bertini.norm_inf(p)`, the infinity norm, and `bertini.relative_distance(p, q)`, `max_i |p_i - q_i| / max(1, norm_inf(p), norm_inf(q))`, the measure the solve groups its endpoints by, each a float (C++ `InfinityNorm`, `RelativeDistance`).  A multiprecision difference is taken at the higher of the two points' precisions, never the default, and nothing is allocated per coordinate; at 3 variables and 60 digits a distance cost 36 µs written in Python and 10 µs through numpy's loops.  Points of two number types are compared in the wider.
- `bertini.random.real_orthonormal(rows, cols=None, symbolic=False)` and `complex_orthonormal` (#670, #519): a random matrix with orthonormal rows (or columns, when it has more rows) and exact rational entries, orthogonal or unitary when square: a product of Householder reflections with random integer vectors, built at the shape asked for (an 8 x 4908 one takes 0.2 s), each vector times a random sign or unit Gaussian rational (C++ `linalg::RandomExactOrthonormal`; ADR-0133, which cites Householder 1958, Stewart 1980 and Mezzadri 2007).  It replaced the first version's Cayley transform, square only and about `n^4` in cost.  It is orthonormal at every precision it is rounded to, and with `symbolic=True` it comes as `Rational` nodes, so a system randomized with it keeps exact coefficients.  It draws from the random stream, so a seed reproduces it.
- `bertini.classic.input_file(system, solver)` writes a whole Bertini 1 classic input file, and `solver.to_classic_config()` a solver's own settings as the body of its `CONFIG` section (#613).  The settings are written from the configs the solver holds (its own, its tracker's and every endgame's), every one with a classic name, `endgamenum` among them, and the choices its kind of tracker makes (`tracktype`, `mptype`); an adaptive-precision bound that is `'auto'` is not written, as Bertini 1 works out a bound a file leaves out; the system's coefficient and degree bounds are added where the system and settings meet.  The `bertini2` command and the classic settings parsers read every setting written back to its value.  A rational setting with no finite decimal, such as 1/3, is written to 40 significant digits with a comment giving the exact value, since neither Bertini 1 nor the classic parsers read a fraction.  In C++, `classic::SolverToClassicConfig` and `classic::ClassicInputFile`; each config struct's classic names are in one table, `classic::ClassicNames<Config>` (`io/classic_settings.hpp`), which the parsers, the writers and the check of a `CONFIG` section's names all read.
- Wheels for Python 3.15 (#627), on Linux (x86_64 and aarch64), macOS and Windows.
- **Every solver's `solve` takes `seed=`** (ADR-0130's amendment): `ZeroDimSolver.solve(seed=k)` and `HomotopySolver.solve(..., seed=k)` in each of its forms run the solve under exactly that seed and derive none, and the master seed and the random state are as they were afterwards.  `bertini.solve(system, seed=k)` is the same spelling with the same meaning, and calls it.  Solves asked different things under one stated seed draw the same: a `ZeroDimSolver`'s have one start system, one gamma and one patch, so a path the changed settings do not reach is the same path, and a parameter homotopy's random gamma is the same for every target.  With `communicator=` every rank states the same seed, and the solve gives the bits of the serial one.

### Changed

- b2 requires numpy 2.5 or later, and builds against its C API (#307, ADR-0122).
- **The record format is `b2rec/2`, and a `b2rec/1` directory is refused** (ADR-0131, spec `docs/records/b2rec-2.md`).  A record is what is kept of a run on disk: the ask, the paths and the answers.  Opening a records directory written in another format, for writing or for reading, in C++ or in Python, raises `InvalidArgument` with a sentence that names the versions that read it: bertini2 3.x and 4.x read `b2rec/1`.  A directory says its format in its `README.txt`; one that says nothing of it is new.  **A run is two files**, which replace `results/<2 hex>/<run id>.jsonl`; the history's `run` line names both (`run_file`, `paths_file`, in place of `results_file`).  **The run's file**, `runs/<2 hex>/<run id>.jsonl`, holds the ask and the answers.  Its header has the ask, the producer and the variable names in the solver's and the user's coordinates.  Then, before the first path runs, come the lines that say what each path runs with (the next entry).  When every path has finished and the checks have run, the answers are appended, for every solver: the midpath check's outcome (`midpath`: the paths some check found crossed, how often each was tracked again, and the paths whose crossing stayed unresolved), an `answers` line (the thresholds the verdicts used, the counts of paths by how they ended, how many solutions, whether the solve is complete, how many rows of the paths file it answers) and a `target` line for each target (its solutions, each with its index, its point in the user's coordinates, its multiplicity, whether it is real and singular, its condition number and accuracy estimate, its paths and its representative; and its paths that gave no solution, by how they ended).  A run's file with no answers is a run that did not finish; when paths are tracked again, new answers are appended and the last ones count.  **The paths file**, `runs/<2 hex>/<run id>.paths.jsonl`, has the names of the fields of a row, then one row per completed path, the values alone.  **A path's row is its metadata stage by stage**: its index and status, the boundary point, the endpoint in the solver's coordinates, and every field of the track to the boundary and of the endgame, named `pre_endgame.<field>` and `endgame.<field>` (a success code by its name, with its number as `success_code_number`).  It holds no flat totals, no `final_time_used`, `endpoint_user` or `crossing_unresolved`, and no samples of the endgame: what is cheap to work out from the row is not stored, and the endpoint in the user's coordinates is worked out from it.  Every line is plain JSON with exact numbers, and a file at the top of the records directory, `LINES.json`, written once when the directory is made, says in words what every kind of line of a run's two files and every field means; each run's header names it (`lines_described_in`), a refinement's included.  **A recalled path equals the computed one in every field**, its times included.  A solve that recalls every path reads the midpath check's outcome from the run's file and takes the grouping into solutions from the answers, when they answer every row and were found with its thresholds, and compares no pair of paths or of endpoints.  **The solver's `result` line is gone** (it listed every finite endpoint): a declared result names a run's solutions and copies no coordinate, `{"solutions_of_run": run}` for a saved result and `{"run", "solution"}` points for some of its solutions; `bertini.solve` declares `solutions [run ...]` by naming the run.  In C++ the `RecordsDirectory` methods `EnsureResultsFile`, `AppendResult` and `Results` are `EnsureRunFile` (which takes the other lines of the ask after the header), `AppendToRunFile`, `RunFile`, `EnsurePathsFile`, `AppendPathRow` and `PathRows`; `records::EncodeFullPathResult` and `DecodeFullPathResult` are `records::EncodePathRow`, `PathRowFields` and `DecodePathRow`, beside the `b2meta/2` encoder of a path's metadata, whose stages gain `success_code_number`; and `records/answers.hpp` has `AnswersLineKind`, `TargetLineKind`, `ThresholdsAsJson`, `RecordedAnswers`, `LastAnswers` and `WhatEachLineOfARunsFileSays`, with `algorithm::AnswersOfASolve` and `FindTheSolutionsTheAnswersSay`.  In Python `_pybertini.records.RecordsDirectory.results` is `run_file` and `path_rows`.
- **`records::OutputDirectory` is `records::RecordsDirectory`** (header `records_directory.hpp`, and `_pybertini.records.RecordsDirectory` in Python), and **the default records folder is `bertini_records`, no longer `bertini_output`**, so the names correspond to the recording system.  A folder named `bertini_output` is no longer found by default: name it with `bertini.records_dir` or `BERTINI_RECORDS_DIR`.  No alias.
- **A random stream is named by what it is for** (ADR-0130).  **Every solve derives its seed from the master seed and what it is asked, and from nothing else** (`SeedForASolve`), inside the C++ solve, before it draws a random gamma or works out adaptive-precision bounds.  What is asked is what the caller stated: the homotopy, with a family's parameter homotopy named by its digest with no values, gamma as stated and the digests of the start and target values; the settings.  Start points and their keys are not part of it.  So a sweep of members written as a loop gives each member the same seed, the same gamma and the same result in any order, and recalls every member when run again; the same solve asked twice under one master seed is the same run, however the first ended: recalled when recorded, resumed when it did not finish, computed again to the same bits when not recorded; another master seed gives an independent run; a solve from some of another's start points runs under that solve's seed; and a script that sets its seed repeats every solve.  A sweep that wants one gamma for every member states it (`gamma=`).  `bertini.solve(system, seed=k)` now leaves the master seed as it was.  `ScopedSolveSeed` (C++) runs solves under a given seed, and `retrack` runs inside it.  On a group of processes the manager derives the seed and every rank runs under it.
- **A start point carries the key of its path's random streams** (bertiniteam/b2#696, ADR-0130, ADR-0071).  `StartSet::random_stream_keys` gives one key for each point, or none, when each path's key is its index.  A point taken from a result keeps the key its path had there (`MakeStartSet`, and Python's solve from a result's solutions), so a solve from some of a result's solutions gives those paths the bits the solve from all of them gave, and a range of a solve's paths run alone gives the same bits.  An endpoint read from the records (`bertini.recorded_endpoints`) keeps its path's key too, and a solve from endpoints gives each new path the key of the endpoint it starts at.  Two paths may have the same key; keys that are not one for each point are refused.  A result says each path's key, `path.random_stream_key` (C++ `PathView::RandomStreamKey()`).  When keys are given they join the ask as the slot `random_stream_keys`, and the run's header line in the records lists them.
- **Turning recording on no longer changes what a solve is asked.**  The ask's `start` slot names the start points by the run and the indices they were taken from, whether or not that run was recorded, else by the digest of the points, so a solve's run id and bits are the same with recording on and off.  `set_recorded_start_provenance` takes only the references the paths' records cite.
- **A rational or an integer gives the double nearest it**, as a literal does (ADR-0130).  GMP's conversions truncated, so a value held as a rational and the same value held as a literal could give doubles a unit in the last place apart; the canonical text of parameter values writes one form for both.
- **A `ZeroDimSolver` draws its start system, gamma and patch when it solves, from streams of the solve's seed, and draws nothing when it is constructed** (ADR-0130's amendment).  What its solve is asked is the system as you gave it, the kind of start system (`total_degree_binomial`, `total_degree_linear_product` or `mhomogeneous`) and the settings; the patch, the start system's coefficients, gamma and the matrix that squares up an over-determined system each come from a stream of their own keyed by the seed (C++ `ReseedThisThreadForThePatch`, `ReseedThisThreadForTheStartSystem`, `ReseedThisThreadForTheRandomization`).  So two solvers of one system under one master seed are one run with one homotopy, in whichever order they are made, and a solver that solves twice under one seed builds and compiles its homotopy once.  Before a solve, `target_system()` and the C++ `TargetSystem()`, `StartSystem()`, `Homotopy()`, `NumPaths()`, `GammaOfTheHomotopy()` and `RandomizationMatrix()` give the systems of the solve the solver would run now.  `bertini.solve(system, seed=k)` solves inside the scope of that seed, and `bertini.solve(system)` lets the solve derive it.  A start system that does not suit the target, such as a total-degree start system for a target with two variable groups, is refused (`UnsuitableSystem`) when the solver first builds it, at its first solve, and no longer when the solver is made.  A `StartSystemFactory` says the `kind` of start system it builds.
- **A zero-dimensional solve of a system files its system once, and nothing the seed makes again** (ADR-0131's amendment).  Its record files the target and the settings: no homotopy, no target as the solver tracked it, and no start points.  The ask has `start_system` and, beside `computed_by`, `homotopy`, the digest of the homotopy the solve built, to check a rebuild against; the run's header says `start_system` in place of `tracked_target`; its path table says `{"kind": "start_system"}`; the history's run line says `start_system` in place of `start_points`.  Ten solves of a system of 27 paths under ten master seeds filed 21 systems and 10 sets of start points, 389 KB under `definitions/`; they now file one system and the settings.  `bertini.records.retrack` of such a run makes a `ZeroDimSolver` again from the filed target, the kind of start system and the settings, refuses with a sentence when the homotopy it builds under the recorded seed is not the one the ask names, and gives the run's bits.  The readers (`recorded_endpoints` with another `status`, `tracks(coordinates=True)`, `load`) take an endpoint to your coordinates with the target's own variable structure, and return what they returned.  A homotopy you build and give a `HomotopySolver` is filed as before.
- Under the same seed, a solve gives other numbers than 4.0 gave, and every run id is new, so no record made by an earlier build is recalled: `computed_by` is `5.0.0/25` (`BehaviorNumber` is 25).
- **A run's file says, before its first path runs, what each path runs with**, so that any path can be tracked again from the record alone.  Every solve writes a path table (`path_table`, in pieces of at most 4096 rows, `path_table_piece`, unless it says itself in one line), which gives each path its start point and says where the start points came from (`start_points_came_from`); a path's random stream key is there when keys were assigned.  **A solve of a family's parameter homotopy is recorded as the family's homotopy once and the values in each run.**  It files the homotopy's definition under `definitions/parameter_homotopies/`, with no values, once for all the members a sweep solves, and files no system: not the member, not the homotopy with its values.  Its run's file says gamma (`gamma`: as stated, and its value, stated or drawn), each distinct set of parameter values once with its digest (`parameter_values`, in a JSON form a person and another program read: each parameter by name with its value as exact decimals or fractions, each slice with its variables and coefficients), and each distinct pair of start values and target values some path has with the adaptive-precision bounds worked out for it (`homotopy`); its path table gives each path its homotopy too.  The header and the history's run line of such a solve hold no `tracked_target`, `adaptive_precision_bounds` or `target_digest`; the run line holds `family_digest`, the family's digest with no values.  A solve with a target for each path is recorded and recalled like any other, and a killed one resumes.  In C++: `ParameterValues::AsJson()` and `FromJson(json, family)`; `ExactNumber::FromCanonicalText`, `ExactParts` and `FromExactParts`, and `ExactRational`, `ExactDecimalOrFractionText` and `RationalFromExactText`; `records/what_each_path_runs_with.hpp` (`GammaLine`, `ParameterValuesLine`, `HomotopyLine`, `PathTable`, `PathTableLines`, `ReadPathTable`, `RecordedParameterHomotopy`, `ReadRecordedParameterHomotopy`, `GammaAsStated`, `GammaFromWhatWasStated`); `algorithm::SolveAsRecorded`; `UserStartSystem::IsGivenInDouble`, `PointsGivenInDouble` and `PointsGivenInMultiplePrecision`.
- **The ask is what is asked, then what tells runs apart**: the slots of what is asked (for a zero-dimensional solve of a system `target` and `start_system`; for a parameter homotopy `parameter_homotopy`, its digest with no values, `gamma` as stated, and the digests of the start and target values; the settings), then `computed_by`, `gamma_value` (the number the solve used, explicitly), `start`, `random_stream_keys` and `seed`.  `computed_by` is in the ask, so a record of another build is not recalled, and it is not part of what a solve's seed is derived from, so a new release does not give every solve other random numbers.
- **Every random draw says by its name what it gives, and all of them are in `bertini.random`** (#519, ADR-0133).  A name is the field, then the distribution: `real_bounded_modulus`, `real_box`, `real_unit`, `complex_bounded_modulus`, `complex_box`, `complex_unit`, `rational`, `complex_rational`, `real_orthonormal`, `complex_orthonormal`.  A real draw gives a `real_mp`, never a `complex_mp` with imaginary part 0.  As in `numpy.random`, `size=` gives the shape (None for one number, an integer for a vector, a tuple for an array), and `symbolic=True` gives constant nodes.  `rational` draws exact `rational_mp` numbers (an object array, since `rational_mp` is not a numpy dtype) or `Rational` nodes, with `digits=` for their size; `complex_rational` draws `Rational` nodes, and raises `NotImplementedError` for numbers, which bertini has no type for.  The orthonormal matrices are exact, and may be rectangular: their rows are orthonormal, or their columns when there are more rows.  The seed and the state are `seed`, `get_seed`, `get_state` and `set_state`, as numpy names them.  Old names, with no alias: `set_random_seed`, `get_random_seed`, `get_random_state`, `set_random_state`; `random_real` and `random_complex` (`real_bounded_modulus`, `complex_bounded_modulus`); `random_vector(n, real=)` (the same, with `size=n`); `random_matrix` (`complex_orthonormal`, `real_orthonormal`, or a draw with `size=(rows, cols)`; its default was orthonormal); `orthonormal(n, real=)`; `conjugate_orthonormal_matrix`; `real_as_complex`, `complex_in_minus_one_to_one` (`complex_box`); `bertini.random_real`, `random_complex`, `random_vector` and `random_matrix` at the top level; `bertini.symbolics.random_real` and `random_complex` (`symbolic=True`); `symbolics.Rational.rand` and `rand_real` (`complex_rational`, `rational(symbolic=True)`).  **In C++ a draw's type is its template argument**, which has no default: `RandomBox<T>()`, `RandomBoundedModulus<T>()` and `RandomUnit<T>()` for `T` one of `double`, `complex_dbl`, `real_mp` and `complex_mp`, at the thread's precision, and `RandomInteger(digits)` and `RandomRational(digits)`; `node::Rational::RandomComplex(digits)` and `RandomReal(digits)` make nodes.  A draw at another precision is the plain draw inside a `ScopedThreadPrecision`.  Removed, with no alias: the `multiprecision::` draws `rand`, `rand_unit`, `RandomUnit`, `RandomReal`, `RandomRealAssign`, `rand_bounded_modulus`, `RandomComplexBoundedModulus`, `rand_real_bounded_modulus`, `RandomRealBoundedModulus`, the `...Assign` forms and the forms taking a precision; `RandomMp` and `RandomMpAssign` (now `detail`); `RandReal`, `rand_complex`, `RandomInt<d>` and `RandomRat<d>`; `node::Rational::Rand<d>` and `RandReal<d>`.
- **Start points are said once.**  The distinct start points of a run are filed each once, a run's set in one file, `definitions/start_points/<2 hex>/start_points-<digest>.json`, and the path table's `start_point` column points into them, so a solve of many targets from one start point files one point.  When every start point is a solution of one earlier run whose answers are in the directory, nothing is filed and the path table says `{"kind":"solutions_of_a_run","run":...}` with each path's solution index, which `retrack` reads back, refusing with the run's id when that run's file is gone; the history's run line says `start_points_are_solutions_of` in place of `start_points` then.  A zero-dimensional solve of a system files none, as an entry above says.  In C++ `records::LoadStartPointsOfARun`, `SolutionsOfARunAsGiven` and `RunWhoseSolutionsAreTheStartPoints`; `PathTable::start_points` is empty for points named in an earlier run's answers.
- **The readers of the records are named for what they give.**  `bertini.recorded_solves(directory=None, family=None)` replaces `bertini.runs` (`bertini.records.runs`): one row for each recorded solve, a column `is_complete` (what the answers say; false with no answers), a column `family_digest`, no column `op`, and `family=system` for the solves of one family.  `bertini.recorded_solutions(run)` gives a run's solutions as its answers say them, each with its index, its run and its representative path's key, so a solve from them is the same ask as a solve from the result and recalls it; it raises `ValueError` for a run with no answers.  `bertini.recorded_endpoints(run, directory=None, status='success')` gives the endpoint of each path that ended as `status` says, never grouped into solutions, whatever the status, each with its path's random stream key.  The two replace `bertini.solutions_of`: an endpoint is what one path computed, and a solution is a distinct point one or more paths ended at.  For a run of a parameter homotopy each point has the values of the member its paths ended on (`point.parameters`), so `solver.solve(recorded_solutions(run), target_parameters=...)` needs no `start_parameters=`, and a run with several targets makes that solve one with a start for each path.  `load` reads solutions from the answers, `provenance`, `tracks`, `provenance_graph` and `plot_chain` follow start points through an earlier run's answers, `crossing_checks` reads the run's file, and `INDEX.txt` says each run's number of solutions, or that it did not finish; each returns what it returned.  No alias.
- **A path's endgame no longer draws from a stream that depends on the number of paths** (ADR-0071).  It draws from a stream of its own, keyed by the path's index like the stream of its track, so a path gives the same bits in a solve of any size.  In C++ `ReseedThisThreadForTheEndgame(stream_key)` seeds the endgame's stream, beside `ReseedThisThread(stream_key)` for the track's.
- **`result.solution_at_point(point, tolerance=None)` replaces `result.metadata_for`.**  It returns the solution the point is, an entry of `result.solutions`, which says its `multiplicity`, its `paths` and each path's `metadata`.  The point is a list, a tuple or an array of any kind of number, and is taken to the number type the result holds its points in.  `metadata_for(point).solution.multiplicity` is `solution_at_point(point).multiplicity`; `metadata_for(point, coincident=True)` is `[path.metadata for path in solution_at_point(point).paths]`; `metadata_for(point)` is `solution_at_point(point).paths[0].metadata`.  The tolerance is the solve's final tolerance when left out, as before, and one that is not positive is refused (it used to mean the default).  `user_coords=False` and `representatives_only=False` are gone: the point is in the user's coordinates, and it is matched against the solutions.  In a result of a solve that gave each path its own target, a point that is a solution of two targets is refused like any point that matches two solutions.  In C++ `SolutionAtPoint(point, tolerance)` and `SolutionAtPoint(point)` replace `MetadataForPoint` and `CoincidentMetadataForPoint`.  No alias.
- **`report.is_complete` is the new name of `report.all_paths_resolved`, and it is now false when a path was not selected** (a solve given `set_paths_to_track`).  It is what `result.is_complete` says.  The line of the printed report that said `all paths resolved?` says `complete?`.  In C++ `SolveReport::is_complete`.  No alias.
- **`solver.is_randomized()` is the new name of `solver.was_randomized()`** on a `ZeroDimSolver`, in C++ `IsRandomized` for `WasRandomized`: it answers before any solve whether the target is over-determined and is squared up by randomization.  No alias.
- **`system.coordinates_restricted_to_group(point, group)` is the new name of `system.coordinates_of`**, in C++ `CoordinatesRestrictedToGroup` for `CoordinatesOfGroup`.  `point.group(k)` is unchanged.  No alias.
- **`solve` returns the result, and the solver holds none** (ADR-0115).  `result = solver.solve()` is a `bertini.ZeroDimResult`; it belongs to its solve alone, outlives its solver, and is not touched by a later solve.  In C++ `Solve()` and `RunParallel(group)` return a `ZeroDimResult<ComplexT>`, `AnyAlgorithm::Run()` returns `std::unique_ptr<AnyResult>`, and the classic output writers (`WriteMainData` and the others) take the result as an argument.
- **A solve's start points are given to `solve`, and a `HomotopySolver` is built from its homotopy alone** (ADR-0123): `HomotopySolver(homotopy, start_points, target)` is `HomotopySolver(homotopy, target=target).solve(start_points)`.  Start points given where the solver is made are refused, with a sentence saying so.  In C++ `HomotopySolver(target, start, homotopy)` is `HomotopySolver(homotopy, target)` with `Solve(start)`; the solver keeps its own copies of both systems.
- **Settings are given to `solve` as configs, for that solve only** (ADR-0123): `solve(final_tolerance=1e-13)` is `solve(settings={'endgame': {'final_tolerance': '1e-13'}})`, and the solver's own settings are as they were afterwards.  Settings meant to stay go to the solver's constructor or `set`.  An unknown config name raises.
- **The endgame is a setting, `zero_dim.endgame`** (ADR-0124), `'powerseries'` (the default), `'cauchy'` or `'none'`, and part of the config's identity.  `endgame=` on `ZeroDimSolver` and `HomotopySolver` sets it, and a solve's `settings={'zero_dim': {'endgame': 'cauchy'}}` changes it for that solve.  The bound solver classes name only their precision (`ZeroDimSolverAdaptivePrecision`, `HomotopySolverDoublePrecision`, ...).  In C++ the solvers are `HomotopySolver<Tracker, System>` and `ZeroDimSolver<Tracker, System>`, the endgame is `ZeroDimConfig::endgame` (`algorithm::Endgame`), and the classic `endgamenum` is read into it.
- **An endpoint at infinity has no user coordinates** (ADR-0125): `path.endpoint` of an infinite path is `None`, as are its entries of `result.paths.endpoints`; `path.endpoint_internal_coordinates` keeps the projective point when the endgame reached it (security level 1).  Dehomogenized, such a point was meaningless numbers.  In C++ `SolutionsUserCoords()` and `Path(i).SolutionUserCoords()` are empty for it (`HasEndpointInUserCoords(i)`); the classic `raw_solutions` leaves it out, and `main_data`, which writes the internal coordinates, keeps it.
- **A solver holds every setting it runs with** (ADR-0124): its own, its tracker's (`stepping`, `newton`, `tracker`, `amp` or `fixed_precision`) and every endgame's (`endgame`, `security`, `power_series`, `cauchy`), given with `set_config`, `update` or `set_settings` and read with `get_config` or `get_settings`; in C++ `Set` and `Get`.  Each solve gives the tracker its tracking settings again, so the predictor a retrack of crossed paths raised no longer stays for the next solve.
- **`start_system::User` is `start_system::UserStartSystem`**, as it is in Python, so its name is not read as the person using the program; its header is `system/start/user_start_system.hpp`.
- A solver's printed form says what the solver is, `<ZeroDimSolver[cauchy, adaptive precision]>` (the endgame its setting selects), and no longer counts solutions; the result's does, `ZeroDimResult(2 solutions)`.
- A path's `solution` is the solution it ended at, an entry of `result.solutions`, or `None`.  What the path computed is its `endpoint`.
- **`max_path_wall_clock_duration` is a field of `TrackerConfig`** (ADR-0127); it was `ZeroDimConfig`'s.  `solver.update(max_path_wall_clock_duration=30)` is as it was; `solver.get_config('zero_dim').max_path_wall_clock_duration` is `solver.get_config('tracker').max_path_wall_clock_duration`, and in C++ `Get<tracking::TrackerConfig>()` holds it.  A solver gives the budget to each path, from its start through its endgame.  A tracker made alone does not read it, and is given a deadline with `set_max_wall_clock_duration` as before.  Still in no identity.  `max_solve_wall_clock_duration` is where it was.
- **Each path sets everything it runs with when it starts** (ADR-0127): the solver's settings, then what `settings_per_path` gives it, then what the re-tracks of crossed paths tighten.  A re-track's tighter tolerance and raised predictor are worked out for each path and no longer set on the solver's tracker.  The solver's settings text has a line for `during_endgame`.
- **In C++ a result is read through its paths and its solutions, as in Python** (ADR-0115, ADR-0126).  `result_zd.Paths()` is every path and `result_zd.Solutions()` the distinct finite solutions; each is indexed, iterated and sized, with the views `Paths().Failed()`, `.Infinite()`, `.Nonsolutions()`, `.NotSelected()` and `Solutions().Real()`, `.Nonreal()`, `.Singular()`, `.Nonsingular()`.  A path has `Index()`, `HowItEnded()`, `HasEndpoint()`, `Endpoint()` (the user's coordinates; for a path with none it throws and says how the path ended), `EndpointInternalCoordinates()`, `Metadata()`, `Start()`, `Tracks().PreEndgame()`, `Tracks().Endgame()`, `EndedAtASolution()` and `Solution()`.  A solution has `Index()`, `Point()`, `RepresentativePath()`, `Paths()`, `Multiplicity()`, `IsReal()` and `IsSingular()`.  Gone from `ZeroDimResult`: `FiniteSolutions`, `RealSolutions`, `NonsingularSolutions`, `SingularSolutions`, `Nonsolutions`, `InfiniteSolutions`, `SolutionsWhere`, `Path(i)`, `HowPathEnded(i)`, `EndedAtSolution(i)`, `RepresentativePathsOfFiniteSolutions` and `PathsEndingAtSolution`.  `EndgameBoundaryMetadata()` is `MidpathReport()`.
- **A path's metadata is one struct for each stage that computes it** (ADR-0126).  `path.metadata` is a `ZeroDimMetaData` with five members: `pre_endgame` (a `TrackMetaData`: how the track from the start to the endgame boundary ended, its steps, its precision facts, its time), `midpath` (`MidpathMetaData`), `endgame` (`EndgameMetaData`), `endpoint` (`EndpointMetaData`: what the path's endpoint says about itself, judged from that endpoint alone) and `solution` (`SolutionMetaData`: what grouping every endpoint found), and beside them the path's `path_index`, `time_seconds` and `error_message`.  A fact is read from the stage that computed it: `pre_endgame_success_code` is `pre_endgame.success_code` and `wall_clock_limit_seconds` is `pre_endgame.wall_clock_limit_seconds`; `endgame_success_code`, `cycle_number`, the condition numbers, singular values, residuals and accuracy estimates, `precision_digits` and `accuracy_digits` are `endgame.<the same name>`; `crossing_unresolved` is `midpath.crossing_unresolved`; `path_time_seconds` is `time_seconds`; and `final_time_used` is `latest_time_used`, for a time a run reached is its latest, and for a run that succeeded it is also its final time.  `is_finite`, `is_real` and `is_nonsolution` are `endpoint.<the same name>`, `multiplicity` and `is_singular` are `solution.<the same name>`, and `multiplicity_representative` is `solution.is_solution_representative`.  A path is not a solution, and a solution's facts are read from the solution: `solution.multiplicity`, `solution.is_real` and `solution.is_singular`, for `solution in result.solutions`.  The classes are `TrackMetaData`, `MidpathMetaData`, `EndgameMetaData`, `EndpointMetaData`, `SolutionMetaData` and `ZeroDimMetaData`, each with `DoublePrec` and `MultiPrec` forms in Python.  The `to_dataframe()` columns `multiplicity_representative` and `final_time_used` are `is_solution_representative` and `latest_time_used`; the other columns and `bertini.tracks()` are as they were.  In C++ `PathMetaData` and `EGBoundaryMetaData` are gone (`nag_algorithms/zero_dim_metadata.hpp`), `records::PathMetaDataToJson` and `PathMetaDataFromJson` are `records::ZeroDimMetaDataToJson` and `ZeroDimMetaDataFromJson`, the JSON form is `b2meta/2`, nested by stage, and `b2meta/1` is refused.
- The solve report's `num_diverged` is `num_infinite`, and its `num_real` and `num_singular` count distinct solutions, as `result.solutions.real` and `.singular` do; they counted endpoints, so a double root counted twice.
- A path the solve was told not to track has the outcome `NotSelected`; `NeverStarted` means that a stop prevented the path from starting.
- Asking a result for an observer that was requested after its solve is an `InvalidArgument`.  A result knows the observers that were asked for when its solve began.
- **Every variable in a function must have a role in its system** (ADR-0112): in a variable group, ungrouped, the path variable, or a parameter.  A function that mentions a variable with no role is now refused, by name, by `degrees`, `is_polynomial` and `is_homogeneous` as well as by evaluation; those three used to read such a variable as a constant.  Adding the function is still fine, since functions and variables are added in any order.  Give the variable a role with `add_variable_group`, `add_parameter` or `add_path_variable`.
- `System::Degrees()` of a system with parameters is the degree in its variables; a parameter counts as a coefficient.
- The canonical encoding of a system is `b2sysenc/3`.  It writes a system's parameters as a `parameters` line and a `parametervalues` line, in place of `implicit` and `explicit`, each structured block's name, and for a linear-forms block whether it is a parameter, so every system's digest moved.
- In C++, `ConstantRecipe` is renamed `ExactConstant`, and is an `ExactNumber` with a slot.
- **Gamma is always said** (ADR-0114).  `straight_line_homotopy(target, start, gamma=...)` has no default for `gamma`, and leaving it out raises with what to choose: `gamma='random'` draws one (the gamma trick, for a start that is not a member of the target's family; it is what leaving `gamma` out used to do), `gamma='none'` is the straight segment (for a path between two members of one family), and a number pins it.  The number `1` is `'none'`: no gamma appears in the arithmetic.  The returned `.gamma` is the number used, also when it was drawn, or `'none'`.  In C++ a builder takes a `Gamma`: `Gamma::None()`, `Gamma::Random()` or `Gamma::Value(g)`.
- **A straight-line homotopy's path variable is named `t`, or `t_1`, `t_2`, ... when a variable of its systems has that name**, unless a name is given.  `straight_line_homotopy`'s `path_variable` defaults to `None`, which chooses the name, and the returned `.path_variable` is the name used.  It used to default to `'t'`, refused for a system with a variable named `t`, and an empty name chose one while the record said `''`.  An empty name is refused.  In C++ each `MakeStraightLineHomotopy` has an overload without a name, which chooses it, and one with a name, which uses it and refuses an empty one; an empty name no longer means "choose".
- **`to_dict()` of a path's track and endgame carries their vectors**: the endgame's `singular_values_internal_coords` and `singular_values_user_coords`, and each stage's `latest_path_point`.  They were bound read-only, and `to_dict()` lists the fields that can be set, so a dict made from a stage left them out.  They can now be set, so `from_dict(stage.to_dict())` equals the stage.  A path's totals (`max_precision_used`, `num_successful_steps`, ...) are functions of its stages and stay out of its dict.
- **`projectivize=True` raises when it cannot be done.**  `straight_line_homotopy` built the homotopy over the coordinates as given when its systems were not polynomial or a block could not be homogenized, without saying so.  It now raises, with the reason; pass `projectivize=False` for a homotopy over the coordinates the systems are given in.  Systems that are projective already are taken as they are.
- **One straight-line builder in C++**: `MakeStraightLineHomotopy(target, start, gamma)`, and `MakeStraightLineHomotopy(target, start, fixed, gamma)` to hold the rows of `fixed`.  They replace `MakeHomotopy(target, start, name, gamma)` and `MakeMovingHomotopy(fixed, start_moving, end_moving, name, gamma)`, which took their a start and a target in opposite orders; the path variable's name is now the last argument.
- **Every add on a `System` returns the system** (ADR-0113), so adds chain: `bertini.System().add_variable_group([x, y]).add_function(x*y - 1)`.  `add_function`, `add_path_variable` and `add_hom_variable_group` returned nothing, and `add_functions` returned how many functions it added.
- **The system adds a slice**: `system.add(slice)`, in C++ `System::AddSlice(slice)`.  `slice.add_to(system)` and `Slice::AddTo` are removed.
- **A homogenized system's form in user coordinates follows its slices** (ADR-0113).  It held the rows a slice had when the system was homogenized.  A slice's rows are now written from the value the slice has when the form is asked for, so a slice may be added after homogenizing, and a system's identity as a family no longer depends on which slice it was first given.
- **An integer index on a `Slice` gives a slice of one form**: `s[i]` is the i-th linear form as a `Slice`, and iterating a slice gives those.  It was the form's coefficient vector, which is now `s.coefficients()[i]`.  A form taken out goes back in with `&`: `s[:k] & other[0] & s[k+1:]` (ADR-0033, amended).
- **`System.slices` is the system's slices, by name or place**, and no longer a method.  The list of every linear-forms block as a `Slice`, which `system.slices()` returned, is `system.linear_forms_as_slices()` (C++ `System::LinearFormsAsSlices()`).
- In C++, a block's kind is `static constexpr std::string_view kind` on its class (`blocks::LinearFormsBlock::kind` is `"linear-forms"`), required by the block contract; the functions `blocks::BlockName` are removed.
- **`is_distinct_up_to` compares points relative to their size** (#670, ADR-0119): two points are distinct when `max_i |p_i - q_i| > tol * max(1, norm_inf(p), norm_inf(q))`, the measure the solve groups its endpoints by; the tolerance was absolute, so it meant fewer correct digits for small points than for large ones.  Up to size 1 nothing changes.  `result.solution_at_point` matches a point by the same measure (C++ `IsSamePoint`, `IsDistinct`), so a point is found at the scale the solve clustered it.
- **Well-conditioned solves do their endgames in double precision** (#580, #617, ADR-0108).  An endgame refines its samples to its sample tolerance, about 1e-13, and did so through the tracker's corrector with AMP criteria B and C, which in double refused to take a second Newton step toward that tolerance at condition numbers as low as 25, though Newton in double reaches it.  The endgame then did the rest of the path in multiple precision, so a path stayed in double only if its samples happened to arrive accurate enough.  Refining at a fixed time now runs Newton and lets convergence decide (C++ `Tracker::RefineAtTime`, which replaces the tolerance-taking `NewtonCorrect`); a refinement that does not converge still raises precision, which is what carries a tight `final_tolerance` to the digits it needs.  On Katsura-8 with the default power-series endgame, 246 to 256 of 256 paths now finish in double instead of 38 to 205, in 2.1 to 2.5 s instead of 3.6 to 7.9 s on one thread, with the same endpoint accuracy; with the Cauchy endgame 255 to 256 in double, in about 3 s instead of up to 4.6 s.
- **A track ends exactly at its end time** (#617, ADR-0108).  Its time was the sum of its steps, and it stopped once that sum was within a unit of rounding of the end, returning the point there; when steps divided the interval, rounding could also leave a remainder too small to resolve, taken as a step of its own.  The last step now lands on the end time, the corrector solves there, and a remainder smaller than the precision resolves, judged by the size of the times rather than the time left to go, is part of that step.
- A fixed-precision path's `newton_residual` is the size of its last Newton step.  It was always 0.
- **Precision has one name per operation, in C++ and in Python** (#119, ADR-0111).  `Precision()` reads and `Precision(n)` changes what the object holds, right away, for every number, array and class; a copy is `AtPrecision` / `at_precision`; anything else has a name of its own.  **Renamed, with no old names kept:**

  | Was | Is |
  |---|---|
  | `SetThreadPrecision(n)` | `ThreadPrecision(n)` |
  | `scoped_thread_precision`, `scoped_mpfr_precision_options_this_thread`, `scoped_mpfr_precision_options_all_threads` | `ScopedThreadPrecision`, `ScopedThreadPrecisionOptions`, `ScopedPrecisionOptions`; new: `ScopedDefaultPrecision`, `ScopedUniformThreadPrecision` |
  | `ChangePrecision(n)` (tracker, predictor, corrector, LU solver) | `Precision(n)`; the tracker's refining form is `RaisePrecisionAndRefine(n)` |
  | `CurrentPrecision()`, `GetCurrentPrecision()` (trackers) | `Precision()`; Python `tracker.precision` (was `current_precision()`) |
  | `MultiplePrecisionTracker::SetPrecision(n)` (stored for the next track) | `Precision(n)` (rounds the tracker's state now) |
  | `StraightLineProgram::precision()`, `precision(n)` | `Precision()`, `Precision(n)` |
  | `tracking::adaptive::SetPrecision`, `tracking::fixed::SetPrecision`, their `MaxPrecision`, Krawczyk's `LargestPrecision` | `Precision(sequence, n)`, `MaxPrecision(x)` |
  | Python `bertini.precision(A, n)` (returned a copy) | `bertini.precision(A, n)` changes `A` and returns None; `bertini.at_precision(A, n)` is the copy |
  | Python `bertini.max_precision()` (the ceiling, a constant) | `bertini.max_precision_allowed()`; `bertini.max_precision(x)` is now the largest precision among numbers |
  | Python `slice.precision()`, `slice.precision(n)` | `slice.precision`, a property |
  | `ZeroDimConfig.initial_ambient_precision`; endgame `minimum_cycle`, `minimum_for_c_over_k_stabilization`, `maximum_cauchy_ratio` | `initial_precision`; `min_cycle`, `min_for_c_over_k_stabilization`, `max_cauchy_ratio` (the config digests are new) |

  A multiprecision interval's precision is set two ways: `Precision(x, n)` (Python `x.precision = n`, `bertini.interval.precision(x, n)`) rounds it outward to n digits, so that it contains what it did, and `WorkingPrecision(x, n)` (`x.working_precision = n`, `bertini.interval.working_precision`) changes only what later operations round to; both refuse 0.  It used to be only the second, under the first name.  `bertini.interval` gains `at_precision`, `at_working_precision` and `max_precision`.
- **A solver keeps its precision to itself** (#119).  `ZeroDimSolver(..., precision=n)`, `HomotopySolver` and `bertini.solve` built the solver at n digits by setting the default precision, and left it set.  The default precision is now what it was.  A track and an endgame run give back the thread's precision as they found it, too.
- **A solution comes back at the precision of its endpoint** (#656), in user coordinates as in internal ones.  User coordinates were made at the thread's precision, so a path that ended in double came back at whatever the default precision was (only 16 of those digits meant anything).  A solve can now return solutions at different precisions; to make them alike, `bertini.precision(points, bertini.max_precision(points))`.  To refine a solution beyond what its precision holds, raise it first (`bertini.at_precision`).
- **`bertini.sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `exp`, `log` and `sqrt` always build an expression** (#537, #528, ADR-0105).  They computed a number for anything that was not a node, so `bertini.sqrt(2)` was `np.float64(1.414...)` and `bertini.sqrt(2) * x` failed at the multiplication.  Now an exact number becomes its exact node first: `bertini.sqrt(2) / 2` is exact, from an `int`, a `Fraction`, an exact string, or any multiprecision number, and an array gives an array of nodes.  `bertini.symbolics.sqrt(2)` is the same function; it raised a C++ signature error.  **To compute with a number, use numpy**: `np.sin(real_mp('0.5'))` keeps every digit.  `bertini.operators` is now the symbolic vocabulary only (the nine functions, `E`, `Pi`, `I`).
- **Every float is refused where an expression is built, with a sentence that says how to write the number exactly** (#339, ADR-0105).  This was already the rule for coefficients; now the elementary functions and the operators of an expression follow it too (`2.0 * x`, `x + 0.1`, `x ** 0.5` raised Python's bare "unsupported operand type(s)").  No float is accepted, not even one that holds its number exactly, such as `2.0` or `1j`: a rule about which floats are exact would depend on rounding and on the machine.  The message names an exact spelling: `2`, `bertini.I`, `'0.1'` or `Fraction(1, 10)`, `Fraction(1, 3)` for `1/3`, `bertini.Pi` for `math.pi`.
- **`bertini.to_symbolic` replaces `bertini.coefficient` and `bertini.coefficients`** (ADR-0105): one function for a number and for an array of numbers, named for what it returns, a node.  When a float is all you have (measured data, another package's numbers), `to_symbolic(v, accept_floats=True)` takes it at its binary value, exactly; every refusal names it.
- **The in-place operators of the multiprecision numbers make a new value**, as Python's numbers do.  `a += 1` changed the number in place, so after `b = a` it changed `b` too, and a number used as a dictionary key changed under it.
- **A system read from classic text is the system Python builds, node for node** (#639).  The parser made `x^2` a general `Power` with an `Integer` exponent, and Python's `x**2` an `IntegerPower`, so the same polynomial was two trees with two digests, and a system read from a file never recalled the records of the same system built in Python.  `pow(node, node)` with an `Integer` exponent that fits an `int` builds the `IntegerPower`, in C++ and in Python (`x ** Integer(2)`) as in the parser.  A parsed system with a power has a new digest, so its earlier records are new asks, and such a system now evaluates its powers by multiplication.
- The operators of an expression take every exact number (ADR-0105): `x * Fraction(1, 3)`, `x / rational_mp(1, 2)`, `int_mp(3) * x` and `x += 1` work.  An integral rational exponent is an integer, so `x ** Fraction(4, 2)` is `x ** 2`, a polynomial term.
- **A matrix comes back from C++ as a 2-D array, whatever its size** (#566, ADR-0104).  eigenpy turned a matrix with exactly one row or exactly one column into a 1-D array, so `eval_jacobian` of one function in three variables and of three functions in one variable both had shape `(3,)`, and code that indexed `J[i, j]` broke only on the smallest systems.  Now the Jacobian is `(num_functions, num_variables)` in double, multiple precision and over intervals, and so is every other matrix the bindings return: `random_matrix`, a solver's `randomization_matrix`, `PathDataCollector.points()`, `tangents()` and `diagnostics()`, the factors and inverses of `bertini.linalg`'s decompositions, and `multiprec.precision` of a matrix.  A vector, such as what `eval` returns, is 1-D as before, and a decomposition's `solve` gives a 1-D solution for a 1-D right-hand side, as `numpy.linalg.solve` does.  **Code that reads a one-row or one-column result as 1-D has to index it as a matrix**; code that called `np.atleast_2d` keeps working, and the one-variable case it turned the wrong way round is now right.
- **Every commit has a version of its own** (#623, ADR-0101).  A build of develop reports `5.0.0.dev<N>+g<commit>`, N rising with every merge, so two builds never share a version, a package can ask for a minimum build (`bertini2>=5.0.0.dev20`), and the version names the commit.  A release tag gives the plain release.  A build from a GitHub download, which has no history to count, reports `5.0.0.dev1+nogit.g<commit>`; `BERTINI2_VERSION` sets any version outright.  Records' `computed_by` is the release being worked toward, the `X.Y.Z` of the `VERSION` file with no dev part, and `BehaviorNumber` (`5.0.0/25`), so recall still crosses commits that do not change results.
- A solve's own thread count wins over `BERTINI_NUM_THREADS` (#532, ADR-0100).  The variable overrode `num_threads`, so a program could not run one solve on a count it chose.  Now a non-zero `num_threads` is used as given; `num_threads = 0`, the default, still means "the variable if set, else every CPU", so the CLI, `bertini.solve` and solvers that set nothing behave as before.
- **The wheels carry no MPI** (#620, ADR-0099).  The Linux wheels bundled a private copy of OpenMPI, which under `mpirun` is not the MPI that mpi4py starts, so `solve(communicator=...)` from a pip wheel could not join the other ranks.  A distributed solve needs bertini2 built from source against the same MPI as mpi4py; `bertini.parallel.have_mpi()` says whether a build has MPI, and without it `solve(communicator=...)` raises `InvalidOperation`.  Python code does not change.
- MPI is a library of its own, `bertini2_mpi` (#620, ADR-0099).  The core library, the Python module and the tests no longer depend on whether MPI is on, so turning it on builds only that library and relinks the CLI.  In C++, a distributed algorithm talks to its processes through `parallel::ProcessGroup` (`Rank`, `Size`, `IsManager`, and typed `Broadcast`, `Send` and `Receive`); `ZeroDim::RunParallel` takes a `ProcessGroup&` instead of an `MPI_Comm`, and `parallel::MpiProcessGroup` makes one of any communicator.  `parallel::WorldComm()` and `bertini2/parallel/mpi_utils.hpp` are gone.
- A serial `solve()` with `BERTINI_RECORDS_DIR` set records on every MPI rank it runs on.  Only world rank 0 recorded, so the independent solves of the other ranks were not recorded.

- `PathDataCollector` collects in C++, so a solve no longer enters Python at every step for it.  Cyclic-5 on 8 threads takes 0.72 s with one on every path, the same as with no observer; the same collecting written as a Python observer takes 5.2 s.  The Python class keeps its `times()`, `points()`, `diagnostics()`, `as_dataframe()` and `len()`.  It and `SampleSequenceCollector` can be stored in an MPI solve.
- In C++, an observer written with `TypedObserver` for an event its observable never emits no longer compiles.  A fixed-precision tracker emits its events as `FixedPrecisionTracker<TrackerT>`, so an observer for `SuccessfulStep<DoublePrecisionTracker>` attached and heard nothing; the error gives the spelling, `SuccessfulStep<typename TrackerTraits<TrackerT>::EventEmitterType>`.  `SuccessfulPredict`, `SuccessfulCorrect` and `Initializing` now derive from `AnySuccessfulPredict`, `AnySuccessfulCorrect` and `AnyInitializing`, which carry no number type.
- The heaviest files of the Python bindings compile in about a third less memory and half the time: 3.2 GB where they took 5.2 GB (ADR-0004).  The bindings' Release build no longer writes debug information, which a wheel never carried (its binaries are stripped) and which cost about a gigabyte of compiler memory on each of those files; a debuggable build of the bindings is `RelWithDebInfo` or `Debug`.  And `nag_algorithms/zero_dim_solve.hpp` no longer includes the classic settings parsers: `HomotopySolver::ApplyParsedConfigs` is defined in the new `nag_algorithms/zero_dim_parsed_configs.hpp`.  Code that only includes the solver header and calls `ApplyParsedConfigs` on one of the production solver types is unaffected; code that instantiates a solver over other types includes the new header as well.
- **`final_tolerance` bounds the error of the solution you receive** (#515, ADR-0084).  The endgames judged convergence in the solver's internal, homogenized coordinates, and converting the endpoint to yours magnified the error by about the size of the point.  Convergence is now judged in your coordinates, relative to max(1, size of the point), so `final_tolerance` is a number of correct digits.  The samples an endpoint is extrapolated from are refined in the same measure, and so is the test for whether two endpoints are the same solution, which was absolute.  Large solutions take longer and use multiple precision more often.  The endgames gain `ConvergenceError()` (in Python `convergence_error()`), the number the test compares, and `endgame.accuracy_digits` of a path's metadata is derived from it.
- The power-series endgame confirms its cycle number before accepting a point (#539, ADR-0085).  It took the best-fitting candidate up to 6 and never asked whether it fitted, so a root of cycle number 7 was accepted with 6: about ten times less accurate than asked, and several times slower, because the path climbed to 70 digits or more.  It now checks every candidate up to `max_cycle_number` before accepting, and goes on if another fits far better.  `max_cycle_number` is 20 by default (it was 6) and stays a firm limit: a path that needs a larger number ends as `CycleNumTooHigh` instead of succeeding with a wrong one.  `PowerSeriesConfig` gains `routine_max_cycle_number`, `cycle_number_fit_factor` and `max_rounds_past_max_cycle_number`.  The config encoding version is `b2cfgenc/5`, so a solve recorded by an earlier version is solved again, not recalled.
- Names say which Newton operation runs (ADR-0102).  A tracker's Python method is `tracker.newton_refine(point, time)`, the same operation and name as `bertini.newton_refine`; it was `tracker.refine`, which ran a different operation from the C++ method of the same name.  That C++ method, the tracker's corrector run at a fixed time (`Tracker::Refine`), is `Tracker::NewtonCorrect`.
- **A decimal is the number it says** (#490, ADR-0103).  `0.37` in a classic input file, and `bertini.to_symbolic('0.37')`, are the rational 37/100, exact at every precision, as Bertini 1 reads them.  They were binary floats rounded at the precision current when they were read, so a 70-digit refinement of a system read at 16 digits converged to a root 1e-17 from the one written.  Systems with decimal coefficients have new digests (so nothing recorded before is recalled for them), and print their decimals as fractions.  An integer literal, and an integer string such as `'7'`, is an `Integer`, the node `to_symbolic(7)` gives; one with a leading zero (`08`) is eight, where it was read as octal and `08` failed to parse.  A decimal written with an exponent beyond 10000 is refused at once, since its exact value would have that many digits.
- **Whether a solution is real is judged relative to its size** (#637, ADR-0107).  A solution is real when its largest imaginary part is at most `real_threshold` times max(1, its size), in the coordinates that are not auxiliary, the measure its accuracy is judged in.  The threshold was absolute, so real solutions larger than about 1e7 came back complex however accurate they were.  `bertini.is_real` uses the same measure, with `tol` relative and defaulting to `real_threshold`'s 1e-8 (it was an absolute 1e-10).  Up to size 1 nothing changes.
- `newton_refine` measures a step relative to the size of the point and in your coordinates, so its tolerance counts correct digits, as `final_tolerance` does.  It was an absolute difference in whatever coordinates the system had.  `achieved` is never less than the working precision can show; it read 0.0 when the last step was exactly zero.
- The trackers' corrector and `newton_refine` share one Newton iteration (ADR-0089).  Tracking results are bit-identical.
- **Recording is opt-in** (ADR-0091).  Solves wrote `./bertini_output` by default, from Python and from the command line; now nothing is recorded until you ask, with `bertini.recording(True)`, `bertini.records_dir(path)`, `directory=` on `bertini.solve`, `record_to` on a solver, or the `BERTINI_RECORDS_DIR` environment variable, which is the command line's switch.  **A killed run resumes only if it was being recorded**, so turn recording on before a long computation.  `bertini.save` of a solve that was not recorded saves the solutions' coordinates.
- Recording a solve costs the same however much is already recorded (#385).  Every solve read the directory's whole history and rebuilt `INDEX.txt` twice, reading every earlier run each time, so by the 400th small solve in a directory recording added about 95 ms to each; it now adds about 1 ms.  `INDEX.txt` is now written only on request, by the new `bertini.records.refresh_index()`.  The readable expressions in a recorded system stop at 2000 characters, because writing shared subexpressions out in full could take exponentially long; the canonical encoding beside them is always whole.
- The power-series endgame solves for each sample's derivative with the trackers' LU solver and reused scratch.  It used Eigen's generic LU, which in multiple precision builds a temporary for every elementary operation (about 7.7 million allocations per factorization at N = 164), and a fresh Jacobian and time derivative per sample.  It now holds a `linalg::PartialPivLU` and the scratch, as the Newton corrector does, so its factorizations allocate nothing in multiple precision and use Eigen's blocked LU in double.  Results move at the level of roundoff.
- The trackers' norms allocate nothing in multiple precision.  The Newton corrector and the predictors take the Frobenius norm of the Jacobian and the norms of the condition-estimate solve and the error estimate, each converted to double at once, through Eigen's `.norm()`, which builds multiprecision temporaries for every entry: 8 allocations per entry, 215,169 for a 164 x 164 Jacobian.  `linalg::FrobeniusNorm` sums the squared magnitudes with MPFR on scratch it keeps, at the entries' precision, and rounds the square root to double; in double it is Eigen's `.norm()`.  On a 164-variable system a 16-step multiprecision track ends at the same endpoint bit for bit, and the track is about 2% faster (medians of five interleaved runs; the ranges overlap, so that is within this machine's noise).  The norms of the AMP criteria and the tracker's own `||z||` still use `.norm()`.
- Double-precision tracking factors its Jacobians with Eigen's blocked `PartialPivLU`.  The trackers' own LU solver is a scalar loop, written to allocate nothing in multiple precision, and in double it gave up Eigen's cache blocking and vectorization: 1.8 to 7 times slower than Eigen's at N = 100 and 164.  `linalg::PartialPivLU<complex_dbl>` is now a specialization over Eigen's, with the same interface and the same partial pivoting; multiple precision is unchanged.  A whole double-precision track of a 164-variable system takes 0.27 s instead of 1.78 s (medians of seven interleaved runs), with the same steps and an endpoint within 5e-15 of the old one: the factorization rounds in a different order, so double-precision results move at the level of roundoff.
- Multiple-precision tracking factors its Jacobians 2.5 times faster.  A profile of a 164-variable homotopy at 20 digits put 95% of tracking time in the LU factorization, whose trailing update did all n^3/3 multiply-subtracts although the Jacobian is about 26% nonzero.  The update now skips every product with an exactly zero factor, which leaves every other entry as it was; the elimination runs under Boost's `assume_uniform_precision` policy (new guard `ScopedUniformThreadPrecision`), since every entry of the matrix has one precision; and each multiply-subtract is four MPFR products at that precision, not a correctly rounded `mpc_mul`.  Tracking that system from t = 0 to 0.5 at 20 digits takes 9.9 s instead of 24.5 s (medians of three interleaved runs), with the same 30 steps and an endpoint within 1e-19 of the old one: the products are rounded one by one, so multiple-precision results move in the last few bits.
- Evaluating a system's Jacobian in multiple precision no longer allocates a number per entry.  Each block writes its Jacobian straight into its rows of the system's (it wrote into a new matrix that was then copied), the straight-line program assigns its outputs into the caller's storage (it returned each by value), and `Precision` rounds a number only when its precision changes (Boost's rounds every time).  On a 164-variable homotopy, Jacobian evaluation was 7% of multiple-precision tracking time, more than half of it allocation and copying; tracking from t = 0 to 0.5 at 20 digits takes 8.41 s instead of 8.93 s (medians of five interleaved runs), with an endpoint identical in every digit.
- Tracking evaluates a system's straight-line program once per point, not twice.  The program computes the functions, the Jacobian and dH/dt in one pass, but every call handed it the point again and that marked its outputs stale, so each predictor stage, which asks for the Jacobian and then dH/dt, ran it twice, and the corrector, which asks for the functions and the Jacobian, ran it twice too.  The program's memory now writes an input only when it differs bit for bit from the one it holds (so a zero of the other sign is a new input, as a branch cut needs; a NaN always is), keeps a separate flag for its double and its multiple-precision outputs, and marks the multiple-precision outputs stale when its precision changes.  Results are bit-identical.  On one thread, the time of a run (its setup included) fell 34% for a dense quadratic system in 20 variables, 23% for Katsura-12 and 24% for cyclic-7, tracked with adaptive precision; 17% for Katsura-12 at a fixed 20 digits; and 2% for a 164-variable homotopy whose time is mostly LU factorization.
- The singular values of the Jacobian at each endpoint of a zero-dimensional solve (`EndgameMetaData::singular_values_internal_coords`, and the condition number taken from them) are computed without Eigen's generic SVD in multiple precision, which allocated a multiprecision temporary for nearly every scalar operation and took 8.4 ms per endpoint at 11 x 11 and 16 digits.  An endpoint the endgame finished in double precision is measured in hardware double; one at higher precision is measured at its own precision by `linalg::SingularValues`, one-sided Jacobi rotations on a workspace that allocates nothing per call (5.85 million allocations for Eigen's at N = 30).  The values differ from before at the level of roundoff: over 600 endpoints of four systems, by at most 4.5e-15 of the largest singular value, and the condition numbers by at most 1.1e-14 of themselves.  At 11 x 11 the multiple-precision SVD is 6 to 7 times faster than Eigen's at 16 to 50 digits, and the double one 180 times faster than Eigen's at 16 digits.  Whole solves on one thread took 23% less time for Katsura-8, 8% for cyclic-5 and 28% for a dense quadratic system in 7 variables.
- Adaptive-precision tracking finds the digit counts its step-size rules need without MPFR's `log10` on almost every step.  The counts are ceilings of logarithms of the step sizes and the time left (`MinDigitsForStepsizeInterval`, and rule B's credit for the smallest step), and MPFR's `log10`, which runs an AGM, was 14% of tracking time on cyclic-7 while the path was in double precision.  Each ceiling is now taken from a double `log10` when that is farther than 1e-9 from an integer (the two differ by less than 1e-12, so the ceiling is the same), and otherwise computed by MPFR as before, remembering the last such value per thread, since the default largest step, 1/10, recurs.  Every digit count is the integer it was, so precisions, steps and endpoints are bit-identical.  Tracking from double precision on one thread took 16% less time for cyclic-7 and 14% for Katsura-12.
- Multiple-precision linear solves after an LU factorization (the trackers' predictor and corrector, and the power-series endgame's derivatives) substitute with the factorization's own multiply-subtract, four MPFR products on reused scratch, and skip the entries of L and U that are exactly zero, as the factorization does since it was made to skip them.  Each step went through Boost's `t = l * y; y -= t` into `mpc_mul`, which computes each part of a product from exact products, and the substitutions subtracted every zero.  Like the factorization's, the results can differ in the last few bits, which a linear solve does not determine (its error is at least the condition number times the unit roundoff); step counts, precisions and endgame verdicts were unchanged in every test.  On one thread, tracking Katsura-12 at 20 digits took 8% less time, a 164-variable homotopy with logarithms in adaptive precision 5% less, and whole solves of Katsura-8 and cyclic-6 4% less.
- The midpath check and the grouping of same endpoints (for multiplicities) compare every pair of points, N(N-1)/2 comparisons, and in multiple precision each one formed the difference as a new vector and took its infinity norm with an `abs` that allocates.  They now measure each pair in double first (`algorithm::PointsInDouble`), and skip it only when its distance exceeds twice the threshold plus a margin far beyond what rounding to double explains; every other pair, and any point outside double's range, is measured exactly as before, so every verdict is unchanged.  A whole solve of Katsura-10 (1024 paths) on one thread took 18% less time; smaller solves gain little, as the comparisons grow with the square of the number of paths.
- Evaluating a system in double precision takes about a quarter less time.  The straight-line program's loop ran every instruction through one switch that also holds the transcendental functions and the variants with real operands; in double, the arithmetic of a polynomial system (complex `+`, `-`, `*`, copies and negation) now takes a short path ahead of it, with the same arithmetic, so every value is the same bit for bit.  One evaluation of the functions and Jacobian of a dense quadratic system in 20 variables took 62 us and now 44-47 us; on one thread, double-precision tracking of that system took 30% less time, adaptive-precision tracking of cyclic-7 and Katsura-12 7-8% less, and whole solves of small systems 2-6% less.
- The arm64 macOS wheels are built on GitHub's `macos-15` runners, and require macOS 15, as the Intel wheels already did.  The `macos-14` runner images were retired on 2026-11-02, and a wheel's minimum macOS follows the runner it is built on, since the Homebrew libraries bundled into it are built for that macOS.  The prebuilt macOS dependency tarballs are rebuilt on the same runners.
- **A path's metadata is named for its path: `path.metadata`, of type `ZeroDimMetaData`** (#540, ADR-0126).  It was `solution_metadata()` and `SolutionMetaData`, but it describes every path, the ones that reached no solution among them: where a path got to, how many steps it took, how its endgame ended.  `solution_metadata()` is gone, with no alias.  The name `SolutionMetaData` now means one of the five stages' structs, what grouping the endpoints found about a solution, as the entry on a path's metadata by stage says.
- **A path's cycle number is `cycle_number`, and it is None when the endgame estimated none** (#536).  `cycle_num` read 0 for every path whose endgame did not succeed, such as a path cut off as diverging, and 0 is not a cycle number: the path near its end is a power series in t^(1/c), and c is at least 1.  In Python it is `path.metadata.endgame.cycle_number`; in C++ the field is `std::optional<unsigned> cycle_number`, on `EndgameMetaData` and on the result a distributed solve sends between ranks.  A path's row in the records writes `endgame.cycle_number`, null for none.  `bertini.tracks()` and `to_dataframe()` have a `cycle_number` column of pandas' nullable integers, `<NA>` for none.  Reading `cycle_num` from Python raises an error that says to read `cycle_number`.  Bertini 1's output files still write 0 for none, because their field is always a number.
- The list of the columns of `to_dataframe` is public, as `bertini.nag_algorithm.DATAFRAME_COLUMNS`, in the order the dataframe has them, the singular values among them (#497).  `to_dataframe` drew its columns from a private list that left the singular values out.  A column holds a fact of the whole path: a total where the metadata keeps a number for each stage, and what the midpath check and the postprocessing found.  A test holds each column to its place in the metadata.
- **A path's condition number and singular values say in their names which coordinates they are in: `condition_number_internal_coords` and `singular_values_internal_coords`, beside the new `_user_coords` pair** (#645, #653, ADR-0110, as ADR-0069 did for the accuracy estimates), on `path.metadata.endgame`.  The bare `condition_number` and `singular_values` are retired: reading them in Python raises a `RuntimeError` that names both successors.  The records and the metadata's JSON are written under the new keys.  The internal singular values are now the functions' own: one per function, at the endpoint scaled to unit length in each variable group.  They were those of the patched Jacobian, one more per variable group, at the endpoint's representative on the random patch, so they depended on the patch; the patch's are exactly 1 on the conjugate patch and say nothing about the root.  `condition_number_internal_coords` is now `max(s_1, 1) / min(s_n, 1)` of them, at least 1.  A system without a patch keeps the singular values of its whole Jacobian.  The classic `main_data` file writes the internal condition number, as before.
- Setting a solver's fields by name, as `solve(settings=...)` and `update` do, no longer works out again on every call which config each field belongs to (#669).  The fields of a config class, the table of fields over a solver's configs and the observer and event classes of a module depend on classes alone, and are now worked out once and kept.  Routing a field took 0.2 ms of a small solve, 13 walks over the classes; it takes 0.03 ms.
- **`System.to_classic_input()` writes the system alone: the body of an `INPUT` section, without a `CONFIG` section** (#613).  It wrote a whole file with settings of its own, numbers typed in twice (as `ClassicWriteOptions`' defaults and as the binding's keyword defaults) that nothing kept equal to b2's.  A whole file is `bertini.classic.input_file(system, solver)`.  Passing settings to `to_classic_input` (`mptype=`, `odepredictor=`, ...) raises a `TypeError` that says so, and so does `Slice.to_classic_input` and `WitnessSet.to_classic_input`, which follow `System`.  `solver.to_classic_input(system)` is retired: it raises an `AttributeError` naming `input_file` and `to_classic_config`.  In C++, `classic::ClassicWriteOptions`, `EmitConfig`, `WriteClassicInput` and `SystemToClassicFile` are gone.
- The wheels bundle eigenpy 4.0.0 and Eigen 5.0.1, where they bundled eigenpy 3.13.0 and Eigen 3.4.0 (#559, ADR-0121).  A source build still accepts Eigen 3.4 or later, with an eigenpy built against the same Eigen.
- A build that finds no jrl-cmakemodules installed fetches its tag v2.4.0, where it fetched whatever the project's default branch held that day (ADR-0121).

### Deprecated

- `SolutionPathCollector` (#530, ADR-0095).  It is removed in 6.0, and warns with a `DeprecationWarning`.  It attaches a collector to each path's tracker from the solver's events, so on rank 0 of an MPI solve, where the paths run in other processes, it collects nothing.  Use `solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')` and read `result.paths[i].observers.steps`, which gives the same in a serial, a threaded and an MPI solve.

### Removed

- **The endgame's samples are heard by an observer, and are in no path's metadata, result or record** (ADR-0126's amendment, ADR-0131).  They are what the endgame passed through, as a track's steps are.  A caller who needs them observes the paths: `solver.observe_paths(solver.observer_types.SampleSequenceCollector, name='samples')`, and `result.paths[i].observers.samples` after the solve (C++ `ObservePaths<SampleSequenceCollector<...>>`), under any number of threads or processes.  `bertini.records.retrack(run, paths=[...], observe_paths={'samples': 'SampleSequenceCollector'})` gives them again, bit for bit, for chosen paths of a recorded run.
- **The solve-seed chain** (ADR-0130): `DeriveSolveSeed()`, in Python `bertini.random.derive_solve_seed()`, which gave each solve of a session the next seed of a chain.  No alias.  A solve derives its own seed from what it is asked (see Changed), so nothing advances a seed before a solve, and the random state holds no count of solves.
- **The result accessors on solvers** (ADR-0115): `all_solutions()`, `solutions()`, `finite_solutions()`, `real_solutions()`, `nonsingular_solutions()`, `singular_solutions()`, `infinite_solutions()`, `nonsolutions()`, `path_metadata()`, `metadata_for()`, `endgame_boundary_solutions()`, `endgame_boundary_metadata()`, `report()`, `paths`, `to_dataframe()`, `num_paths_recalled()`, `was_stopped_early()`, `num_paths_never_started()`, `records_run_id()` and `result()`; in C++ the same accessors on `HomotopySolver` and `ZeroDimSolver`, `Path`, `RecordsRunId` and `AnyZeroDim::RecordsRunIdentity`.  Read them from what `solve` returns.
- **`bertini.solve(system, homotopy=..., start=...)`** (ADR-0123).  `bertini.solve` takes a system and nothing about starts; a chain of solves is a `HomotopySolver`, which files in the records where its paths started, as this did.
- **A solver's tracker and endgame are no longer handed out** (ADR-0124): `solver.get_tracker()` and `solver.get_endgame()`, and in C++ `GetTracker()`, `SetTracker()`, `GetEndgame()`, `SetEndgame()`, `GetFromEndgame()` and `SetToEndgame()`.  Give their settings to the solver.  **This breaks serial code that worked**: an observer attached with `solver.get_tracker().add_observer(x)` heard a serial solve and nothing of a threaded or MPI one, where each path runs on a copy, so the same script collected data on one machine and nothing on another (#530, ADR-0095).  Ask for an observer on each path with `solver.observe_paths(type(x), name='...')` and read `result.paths[i].observers`.  A tracker or an endgame made alone (`track_path`, `endgame.run`) keeps its settings and hears its observers as before.
- `algorithm::classic::EndgameChoice`, `EndgameChoiceConfig` and `blackbox::type::Endgame`: the endgame is `ZeroDimConfig::endgame`.
- **`nag_algorithm.user_homotopy`**, a second name for `HomotopySolver`, and **`nag_algorithm.parameter_sweep`**, which built a homotopy and a solver for every member; a sweep is a `HomotopySolver` built once from a family's parameter homotopy.
- The command-line program's user-homotopy code (`blackbox/user_homotopy.hpp`, `MakeUserHom`, `blackbox::type::Start::User`), which the program refused and nothing reached.
- `SolveResult`, its `.answer` and `.solver`, and `SolveResult.from_solver`.  A zero-dimensional solve returns a `ZeroDimResult`.
- The `group=`, `merge_multiplicities=` and `user_coords=` options of the point getters, with the getters: `point.group(g)` gives one variable group's coordinates, the paths are the unmerged view, and `path.endpoint_internal_coordinates` is the endpoint in the solver's coordinates.  `to_dataframe` keeps its options.
- `System`'s explicit and implicit parameters, which nothing evaluated: `AddParameter(named expression)`, `AddImplicitParameter`, `AddImplicitParameters`, `NumImplicitParameters` (ADR-0112).  A parameter that is a function of the path variable is a named expression (`bertini.Named`); a parameter of the system is added with the new `AddParameter(variable)`.
- The classic keyword `implicit_parameter`, which Bertini 1 does not have.  Write `parameter p;` with no defining line.
- `Slice.add_to(system)` (C++ `Slice::AddTo`): write `system.add(slice)` (C++ `system.AddSlice(slice)`) (ADR-0113).
- `bertini.system.make_homotopy` and `bertini.system.make_moving_homotopy`: write `bertini.nag_algorithm.straight_line_homotopy(target, start, gamma=..., projectivize=False).homotopy`, with `fixed=` for rows that are held.  The bindings beneath it are `make_straight_line_homotopy` and `make_straight_line_homotopy_with_fixed_rows`, which take a `bertini.system.Gamma`.
- A gamma that is an expression with variables in it.  Gamma is a number: an exact number, a multiprecision number, or an expression in numbers alone, which is evaluated at the maximum precision.
- `+` on two slices, which concatenated them: write `top & bottom` (ADR-0113).  A `Slice` has no `+`.
- `bertini.coefficient` and `bertini.coefficients`: use `bertini.to_symbolic` (ADR-0105).
- `bertini.multiprec.sin`, `cos`, `tan`, `asin`, `acos`, `atan`, their hyperbolic forms, `exp`, `log` and `sqrt` (ADR-0105).  Use numpy's, which keep every digit and give a `real_mp` for a `real_mp` (these gave a `complex_mp`); the names build expressions in bertini.  `multiprec.abs`, `arg`, `real`, `imag`, `conj` and `polar` stay.
- The hyperbolic functions `bertini.sinh`, `cosh`, `tanh`, `asinh`, `acosh` and `atanh`, which had no symbolic form and only computed numbers (ADR-0105).  numpy's `np.sinh` and the rest work on multiprecision numbers.  `bertini.operators` no longer carries `abs`, `arg`, `real`, `imag`, `conj`, `round`, `sum`, `norm` and `is_real`; they stay at the top level, as `bertini.real` and so on.
- `solution_index` in a path's metadata (#543).  It always equaled `path_index`, the position of the path's endpoint in `all_solutions()`, and it was never a position in `solutions()` or the other filtered lists: used there, it picked the wrong root without an error.  Bertini 1 numbered solutions in the order workers returned them, apart from the paths; b2 stores every result at its path's index, so the two numbers could not differ.  Reading it from Python raises an error that says to read `path_index`.  The metadata's JSON no longer holds it, and Bertini 1's `main_data` file writes the path index in its place.
- Intel macOS wheels (ADR-0080).  b2 5.0 is not built or tested for Intel Macs; the 4.0.x Intel wheels stay on PyPI.  Homebrew, whose libraries the macOS wheels bundle, no longer provides prebuilt current versions for Intel Macs, so every Intel build compiled its dependencies from source, and the Intel wheels required macOS 15 regardless, which left out the older machines they were meant for.
- The thread's `std::mt19937` engine and `ThreadEngine()` (ADR-0077).  Every draw comes from the `b2rand/1` draw stream (ADR-0044), and nothing in the library drew from the engine, so no result changes; a second piece of random state was a trap for anyone saving the state.
- In C++, `EGBoundaryMetaData` and the stateful `MidpathChecker` (ADR-0126).  The point at the endgame boundary is `path.tracks.pre_endgame.endpoint`; `PostProcessMidpath` is one check, a function that holds nothing.  The flat names of a path's metadata are gone as well, with no aliases: read them from the stage (`path.metadata.endgame.cycle_number`, `path.metadata.solution.multiplicity`).
- Python 3.10 and 3.11 (ADR-0121, ADR-0122): b2 5.0 has no wheels for them and `requires-python` is `>= 3.12`.  b2 needs numpy 2.5, the first numpy that lets its complex types define `.real` and `.imag`, and numpy 2.5 needs Python 3.12.  Python 3.10 reached its end of life in October 2026, and eigenpy 4 is not built for it.

### Fixed

- **A solve's random gamma was drawn only in the first quadrant** (#713): its argument was always between 0 and pi/2.  The draw of a unit at a stated precision, `RandomUnit(digits)`, took each component from [0, 1), where the draw at the default precision took it from [-1, 1], and gamma is drawn at the maximum precision.  It has been so since 3.0.0.  The gamma trick held (the gammas that make a path meet a singularity are finitely many), but the draw was not the documented one.  A draw at a stated precision is now the draw itself inside a `ScopedThreadPrecision`, so a unit is the same distribution at every precision (#519).  `BehaviorNumber` rose.
- **Dehomogenizing a point of a system that is not homogenized read past the end of the point** when the system had affine variable groups of different sizes: every group after the first was read at the first group's size.  The endgames' security check and post-processing's `is_finite` dehomogenize every endpoint, so an affine solve over such groups corrupted the heap or crashed.  Each group is now read at its own size.
- A random `Rational` node drew its real and imaginary parts in one expression, whose order C++ leaves unspecified, so one seed could give different nodes on different compilers.  It draws the real part, then the imaginary part (#519).
- **A NaN in a record read back with other bits on Windows**, so a recalled path whose endpoint was at infinity, whose condition number in the user's coordinates is NaN, did not equal the computed one.  A record writes a NaN as `nan` and an infinity as `inf` or `-inf`, on every platform, and reads them back as the platform's one quiet NaN and the infinity of that sign; a negative zero is `-0`.  A test reads back a row with a NaN, an infinity or a negative zero in every double field.
- The records' recall of path rows did not compile with AppleClang, which needs `template` before a member template called on a dependent value; the code reads JSON numbers with `boost::json::value_to`.
- **The adaptive-precision tracker read the order of its predictor from a member that was never written** when the tracker kept the default predictor, so the precision it chose when leaving double precision depended on what its memory held: two identical solves in one process could run a path at 20 digits in one and 30 in the other, with different points from that step on.  It has been so since September 2026.  The tracker now asks its predictor for its order where it uses it.  A test builds trackers in memory filled three ways and compares every step.  `BehaviorNumber` rose: a tracker in fresh memory used order 0 and now uses the predictor's.
- An observer at the start of a track read what the track before left on the tracker (b2#699).  `Initializing` was sent before the tracker took the new start, so it read the time, the point, the precision and the step counts of the track before; and the condition number, the error estimate, the norm of the Newton step and the step increment were the track before's until a step of the new track wrote them.  A track now forgets the latest step when it begins, and sends `Initializing` once it holds its own start.  Nothing a track computes changed.
- An endgame's run that was not entered through `Run` left this thread's precision where the run had set it (b2#699).  The endgame that is off and the power series endgame, and the adaptive drivers of the power series and Cauchy endgames, now put it back themselves, as ADR-0111 asks of an entry point.
- A solve on a group of processes read the whole-solve deadline an earlier serial solve of the same solver had left, and once that deadline had passed it began no path (b2#699).  Every solve now begins with none, and the serial solve sets its own.  Whether a solve on a group applies the budget is b2#701.
- A recall that ended with a row it could not read left set the flag that keeps the records from writing the rows being replayed (b2#699).  No later solve read it, since every recorded solve recalls first and the recall sets the flag afresh; the recall now clears it however it ends.
- The start provenance declared for one solve (`SetRecordedStartProvenance`, Python's chains and givens) was recorded for every later solve of the same solver from C++ (b2#699).  It is forgotten when its solve ends, and a number of references other than the number of paths is refused.
- A fresh double-precision tracker held step sizes that no constructor wrote, so it reported whatever its memory held, and a first track that kept its step size stepped from it (b2#699).  A tracker now begins with the first step size of its settings.
- The power series endgame's bound on the cycle number was never initialized, and a run that failed before its first estimate reported the bound of the run before (b2#699).  It is the latest run's, and 0 when that run computed none.
- A path whose endgame did not succeed reported 0 for its residuals, its accuracy estimates and its condition number in internal coordinates, which it had not computed (b2#699); a residual of 0 reads as a perfect one.  A value a path's metadata holds that was not computed is now NaN, as the condition number in the user's coordinates already was, and `==` on the metadata takes two NaNs for the same.  A track never started reports NaN for its last step size.  A path a solve never began is named by its own index, where it said 0.  In the classic `main_data` and `raw_data` files such a path's fields read `nan`.
- A random stream that had drawn nothing (`records::DrawStream`, `RandomState`) printed and compared bytes that were never written (b2#699).
- A tracker reported 0 for the latest condition number, error estimate and norm of the Newton step, and for the step increment, before the track had computed them (b2#699); a condition number of 0 or a Newton step of 0 reads as a real value.  Each is now NaN until the track computes it, in C++ (`LatestConditionNumber`, `LatestErrorEstimate`, `LatestNormOfStep`, `DeltaT`, which has a NaN part) and in Python (`latest_condition_number()` and the others).  A fixed-precision tracker computes no error estimate, so its is always NaN, and `PathDataCollector`'s condition number at the start of each of its tracks is NaN.  Nothing read these values before they were computed: no path's result changed.
- `==` on a path's metadata compared the wall-clock times, so the metadata of one path from two runs of one solve was never equal.  A time is not a fact about what was computed.  `==` on `ZeroDimMetaData`, `TrackMetaData`, `MidpathMetaData`, `EndgameMetaData` and `SolutionMetaData` is now the C++ structs' own: it leaves `time_seconds` out and compares everything else, the fields that are read-only in Python among them (the singular values, the point a failed path stopped at).
- A solve given `settings=` with a config name the solver does not have left the configs named before it changed on the solver.  The solver is now as it was, whatever the solve was refused for.
- A `UserStartSystem` read from an archive owns the system it was made for, and keeps its points.  It held a reference to a system that was gone when the read returned, and one with multiprecision points came back with none, because the load read only one of the two point containers the save writes.
- A solve restricted to some paths (`set_paths_to_track`) reported the paths it was told not to track as failures, and its report said that not all paths were resolved.  Those paths have the outcome `NotSelected` and their own count (ADR-0115).
- The printed midpath check report always said the check did not pass.  It prints what the check found.
- A path that the whole-solve wall-clock budget (`max_solve_wall_clock_duration`) cut during its track to the endgame boundary was recorded as `WallClockLimitReached` while its metadata said `ExternallyTerminated` (ADR-0126).  It is `ExternallyTerminated` in both, as that setting's documentation says.
- The samples a failed path's endgame handed back could hold a sample the endgame never computed: the endgame added the slot for the next sample before tracking to it, and when that track failed the slot stayed, holding leftover memory in double precision, different from run to run, and NaN in multiprecision.  The endgame now keeps only the samples it computed.  No successful path was affected.  Records written before are no longer recalled (`BehaviorNumber`).
- The command-line program's source said its default endgame was Cauchy, and read as if a homotopy written by the user could be run from it another way (#681).  The default is power series, as in Bertini 1, and a homotopy of your own is run from the library or from Python, with a `HomotopySolver`.
- `result.solutions` included the nonsolutions of a randomized system, which `finite_solutions()` left out.  It lists the distinct finite solutions.
- `StraightLineProgram::Precision(n)` makes the program's constants at `n` digits whatever precision the thread has.  It made them at the thread's precision and then gave them `n`, so a program moved to 100 digits on a thread working at 30 held pi to 30.  An evaluation through a `System` sets the thread's precision to the point's first, so no solve was affected; a program evaluated on its own was.
- **numpy's `.real` and `.imag` of an array of `complex_mp` are its real and imaginary parts**, arrays of `real_mp` at every digit, and so are `np.real` and `np.imag` (#307, ADR-0122); for `complex_iv_mp` they are arrays of `real_iv_mp`.  They were the complex values themselves and zeros, without a word, because numpy recognised only its own complex types; numpy 2.5 lets a type say what its parts are, and the bindings now do.  The parts are read-only copies: `a.imag = ...` raises `TypeError`.  `np.real` and `np.imag` no longer raise on these arrays, and a `Solution` no longer needs its own `.real` and `.imag`.  `np.angle` still raises, naming `bertini.multiprec.arg`, since it recognises only numpy's own complex types.
- A tracker announces Newton's running out of iterations in the corrector as `CorrectorFailedToConverge`, a new tracking event, and `CorrectorMatrixSolveFailure` only when a Jacobian could not be factored (#647).  Both trackers announced every corrector failure as a matrix-solve failure, and that is by far the most common failure on a healthy path: an `EventLog` of a path of x^2 + 1 showed fourteen of them on a path whose Jacobian was fine, where Newton had not converged in its iterations at a large step.  The handling of either failure is unchanged, and so is every result.  `CorrectorFailedToConverge` is a `TrackingEvent`, not a `MatrixSolveFailure`: an observer listening for matrix-solve failures no longer hears the failures to converge.
- `random_matrix`'s and `random_vector`'s docstrings said a real orthonormal `random_matrix` has quantized entries (±1/√n); its draw has been continuous since the fix to its columns, and they now say so.
- **What a system computes no longer depends on what it computed before** (#673).  A patch and the linear-forms (slice), products-of-linears and randomization blocks keep their coefficients at full precision and a copy rounded to the working precision.  A new one kept the full-precision digits in that copy until its first change of precision, a lower precision was reached by rounding the copy again, and a copied patch (what `System.clone()` makes) kept the full-precision digits while taking the default precision as its own.  So refining several points one after another against one system gave other last digits than refining each against a system of its own, and a clone could evaluate differently from its original and from a deep copy.  The copy is now always the full-precision coefficients rounded once to the working precision: when a holder is made, copied or loaded, and at every change of precision.  A clone, a deep copy and the original now evaluate alike, digit for digit.  And `Randomize` draws its matrix at the ceiling of adaptive precision, as the patch, slices, gamma and the start systems draw theirs, so under one seed it returns the same system whatever the default precision is; it drew at the default precision in force.  The digits of solves of patched, sliced or randomized systems, and of solves from a total-degree or multihomogeneous start system, can change in their last places.
- Every wheel carries the license texts: Bertini 2's own (GPL v3 or later, and the additional terms of its section 7), and those of the libraries it contains, with `licenses/THIRD_PARTY_NOTICES.md` saying where each library's source is and which file holds its license.  Wheels up to 4.0.0 carried no license text at all.  The package's metadata states its license (`License-Expression: GPL-3.0-or-later AND LicenseRef-Bertini2-Additional-Terms`, PEP 639) and lists the files, which install into the `dist-info/licenses/` folder; a test of the installed package checks that every text the notices name is there (ADR-0118).  In `licenses/`, the texts have plain names (`GPL-3.0.txt`, `LGPL-3.0.txt`, `MPL-2.0.txt`, `BSL-1.0.txt`), the texts with copyright lines (eigenpy, mimalloc, winpthreads, the GCC runtime exception, the Microsoft C++ runtime) are in `third_party/`, and the notices replace `dependency_licenses`, which was from 2016 and named neither MPC, FLINT, eigenpy nor mimalloc.
- The CLI page of the documentation is published.  Every release from 3.0.0 to 4.0.0 linked to it from its front page, but the docs build never copied it, so the link led nowhere; and what it said was wrong, that the thread count comes from `OMP_NUM_THREADS`, 1 when unset (it is `BERTINI_NUM_THREADS`, and every CPU the process may run on when unset).  The docs build now checks every link from one component to another, and from the landing pages, before it publishes (`tools/docs_site/check_site_links.py`), on every build, deployed or not.
- `solve(communicator=comm)` lets go of Python's GIL before its first MPI call, duplicating the communicator, and takes it back after its last, freeing the duplicate.  A rank waiting there for a rank that never came held the GIL, so nothing in Python could run: a timer (pytest-timeout), a signal handler or another thread could not report the hang or end the process.  In CI the Python MPI job, whose tests stop after two minutes, waited out its hour.  That job now also stops a test with faulthandler, whose watchdog needs no GIL, and stops `mpirun` itself after five minutes.
- A build with asserts on did not compile the adaptive tracker: a check asked the system for a precision it no longer has (ADR-0057).
- A polynomial block reported, through `Precision()`, a precision it no longer worked at: only its straight-line program followed the point it was evaluated at.
- `scoped_mpfr_precision_options_all_threads` restored the global variable-precision policy as the thread's.
- The docstring of `EndgameConfig.final_tolerance` said convergence is measured in the internal coordinates, which it has not been since #515.
- In double precision the power-series endgame lost one root of x^2 + 1 on 0.3% of seeds (#605).  When the random patch is nearly degenerate at a root, the internal coordinates are many times larger than yours, and the samples were still refined to an absolute tolerance in them: about 1e-13, which Newton's method in double could not always reach, though the error it left was along the projective ray, invisible in your coordinates.  The tolerance is now converted from your coordinates in both directions, one variable group at a time (`System::DehomogenizationErrorGrowth`), as ADR-0084 meant.  Over seeds 0 to 9,999 the failures went from 30 to none; the rescued paths are correct to 1.5e-13.  A point too large to be dehomogenized (projective variable groups, or a homotopy that is not homogenized) was also asked for an absolute tolerance, which double cannot give a point of size 10^4; it is asked for relative digits.
- The fixed-precision trackers (double, and fixed multiple precision) never grew their step size; only the adaptive one did.  Every failed step halved it for the rest of the path, so a path with a dozen early failures went on in steps of 6e-6 and ran out of its 100,000 steps: one path of x^2 + 1 on about 1 seed in 70,000, with either endgame (#605).  After `consecutive_successful_steps_before_stepsize_increase` successful steps in a row the step is multiplied by `step_size_success_factor`, up to `max_step_size`, as the settings always said.  Those paths now succeed in about 125 steps, and cyclic-6 in double takes 0.65 s instead of 2.55.
- Each path's endgame tracks on the conjugate patch at its boundary point, `conj(X/|X|) . x = 1` in each patched variable group (#651, ADR-0109).  The random patch, drawn once for all paths, can be nearly degenerate at a root: then the root's internal coordinates are many times yours and the internal path has a pole inside the endgame, which no extrapolation can see past.  On patches more than 400 times degenerate that still lost a path of x^2 + 1 on 1 seed in 40,000 after the two fixes above; it now loses none in 200,000, with either endgame.  The endpoint and the path's latest point are handed back on the system's own patch, as before; systems without a patch are tracked as they are, and a real path stays real.  What the endgame measures internally is now on the path's own patch: `endgame.accuracy_estimate_internal_coords` is relative to a point of length 1 (it was to the random patch's representative), and an observer of the endgame's events sees its points on that patch.  cyclic-5 and cyclic-6 find the same solutions in the same time.
- An endpoint's condition number depended on the random patch (#645, ADR-0110).  It was measured on the homogenized system at the endpoint's representative on the patch, which is large where the patch is nearly degenerate at the root: for x^2 + 1 it ranged from 1.02 to 8155 over seeds 0 to 1999, at the same two roots, and a simple root of (x - 10^6)(x + 1) reached 6.1e7, near the threshold of 1e8 above which an endpoint is called singular.  It is now measured as the conjugate patch at the endpoint would measure it, at the endpoint scaled to unit length in each variable group (`System::UnitRepresentative`), where the patch adds singular values of exactly 1: `endgame.condition_number_internal_coords = max(s_1, 1) / min(s_n, 1)`, with s the functions' own singular values.  x^2 + 1's is 2 on every seed, cyclic-5's 70 solutions have two values, 14.7 and 52.8, one per symmetry class (they had 8.28 to 1.42e5), and cyclic-6's range from 49 to 628 (11.2 to 3650).  No singular verdict changed on the systems measured.  A system without a patch is measured as before.
- The Cauchy endgame judges whether a loop closed relative to the size of the point (#649): its start and target must agree to the tracking tolerance times max(1, the size of the first), not to the tracking tolerance absolutely, which judged the same closure 1000 times more strictly where the internal point had size 1000.  When they do not agree as tracked, both ends are refined to the tolerance the endgame's samples are refined to (it was `final_tolerance`, absolute in the internal coordinates), and a refinement that falls short is handled as a sample's is (ADR-0108): in adaptive precision the precision rises, every sample together, and the circle is tracked again; in fixed precision the ends are compared as Newton left them, and the path goes on.  The result of those refinements used to be ignored in both.  Since the endgame tracks on the conjugate patch (ADR-0109), where the samples have unit length, no outcome changed on the systems measured (cyclic-4 to 6, a triple root, the singular reference system, a root of size 1000; double and adaptive); the difference is for systems tracked in the user's own coordinates.  The mid-path check compares start points relative to their size too, as it already compared the endpoints beside them.
- A sample refinement that falls short no longer ends a path (ADR-0108's model, applied to every refinement of the endgames).  In fixed precision the power-series endgame ended the path with `FailedToConverge` when Newton could not refine a sample to its tolerance, while the Cauchy endgame went on with the sample as Newton left it; both now go on, and the convergence test, in your coordinates, judges the approximations.  (In adaptive precision a shortfall raises the precision, as before.)  Refining all of an endgame's samples also stopped at the first shortfall in fixed precision, leaving the rest unrefined; it refines them all.  In double at `final_tolerance` 1e-14 (power series): x^2 + 1 kept every path over seeds 0 to 1999 (227 of 4000 had ended `FailedToConverge`), cyclic-5 all 350 of its finite roots over five seeds (214 had been lost) and cyclic-6 all 312 over two (186 had been found); a path that still cannot meet the tolerance ends by the convergence test, as `MinStepSizeReached`.  At the default tolerance only cyclic-4 changed: 10 of its 13 `FailedToConverge` paths succeed.
- `ZeroDimSolver`'s docstring said the default endgame is Cauchy; it is the power series (ADR-0058), and its example, which said so too, sat behind a `::` that made it a literal block, so it was never run (#648).  It runs now, and solves its system.  The two examples in `to_symbolic`'s docstring, behind a `::` the same way, run too.
- The multiprecision numbers do arithmetic with a Python int of any size, on either side, exactly.  `int_mp(3) + 5` and `rational_mp(1, 3) + 1` were TypeErrors for every int, and `real_mp` and `complex_mp` raised OverflowError in `+ - * / ** == !=` and the orderings for an int of 2**31 or more.  A comparison with an int is exact: boost's rounded the int to the current precision, so `real_mp(2**70) == 2**70 + 1` was true at 16 digits.
- An integer power with a negative exponent, `x**-2`, reported a degree of -2 in `x` and 0 in every other variable, as if it were a polynomial there; it reports -1 (not a polynomial) in every variable, as a general power with a negative exponent always did (#639).
- `int_mp(2) ** -1` killed the interpreter (the exponent became a huge unsigned power); it is a ValueError that names `rational_mp`.  `real_mp(-1) ** (2**70 + 1)` was `+1`: an exponent past a C int is taken exactly (`mpfr_pow_z`, `mpc_pow_z`), not rounded to the current precision.
- `Node.subs` read an int as a C int (OverflowError from 2**31) and took a float silently; it takes the values every expression takes, by the same rule (ADR-0105).
- `real_mp`, `complex_mp` and the `Integer` node take a numpy integer, exactly, and `real_mp` and `complex_mp` a numpy float; `complex_mp(2**60 + 1, 0.5)` rounded the int through a double.  The `Complex` and four-int `Rational` nodes take ints of any size; `IntegerPower(x, 2**31)` says the exponent must fit a C int.  An argument a constructor cannot take is refused in a sentence, not with Boost.Python's list of signatures.
- `from_sympy` read a sympy `Float` from its decimal text at the current precision, which rounded when that was below the Float's own; it is the binary number the Float holds, exactly (ADR-0105).
- A negative power is a constant in the variables its base does not contain: `x**-2` has degree -1 in `x` and 0 in `y`, as `sin(x)` and `x**(1/2)` do, and a negative power of a constant (`2**-1`, `pi**-1`) is a coefficient, so `2**-1 * x` is a polynomial of degree 1.  Both were -1 ("not a polynomial") in every variable, from Python and from the classic parser alike.
- A refusal of a large float names its decimal (`'1e+23'`), not its binary value (`99999999999999991611392`), and a float32 is shown and spelled as numpy prints it.
- The degree of a power too large for an int wrapped around (`x**(2**40)` reported degree 2**31 - 1 and called itself a polynomial; `(x**2)**(2**30)` a negative degree); it raises `NotSupported`.
- `to_symbolic('1/0')` made a node with a zero denominator, and `'4/2'` an unreduced one, a different node from 2; a string fraction is read in lowest terms and a zero denominator refused (`ZeroDivisionError`), in Python and in the `Rational` node's C++ string constructor.  `'1.5/2'` and digits of other scripts are a ValueError in a sentence.
- An integral rational is the `Integer`: `to_symbolic(Fraction(4, 2))`, `Decimal('2')` and `'4/2'` are the node 2, and `x ** Rational('4/2')` and the parser's `x^2.0` are the `IntegerPower` `x**2`.  `to_symbolic` takes a `decimal.Decimal` as the decimal it says, and refuses a NaN or infinite multiprecision number.
- `rational_mp ** n` for an int `n` (it was a TypeError); `rational_mp(1) / 0` is a ZeroDivisionError, not a RuntimeError.  `real_mp` and `complex_mp` compare with an `int_mp` exactly, as with an int.  `complex_mp(2) < 3` overflowed the stack; complex numbers have no order, a TypeError.
- `int_mp`, `rational_mp` and their hashes agree with `==`: `hash(int_mp(5)) == hash(5)`, so they work as dictionary keys beside ints.
- `complex_mp(np.int64(3), 1)` and `Node.eval(x=2**53 + 1)` (or a numpy int, or a Fraction) take the int exactly; `eval` rounded it through a double or refused it.
- `straight_line_homotopy(..., gamma=...)` takes a gamma by the expression rule: a Fraction or a numpy int is exact, a float refused in a sentence (they reached the C++ signature).  `s += array` adds entry by entry, as `s + array` does.  `np.sin` and the others apply to an object array of expressions.
- `2 ** x` raised TypeError: an expression had no reflected power.  It is the node the classic parser reads for `2^x`.
- An integer of 2**31 or more overflowed wherever it became part of an expression (#638): `to_symbolic(2**31)`, `x + 10**12`, `Integer(10**12)`, and since #628 an integer string such as `'1000000000000'`.  It is exact at any size, as the classic parser reads it.
- `real_mp(0.1)` raised a C++ signature error (`complex_mp(0.1)` worked), and `real_mp` and `complex_mp` raised `OverflowError` for a Python int of 2**31 or more; both take any float and any int.  `np.array([1 + 2j]).astype(complex_mp)` had no cast; it keeps each double's value, as the cast from `float64` does.
- `bertini.to_symbolic(int_mp(3))` (formerly `coefficient`) raised a C++ signature error, and a `rational_mp` became a binary `Complex` rounded at the current precision; they are the exact `Integer` and `Rational`.  `x ** Fraction(1, 2)` silently took a float exponent, through `Fraction.__rpow__`; it is the exact `Rational` (ADR-0105).
- `System.eval_jacobian` and `eval_time_derivative` take the points `eval` takes, an array or a list of `complex_mp` with or without a time, where they raised Boost.Python's `ArgumentError` (#556).
- A solve on a part of a split MPI communicator that does not contain world rank 0 hung: it asked the world, not its communicator, which rank was in charge, so no rank was (#620).  A solve now asks only its own processes, so each part of a split world can run a solve of its own.

- The Cauchy endgame goes around its circles, not their chords (#542, ADR-0098).  It tracked each arc between sample points as a straight line in t, which dips toward the singular endpoint (to r/2 at the middle of a 120 degree chord), where the Jacobian is worse conditioned.  It now tracks the circles on the log-polar homotopy H(x, c + e^w), where a circle is a straight segment, with a copy of the path's tracker whose steps come from the endgame's own settings (at most min(|log sample_factor|, pi/n) in w; the first the path's latest step over the radius).  On a multiplicity-35 point (the (7,5) rhodonea), a Cauchy solve took 2.5 s instead of 10.9 s, and 1 of 48 paths needed 30 digits instead of 33; Katsura-6 0.34 s instead of 0.47 s, cyclic-5 3.75 s instead of 4.84 s; the same verdicts, cycle numbers and accuracy.  The path's observers hear the circles, in t; the path's step counts and `max_precision_used` include them.  Results of the Cauchy endgame change: the circles take more and safer steps (in the reference solves, failed steps fall from 11, 0, 11, 10, 1, 9 to 0, 0, 1, 0, 1, 1), and a divergent path may now be reported as `GoingToInfinity` rather than `SecurityMaxNormReached`, the tracker's truncation catching it while it goes around.
- Evaluating a system leaves the precision of its caller alone (#572).  A system evaluates at the precision of the point it is handed, and doing so used to change the precision new numbers were made at: every evaluation at another precision left the thread's precision there (`default_precision()` still read the old value while new numbers came out at the new one), and the first use of a system, which compiles it, wrote the process-wide default.  The default precision and the thread's precision are now what they were, after `System::Eval`, `Jacobian`, `TimeDerivative` in every number type, after `NewtonRefine`, and after a Krawczyk test; and what an evaluation returns does not depend on the precision in force around it.  `scoped_thread_precision` is the guard that does it, for any code that works at a precision of its own.
- A power whose exponent depends on a variable is differentiated in its exponent too: `d(u^v) = v u^(v-1) du + u^v log(u) dv`.  The second term was missing, so the Jacobian of a system holding `2^x` or `x^y` was wrong in every entry that differentiates such an exponent (`d/dx 2^x` was 0).  Polynomials, roots and every power with a constant exponent were never affected.
- Evaluating a system at "the point already set" when none has been set raises instead of crashing (#412).  `System::Eval<T>()`, `Jacobian<T>()` and `TimeDerivative<T>()` (Python: `sys.eval()`, `sys.eval_jacobian()` with no point) read past the end of an empty vector, a segmentation fault, when no point had been set in that number type; a point set as `complex_mp` is not a point set as `complex_dbl`.  They throw `std::runtime_error` (`RuntimeError`), "no point has been set for this number type".
- A straight-line program asked for values in one number type after being evaluated in another evaluates in the type asked for (#412).  Its memory recorded "evaluated" without recording in which type, so `GetFuncVals<complex_mp>()` after an evaluation in `complex_dbl` at newly set values returned the outputs of an earlier evaluation.  `System` always evaluates and reads in one type, so no solve was affected; direct users of `StraightLineProgram` were.
- `System.eval_jacobian` and `System.eval_time_derivative` in Python take a list or tuple for the point, as `System.eval` does (#367); they raised an argument error quoting C++ types.
- `int_mp` and `rational_mp` construct from a Python int of any size, and `int()` of them is exact at any size.  The constructors were bound as taking a C `int`, so `int_mp(2**31)` raised `OverflowError` and the way through was `int_mp(str(n))`; and `int(n)` went through decimal digits, which CPython refuses beyond 4300 of them.  Both directions go through the integer's bytes.
- A refused assignment into a numpy array of `real_mp` or `complex_mp` leaves the entry as it was (#412).  The guard that zeroes a slot before an assignment (ADR-0006) did not put the old value back when the assignment failed, so `a[0] = "oops"` raised and also left `a[0]` equal to zero.
- `WitnessSet.get_point(i)` one past the last point raises `IndexError`; it read past the end and crashed (#592).
- `System.add_linear_forms_block` and `add_products_of_linears_block` refuse a coefficient matrix with the wrong number of columns (#593).  A release build accepted it and evaluated it to a wrong value.  A block for another number of variables than the system has is refused when it is evaluated; it read past the end of the point.
- An error while a path is tracked no longer ends the process or loses the other paths (#552, #553, ADR-0092).  An exception on a worker thread, such as one raised by a Python observer, ended the process; on one thread it left `solve()` with every path lost; under MPI the other ranks waited for ever.  Now an arithmetic error, such as an overflow, fails only its path, and the solve goes on.  Any other error stops the solve: paths in flight finish, finished paths are kept as after Ctrl-C, and `solve()` raises the original exception, with its traceback, the same one on any number of threads.  Under MPI every rank raises.  The command-line program prints the error and returns 1.
- An observer that raised left the object it watched broken: observers added or removed afterwards had no effect, and a removed one was still called.
- `solve(communicator=...)` on a single rank solves.  It tracked no path and returned empty solutions, without an error.
- A solver that solves again starts from nothing.  A path the second solve did not reach, because it was stopped, showed the first solve's result.  A path tracked again after a crossing no longer inherits the first try's highest precision.  So records made before are not recalled.
- The solve report gives the reason a path failed before its endgame.  It counted every such path as `NeverStarted`.
- Recall no longer returns answers this version of bertini would not compute (#420, ADR-0090).  A recorded solve now names the library version, and a number that is raised whenever numerical behavior changes within a version; records made before this are not recalled, though they can still be read.
- Solves that differ only in `path_truncation_threshold` are recorded as different.  The setting was missing from a run's identity, so the second was answered with the first's results.
- `bertini.linalg.solve` and `lstsq` take a multiprecision operand with a double one, or a real one with a complex one (#511).  The other operand is converted exactly and the solve runs in multiple precision; it raised `ArgumentError`, which a caller's `except` read as "no step", silently.
- A tracker refines a point from Python (#511): `tracker.newton_refine(point, time, tolerance=None, max_iterations=None)`, with the tracker's settings as defaults, and returns what `newton_refine` does.
- Settings stored as exact fractions (step sizes, step-size factors, the homotopy's times) are set exactly from Python.  `max_step_size='0.1'` stored one tenth rounded to the session's precision, so a run's recorded identity depended on that precision, and `'1/10'`, the spelling the error message recommends, was refused.
- Two processes storing the same definition in one records directory no longer collide.  They shared a temporary file, and the one that renamed it second could fail.  On Windows they could still fail now and then (#596): a writer gave up when it could not rename its finished file into place, though another program, such as a virus scanner, may hold a file just written for a moment; it now retries for up to two seconds while no copy is in place.  And a writer that found the definition already stored could fail to read it back, about once in 1000 such reads: in the moment after another writer's copy appears, the handle that writer renamed it through is still open, and a read that did not allow the file to be renamed or deleted was refused.  A definition is now read with that allowance, and a read refused because another program holds the file is retried for up to two seconds.  Writers making the same new folder at once no longer fail either, and a definition whose temporary file could not be written is refused rather than stored empty.
- The multiprecision LU solver the trackers use allocates nothing in a factor and solve; it made 3.2 million allocations per factor and solve at N = 164, where it was documented as making O(1).  Four operations allocated inside MPC or Boost and are replaced: each product was formed in place (`t = a; t *= b`, 2 allocations per multiply-subtract, O(N^3)), now `t = a * b`, the same correctly rounded value; the pivot search used `abs` (12 per call), now the squared magnitude formed by MPFR on preallocated storage, which orders the candidates the same way; each pivot's reciprocal and each back-substitution used `mpc_div` (12 per call), now a reciprocal formed as conj(z)/|z|^2 and stored, which Solve multiplies by; and the health check of the factors built multiprecision temporaries (about 16 per diagonal entry), now done on preallocated storage with its thresholds cached per precision.  A multiprecision tracking step on a 164-variable system is 22% faster for the first change and 4.7% faster again for the rest (interleaved runs, ranges not overlapping).  The reciprocal is not correctly rounded as `mpc_div` is, so multiprecision results move in the last few bits: at most 3.5e-19 at 20 digits over a 16-step track.  A new test requires a factor and solve to allocate nothing, the LU is checked against Eigen up to N = 164 (it was 100), and the opt-in LU benchmark (`BERTINI2_BENCH`) now times double as well, at 20 and 40 digits, with allocations per call.
- Pickling or copying a solution's metadata in Python keeps every field (#521).  It went through the fields that can be set, so the two read-only ones, `singular_values` and `latest_path_point`, came back empty.  A class that writes itself exactly (`to_json` / `from_json`) now pickles and copies through that.
- A `HomotopySolver` solve's ask names its start points (#498).  It named the homotopy, target, settings and seed but not the given start points, so with recording on a second solve of the same homotopy from different start points was the same ask, and was answered from the record of the first: it silently returned the first solve's endpoints.  The ask's `start` slot now names the start points, by the run and the indices they were taken from, or else by a digest of their exact values (`StartSystem::GivenStartIdentity`).
- `from bertini.nag_algorithm import *` and `from bertini.multiprec import *` work, and so does the same import of `bertini.tracking.observers.amp`, `.double` and `.multiple`.  Each module's `__all__` listed names the module does not have (`moving_homotopy`; the elementary functions that left `multiprec`; private names of the bindings), so the import raised `AttributeError`.  A test holds every module's `__all__` to names the module has.
- Differentiating an expression differentiates each distinct subexpression once, however many paths in the expression reach it (#505).  It used to differentiate a shared subexpression once per path, so a determinant built by cofactor expansion with its sub-minors shared took time proportional to k! -- 24 s for the three partial derivatives of a 7 x 7 determinant of quadratics, all of it paid on a `System`'s first evaluation, which builds its Jacobian.  `Node::Differentiate` now keeps each derivative for the length of the outermost call, and a Jacobian is built under one `node::DerivativeScope`, so subexpressions its functions share are differentiated once among all of them.  A node type's own rule is now `DifferentiateImpl`; a Python subclass of `Node` still overrides `Differentiate`.
- Building a sum or product no longer walks its operands (#505).  Putting the operands in canonical order asks each one's variables, multidegree and, on a tie, canonical encoding, and each answer was a walk of the operand's DAG -- of its whole expansion, for `Degree(v)` under a negation -- so building an expression cost the square of its size, or worse.  Each node now keeps a degree record, made once from its operands' records: its variables, its degree and multidegree in each variable it mentions, its total degree, and its answer for every variable it does not mention.  `Degree`, `MultiDegree` and `GatherVariables` read it.  On the Barth sextic's 50 deflated critical-point systems, the first evaluations took 121 s and take 0.6 s.  A node type's degree rule is now `DegreeImpl`; a Python subclass of `Node` still overrides `Degree`.
- **The canonicalization tie-break is a content key, and the system encoding version is `b2sysenc/3`** (#505, ADR-0073).  Operands that tie on multidegree were ordered by their whole canonical encoding, which costs a walk of the operand.  They are now ordered by a content key: the SHA-256 of the operand's own canonical encoding with each of its operands written as that operand's key -- a Merkle hash, made from the operands' keys once per node.  The first evaluation of a 7 x 7 determinant of quadratics took 24.6 s in 4.0.0 and takes 0.04 s.  Where operands tie, their order in a system's canonical encoding changes, so the encoding version moves to `b2sysenc/3` and every system digest changes: records written by 4.0.0 are asked again rather than recalled, and `System.from_canonical` refuses `b2sysenc/2` text.
- Every step a track takes is at most `max_step_size`, the first one included (#508).  A track opened with `initial_step_size` whatever `max_step_size` said, and `max_step_size` bounded only the step's growth after that, so with `max_step_size` 1e-3 and the default `initial_step_size` 1/10 the adaptive tracker took 17 steps above the maximum before reaching it: six of 0.1, six of 0.05, then halving down.  A track asked to cross a stretch of the path in small steps could cross it in one, and land on another path.  A track now opens with the smaller of the two (`Tracker::FirstStepSize`).  With the defaults, where both are 1/10, nothing changes.
- On Windows, a worker thread's exit no longer reads freed memory in an executable (ADR-0079).  Boost.Multiprecision freed MPFR's per-thread caches from a `thread_local` destructor, which in an executable ran after the thread's MPFR state had gone, and corrupted the heap.  b2's worker threads now free those caches themselves before they exit.
- A path's metadata reports a precision increase that the endgame makes between two tracks (#577).  With the power-series endgame, the default, `precision_changed` was false and `time_of_first_prec_increase` zero for a path whose endgame had moved from double to multiple precision, or the time was that of a later increase: the tracker started its next track at the new precision without announcing a change, and the recorder listened only for announcements.  It now compares each precision it sees with the last.  `max_precision_used` was always right.  The test that guards ADR-0038 (cyclic-5 paths staying in double) ran with a fixed double-precision tracker, so it could not fail; it now runs the adaptive one.
- Every endpoint of a multiple solution reports the same multiplicity (#541).  Each endpoint counted the others within the same-point tolerance of itself, so when the endpoints of one solution were strung out farther than the tolerance, its members disagreed: a multiplicity-35 root was reported as 28, 31, 34 and 35 at once, and the count of distinct solutions, which sums the reciprocals, was wrong with it.  Endpoints are now grouped: two are the same solution if they are within the tolerance or a chain of such pairs joins them, and the multiplicity is the size of the group.  `result.solution_at_point(point).paths` is that group.  In C++ the grouping is `algorithm::GroupSamePoints`.
- Matching a point against a solve's endpoints no longer crashes when some path has no endpoint (#535).  4.0's `metadata_for(point, coincident=True)` compared the point with every path's endpoint, and a path that failed or was truncated has an empty one.
- A path that starts beside a multiple root is no longer accepted before it has got there (#578, ADR-0086).  Such a path hardly moves until t is tiny, so successive approximations agreed at once, and both endgames reported success with cycle number 1 at a point wrong by as much as 0.08, which also split the root's multiplicity.  The samples showed it, by moving apart, but the estimate of c/k dropped the sign.  It keeps it now, and the power-series endgame, like the Cauchy one, accepts nothing until the estimates have settled.  `cycle_cutoff_time` moved from `CauchyConfig` to `EndgameConfig`, since both endgames use it.
- An endgame forgets the previous path when it starts a new one.  A run that failed before computing an approximation left `final_approximation()`, `previous_approximation()`, the cycle number and the error estimates of an earlier path in place, so reading them gave another path's answer.  They are empty, zero and infinite until the run computes its own.  Solvers never read them after a failure, so no solve is affected.
- The adaptive endgames retry a sample refinement in higher precision when its linear solve fails, as they do when Newton's method does not converge, and as the tracker does in both cases.  The path was given up on, with `MatrixSolveFailure`: about 1 path in 2000 to a root of multiplicity 9.
- Solving no longer crashes Python when a script has let go of the variables or expressions of a system (#584, ADR-0087).  A loop that built and solved one system after another, reusing its names, was enough.  C++ held the Python objects around the nodes, and dropped them during a solve, when Python's global lock is released.  It holds the nodes themselves now.
- An observer that returns `ObserveResult.Unsubscribe` during a solve no longer crashes Python when nothing else holds it (#584).
- A tracker built from Python keeps its system alive, an endgame its tracker, and a user start system its target (#510).  Built in a function that returned them, they read freed memory: `track_path` complained about the size of the start point, and printing the system crashed.
- The classic parser reserves whole words, not prefixes (#495).  A name that began with a constant (`pi`, `e`, `I`), a keyword or a name already declared was refused at its declaration, so `ex`, `energy`, `pivot`, `Iy` and `xy` (with `x` declared) could not be used, and a system b2 had built with such a name did not parse back from its own classic text.  A subfunction line `constantly = x;` was read as the keyword `constant`, and with `function f;` declared, a subfunction `fx = ...;` was read as the start of `f`'s definition; both are subfunctions now.  The constants, keywords and declared names themselves stay reserved.
- `System.to_classic_input()` writes the system in user coordinates (#545, ADR-0096).  A homogenized system was written with functions that used `HOM_VAR_0` and declarations that did not declare it, so its text did not parse.  It is now written as it was before homogenizing, and a patch is not written: both are internal coordinates (ADR-0013), which classic syntax does not express, and the canonical encoding keeps them.  Variable groups are written in the order they were declared, and ungrouped variables are written; a system that declared a projective group before an affine one parsed back with another variable ordering, and one with an ungrouped variable did not parse.  A system with functions added after it was homogenized has no known form in user coordinates, and is refused with `InvalidOperation`, as is its user-coordinate Jacobian.  In C++ the functions are `System::NaturalFunctionsInUserCoordinates()`.
- A multiprecision coefficient is written with every digit of its exact value (#494), in classic text and wherever a system or expression is printed.  It was written with the fewest digits that read back to it at its own precision, so text read back at a higher precision held a different number: a coefficient drawn at 30 digits came back 1.2e-33 away.  A binary number's decimal expansion is finite, and that is what is written; it reads back to the same number at any precision that holds it, and is correctly rounded at a lower one.  The text is longer: about as many digits as the coefficient has bits, for one near 1.
- The classic parser reads an exponent with a plus sign: `1.5e+3` is `1.5e3`.  A large coefficient was printed that way, and the text did not parse.
- A parse error is raised, not also printed (#545).  Every classic parser wrote the message to standard error before raising it, so a caller that caught the error still showed it, once per attempt, and the command-line program showed it twice.
- **The `bertini2` command refuses a `CONFIG` setting it does not know**, and solves nothing (#680).  A misspelled setting, or a Bertini 1 setting Bertini 2 does not have, ran an ordinary solve with the default in its place, and nothing said so: each classic settings parser passed over text that was not one of its own names.  Every unknown name is now named in one error, with the known names close to it (`'MaxStepSise' is not a setting Bertini 2 knows.  Did you mean 'maxstepsize'?`); `ParameterHomotopy` and `UserHomotopy` say what to use instead.  Text that is not a setting `name: value;`, or a setting without its `;`, is refused too.  A known setting the solve does not use, such as one for the other endgame, is allowed, as in Bertini 1, where a file keeps the settings of other modes.
- The `bertini2` command applies the adaptive-precision settings of a `CONFIG` section (#680).  `coefficientbound`, `degreebound`, `epsilon`, `phi`, `psi`, `ampsafetydigits1`, `ampsafetydigits2`, `ampmaxprec` and `maxnumprecdecreases` were read and then dropped, the solver deriving all of them from the homotopy.  Each one given now replaces the solver's, and one not given stays as the solver has it, a bound `'auto'` unless it was given a number (ADR-0116); when a section gives the coefficient or degree bound, `phi` and `psi` become `'auto'` again, worked out from the bounds in force when the solve starts, unless it gives them too.
- A `CONFIG` section's `precision` sets the precision of a fixed-multiple-precision solve (`mptype: 1`), in bits as in Bertini 1: it becomes the fewest decimal digits whose bits hold it (96 bits are 29 digits), and a solver writes its precision back in bits.  No grammar read it, so the command ran at its own default precision.  A double-precision or adaptive-precision solve ignores it, as Bertini 1 does.
- `odepredictor: 3` is Heun with Euler for the error estimate, as in Bertini 1, and the classic writer writes `HeunEuler` as 3.  It was read as Heun, the same as 1, and `HeunEuler` was written as 1.
- `starttime`, `endgamebdry` and `targettime` in a `CONFIG` section are read exactly, as decimal text is everywhere (ADR-0100): `endgamebdry: 0.05` is 1/20.  They went through a multiprecision real, which made them the binary numbers nearest the decimals.  Found by the classic writer's round trip (#613).


_______________________________________________________________________________

## [4.0.0] - 2026-10-06

The release where a solve tells you what it is doing.  Multiprecision numbers go straight onto a
matplotlib axis, every object describes itself when printed instead of giving you its address, and
a long solve reports how far it has got.  Underneath that sits a large correctness pass --
precision, endpoint classification, the classic-format round trip, path crossings, start points --
and Intel macOS wheels are built and tested again.  A seeded solve now gives the same bits however
it runs: serially, on any number of threads, or across MPI ranks.

**A major version because it breaks source compatibility.**  A `System` no longer carries a
precision, because evaluation happens at the precision of the point it is handed.
`final_tolerance` belongs to the endgame alone.  The tracker's predictor, tracking tolerance and
path truncation threshold are a config rather than bare members.  `moving_homotopy` is gone,
subsumed by `straight_line_homotopy`, which returns a record carrying the homotopy, its start and target
and the gamma actually used.  `Homogenize()` throws where it used to half-succeed.

**It also breaks quietly, which matters more**: code that still compiles can get different
answers.  The default endgame is power series rather than Cauchy, `InEGOperatingZone` changed
meaning, a system can now declare coordinates that the finiteness and realness tests must ignore,
and `function(i)` addresses the patch rows on a patched system.  The thread count is
`BERTINI_NUM_THREADS`, which defaults to every available CPU: `OMP_NUM_THREADS` no longer reaches
b2, and MPI ranks no longer default to one thread.  `set_random_seed(0)` is now an ordinary,
reproducible seed rather than a request for entropy.  Read Changed and Fixed before upgrading a
script whose answers you rely on.

**Records written by 3.x are not recalled.**  Both content encodings moved -- `b2sysenc/2` for
systems, `b2cfgenc/4` for configs -- so a record written by an older version describes a different
ask and is recomputed rather than reused.  Nothing is lost and nothing is silently wrong; it is
simply not reused.  That remains the honest outcome for as long as a record's ask does not carry
the identity of the algorithm that answered it (#420).

**A System archived or pickled by 3.x does not load in 4.0.**  What a System writes to a Boost archive changed: its precision is no longer written, and its auxiliary variable groups and auxiliary coordinates now are.  A pickle holds such an archive, so a pickled System, or anything pickled that contains one, is affected in the same way.  Rebuild the system from the code or the input file that made it.  A records directory stores its systems as JSON and is not affected.

### Removed

- **The windows DLL plumbing is no longer part of the interface** (#99).
  `bertini.windows_dll_manager` was importable, was listed in the API reference beside
  `System` and `tracking`, and put `get_dll_paths` and `build_directory_manager` into the
  `bertini` namespace on windows -- along with `bertini.p`, the leftover loop variable from
  the import-time DLL search.  It exists so that `import bertini` can find the DLLs the
  native module needs, which is nothing a caller has business with, and it is
  `bertini._windows_dll_manager` now.
- **A System no longer carries a precision.**  `System::precision(unsigned)`,
  `System::precision()` and the `precision_` member are all gone, in C++ and in Python.
  Evaluation happens at the precision of the point it is handed, so there is nothing for a
  caller to set and nothing to keep in sync -- that hand-alignment
  (`target = max(point, system, ambient); system.precision(target); ...`) was the complaint
  in #377, and refusing to evaluate on a mismatch could wedge a System outright, with no
  escape through either setter.
  The "materialized at" tag now lives with each holder of multiprecision values -- every
  block's working coefficients, the patch, the SLP's memory -- each of which returns
  immediately when already there, so `SetVariables` fans out on every evaluation for the
  cost of a few integer compares.  The elision is deliberately per-holder and not at the
  System: holders can legitimately disagree (that disagreement IS #377), and a System-level
  cache would skip the very repair such a case needs.
  There is also nothing to prepare and nothing to fan out.  Every evaluable type -- each of
  the four blocks, the patch, and the SLP -- self-aligns to the precision of the point it is
  handed, under one uniform `SyncPrecision`.  Two of them already did this independently;
  the change makes the pattern and the name uniform, and the patch had a commented-out
  assert demanding callers match its precision, which it now honours by aligning itself.
  See ADR-0057.
  **Archive format changed**: `precision_` is no longer serialized (transient evaluation
  state, which the same `serialize` already excludes elsewhere), so a System archived by an
  older build will not load into a newer one.  Boost archives carry Systems between MPI ranks
  of one run; durable storage is the records/JSON path and is unaffected.

### Added

- **A node compares by what it is** (ADR-0068).  `Variable('x') == Variable('x')` is true, and
  so is `x*y + 1 == 1 + y*x`: nodes are interned, so equal expressions are one node, and `==`,
  `!=` and `hash` now compare the node.  They used to compare the Python wrapper, which is a
  new object on every call, so two handles on the same variable said they differed.  Nodes
  work as dictionary keys and in sets, and a `VariableGroup` compares equal to a list of the
  same variables.  Comparing a node with something that is not a node is false.
- **A system that declares no variables takes the variables of the one it is combined with**
  (ADR-0068): functions with nothing said about variables can be concatenated onto, or
  blended with, a system that has them.  `AdoptVariableStructure` in C++.
- **bertini's list containers compare by value.**  `sys.degrees() == [2, 2]` is now true when
  the degrees are 2 and 2; before, every container's `==` was object identity, so it was false
  -- as was comparing two calls of `sys.degrees()` -- and a check had to be written
  `list(sys.degrees()) == [2, 2]`.  Every list container (`ListOfInt`, `VariableGroup`, the
  solution lists, ...) is equal to any Python sequence of the same length whose elements are
  equal pairwise; a solution vector counts as equal when all of its entries are.  Like
  Python's own `list`, the containers are no longer hashable.
- **Wheels for linux-aarch64** (#474).  `pip install bertini2` now works on 64-bit ARM Linux --
  a Linux VM on an Apple silicon Mac, a Raspberry Pi 4 or 5, an ARM cloud instance -- instead of
  requiring a build from source.  Every supported Python (3.10 through 3.14) is covered, and
  aarch64 is tested like the other platforms: the C++ test suite, and the full pytest suite
  inside the manylinux container for each wheel.
- **A system can say which of its coordinates are auxiliary** (#403).  Bertini judges a point by
  its largest coordinate, three times over: the tracker truncates a path past
  `path_truncation_threshold`, the endgame abandons one past `Security.max_norm`, and the solver
  calls an endpoint past `endpoint_finite_threshold` infinite.  Several standard constructions
  carry coordinates that exist for the construction rather than the answer -- a critical-point
  system in null-vector form needs a patch on its null vector, and that patch fixes a
  normalization nobody chose, so the block's direction is meaningful and its magnitude is an
  artifact.  Judged on such a coordinate, genuine solutions were declared at infinity, and there
  is no threshold that would have been right, because the quantity is not governed.
  `System.set_auxiliary_variable_groups` and `System.set_auxiliary_coordinates` name the
  coordinates the question is not about; `System.is_finite` and `System.is_real` are the
  judgements, and the system owns them, so the tracker, the endgame and the classifier stop each
  deriving their own.  Realness had the identical defect one line from finiteness and is fixed
  with it.  Nothing else changes: an auxiliary coordinate is tracked, recorded and returned
  exactly as before.  Which coordinates are auxiliary is part of the system's content identity,
  since the tracker truncates on the ones that are not -- so declaring one changes the digest and
  makes a new ask.  See ADR-0062 and the new "Auxiliary coordinates" tutorial.
- **The path-crossing verdict reaches the records** (#365).  The midpath check compares every path
  against every other at the endgame boundary and re-tracks the ones that appear to have jumped
  onto a neighbour; a path it finally gives up on has carried `crossing_unresolved` in the solver's
  metadata since this release's earlier work, but nothing persisted it.  A records directory could not be
  asked which paths were flagged, and recall brought such an endpoint back with the flag cleared --
  the one point the library could not vouch for, arriving vouched for.  Now the flag is part of the
  path record and comes back with it, and each recording solve also writes one `midpath` record
  carrying the check itself: whether it passed, how many crossings it found, how many re-tracks it
  spent.  Read them with the new `bertini.crossing_checks()` and the `crossing_unresolved` column
  of `bertini.tracks()`.  A run with no `midpath` record never reached the check -- a solve cut
  short skips it -- which is deliberately distinguishable from a run that checked and found
  nothing.  Records written before this simply lack the field, and read as unflagged, which is all
  they were ever able to say.
- **A configuration reference page: every setting there is, with its default** (#406).  There was
  no single place that answered "what settings exist, and what do they default to?".  The class
  listings name fields but no defaults, the config classes are spread over three modules with no
  index, and a handful of tracker settings are set by method and belong to no config struct at
  all, so every "here are the configs" listing misses them by construction.  The new page, in the top-level reference navigation, collects all of it and is
  **read out of the library when the docs are built**: adding a config field, changing a default or
  rewriting a field's docstring updates the page with no documentation change.  A hand-maintained
  table drifts from the code silently, which is what the issue was filed about.  The settings with
  no config struct are hand-written, in their own section, since no amount of introspecting config
  classes will find a method.
- **Ctrl-C stops a solve.**  A solve releases the interpreter lock and runs on the calling
  thread, so a keyboard interrupt was noted by CPython and ignored until the solve finished;
  in a notebook the kernel was simply trapped, and killing the process was the only exit.
  Now the solve installs a signal handler for its duration, every path being tracked notices
  the request between steps, the solve unwinds cooperatively, and `KeyboardInterrupt` is
  raised -- with the solver left exactly as the stop found it.  Finished paths stay finished
  and readable; paths in flight are abandoned and read `SuccessCode.ExternallyTerminated`, a
  value that had been in the enum, unproduced, for years; paths not yet begun stay
  `NeverStarted` and are not recorded.  `solver.was_stopped_early()` and
  `solver.num_paths_never_started()` say what happened, and the midpath check is skipped on a
  partial set rather than comparing paths that never ran.  Because the records hold every
  finished path, re-running the same solve recalls them and tracks only the rest: an
  interrupt is resumable.  Also programmatic: `bertini.request_stop()` from another thread
  stops the running solve without raising.  In C++, `bertini::RequestStop()`,
  `StopRequested()`, `ClearStopRequest()` and the RAII `ScopedStopRequest`; a bare tracker
  honours the request too, since it is the tracker that checks.  Not applied to the MPI
  solve.
- **Wall-clock budgets.**  `max_path_wall_clock_duration` on the solver (seconds, 0 = none)
  gives every path a budget; a path that has not finished when it runs out is abandoned
  between steps with `SuccessCode.WallClockLimitReached`, stamped with where it got to, and
  recorded with the budget that stopped it.  `max_solve_wall_clock_duration` budgets the whole
  `solve()` call instead: once it runs out no further path starts and any in flight is
  abandoned, and the solve reads exactly as if Ctrl-C had been pressed (`was_stopped_early()`,
  `ExternallyTerminated` / `NeverStarted`, re-tracked on recall).  The overrun is at most one
  step.  Both are plain numbers of seconds and both are off by default.  A bare tracker
  can be limited on its own: `set_max_wall_clock_duration(seconds)` /
  `clear_max_wall_clock_time()` in Python, `SetMaxWallClockTime(time_point)` /
  `SetMaxWallClockDuration(duration)` / `ClearMaxWallClockTime()` in C++.  The primitive is a
  deadline, not a duration, because an endgame issues hundreds of tracking calls for one path
  and a per-call budget would restart with each.  The budget is deliberately not part of the
  run's identity: a 60 s and a 61 s run are the same ask.  Wall-clock time is machine
  dependent; the recorded stamp is the machine-independent account.
- **A tutorial on stopping a solve and budgeting paths** ("Stopping a solve, and giving paths a
  budget", under "Solver settings & multiprecision"): Ctrl-C and `request_stop`, the stamp an
  abandoned path leaves, the per-path and whole-solve budgets, and how the recall policy reads
  an abandonment.  Doctested with budgets of a nanosecond and an hour, so it is the same on
  every machine.
- **A recall policy, in its own config.**  What already-recorded work counts as done is now
  `RecordsConfig.recall`, a `RecallPolicy`: `Nothing` tracks every path fresh (the old
  `recall = False`), `Completed` (the default) reuses completed paths and re-tracks abandoned
  ones -- except a path a wall-clock budget cut off, which is reused while the current budget
  asks no more patience than the one that abandoned it, and re-tracked once the budget goes up
  -- and `Everything` reuses every recorded outcome as recorded.  An interrupted path is always
  re-tracked.  A bool is still accepted (`True` is the default policy).  It moved out of
  `ZeroDimConfig` because the question is the same for every algorithm that records paths.
- **A path that did not succeed says where it got to.**  Its metadata now carries
  `latest_path_point`, the point the tracker was at when it gave up (in the solver's internal
  coordinates), with `final_time_used` holding the matching time -- previously a failed path
  reported a time of zero and no point.  Every path also carries `num_successful_steps` and
  `num_failed_steps`, the predictor-corrector steps over the whole path, pre-endgame and
  endgame together, so the cost of a path is visible without timing it; and
  `max_precision_used` is honest for fixed-precision solves too, where it read zero.  The
  stamp is recorded with the path and comes back on recall.  Two corrections came with it: a
  path whose endgame failed used to be handed the previous path's approximation as its
  "solution" (the accessor was stale); its solution slot is now empty, and the stamp is where
  its point lives.  In C++ the tracker exposes the tally that made this possible:
  `ResetCumulativeStepCounts()`, `CumulativeSuccessfulSteps()`, `CumulativeFailedSteps()`,
  counting across `TrackPath` calls (an endgame issues hundreds per path) until told to start
  over.
- **A tutorial on tracking an analytic homotopy** ("Tracking an analytic homotopy", under
  "Doing things manually").  Sine has no degree, so no start system exists and no count bounds
  its roots -- but a homotopy needs neither, only start points you choose.  The page tracks
  `sin(x) = 1/2` from five zeros of sine and checks the endpoints against `arcsin`, shows why
  the precision model has to be chosen rather than defaulted, and walks into a branch point at
  `sin(x) = 1` where the power series endgame reports cycle number 2 -- correct, and explained
  by Weierstrass preparation, which says an analytic family branches like an algebraic one near
  a finite endpoint.  Doctested, with a figure of the paths in the complex plane drawn from real
  tracked data, and plain about what this does not give you: no solution count, no completeness,
  and no theory for paths that run to infinity.  The neighbouring tutorial has promised this
  since it was written, and then changed the subject.
- The endgames announce every sample point they compute along a path (`ComputedSamplePoint`,
  carrying the point and its time), from both the power series and the Cauchy endgame, and a
  `SampleSequenceCollector` observer (C++ and Python, `bertini.endgame.*.SampleSequenceCollector`)
  gathers them: the sequence of points on the path at shrinking times, kept apart from the
  Cauchy loop's circle points and from the successive approximations of the root, with run
  boundaries so one collector attached to a solver's endgame can tell one path from the next.
  This is what lets a caller watch a quantity such as a Jacobian's singular values as a
  function of distance to the root instead of judging it at one point.  Every endgame run now
  announces `Initializing`; an adaptive endgame that needs a higher precision before its first
  approximation recomputes its sample window at the new precision and announces
  `SamplesRecomputedAtHigherPrecision`, so the collector drops the superseded samples as the
  endgame does, and counts every precision increase (`num_precision_increases`).  (#361, in part)
- The records archive is reloadable.  Every system and homotopy a solve records is stored as its
  exact canonical encoding (the text its content digest is the hash of); there is now a reader for
  that text: `System.from_canonical(text)` rebuilds a system from it, `System.canonical_encoding()`
  produces it, and `bertini.records.load_system(digest, directory)` fetches and rebuilds an
  archived one.  The rebuilt system's content digest equals the archived one, and that equality is
  checked on load.  Classic (Bertini 1) text plays no part in persistence.  (C++:
  `System::FromCanonicalEncoding`, `records::LoadSystem`, `node::DecodeCanonical`.)
- `SolutionMetaData.singular_values`: the singular values of the target system's Jacobian at the
  endpoint, largest first, at the endpoint's own precision -- the spectrum `condition_number` was
  already computed from and threw away.  Published raw, archived with each path record and
  restored on recall, so a caller can read a numerical rank at a tolerance of its own choosing;
  no rank verdict is baked in, because no single tolerance suits every endpoint.  (#409)
- `SolutionMetaData.crossing_unresolved`: true for a path that was flagged as crossing another at
  the endgame boundary and whose crossing re-tracking did not resolve.  Its success codes may
  still read `Success`; this flag is the per-path form of the solver's "the affected solutions
  may be wrong" warning, and it is recomputed on recall from the archived boundary data.  Also a
  column of `to_dataframe()`.  (#365)
- Python bindings for two endgame accessors that already existed in C++ but were unreachable:
  `previous_approximation()` and `approximate_error()`, alongside the already-bound
  `final_approximation()`.  Together they give the pair of successive root approximations the
  endgame's own convergence test compares, plus the infinity norm between them -- a second
  sample of the root at a known, coarser accuracy, which is what lets a caller judge how a
  derived quantity (the singular values of a Jacobian, say) behaves as the approximation
  improves, rather than thresholding it at one point.
- **Multiprecision numbers plot** (#389).  `real_mp` data goes onto a matplotlib axis as it is,
  including the calls that compute against plain floats before they draw (`hist`, `bar` with a
  float width), which previously died with a numpy dtype promotion error.  Importing bertini
  registers a units converter with matplotlib -- whether matplotlib is imported before bertini or
  long after -- so conversion to `float64` happens at the axis, which is the one place where
  dropping digits is right, and nowhere else.  Nothing about ordinary arithmetic changes: there is
  still no common dtype between `real_mp` and `float64`, deliberately, so nothing silently
  downcasts.  Image data, contour levels and marker sizes are cast explicitly with
  `.astype(float)`.  New tutorial: "Plotting solutions and paths".  See ADR-0064.
- **Every conversion out of a multiprecision number is defined** (#389).  `int_mp` and
  `rational_mp` had no `__float__` or `__int__` at all, so neither could be plotted, serialized or
  handed to any library expecting a number; `int_mp` is now usable as a sequence index too.
  `int()` of a `real_mp` truncates toward zero and keeps every digit before the point (a python
  int is arbitrary precision, so nothing is lost), and refuses NaN and infinity the way python
  does.  `bool()` of an `int_mp` or a `rational_mp` was `True` for zero, because neither type had
  a `__bool__` and python's "every object is true" default applied.
- **Printing a bertini object says what it is and where it has got to** (#99).  106 of the 188
  public classes printed `<bertini._pybertini.tracking.AMPTracker object at 0x7f3c...>` -- the
  type you already knew and an address you cannot use.  Each of them now describes itself:
  `<AMPTracker: homotopy in 2 variables, RKF45, tolerance 1e-05, adaptive precision at 30
  digits, at t=0.31 after 47 steps>`, `<PrecisionIncreased: 30 -> 40 digits, at t=0.7>`,
  `<PathDataCollector: 12 steps>`, `<PartialPivLU: 3x3>`.  A tracker's description is live, so
  printing one inside an observer callback says where the path is rather than repeating its
  settings.  Configs and metadata keep the `SteppingConfig(initial_step_size=...)` form they
  already had.  A test walks every public class and fails if one prints an address, so the next
  binding arrives with a description.  See ADR-0065.
- **A solve says how far it has got** (#359).  `paths: 61%|██████ | 39/64 [00:41<00:26] 37 ok, 2
  diverged`, riding the path events the solver already emits.  On by default, and shown only
  when it would help: nothing is drawn for the first few seconds, nothing at all when stderr is
  not a terminal, and only the manager rank draws under MPI -- so scripts, pipelines and test
  runs are unaffected.  `show_progress=False` on any `solve` is the certain silence.  Recalled
  paths are reported separately (`recalled 64 of 64 paths from the records`), since a recalled
  solve tracks nothing and has no progress to show.  Redrawing is throttled to about two hundred
  updates over the whole solve however many paths there are, which is what b1's
  `printpathprogress` was for.  tqdm is now a dependency.
- **`PathComplete` carries how the path ended**, as a `SuccessCode`, so a watcher can tally
  outcomes as they arrive rather than reading metadata that a worker thread is still writing.
  A solver also reports `num_paths()`, the count it is working through.

### Changed

- **Seed 0 is a seed** (#475, ADR-0072).  `bertini.set_random_seed(0)` and `SetGlobalSeed(0)`
  meant "draw a seed from entropy", so a script that set seed 0 to make a run reproducible got
  a different run every time.  0 is now an ordinary seed, as in numpy and Python's `random`.
  Entropy is asked for by omitting the seed: `set_random_seed()` or `set_random_seed(None)` in
  Python, `SetGlobalSeedFromEntropy()` in C++.  `set_random_seed` now returns the seed in
  effect, so the run can be reproduced from it.  The classic input format keeps Bertini 1's
  meaning: `randomseed: 0`, its default, still draws from entropy in the command-line program.
  Seed 0 is therefore the one value that does not carry between a Python script and a classic
  input file.
- **The thread count is `BERTINI_NUM_THREADS`, and it defaults to every available CPU.**
  b2 used to read `OMP_NUM_THREADS`, although it uses no OpenMP: its threads are its own
  `std::thread` pool.  That variable also sets the thread count of numpy's OpenBLAS, so one
  setting tied the two libraries together, and pinning b2 to one thread for a reproducible run
  pinned numpy's linear algebra as well.  b2 now reads `BERTINI_NUM_THREADS` and ignores
  `OMP_NUM_THREADS`.  The order is the variable if set, then the solver's `num_threads`, then
  the number of CPUs the process may run on, which on Linux respects the affinity mask that
  `taskset`, cpusets and a launcher's binding set.  That last default is OpenMP's, so threaded
  runs come without configuration.
  **MPI ranks change the most.**  A rank used one thread unless `OMP_NUM_THREADS` was set; it
  now follows the same rule as a standalone solve, `num_threads` included.  How many CPUs a rank
  may run on depends on how the launcher binds it, so several ranks on one machine can together
  start more threads than the machine has cores.  Set `BERTINI_NUM_THREADS` whenever you run
  more than one rank per machine.  A script or job file that set `OMP_NUM_THREADS` for b2
  should set `BERTINI_NUM_THREADS` instead.
- **An accuracy estimate names its coordinates** (ADR-0069).  A solution's metadata has two
  accuracy estimates, both the distance between the endgame's last two approximations of the
  root.  `accuracy_estimate` is renamed **`accuracy_estimate_internal_coords`**: it is in the
  solver's internal coordinates (homogenized, on the patch), it is what `final_tolerance` is
  compared with, and it reads as a number of correct digits.
  `accuracy_estimate_user_coords` keeps its name: it is the absolute error in the units of
  your variables, so a solution of order 1000 with six correct digits has about `1e-3`
  there.  The plain name read as the second and held the first.  It is **retired**, not
  reassigned: reading `accuracy_estimate` raises an error that names both, so no code goes on
  running with a number that changed meaning.  The dataframe column and the records key are
  renamed with it; records written under the earlier key still load.
- **Combining systems compares the variables** (ADR-0068).  `concatenate`, the homotopy
  builders (`straight_line_homotopy`, and `MakeHomotopy` / `MakeMovingHomotopy` beneath it) and
  `+` on systems now all make one check: the two systems must be over the same variables, in
  the same groups, in the same order.  The homotopy builders and `+` used to compare counts
  only, and evaluate their operands by position, so moving rows over `(y, x)` blended with a
  system over `(x, y)` were accepted and evaluated with the coordinates exchanged: `y - 3` at
  `(x, y) = (7, 11)` came out as 4.  Such a combination is now refused, and the message names
  both structures and says whether the order, the grouping or the variables differ.  Code
  that relied on matching by position has to put its variables in one order.
- **The tracker's own settings are a config** (#457).  The predictor, the tracking tolerance and
  the path truncation threshold were bare members of the tracker, each with its own setter and
  getter and no config struct.  They were therefore absent from `get_settings`/`set_settings`, from
  the settings digest, and from the generated configuration reference; `path_truncation_threshold`
  had no route through a solver at all, so the only way to change it was to reach for the tracker
  and call a method.  They are `tracking::TrackerConfig` now, so `solver.update(predictor=...,
  tracking_tolerance=..., path_truncation_threshold=...)` works, a settings bundle carries them,
  and the reference page lists them.  The methods still work and read and write the config.  The
  tracker derives what it had been caching -- the digits implied by the tolerance, the predictor
  object -- when it starts a path rather than when a setter is called, so a value set by any route
  takes effect.  In the same move `final_tolerance` lost its duplicate: it was a field of both the
  solver's `TolerancesConfig` and the endgame's `EndgameConfig`, with the solver's pushed onto the
  endgame at solve time, and it now lives only on the endgame, which is what achieves it.  No field
  name is shared by two configs any more.  Setting `final_tolerance` on a solver still works and
  reaches the endgame's config.  **Identity:** both moves change the settings text a solve folds
  in, so `b2cfgenc/4`'s registry line was edited in place -- 4.0.0 is unreleased, which is exactly
  the case ADR-0061 covers.
- **Encoding versions now count encodings, not commits: at most one per released version.**
  `b2sysenc/<n>` and `b2cfgenc/<n>` are part of the digest preimage, so moving one makes every
  existing record a different ask -- and the old "append a line, never edit one" rule made the
  number climb with development rather than with releases.  The evidence was already in the
  registry: `b2cfgenc/1` and `/2` were both minted while 3.0.0 was being developed and neither
  ever shipped, so the number claimed three encodings existed when one had ever been written.
  Now each registry line records the release it first shipped in, no two lines may claim the
  same release, and while a release is unreleased its line is edited in place rather than
  superseded; once it ships it is history and is never touched.  The consequence for a user is
  a promise the version can keep: `b2sysenc/2` means "the second encoding b2 has ever written",
  and a record names the release that wrote it.  The registry also gained a column for the
  *composition* of the settings text -- which configs a solve folds in -- because the existing
  hash could not see it: `b2cfgenc/3` and `/4` are byte-identical there, `/4` having been
  exactly a composition change.  (ADR-0061)
- **Path-crossing detection joined the ask: config encoding `b2cfgenc/4`.**  `MidPathConfig`
  decides when two paths at the endgame boundary count as the same point, and so decides which
  paths get re-tracked and what the solve returns -- but it was not in the settings text, so two
  solves that disagreed about `same_point_tolerance` were the same ask and would recall each
  other's results.  It is in the text now, appended last, since the order is extended by
  appending and never by reordering.  **Every settings digest therefore changes**: runs recorded
  by an earlier version are a different ask now and will be recomputed rather than recalled.
  The gap that let this sit unnoticed is closed too.  The golden fixture and the version registry
  both watch the encoders -- what one config struct turns into -- and neither watched the
  composition, which configs a solver folds into its settings text.  A new test pins that list in
  order, so adding, removing or reordering a config is a named failure rather than a silent
  change of identity.
- **One homotopy builder, named for the mathematics: `straight_line_homotopy`** (#371).  It
  replaces both `blend_homotopy` and `coefficient_parameter_homotopy`, which built the same
  object and differed only in gamma.  "Blend" named the implementation, a blend block, rather
  than the mathematics; and a coefficient-parameter homotopy is not a different construction, it
  is this one with gamma fixed at 1, so the second name claimed a specialization it did not have.
  `straight_line_homotopy(target, start, *, path_variable='t', gamma=None)` is
  `(1-t)*target + gamma*t*start`, with the gamma trick by default.  **Both old names are gone**:
  read `blend_homotopy(a, b)` as `straight_line_homotopy(a, b)`, and
  `coefficient_parameter_homotopy(a, b)` as `straight_line_homotopy(a, b, gamma=1)`, where the
  `gamma=1` is now visible rather than hidden in the choice of function.  `gamma` also accepts a
  plain int, so `gamma=1` needs no `Integer` wrapper.
- **The adaptive-precision error bounds are named after what they bound.**  On
  `AMPConfig`, `Phi` is now `jacobian_eval_error_bound`, `Psi` is now
  `function_eval_error_bound`, and `epsilon` is now `linear_solve_error_bound` -- in C++ and
  in Python (`phi`, `psi` and `epsilon` as attribute names are gone).  `SetPhiPsiFromBounds`
  is `SetErrorBoundsFromDegreeAndCoefficient` (`set_error_bounds_from_degree_and_coefficient`
  in Python) and `SetBoundsAndEpsilonFrom` is `SetBoundsFrom` (`set_bounds_from`).  A Greek
  letter told a caller nothing, which matters more now that a refusal invites them to set
  these values by hand.  **No digest moved**: the canonical encoding keeps the old spellings,
  because that text is a preimage rather than presentation, so `b2cfgenc` is untouched and
  every existing record still recalls.
- **Adaptive precision refuses a system that is not polynomial, instead of miscalibrating.**
  Its error bounds are derived from the system's degree, which such a system does not have,
  and the derivation used to produce a plausible-looking Jacobian bound and a **negative**
  function bound; every path then died before the endgame with
  `FailedToSelectPrecisionAndStepsize`, after precision had climbed to 290 bits.  Tracking
  an analytic homotopy at fixed precision was, and remains, fine -- the refusal names that
  way out, and the other one: supply the two evaluation error bounds yourself, which
  `bertini.HomotopySolver` now accepts as `amp_config=`.  The open question of what those
  bounds should be for an analytic system is issue #439.
- **Printing is a family of dialects, one per audience** (ADR-0059).  `str(node)` and
  `str(system)` are the Python spelling: powers as `**`.  `repr(node)` is the exact Python
  spelling: `eval` of it in the `bertini` namespace rebuilds an equal node at full precision
  (`real_mp('digits', precision)`, `Complex('re', 'im', precision)`, `Rational('p/q')`; integers
  and values a Python literal holds exactly stay bare).  `node.to_classic()`,
  `System.to_classic_input()` and the CLI write Bertini 1's spelling: `^`, and a complex
  constant as `(re+im*I)` -- the only complex form Bertini 1 reads.  The `(re,im)` pair form is
  gone from every output, and so are the two Python shims that patched around it (the `^` to
  `**` character replace in `repr`, the `(re,im)` regex in `parse.system`).  `real_mp(text,
  precision)` and `Complex(re, im, precision)` construct a value at a chosen precision.
- **The system encoding version is `b2sysenc/2`.**  Canonicalization breaks multidegree ties
  between operands on the canonical encoding instead of on printed text, and the encoder writes
  operands in that order; the encoding also carries which coordinates a system has declared
  auxiliary (#403).  Both changes land under the one version, which is the point of ADR-0061:
  a release gets one encoding, not one per change.  Records written by earlier versions carry
  `b2sysenc/1` and are not recalled; the "records read forever" promise is withdrawn until the
  identity of the algorithm itself is part of a record's ask (#420).
- **The default endgame is the power series endgame**, matching Bertini 1's documented default
  (`EndgameNum: 1`), at every choice point: the configuration default (so the CLI and a classic
  input without `endgamenum`), and the Python factories `ZeroDimSolver`, `HomotopySolver`,
  `user_homotopy`, `parameter_sweep` and `bertini.solve`.  Measured on a regeneration workload,
  the Cauchy default cost 190 s where power series takes 2.5 s, because slowly diverging paths
  are a Cauchy-specific pathology.  Cauchy remains available by explicit request
  (`endgamenum: 2`, `endgame='cauchy'`).  A solve that relied on the default is now a different
  computation, so its records are new asks rather than recalls.  See ADR-0058.

### Fixed

- **A threaded solve gives the same bits as a serial one, and a path no longer depends on the
  paths before it** (#378, ADR-0071).  Each path's random draws were already deterministic,
  but state that is not random flowed from one path into the next on a reused tracker or
  endgame.  Under a thread pool the scheduler chose each thread's predecessors, so a seeded
  threaded solve differed from run to run in step counts, precision and the last digits of
  its endpoints, and algorithms built on those endpoints differed with them.  A serial solve
  depended on path order.  There were five sources:
  - an adaptive track built its first step at the precision the previous track ended in;
  - a drop to double left the step size and the time at the old multiple precision;
  - the condition-number probe was rounded in place at each change of precision;
  - the endgame's c/k probe was drawn once per endgame object, by whichever path first needed
    it, or redrawn mid-path after an escalation;
  - an endgame run in double left an earlier run's multiprecision times in place, so
    `final_time_used` reported another path's last time.
  Now a solve at any thread count, under MPI or not, is bit-identical path by path to a
  serial solve with the same seed: every endpoint and every metadata field but the
  wall-clock time.  A tracker or endgame driven by hand gives a track the same result as a
  fresh one would.  Results differ from 4.0.0.dev1 in the last bits and, occasionally, in step
  counts.
- **`max_precision_used` is the highest precision a path used, over all of its tracking**
  (ADR-0071).  The endgame tracks a path in many calls, and the solver's record started afresh
  with every one, so a precision raised in an earlier endgame sub-track and lowered before the
  last went unreported: seeded cyclic-5 had paths that reported 30 digits after tracking at 40.
  The tracker's `FirstPrecisionRecorder` and `MinMaxPrecisionRecorder` now record each track
  from its very start, the start-point refinement included, and keep recording every track
  once attached.  `FirstPrecisionRecorder` used to unsubscribe at its first increase and
  report that track ever after, and a track whose initialization failed was reported with the
  previous track's values.  A new `PathPrecisionRecorder` records a whole path.
- **A copied or unpickled system combines with its original** (ADR-0068).  `copy.deepcopy`,
  `copy.copy` and `pickle` go through an archive, and loading from one built variables
  outside the variable factory: a copy was over fresh variables with the same names, and
  `concatenate(system, copy.deepcopy(other))` was refused for "differing variable
  orderings".  A `System` and a `Slice` now re-intern what they hold as the last step of
  loading, so a loaded system is over the same variables as every other system that names
  them.  `straight_line_homotopy(..., fixed=...)` accepts deep-copied operands as a result;
  it had refused what the builder beneath it accepted.
- **A moved or assigned system keeps its auxiliary coordinates.**  `System`'s `swap`, which
  move construction and assignment go through, left out the auxiliary declarations, so a
  system that was moved or assigned was judged on every coordinate again.  It did not show
  while every function returning a `System` had a single return statement, because the
  compiler elided the move.
- **The Cauchy endgame honours the security ceiling as the power series endgame does.**  At
  security level 0, two consecutive endpoint approximations whose largest coordinate is above
  `max_norm` truncate a path with `SecurityMaxNormReached`.  The power series endgame asks
  that after every approximation; the Cauchy endgame tested acceptance first, so a path that
  converged to a finite point above the ceiling came back `Success` from Cauchy and truncated
  from power series -- for `x^2 = 1e8, y = 2x` at the default ceiling of 1e4, two solutions
  under one endgame and none under the other.  Cauchy now asks security first, and never
  accepts an approximation above the ceiling.  Its count still runs over rounds in the
  operating zone only, where the Cauchy mean can be trusted.  The two endgames differ in how
  they estimate the root and in nothing else (ADR-0067).  A solve whose solutions lie above
  `max_norm` needs the ceiling raised (`solver.update(max_norm=...)`) or security level 1,
  under either endgame.  The `SecurityConfig.level` docstring said the opposite of what the
  level does, and is corrected.
- **A wide real random orthonormal matrix has distinct columns again.**  The faster
  factorization from #401 (below) QR-factors a tall seed matrix, and for a *real* request that
  seed was a matrix of units, which for real numbers means signs.  A tall matrix of signs has
  only `2^thin` distinct rows, so the resulting `rows x cols` matrix had at most `2^rows`
  distinct columns: a `3 x 5` real draw had 3, an `8 x 4908` one had 256, and randomizing an
  overdetermined deflated system down to square with `random_matrix(n, m, real=True)` produced
  a singular square system at a point where the deflated Jacobian had full rank, so Newton
  could not converge there.  The real seed is now a continuous draw on `[-1, 1]`; the QR still
  launders it into an orthonormal matrix, now a generic one.  Complex draws are unchanged.
  Real orthonormal draws -- `random_matrix(..., real=True)` and `Slice.random_real` -- differ
  from before for the same seed, so a record of a solve that used one is a new ask.
- **`solutions(group=...)` and its siblings no longer fail on a path without an endpoint.**
  `all_solutions()` holds an empty placeholder for a path that went to infinity or failed, and
  projecting one onto a variable group raised `CoordinatesOfGroup: point is shorter than the
  system's variable structure implies`.  The placeholder is passed through empty, so the list
  keeps one entry per path, aligned with `solution_metadata()`.
- **A fast parameter sweep no longer dies after 25 recorded solves** (ADR-0066).  Every
  recorded solve that found no other solver attached to its records directory started a new
  session, and a session claims a history file named for the current second, the process id,
  and one of 25 suffixes.  `parameter_sweep` runs its solves one after another, so each
  started its own session, and the 26th solve within a second failed with
  `OutputDirectory: could not claim a session history file`.  A records session now lasts as
  long as the process: however many solves a process records into a directory, they share one
  history file (including the first solve into the default relative `bertini_output`, which
  used to get a session of its own; `records_path()` now reports that directory's absolute
  path).  A deleted directory or session file is recreated rather than written into,
  a forked child starts its own session, and neither a long sweep nor a process recording
  into many directories accumulates open files: a directory's files close as soon as no solve
  is using it, so on Windows a finished solve's records directory can be deleted while the
  process is still running.
- **Four ways to crash the interpreter from python, all closed** (#389).  `int()` of a `real_mp`
  or a `complex_mp` segfaulted, and `byteswap()` on either -- as a scalar or across a whole array
  -- aborted inside mpfr.  Both types become subclasses of `numpy.generic` when their dtypes are
  registered, and the inherited implementations reach for machinery a user dtype does not have: a
  cast function to `int64` that was never registered, and a scalar payload at an offset where
  Boost.Python does not keep one.  All four now convert or raise.  A regression test exercises
  every inherited `numpy.generic` member of both types in a subprocess, so a future one cannot
  take the test suite down with it.  The array-level `byteswap` was eigenpy's `copyswap`
  dereferencing a null `src` on an in-place swap request, now guarded on our side beside the other
  `Harden*` slot repairs.
- **Drawing a multiprecision complex array no longer silently draws the wrong picture** (#389).
  numpy's `.real` and `.imag` on an array of a user complex dtype return the array itself and an
  array of zeros, so `scatter(points.real, points.imag)` -- the usual spelling -- put every point
  on the x axis, with no error.  numpy offers no hook to correct that, so complex data handed to a
  matplotlib axis now raises a `TypeError` naming `bertini.real` / `bertini.imag` instead.  The
  refusal catches exactly the wrong spelling, because `.real` of a `complex_mp` array is still
  `complex_mp`.  A `Solution` is unaffected: it overrides `.real` / `.imag` correctly.
- **A tracker's step counters are zeroed at construction** (#99).  `ResetCountersBase` runs at
  the top of `TrackPath`, so until a path had been tracked `num_total_steps_taken()` read two
  uninitialized members -- on a fresh tracker it returned whatever had been in that memory
  (1093431419, in the case that found it).  The two cumulative counters, added later, already
  had initializers; the four per-call ones now do too.
- **A variable group prints its variables** (#99).  `repr` of a `VariableGroup` printed the
  addresses of the variables it held -- `[0xae8010b19520, 0xae8010b100f0]` -- because the bound
  container streams its elements in C++ and an element is a pointer to a node.  It reads
  `VariableGroup([x, y])` now, as does a list of them.
- **A `SolveResult` names only what it has** (#99).  With recording off there is no run and no
  directory, and the repr said so as `SolveResult(4 solutions, run , 0 recalled, records at
  None)`, which reads like something went wrong.
- **Linear-product start points no longer compute a thousand digits to keep thirty** (#351).  Both
  `TotalDegreeLinearProduct` and `MHomogeneous` produce each start point by solving an n-by-n
  linear system whose coefficients come from masters stored at `MaxPrecisionAllowed` -- a thousand
  digits, so that the masters are precision-faithful.  Boost's variable-precision backend computes
  at its operands' precision, so the whole LU ran at a thousand digits and the rounding at the end
  of the routine then discarded every digit past the working precision.  The masters now enter the
  solve already at the working precision; they are themselves untouched, so asking for the same
  start point at a higher precision still refines toward the same point.  Measured over three
  passes of every start point: three variables of degree three, 0.015s to 0.004s; four variables
  of degree two, 0.014s to 0.002s.  The tell was that the old timings did not depend on the
  precision asked for -- the cost was set by the masters' storage precision, not by the user's
  choice.  Same shape as #346, which fixed the binomial start system.
- **Multiprecision values in an object-dtype numpy array reach the solver** (#348).  `np.array` over
  `complex_mp` values infers the registered `complex_mp` dtype and the native converter takes it,
  but an array built any other way -- `dtype=object`, or grown by assignment, or sliced out of a
  larger object array -- holds the same values behind a dtype no overload matches.  Start points
  were already rebuilt at the Python seam (#347); `System.eval` and `Tracker.track_path` were not,
  and answered a caller with a dump of C++ Eigen signatures.  Both now take an object array of
  numbers, and a plain list, exactly as start points already did; the conversion lives in one place
  rather than in each seam that owns one.  An object array of anything else is still refused rather
  than reinterpreted.
- **One homotopy builder, and it hands back both ends** (#382).  `moving_homotopy` is **gone**;
  `straight_line_homotopy(target, start, fixed=None)` does both jobs, because they were always one
  construction -- with no `fixed` the whole system deforms, and with it only the rest does, the held
  rows evaluated once rather than blended and carrying no path-variable dependence at all.  The
  moving rows may be given as complete systems, as a `Slice`, or as a plain list of functions when
  `fixed` supplies the variable structure.
  It returns a `StraightLineHomotopy` -- an inert record with `.homotopy`, `.target`, `.start`,
  `.fixed`, `.gamma` and `.path_variable` -- rather than a bare System, so **neither end system is
  yours to assemble**.  That is a correctness matter rather than a convenience: the rows must come
  held-first, and nothing would have caught it if they had not.  `.start` is the system whose
  solutions are the start points, `.target` is what the answers satisfy, and `.gamma` is the
  coefficient actually used, random default included, so a path can be reproduced.  Pass the record
  straight to `HomotopySolver` or `bertini.solve(homotopy=...)` and the target comes with it.
- **The homotopy builder projectivizes by default** (#382).  `straight_line_homotopy` now
  homogenizes and patches the systems it is given before combining them, so
  a homotopy is tracked over projective coordinates and infinity is an ordinary place a path can
  reach rather than somewhere it runs off to.  That is what `ZeroDimSolver` has always done with
  the systems it builds for itself, and the reason the option lives on the builders rather than on
  the solver: once a blend block exists its operand systems are fixed and cannot be homogenized,
  so the moment a homotopy is built is the only moment this can happen.  The operands are converted
  **in place**, which is what keeps the target you hand the solver in the same coordinates as the
  homotopy; pass clones to keep your originals, or `projectivize=False` to build the homotopy
  affinely as written -- the right choice when the affine coordinates are the point, as in all-real
  tracking.  `HomotopySolver` lifts start points written in your own coordinates onto the patch for
  you, so an affine solve's solutions feed a projective homotopy directly.  A family that cannot be
  written projectively at all -- a products-of-linears block over more than one affine group -- is
  built affinely rather than half-converted.
- **Combining systems that describe points differently is refused** (#382).  A homotopy whose two
  ends are one projective system and one affine one deforms between points that do not correspond,
  and nothing downstream notices: the shapes agree, the tracking runs, the answers are wrong.  The
  variable-structure check `System+=System` already made -- variable count, homogenizing-variable
  count, variable-group count, and a common patch where both are patched -- is now a named function
  that `MakeHomotopy` and `MakeMovingHomotopy` make too, so every caller gets it rather than only
  the addition operator.  A projective/affine mix is diagnosed as such rather than reported as a
  variable count that happens to differ.
- **A patched system's patch rows are reachable through `function(i)`** (#464).  `num_functions()`
  counts the rows an evaluation returns, patch rows included; `function(i)` returned only the
  functions as authored, so the two disagreed by exactly the number of patches and the obvious loop
  over `range(num_functions())` raised on the last index.  Once a system is patched the patch *is*
  one of its functions -- a row of the vector `eval` returns and a row of the Jacobian -- so it is
  reachable there now, and the pair agrees.  `functions()` still returns the equations as authored
  and nothing else, so copying them into another system copies equations rather than somebody
  else's choice of patch; `get_functions()` is the whole evaluated set.  (The Python docstring for
  `num_functions` had also said it excluded patches while being bound to the count that includes
  them.)
- **Homogenizing a system that contains a blend block is refused** (#463).  A blend's operands are
  fixed when it is built, so its own homogenization is a no-op; converting the system's other
  blocks around it left the parts disagreeing about how many variables there were.  The system
  reported the new count, evaluated against the old, and said nothing until the first evaluation
  failed with a message about variable counts that did not name the mistake.  It now refuses, and
  says that the operands must be homogenized before the homotopy is built.
- **The first start point after a precision change is no longer short of digits** (#461).  Rescaling
  a point onto a patch read the patch's *working* coefficients without first bringing them to the
  precision of the point.  Every other evaluable path self-aligns that way (ADR-0057); this one
  demanded that the caller align it beforehand, in an assertion that a release build compiles away.
  So a rescale following an evaluation at a lower precision -- which is exactly what generating the
  second start point of a solve does -- returned a point *reporting* the requested precision while
  carrying only the older one's correct digits.  At 120 digits the point was short by 29, and
  nothing downstream could tell: `Precision()` reported 120, and only a residual check revealed it.
  Adaptive precision moves the working precision during a solve, so this was reachable in ordinary
  use, not only in a test.
- **`InEGOperatingZone` means the same thing in both endgames** (#402).  The event says the path
  has reached the asymptotic regime, where the Puiseux model the endgame is built on dominates --
  which is what makes the samples usable quantitatively, for anyone fitting a power law against
  `|t|` to see what vanishes at the root.  The Cauchy endgame emitted it once, on a real test: its
  c/k estimates settling.  The power series endgame emitted it at the end of every successful
  advance, with no test at all, so there it meant "advanced", and a consumer that trusted it got a
  silently wrong answer under one flavor and a right one under the other.  Both run the same test
  now.  It reads only the geometrically spaced approach samples, which every flavor already keeps
  -- the power series endgame's `samples_` and the Cauchy endgame's `pseg_samples_` are the same
  window under two names -- so it lives on the base endgame, along with the fixed probe direction
  that keeps consecutive estimates comparable.  `minimum_for_c_over_k_stabilization` and
  `num_needed_for_stabilization` move from `CauchyConfig` to `EndgameConfig` with it, which is
  where a setting every endgame reads belongs; scripts that set them on the Cauchy config need the
  one-line change.  Every config digest moves, under the existing `b2cfgenc/4` rather than a new
  version, per ADR-0061.
- **Four settings had no default at all.**  `SharpeningConfig.sharpendigits` and
  `RegenerationConfig`'s three slice tolerances were declared without initializers, so a
  default-constructed config held indeterminate values and reading one was undefined behaviour --
  and there was no default to document, which is how the omission surfaced while generating the
  configuration reference.  They are initialized now: sharpening off (`0`, Bertini 1's default),
  and the slice-moving tolerances matching the main tracking tolerances they shadow, which is
  where Bertini 1 takes its own `SliceTol*` defaults from.  Nothing computes differently: the
  classic parser was the only thing that ever set them, and regeneration is scaffolding.
- The classic parser reports two mistakes it used to let through (#441).  A name declared and
  never defined -- `function f, g;` with only `f` defined -- reached a `std::map::at` lookup and
  surfaced as `map::at` (an `IndexError` in Python), naming neither the forgotten name nor the
  problem; it now says which name was declared and never defined, and what it was declared as.
  A second `pathvariable` declaration was accepted, quietly overwriting the first; a system has
  exactly one path variable, so the second declaration is now refused.  `System::AddPathVariable`
  stays permissive, so a caller building a system programmatically may still change its mind --
  the enforcement is on the declaration, in the input file.
- Every setting a solve uses is settable through the solver's own settings surface (#364).  The
  tracker's (`max_step_size`, the Newton counts, the precision configs) and the endgame's
  (`num_sample_points`, `sample_factor`, the security and flavour settings) used to be reachable
  only by fetching the sub-object and round-tripping its config -- `solver.get_endgame()
  .get_endgame_settings()`, modify, set back -- which is easy to get wrong and unreachable from
  any code path that only carries a settings dict.  Now `solver.update(num_sample_points=6,
  max_step_size="0.05")`, `solve(**settings)`, `configure()`, `get_settings()` and
  `set_settings()` all reach them, routed to whichever object holds each field.  One field name
  is shared by two configs -- `final_tolerance`, on the solver's tolerances and on the endgame --
  and the solver's own keeps winning, with the endgame's reachable as
  `configure(endgame={'final_tolerance': ...})`.  Endgames also gained the config surface
  trackers and solvers already had (`get_config`, `set_config`, `config_types`, and with them
  `update` / `configure` / `get_settings`).
- A misspelled setting suggests the one you meant.  A settings call names its fields as keywords,
  so a typo is silent where it is written and the error message is the only place it can be
  caught; listing the valid names says what exists, not what was meant, and those lists run to
  dozens of entries.  `solver.update(final_tolerence=...)` now answers `Did you mean
  'final_tolerance'?`, for fields, for config names, and whether the field belongs to the solver,
  its tracker or its endgame.  Nothing close by means no guess, and the valid names are still
  listed either way.
- The last settings that no caller could name are nameable (#364).  `same_point_tolerance`, which
  governs path-crossing detection, was held only by the midpath checker and so appeared in no
  config list the solver publishes; the solver holds it now and pushes it into the checker at the
  start of each solve, which makes it settable like anything else and gives the setting one home
  rather than two.  `EndgameConfig.refine_when_increasing_precision`, and `ZeroDimConfig`'s
  `initial_ambient_precision` and `path_variable_name`, existed in C++ but had never been exported
  to Python at all.  The path variable's name is read when a solver builds its homotopy, so it
  belongs on a config you hand to a constructor; its docstring says so, since setting it on a
  solver that already built one would leave the two disagreeing.
- An exact-rational setting takes every exact spelling (#364).  `sample_factor` is a rational,
  and accepted only a `rational_mp`: a string went to the float parser and came back with
  `Unable to parse string "1/10" as a valid floating point number`, which is a confusing thing to
  be told about a field that is not a float.  It now takes `'1/10'` and `'0.1'` -- the same
  number, both exact, since a decimal is read as the rational it denotes and never as a rounded
  binary float -- and an `int`, a `fractions.Fraction`, or a `rational_mp`.  A Python float is
  still refused, now saying why.  Rationals are also picklable now, so a settings bundle
  containing one still travels.
- **A degree that does not exist is refused rather than laundered into a number.**  A function
  that is not a polynomial reports degree -1, which is the right answer and a catastrophic
  operand, and four places treated it as one.  `System::DegreeBound()` took a maximum, so the
  sentinel vanished behind any function of positive degree -- a system of one polynomial and
  one sine reported a degree bound of 2 and said nothing; it now refuses.  `System::Randomize`
  compensates differing degrees with powers of a homogenizing variable, and its target degree,
  starting at zero, clamped the sentinel to a definite claim of degree zero, after which a
  transcendental function was quietly multiplied by one such power; it now refuses, and
  whether squaring up means anything for an analytic system is issue #440.  `BlendBlock` did
  the same clamping, so a homotopy onto a sine reported itself as a constant; it now
  propagates the sentinel.
- **`System::IsPolynomial()` looked only at the declared variable groups**, never at the
  ungrouped variables, and a variable outside every group has degree 0 with respect to every
  group.  So `sin(t)*x^2` with `t` ungrouped reported degree 2 and claimed to be polynomial,
  and a system with no variable groups at all was vacuously polynomial whatever it contained.
  Every guard built on the check inherited the hole, including the zero-dimensional solver's
  refusal of non-polynomial systems.  Removing the ungrouped-variable concept entirely is
  issue #442, targeted at 3.6.
- A power with a non-integer exponent and no variable in it -- `5^(1/2)`, which is how Bertini 1
  input spells a square root -- answered "not homogeneous" while reporting degree 0.  A system
  with such a constant among its coefficients (the Barth sextic with the golden ratio written
  as `(5^(1/2)+1)/2`) therefore homogenized to nothing and `AutoPatch()` refused the result
  with "requesting to AutoPatch a system which is not homogenized".  A variable-free power is a
  constant and is now homogeneous whatever its exponent, in agreement with its degree.  A
  table-driven test pins the variable-free form of every operator (`sqrt`, `exp`, `log`, the
  trigonometric functions, rational powers, and compositions of them) as degree 0, polynomial
  and homogeneous, both on its own and as a coefficient of a system that must homogenize and
  patch.  (#419)
- Negating a sum inflated its degree with respect to a variable group: `NegateOperator`
  inherited `UnaryOperator`'s group degree, which summed the per-variable degrees -- correct
  only for a single monomial -- so `-(x^2+y^2)` reported degree 4, and `System::DegreeBound()`,
  which sizes adaptive precision, followed it.  This is the defect #397 found in
  `PowerOperator`, in the other class that inherited the sum.  Negation now passes its
  operand's degree and multidegree through, and the non-polynomial rule (a variable-free
  operand makes a constant; anything else is not a polynomial) lives once in `UnaryOperator`
  instead of in four identical copies in `sqrt`, `exp`, `log` and the trigonometric operators.
- The tracker's path-truncation check measured the 2-norm of the point while the endgame's
  `Security::max_norm` check and the post-processing `endpoint_finite_threshold` measure the
  infinity norm (the largest coordinate), so the three thresholds did not measure the same
  quantity: a path whose coordinates all stayed under `path_truncation_threshold` was truncated
  once `sqrt(n)` carried its 2-norm over the line.  The tracker now uses the infinity norm too,
  as Bertini 1 does.  The never-incremented `num_total_steps_taken_` member is gone
  (`NumTotalStepsTaken()` already computed the sum).  (#404)
- `RandomConjugateOrthonormalMatrix(rows, cols)` factored a square matrix of the *larger*
  dimension and truncated it, so an `8 x 4908` randomization matrix for an isosingular deflation
  became a `4908 x 4908` multiprecision factorization that did not finish in 900 s.  It now
  factors a matrix sized to the request (the longer side by the shorter, transposed when the
  shape is wide): the same distribution, at O(max * min^2) instead of O(max^3) -- milliseconds.
  Square requests draw and factor exactly as before; non-square ones consume fewer random draws
  and so differ from the old recipe for the same seed.  (#401)
- `to_classic_input()` left out the `pathvariable t;` declaration, so the classic text of a
  homotopy did not parse back: the functions used a variable the file never declared.  A
  homotopy is a system too; the declaration is now emitted with the variable groups, and a
  homotopy round-trips through the classic writer and parser.  (#366)
- An affine products-of-linears block (`add_products_of_linears`, the shape of a regeneration
  deformation) did not homogenize: its `Homogenize` was a no-op written for the m-homogeneous
  start system's already-homogeneous form, and its `IsHomogeneous` always answered true, so a
  homogenized system kept an affine block with the wrong variable count and could neither be
  expanded to nodes ("variable count mismatch") nor tracked projectively.  The block now folds
  each factor's constant column onto the homogenizing variable, exactly as the linear-forms
  block does, and reports homogeneity from its shape.  (#376)
- Four Python-boundary defects where a caller error killed the interpreter or came back as a raw
  Boost.Python error, now Python exceptions that name the problem: a start point with the wrong
  number of coordinates, or a homotopy with more functions than variables, handed to
  `HomotopySolver` aborted the process from inside the tracker (`ValueError` at construction;
  #369, #383, #386); a non-square matrix, or a right-hand side of the wrong length, handed to
  `bertini.linalg.solve` corrupted the heap inside Eigen's LU (`numpy.linalg.LinAlgError`, as the
  double path already raised, and the native layer refuses too; #390); `System.eval` did not
  accept a plain list as the point (#367); a `Slice` was not accepted by `System.add` or by
  `moving_homotopy` where a system of linear forms was meant (#372, #381).
- Two solver-configuration traps (#392): `get_config()` refused the very names `config_names()`
  lists (it takes them now, alongside the class); and `final_tolerance` set directly on the
  endgame was silently reverted at every `solve()` by the solver's own copy.  The solver's value
  now flows into the endgame at setup and whenever the solver's value changes, so whichever was
  set last wins and nothing is reverted without a word.
- Building a large expression no longer costs its expansion (the second half of #417, closing
  it): canonicalization broke multidegree ties by printing the operands, and the printer walks
  the tree -- a 46-node graph printed as 196 KB at every level.  Ties are now broken on the
  canonical encoding, which is linear in the graph, computed only when two operands tie.
- Classic input with Bertini 1 comments (`%` to the end of the line) is accepted by every
  parse entry point (`System(text)`, `parse.system`, the CLI), including a comment that
  mentions `INPUT` or `END;`: comments are removed in C++ before the file wrappers are
  unwrapped and the grammar runs.  The Python text-scanning shim that looked for the INPUT
  section is gone.  (#407)
- Asking for a random slice with more linear forms than variables (`Slice.random_complex(vars,
  dim)` with `dim > len(vars)`, and the real and through-point forms alike) silently produced
  dependent rows; it is now a `ValueError` (C++ `std::invalid_argument`) that says so.  (#380)
- `MakeMovingHomotopy` no longer rejects a valid deformation whose two moving endpoints merely
  *print* the same.  Both of its guards (a fixed function duplicated in the moving rows, and a
  moving row identical at both endpoints) compared functions via `operator<<`, whose default
  stream precision is **6 significant digits** -- so two genuinely different rows agreeing to 6
  digits compared equal and the homotopy was refused with a message asserting the endpoints were
  the same row.  The collision is ~1e-6 *relative*, so it bit at every coordinate scale.  Identity
  is now decided on `node::CanonicalEncoding` -- the exact-value encoding the content digests are
  built on (ADR-0042) -- while `operator<<` is still used for the human-readable message text.
  Found by a surface cell decomposition whose slice values were 1.9e-5 apart at a magnitude of
  2409, and reproduced at order one (0.162749 vs 0.1627491).  (bertiniteam/b2#391)
- The power series endgame left `previous_approximation_` holding a COPY of
  `final_approximation_` after every successful run.  It assigned the two at the bottom of its
  convergence loop while testing the loop condition at the top, so the assignment ran one final
  time on the way out.  The Cauchy endgame never had this -- it returns from its acceptance gate
  before the corresponding assignment -- so the two endgames disagreed about their own post-run
  state.  Power series now matches Cauchy.  Consequences: `PreviousApproximation()` is now a
  genuine predecessor for both endgames, and `ZeroDimSolver`'s reported
  `accuracy_estimate_user_coords` -- computed as the distance between the final approximation and
  the previous one -- is no longer identically zero for power-series solves, which had it
  reporting an exactly-perfect accuracy for every such path.
- `EndgameBase::approximate_error_` was left uninitialized, so `ApproximateError()` read an
  indeterminate value before any run.  Now initialized to infinity, which is the only safe
  sentinel: the convergence gates compare it in both directions, and NaN -- which loses every
  relational comparison -- would make the power series loop's `error > tolerance` test false and
  skip the loop entirely, reporting instant success.

_______________________________________________________________________________

## [3.4.0] - 2026-07-16

A one-call way to build a linear slice that passes through a chosen point, an endgame-hardening
sweep (power series and Cauchy both), and friendlier start-point handling in the Python layer.

### Added

- **`Slice.through_point(variables, point, dim=1, coefficients=None, real=False, orthogonal=True, homogeneous=False)`**
  — the single place to make a slice through a given point (#343).  With `coefficients=None` (the default) it
  draws a random block of `dim` linear forms (complex, or real with `real=True`; orthonormalized when
  `orthogonal`) and sets the constant column so every form vanishes at `point`; pass `coefficients` (a
  bare, non-augmented block) to use exactly those directional coefficients.  Backed by the new C++
  primitives `Slice::ThroughPoint` and a `through_point` option on `Slice::RandomReal` /
  `Slice::RandomComplex`.  `homogeneous=True` builds a projective slice through the point (rows
  orthogonal to it); it is random-only.
- **`HomotopySolver` accepts start points in any faithful numeric representation** (#350, fixing #347):
  multiprecision scalars, Python/numpy numbers, and *constant* symbolic nodes (an ndarray of
  `symbolics.Complex` previously crashed with a raw eigenpy converter error).  Start points are
  transported values — the tracker refines them — so lossy doubles are welcome here; expressions still
  containing variables are refused as the math errors they are, with an error that names the variables.
  `complex_mp` now constructs explicitly from a Python `complex` (still no implicit conversion).

### Fixed

- **The power-series endgame's Hermite interpolation now evaluates the actual Hermite
  interpolant** (#353).  The Horner walk over the doubled node list advanced at half speed, evaluating
  a different (lower-order) interpolant — the limit was still correct, but convergence order was
  degraded.  This changes computed results at agreeing inputs: approximations land measurably closer
  to the truth (the old test oracle values were themselves off and have been re-pinned exactly).
- **`max_cycle_number` is enforced as a ceiling, not a floor** (#353).  The bound was applied with
  `max()`, and a near-unity sample ratio could push the estimate through an unsigned conversion of
  infinity (UB).  Clamped before conversion; cycle-number candidates now default sanely on
  degenerate samples.
- **NaN is a failure, never `Converged`** (#354).  IEEE comparison semantics made every NaN
  comparison false, so a NaN correction step exited the convergence loop as success, and the
  security valve (`norm > max_norm`) was blind to NaN norms.  Both endgames now fail fast on NaN
  approximations (new `bertini::ContainsNaN` in `eigen_extensions.hpp` — component-wise, because
  multiprecision complex NaN compares *equal* to itself) and the valve is NaN-aware.
- **Slow divergers truncate honestly in the Cauchy endgame** (#355).  Paths diverging to infinity
  slower than the shrinking time zones could grind precision escalation for minutes before dying.
  The security valve now also arms below B1's `cycle_cutoff_time` and watches the *loop floor* — the
  minimum dehomogenized norm over the Cauchy loop samples — which exceeds `max_norm` only when the
  entire loop is beyond it (single-sample spikes on legitimate paths cannot trip it).
- **Singularity classification uses the endpoint's spectral-norm condition number** (#344, the B1
  `CondNumThreshold` spec), instead of a mixed-norm estimate that mislabeled borderline endpoints.
- **`frequency_of_CN_estimation` was inert** (#345): the tracker's condition-number refresh counter
  was passed by value, so the estimate never refreshed at the configured cadence.
- **`max_precision_used` is harvested from failed endgames too** (#349); previously a path that
  failed after escalating precision reported as if it had never left double.

### Changed

- **Binomial start points are computed at working precision** (#346) — about 3.2× faster on small
  total-degree solves, with start-point accuracy unchanged (start points are transported values).

_______________________________________________________________________________

## [3.3.2] - 2026-07-13

A `metadata_for` robustness patch (feed a solver result straight back in and it resolves), plus a
documentation showcase and a friendlier docs site.

### Fixed

- **`metadata_for(point)` no longer reports a spurious "more than one distinct solution cluster"
  for a point taken from the solver's own results** (#338).  It now matches against the multiplicity
  REPRESENTATIVES (one per distinct solution) rather than the complete set of coincident copies, and
  defaults the match tolerance to `final_tolerance` (the accuracy each endpoint is computed to) instead
  of the looser same-point clustering tolerance.  Because representatives are at least the same-point
  tolerance apart, a `final_tolerance` window holds at most one — so a solution fed straight back
  resolves to its representative (carrying its `.multiplicity`) and can never be called ambiguous, even
  at a tolerance far tighter than the clustering scale.  This bit hardest on singular points.  See
  ADR-0056.

### Added

- **`solver.same_point_tolerance()`** — the clustering tolerance
  (`final_tolerance × same_point_tolerance_multiplier`), the scale the solver uses to group coincident
  endpoints into multiplicities.  `default_point_match_tolerance()` now returns `final_tolerance`.
- **`metadata_for(..., representatives_only=False)`** — a debugging view that matches against every
  endpoint, including non-representative multiplicity copies.

### Documentation

- **New "Showpieces" gallery** (#341): beautiful renders generated entirely from real tracked data.
  *The Monodromy Loom* — a 3-D braid of solution paths as a parameter loops the discriminant, showing
  a family's monodromy (its Galois action). *The Flight Recorder* — one hard path to a
  multiplicity-35 singular point with the adaptive-precision tracker's full telemetry (endgame spiral,
  precision staircase into mpfr, condition blow-up, step-size sawtooth), plus a system-level view of
  all 35 paths converging.
- **`bertini2.org` lands on the current release** (#340): the docs-site root now redirects straight to
  the latest version instead of a version chooser (which moves to `/versions.html`).

## [3.3.1] - 2026-07-13

A bindings-robustness patch.

### Fixed

- **Storing a multiprecision complex into a real numpy array no longer crashes the
  interpreter** (#336). Assigning a `complex_mp` that carries a nonzero imaginary part into a
  `float64` array — e.g. `M = np.zeros(...); M[i, j] = solver.real_solutions()[k][0]`, whose
  solution coordinates carry ~1e-13 imaginary noise — routed through a `complex_mp → double`
  cast that threw a C++ exception (`"Could not convert imaginary number to scalar."`) *out of*
  numpy's C cast loop, calling `std::terminate()` → SIGABRT. The cast now mirrors numpy's
  builtin `complex128 → float64` behavior (keep the real part, discard the imaginary part).
  See ADR-0055.

### Internal

- The `eigenpy_numpy` numpy-interop test suite was never collected by pytest (its filename
  matched neither `test_*.py` nor `*_test.py`); renamed to `eigenpy_numpy_test.py` so it runs,
  and added regression coverage for the mp → narrower-dtype casts.

## [3.3.0] - 2026-07-12

A large pass on the symbolic and solve/result ergonomics: symbolic substitution and
richer differentiation on the function tree, a friendlier solve/settings surface, and a
typed result taxonomy — plus internal tolerance typing and a documentation refresh.

### Added

- **Symbolic `subs`, richer differentiation, eval ergonomics** (#327): leaf-level
  `node.subs({var: expr})` symbolic substitution; `differentiate(x, 2)` /
  `differentiate([x, x, y])` repeated / sequence differentiation; positional eval with an
  explicit coordinate ordering and a `strict=False` option; constant-power folding (so
  `I**2 → -1`); `node.simplify()`; and a Python `__repr__` that renders `**`.
- **`solver.solve()` returns a `SolveResult`** (#330), and `solver.result()` re-derives it:
  the bare `ZeroDimSolver` / `HomotopySolver` record themselves, so they hand back the same
  records-aware result that `bertini.solve` returns.
- **`ZeroDimResult`** (#331): the typed *answer* of a zero-dimensional solve — the distinct
  finite solutions plus `real` / `singular` / `nonsingular` / `at_infinity` / `nonsolutions`
  views. `SolveResult` is now a records decorator around `.answer`; both `ZeroDimSolver` and
  `HomotopySolver` produce one.
- **Config settings at solve / construction** (#330): `solve(**settings)` and
  `ZeroDimSolver(..., **settings)` (keywords or a `settings={...}` dict), plus
  `get_settings(as_dict=True)` for a flat `{field: value}` view.
- **Random symbolic constants** (#330): `random_real(symbolic=True)` /
  `random_complex(symbolic=True)` / `random_vector(..., symbolic=True)` and
  `symbolics.random_real()` / `random_complex()` produce random constant *nodes*.
- **`metadata_for(pt)` needs no explicit tolerance** (#330): it defaults to the solver's own
  same-point tolerance (`default_point_match_tolerance()`).

### Changed

- **`precision=` is now an integer number of digits; `mptype=` is the precision model**
  (`'double'` / `'multiple'` / `'adaptive'`) everywhere — `ZeroDimSolver`, `bertini.solve`,
  `HomotopySolver`, `user_homotopy` (#330). A *string* `precision=` is still honored as the
  old model alias for one release, with a `DeprecationWarning`.
- **Clearer errors**: a SymPy expression passed to `add_function` now points at
  `bertini.sympy_bridge.from_sympy`; `bertini.solve` on a positive-dimensional
  (under-determined) system raises a clear "needs numerical irreducible decomposition, not
  yet implemented" instead of a raw solver error (#330, #331).
- **`NumErrorT` for tolerance typing** (#329): the error / tolerance type now lives in
  `num_traits.hpp` and types the tolerance parameters across the trackers, endgames, and
  point-comparison helpers (readability only — `NumErrorT` is `double`).
- An informative `repr(solver)` replaces the default object line (#330); the CLI splash drops
  its stale primary-authors block (#332).

### Fixed

- **A `Complex` (constant) node is accepted as a coefficient** (#326, #328), matching the
  existing `complex_mp` behavior.
- **Publishing downloads only the wheel artifacts** (#325): the Doxygen `docs-cpp` artifact
  no longer leaks into the release upload.

### Documentation

- The classic continuation-cartoon figure now auto-fits the finite paths, uses a
  total-degree linear-product start so start points do not overlap, and marks divergences
  with ∞ (inside the axes) and the start system with a green play triangle (#329).

_______________________________________________________________________________

## [3.2.0] - 2026-07-10

Multiprecision linear algebra and a more flexible randomization on the library
side, plus a substantial CI / build-infrastructure pass that markedly shortens
the release cycle.

### Added

- **`bertini.linalg`** (#317): multiprecision linear algebra — LU, QR, and SVD —
  exposed by instantiating eigenpy's own decomposition visitors on the `real_mp`
  / `complex_mp` matrix types (reuse, not re-export). One dtype-agnostic surface
  that also handles `float64` / `complex128` via NumPy. See ADR-0054.
- **`bertini.precision(A, n)`** (#317): set the working precision of an entire
  vector or matrix in a single call.
- **Randomization to any codimension** (#315): `System.randomize(codimension=…)`
  and the `bertini.randomize(system, codimension)` free function generalize the
  square case; all prior `randomize()` calls are unchanged. See the ADR-0025
  amendment.

### Changed

- **Windows drops the `/WHOLEARCHIVE` link workaround** (#287): the
  `ExplicitRKPredictor` Butcher tables are now C++17 inline members in the
  header, so the Windows test executables link normally. See ADR-0052.
- **Faster CI**: wheel builds now run concurrently with the C++ tests — they are
  independent full compiles that shared no artifacts — and the Doxygen build runs
  in parallel with the wheel in the docs workflow (#316, ADR-0053). The Windows
  C++ test build now runs through ccache (#322).
- A **wheel-free Python docstring lint** (`tools/py_doclint.py`) now runs beside
  the C++ Doxygen lint as part of the cheap doc-lint gate (#316).

### Fixed

- Docstrings and tutorials: escaped absolute-value bars that reStructuredText
  misread as substitution references, which had broken the documentation build
  (#313).

_______________________________________________________________________________

## [3.1.0] - 2026-07-09

Quality-of-life and correctness release on top of 3.0.0: a thorough NumPy
interoperability pass for the multiprecision dtypes, a batch of Python UI
ergonomics discovered while writing a real-cellular-decomposition notebook, a
records-recall escape hatch, and CI / documentation-infrastructure work.

### Added

- **NumPy interoperability for `real_mp` / `complex_mp`** (#306): full ufunc
  coverage, sorting slots, safe reductions (`sum`, `prod`, …), and
  tolerance-based comparisons against `float64`; element access returns owned
  copies. See ADR-0051.
- **Python UI ergonomics** (#293–#304, #305):
  - list form `x, y, z = bertini.variables(['x', 'y', 'z'])` and variadic
    `System.add_variable_group(x, y, z)`;
  - random factories `random_real()`, `random_complex()`,
    `random_vector(n, real=…)`, all visible under `bertini.random`;
  - `bertini.is_distinct_up_to(p, q, tol)` — infinity-norm point comparison,
    accepting multiprecision and double vectors alike;
  - `merge_multiplicities=` on every solution accessor (**default True**);
  - `solver.metadata_for(point)` with a call-shape-determined return type;
  - `System.functions()`, `System.copy_functions()`, `System.clone()`;
  - a `group=` projection kwarg on every solution getter and `to_dataframe()`,
    plus the `System.coordinates_of(point, group)` primitive behind it;
  - a sympy auto-sympify bridge, so `sympy.Matrix([...nodes...]).det()` works;
  - `node.eval(point | dict | array)` (previously keyword-only);
  - `variable_group @ coefficients` dot-product sugar;
  - NumPy-native helpers `bertini.real` / `imag` / `abs` / `conj` / `round` /
    `sum` / `norm` / `is_real`.
- **`ZeroDimConfig.recall`** (#308, default `True`): set `False` to force a
  fresh re-track even when an identical ask is already recorded — the escape
  hatch for path observers, benchmarking, and re-verification. Transient: it
  does not affect the run's identity digest.

### Changed

- Solution accessors now **merge multiplicities by default**; pass
  `merge_multiplicities=False` for the raw per-path endpoints (#299).
- CI builds against **prebuilt dependency artifacts** — a custom manylinux
  image plus macOS Boost / eigenpy tarballs (ADR-0049, #282) — cutting build
  time and flakiness.
- Documentation is served from a branch-source `docs-store` with per-version
  snapshots (ADR-0050, #291, #292).

### Fixed

- Random seeding: `set_random_seed` now governs every draw, and real
  projection directions come out actually real (#294).
- NumPy 2.5 reduction use-after-free / uninitialized-slot hazards in the
  eigenpy bindings (#306).
- Windows wheel builds no longer spuriously fail on a precompiled-header
  mtime race (`-fno-pch-timestamp`, #306).

_______________________________________________________________________________

## [3.0.0] - 2026-07-07

The first stable release of the modernized Bertini 2: a rebuilt C++17 core and
a much friendlier Python interface (`import bertini`), with the `bertini2` CLI
shipped inside the wheel. Wheels for CPython 3.10 – 3.14 on Linux
(manylinux_2_34), macOS (arm64), and Windows. This release consolidates ~70
internal PRs; the full themed index, per-PR links, and the upstream issues it
closes are in #238.

### Added

- **Durable, resumable output with provenance.** Every solve writes a
  plain-text structured output directory — content-addressed inputs, one
  results file per run, walkable provenance chains. Solves consult it first, so
  a killed run *finishes* on rerun instead of restarting. Content-identity
  digests mean `seed=42` reproduces the exact same homotopy forever, across
  machines and versions.
- **Content-addressed function trees and systems** — hash-consing / interning,
  symbolic Jacobian, `Seal()` — so equal objects share an identity.
- **Block-structured systems**, with the multihomogeneous start system exposed
  to Python; **user-defined homotopies** with start points; automatic square-up
  and filtering of overdetermined inputs; first-class randomization.
- **sympy bridge** — exact two-way conversion and round-trip solving.
- `to_dataframe()` for pandas; Unicode / emoji identifiers and string-valued
  config fields.
- **The `bertini2` CLI ships inside the wheel** (`bertini2` on your PATH after
  `pip install`), emitting Bertini 1.7-compatible solution files.
- Executable, **doctest-verified** tutorials; a C++ documentation-lint gate;
  and ADRs for load-bearing design decisions. Docs at https://bertini2.org.

### Changed

- **Flattened, discoverable public Python API**; build systems from a list of
  functions (`System.add_functions`) and get solutions back in your own
  coordinates by default; a revamped configuration model.
- **Parallel-by-default solving** on shared memory — **no MPI required** — with
  MPI serialization and reproducibility fixes for multihomogeneous solves at
  scale.
- **~10× faster multiprecision evaluation** (tiered SLP arithmetic,
  allocation-free eval, common-subexpression elimination, a stateful in-place
  multiprecision LU solver) and **5 – 7× faster well-conditioned
  adaptive-precision solves** by staying in double precision where it is
  provably safe (cyclic-5: **11s → 3.5s**).
- Rewritten predict / correct (per-track condition probe, pure kernel);
  adaptive-numeric-type AMP endgames.

### Fixed

- Cauchy endgame **security and pole-zone guards** — never reports success at a
  non-root.

_______________________________________________________________________________

## [2.0.2] - 2026-05-22

Packaging and CI maintenance following the 2.0.1 PyPI debut.

### Changed

- Factored out the documentation workflow and added a `ref` input for tag
  rebuilds (#223, #224).
- Extended the Python support matrix in CI and updated cibuildwheel (#229).
- Minor 2.0.1 follow-up fixes and MPI sync force-push handling (#226, #227).
- Version bump to 2.0.2 and README Python-version refresh (#225, #230).

Full changelog: <https://github.com/bertiniteam/b2/compare/v2.0.1...v2.0.2>

_______________________________________________________________________________

## [2.0.1] - 2026-05-16

First release under the `bertini2` PyPI name. This is the consolidation of
several months of cross-platform packaging work, dependency-compatibility
fixes, documentation, and a final round of precision-handling fixes in the
system / SLP path. Intel macOS is dropped from the supported platform list
for this release (see Removed below).

### Added

- Wheel distributions on PyPI for Linux, macOS (Apple Silicon), and Windows
  across Python 3.9 – 3.13. Linux wheels use the `manylinux_2_28` image; macOS
  and Linux wheels are produced via `cibuildwheel`; Windows wheels bundle
  required DLLs via `delvewheel` and a `windows_dll_manager.py` helper that
  registers DLL search paths before importing `_pybertini`.
- GitHub Pages documentation site: C++ API via Doxygen, Python API via Sphinx.
- Version numbers (b2, GMP, MPFR, Eigen, Boost) exposed from the Python
  package so users can query them at runtime.
- `CHANGELOG.md` itself, following the *Keep a Changelog* format.

### Changed

- **Package renamed: `pybertini` → `bertini` → `bertini2`.** The current PyPI
  name is `bertini2`. Update your `pip install` and import statements
  accordingly; the Python module still imports as `import bertini`.
- Version is now read from `pyproject.toml` by CMake, removing the two-place
  manual sync that previously drifted.
- Build system: `scikit-build-core` configures CMake for the wheel build;
  `pyproject.toml` is the single source of truth for build inputs. The Linux
  wheel build rebuilds Boost.Python and eigenpy per target Python version so
  each wheel ships a matching `libboost_python3X`.
- CI matrix expanded to cover Ubuntu, macOS (Apple Silicon), and Windows for
  Python 3.9 – 3.13. PRs targeting `develop` and pushes to `develop` / `main`
  run the full matrix; other branches run a fast Ubuntu + macos-14 + Python
  3.11 matrix.
- CI build now uses Boost 1.90 (was 1.87). Boost 1.90 pre-seeds
  `thread_default_precision` from the global default and guards against 0,
  removing a class of MPFR abort hazards.
- `boost_system` is now conditionally linked for Boost < 1.89 only (Boost 1.89
  dropped the separate library).
- Eigen requirement updated to `3.3...3.4` with the macOS install switched to
  Homebrew's `eigen@3` formula.
- Tests across platforms now use a unified precision-handling pattern,
  eliminating per-platform skips and conditional precision rituals.
- `MACOSX_DEPLOYMENT_TARGET` co-varies with the runner version so wheels
  produced on macos-14 are loadable on the same OS family.
- TestPyPI publishes on every push to `develop`; PyPI publishes on tagged
  releases (`v*.*.*`) with Sigstore signing and a GitHub Release.

### Fixed

- `System::operator+=` and `System::operator*=` now invalidate the cached
  derivatives flag (`is_differentiated_`), so a subsequent `eval` rebuilds the
  SLP instead of evaluating against stale derivatives. The companion mutators
  `Reorder`, `Simplify`, and `ClearVariables` also invalidate the cache.
- `SLPCompiler::Compile` now seeds the mpfr default precision from the SLP's
  own `precision_` immediately before growing the `mpfr_complex` memory block.
  This prevents a `mpfr_init2(x, 0)` abort when `thread_default_precision()`
  is left at 0 on a fresh thread under Boost ≥ 1.87.
- Python module init seeds `thread_default_precision` so the first MPFR
  construction on the interpreter thread is always valid.
- `eval` overload registration order in the Python bindings changed so the
  double-precision overload is tried before the multi-precision overload for
  ambiguous inputs (e.g. NumPy int64 arrays); this avoids the eigenpy
  `Vec<mpfr>` extractor probing MPFR construction with precision 0.
- `EIGEN_MAKE_ALIGNED_OPERATOR_NEW` moved to the `public` section of the
  `System` class (was incorrectly placed in a non-public section).
- A second `find_package(Boost)` no longer clobbers `Boost_LIBRARIES`.
- The `_pybertini` target is always created (previously it was only created
  when bertini was the top-level CMake project, breaking out-of-tree builds).
- Various MSVC-specific build fixes: `/bigobj`, `/EHsc`, explicit-type
  workarounds for template instantiation issues, Release-config library
  linking.

### Removed

- **Intel macOS (`macos-15-intel`) is not built or tested in this release.**
  A SIGABRT in pytest involving MPFR/Boost surfaces only on Intel runners and
  cannot be reproduced on the maintainer's development hardware. Intel wheels
  will return once a reproducer or upstream fix is in hand. Users on Intel
  Macs should pin to a 1.0.x release or build from source.
- Stale build artifacts and outdated Python-binding documentation removed
  from the repo.

_______________________________________________________________________________

## [1.0.3] - 2025-05-16

Preparation for pypi release with github workflow

### Changed

* make it compatible for Windows

_______________________________________________________________________________

## [1.0.2] - 2025-05-07

Preparation for pypi release with github workflow

### Added

- github workflow for pypi and github release

### Changed

- `publish-to-test-pypi.yml` for handling the comments correctly

### Changed

* merged the pull request for github ci release by @hkmoon in https://github.com/hkmoon/b2/pull/1
* windows release preparation
    * `size_t` is translated into `unsigned long` in linux, mac while `unsigned long long` in windows 10: `core/include/bertini2/eigen_extensions.hpp` and `core/test/classes/start_system_test.cpp` are modified
    * use `clang` of LLVM in Windows since MSVC has different compiling way for `template`
    * use `--no-isolation` for `scikit-build` in Windows
* For linux wheel naming convention, we cannot use x86_64, x86_i386 anymore for pypi repository. https://peps.python.org/pep-0600/
    * use `auditwheel` for it

### New Contributors
* @hkmoon made their first contribution in https://github.com/hkmoon/b2/pull/1

_______________________________________________________________________________

## [1.0.1] - 2025-05-06

This is the initial version of the project.

### Added

- The base project

[CHANGELOG.md]: https://keepachangelog.com/en/1.1.0/
[Semantic Versioning]: http://semver.org/

<!-- markdownlint-configure-file {
    "MD022": false,
    "MD024": false,
    "MD030": false,
    "MD032": false
} -->
<!--
    MD022: Blanks around headings
    MD024: No duplicate headings
    MD030: Spaces after list markers
    MD032: Blanks around lists
-->
