# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Bertini 2 (b2) is a C++17 numerical algebraic geometry library with Python bindings. It implements homotopy continuation for solving polynomial systems, including path tracking, endgames (power series, Cauchy), and start systems (total degree, multihomogeneous). The Python package is published to PyPI as `bertini`.

## Build Commands

### C++ Core Library (CMake + Ninja)

```bash
# Configure (from repo root)
cmake -DENABLE_UNIT_TESTING=ON -G Ninja -B build -S .

# Build everything (core library, bindings, exe, tests)
cmake --build build --target all --config Release

# For iterative C++ work, build just the core library first -- it's much faster, and
# the heavy Boost.Python/eigenpy bindings (`_pybertini`) only need rebuilding when the
# bindings themselves change:
cmake --build build --target bertini2 --config Release

# Run all C++ tests
ctest --test-dir build/core
```

### Python Wheel (scikit-build-core)

```bash
python3 -m build --wheel
```

The build system uses `scikit-build-core` (configured in `pyproject.toml`). The wheel build invokes CMake internally.

### macOS Dependencies (Homebrew)

```bash
brew install gmp mpfr libmpc flint eigen eigenpy boost boost-python3
```

### Linux/CI Dependencies (conda)

Use `environment.yml` (Ubuntu) or `environment-win.yml` (Windows) with conda/mamba/micromamba.

**Compiler: GCC 15.**  CI's Linux C++ jobs run on Ubuntu 26.04 and compile with its GCC 15, and
`environment.yml` pins `gxx==15.3.0` to match, so code that builds locally builds in CI.  GCC 15
is stricter than 13 (e.g. about headers that used to arrive indirectly); when moving the
compiler, the build directory must be recreated -- CMake will not switch compilers in place.

## Running Tests

### C++ Tests (Boost.Test)

Test executables are defined in `core/CMakeLists.txt` (`b2_add_test_executable`), one per
subsystem: `test_numbers`, `test_intervals`, `test_symbolics`, `test_system`, `test_start_systems`,
`test_records` (these six were `test_classes`), each built from its folder of `core/test/`,
`test_blackbox`, `test_classic`, `test_endgames`, `test_generating`, `test_nag_algorithms`,
`test_nag_datatypes`, `test_pool`, `test_settings`, `test_tracking_basics`, `test_flint`, and with
MPI `test_process_groups`.  They share one Boost.Test main and its fixtures
(`core/test/utility/test_main.cpp`), so no test source defines `BOOST_TEST_MODULE` or a `DYN_LINK`
macro.  **ctest runs each top-level suite as its own test**, `<executable>/<suite>`, found when ctest
starts (`cmake/B2DiscoverTestSuites.cmake`): a new suite is a new test with nothing to register.

```bash
ctest --test-dir build/core -j 8                      # everything, 8 at a time
ctest --test-dir build/core -R test_system/           # one executable's suites
ctest --test-dir build/core -L ambient_threads        # the suites the two thread legs differ on
ctest --test-dir build/core -LE slow                  # a quick loop: all but the few slow suites
./build/core/test_nag_algorithms --run_test=zero_dim  # one suite directly
```

A suite's Boost.Test labels are ctest labels, so they are written in the source:
`BOOST_AUTO_TEST_SUITE(name, * boost::unit_test::label("ambient_threads"))`.  **`ambient_threads`**: a
solve in the suite takes its thread count from `BERTINI_NUM_THREADS` (sets no `num_threads`), so its
results differ between the threaded and serial legs; a new suite that solves this way carries it.
**`slow`**: seconds rather than milliseconds; ctest starts these first.  Every suite must pass when
run alone (`--run_test=<suite>`): one that sets the default precision or the seed sets what it
uses itself.  The test files compile at `-O1` (`BERTINI2_TEST_OPTIMIZATION`) and the library at
`-O3`: the time a test spends is in the library (with AppleClang before 21 the tests stay at -O3:
at -O1, AppleClang 17 let a Spirit exception escape its handler).  **Each test file's body is in
`namespace <file>_tests { ... }`**, so that CI can compile them in unity batches
(`-DBERTINI2_TEST_UNITY_BUILD=ON`, eight files to a translation unit, 37% less compile CPU; off
by default locally); a file-scope helper, alias or `using namespace` outside it collides with
whichever file shares its batch.  See ADR-0106.

**Threads.**  A solve's own `num_threads`, when it is not 0, wins; 0 (the default) means "not set"
and follows `BERTINI_NUM_THREADS` if set, else every CPU the process may run on (ADR-0100, which
superseded ADR-0070's order).  So a test or caller that needs a particular count sets it, and the
variable never overrides it.  It does *not*
read `OMP_NUM_THREADS`, which is numpy's OpenBLAS setting.  CI runs the C++ suite with the variable
unset and again with `BERTINI_NUM_THREADS=1` (that leg only for the suites labelled
`ambient_threads`, the ones it changes); do the same locally (the bert2 MCP's `ctest` tool does both
with `threads: "both"`).  Under `mpirun`, several ranks on one machine each default to all the CPUs they
may run on, so set the variable there.

**Seeds.**  To `set_random_seed` / `SetGlobalSeed`, 0 is an ordinary seed, as in numpy;
`set_random_seed()` (or `None`) draws one from entropy and returns it.  A classic input file's
`randomseed: 0` keeps Bertini 1's meaning, "draw from entropy" (ADR-0072).  A reproducible test sets
a seed explicitly.

**Timing multiprecision from Python on Linux.**  `import bertini` loads MPFR late, and its
thread-local block does not fit glibc's default static reserve, so every MPFR operation reads its
per-thread state through the dynamic loader: about 9% of a multiprecision step (#548).
`GLIBC_TUNABLES=glibc.rtld.optional_static_tls=65536` removes it (glibc reads it only at process
start, so it cannot be set from Python).  An A/B timing of multiprecision code from Python must
hold this setting fixed on both sides; the C++ executables load MPFR at startup and never pay it.

### Python Tests

`pytest` is the single way to run the Python tests (the suites are plain pytest
functions + fixtures; the old `unittest` `TextTestRunner` aggregator scripts are gone):

```bash
pytest python/test/
```

The multiprecision default precision is **global mutable state**
(`bertini.default_precision(n)`). An **autouse fixture in `python/test/conftest.py`**
(`_reset_precision`) resets it to a known baseline (`DEFAULT_TEST_PRECISION = 30`) before
every test and restores it afterward, so no test can inherit a neighbor's precision — do
**not** re-introduce per-test `default_precision(...)` setup. To override the precision for
a specific test, use the `precision` fixture (parametrize it indirectly, e.g.
`@pytest.mark.parametrize("precision", [30, 50, 80], indirect=True)` with a
precision-derived tolerance). When adding or debugging precision-sensitive tests, run the
file on its own (`pytest python/test/classes/<file>.py`) to confirm it does not depend on
cross-test state.

### Tutorial doctests and doc figures

Tutorial code blocks are executable and CI-tested: `python -m sphinx -b doctest source
build/doctest` from `python/docs/` (the output goes under `python/docs/build/`, which is
gitignored).  Behavior changes that alter tutorial output (path counts, verdicts, printed
tables) will fail there -- update the prose *and* the doctest expectations together.

**Before pushing any docstring change, run `PYTHON=<env python> tools/build_docs_check.sh`**: CI's
docs job, the doctests and `sphinx-build -b html -W`.  The doc lints never render a docstring, so
only this catches reStructuredText in one, and binding docstrings (`python_bindings/src/*_export.cpp`)
are rendered too, after the bindings are rebuilt and installed.  `|x|` in a docstring is a
substitution reference: write a formula with bars as a literal, ``` ``max_i |p_i|`` ```.

Committed tutorial figures ship as **both** `.png` and `.svg` and are regenerated ONLY
through `tools/refresh_doc_artifacts.py`.  Mind the flags: the default (no flags) runs the
**timing benchmark tables**, not plots -- to redraw one figure use
`python tools/refresh_doc_artifacts.py --plots --only <name>`.

How the plot refresh works, so a new plot script fits it:
- The tool runs each script **with its image folder as the working directory**, so a script
  saves with plain filenames (`fig.savefig('name.svg')`) and needs no path handling.  A new
  figure needs an entry in the tool's `_plots()` manifest.
- A plot **fails** if its image folder does not exist, or if any image its entry lists was not
  written during the run -- a clean exit alone is not success.
- Solve records go under the docs' gitignored build output, never into `python/docs/source`:
  the refresh records each plot to `python/docs/build/refresh_records/<plot>/`, and the doctest
  build (via `conf.py`) to `python/docs/build/doctest_records/`.  Both are **emptied before each
  run**: records kept from an earlier run would *recall* a solve instead of computing it, which
  draws a figure from an older library and leaves path observers with nothing to see.

## Architecture

The project has three layers, built in order:

1. **`core/`** -- C++ shared library (`libbertini2`). Header-only-heavy design under `core/include/bertini2/`. Key subsystems:
   - `function_tree/` -- Expression tree (nodes, operators, symbols) for *building and representing* polynomial systems. Nodes no longer evaluate: node-level recursive evaluation was removed -- the **SLP (`straight_line_program`) is the sole evaluator** (compile a system once, evaluate the compiled program). `Function`/`Handle` are gone; `NamedExpression` is the sole root node. See ADR-0027 (SLP: immutable Program + per-thread Memory) and ADR-0028 (named-node taxonomy).
   - `system/` -- Polynomial system construction, start systems (`start/total_degree_linear_product.hpp`, `start/mhom.hpp`), patches, slices.  **Variables are canonical by name** (`Variable::Make` interns), and every operation that combines systems (`Concatenate`, `MakeStraightLineHomotopy`, `+=`) makes ONE check, `CheckVariableStructuresMatch`: same variables, same groups, same order.  Do not compare counts, and do not give an operation its own comparison.  A `System` or `Slice` loaded from an archive re-interns itself as the last step of the load, so copies and unpickled systems recombine with their originals; a new archivable class that holds nodes needs the same step.  See ADR-0068.  **A parameter is a `Variable` with the parameter role in a System** (`AddParameter`; a variable has one role), and a System with parameters is a family: `Specialize` / `SetParameterValues` give values and the parameters stay parameters, so every member shares one compiled program (the SLP takes the values as a third input bank, frozen inputs of its tape).  A value is an `ExactNumber` and is never rounded in place.  `ContentDigest()` includes the values and `ParameterizedSystemDigest()` leaves them out; never take them out of the first, or recall hands one member another's answer.  Every variable in a function must have a role, checked by `BlocksOfTheWholeSystem()`: a function that reads the system as a whole takes the blocks from it and has no check of its own, and `AddFunction` checks nothing.  See ADR-0112.  **A structured block may be given a name and never has to be** (`blocks::OptionallyNamed`; the polynomial block has none; never a default name, which makes two plain adds and `Concatenate` clash), and its kind is `static constexpr std::string_view kind` on the class.  **Every slice of a System is a parameter of it** (`AddSlice`; the slice it is added with is its first value; there is no flag and no `Slice::AddTo`), and one may be added with no value yet (`AddSliceOfDimension`): `SliceValuedParameter` stands for it, by name or, without one, by its place among the system's slices, has no coefficients in it, and takes `Slice`s as values through `ParameterValues`, never a bare matrix; never make a `Slice` its own handle or a key.  Linear rows added as a linear-forms block (`AddBlock`, Python `add_linear`) are equations of the problem and not slices; the block's mark (`LinearFormsBlock::IsParameter`) is set by the function that added it.  `LinearFormsBlock::Coefficients()` throws for a slice with no value, so a reader of a block's shape asks `NumFunctions()` and `NumColumns()`, and nothing reads zeros in a missing value's place.  `Homogenize` does not remember a slice's rows: `NaturalFunctionsInUserCoordinates` writes them from the slice's value now; never put them back into the snapshot, where they would be one member's rows in the family's digest.  `&` concatenates slices and systems, and a `Slice` has no `+`.  A block's name and mark are members of the block so every copy carries them: a block class with a hand-written copy copies its `OptionallyNamed` base, and archives `name_`.  In Python every add on a System returns the system, and the slices are in `system.slices`.  See ADR-0113.  **A homotopy's gamma is always said** (`Gamma::None()`, `Gamma::Random()`, `Gamma::Value(g)`; Python `gamma='none'`, `'random'` or a number): never give a builder a default for it, and never let `projectivize` fall back to building a homotopy over the coordinates as given, which it used to do without saying.  There is one straight-line builder, `MakeStraightLineHomotopy(target, start[, fixed], gamma)`, with the start and target in that order.  **A family has a parameter homotopy** (`MakeParameterHomotopyProjectivized`, `MakeParameterHomotopyAsGiven`; a `ParameterHomotopy` object, a friend of `System`): it is built once for a family and a gamma, and each use gives it a start and a target (`SetStartAndTarget`, or `Specialize` for a copy that shares the compiled program), the start stating every parameter and the target naming what moves.  What moves is decided by comparing the values as given, exactly; never add a tolerance there, never decide it by evaluating, and never blend a row that is held.  A symbol is replaced by its curve between two parameters of the homotopy, `tau*s0 + (1-tau)*s1` with `tau = gamma*t/(gamma*t + (1-t))` (the Bertini book's equation (6.4); one shared node, so one division), and the gamma stays on it: never the bare blend, which starts at `gamma*s0`; a slice becomes a `blocks::MovingLinearFormsBlock`, which holds both ends and blends the rows that differ; a random gamma is a value given with `SetGamma`.  A new block type goes into the `Block` variant, the canonical encoding and its decoder, the JSON summary and `AppendBlockAsNodes`.  See ADR-0114.  **A System also evaluates over intervals** (`complex_iv_mp`, and `complex_iv_dbl` for systems of field operations and integer powers; ADR-0082): values and Jacobian over a box enclose those at every point of it.  The SLP names its four number families (double, multiprecision, multiprecision interval, double interval) and keeps a constants-valid flag and an outputs-current flag for each (an input setter clears its own family's outputs-current flag, and only when an input changes; a change of precision clears both multiprecision families'); never write "not double" to mean multiprecision there, and ask `IsVariablePrecision<T>` (false for both double families), never `!is_same<T, complex_dbl>`, where the question is whether a type's precision can change (a fixed-precision type, double or any other, answers false).  **Interval storage is made at first use, per family**: the SLP's interval register banks (`EnsureIntervalBanks`), a block's interval copy of its coefficients (`EnsureIntervalWorking<T>`, dropped by `ForgetIntervalWorking` when the coefficients change or on load) and the patch's; nothing for intervals is built at construction, and a new holder of coefficients follows the same rule.  A block evaluates over intervals only if it opts in (`blocks::EvaluatesOverIntervals`); every block type there is does, and the patch evaluates too, each holder of coefficients through an interval copy of its master coefficients (exact for the multiprecision intervals, enclosed and rounded outward for the double ones), never the rounded working copy (#567).  An interval evaluation never rounds a stored value (a float literal, an entry of a randomization matrix): a holder sets an interval's precision with `WorkingPrecision`, which leaves the ball as it is, never `Precision`, which rounds it outward (ADR-0111).  **A holder's multiprecision working copy of its coefficients is its master rounded once to the working precision** (ADR-0071's amendment, #673): made in one function (`Patch::RoundWorkingCoefficients`, the blocks' `RoundWorking`) when the holder is made, copied or loaded and at every change of precision; never rounded again in place to reach a lower precision, and never left at the master's digits, or what a system computes depends on what it computed before.  A random master (a patch, a slice, gamma, a start system's or `Randomize`'s coefficients) is drawn at `MaxPrecisionAllowed()`, never at the default precision in force.
   - `trackers/` -- Path tracking (fixed-precision and adaptive-precision trackers, predictors, Newton correctors).  **A path's result depends on the systems, the settings, the seed and its index -- never on what a reused tracker or endgame ran before it, or on how many paths its solve has**, so threaded, MPI and serial solves are bit-identical path by path (ADR-0071).  A track or run sets what it uses from its own inputs, not from a leftover member; a random direction is stored as drawn and every working copy derived from it, never rounded in place; a per-path direction is drawn at run start after the per-path reseed, never lazily.  A new member of a tracker or endgame needs a stated place where each track gives it its value.
   - `endgames/` -- Power series and Cauchy endgames for singular endpoint handling, and the endgame that is off (`NoEndgame`, ADR-0125).  The Cauchy endgame goes around its circles on H(x, c + e^w), made by `System::SubstitutePathVariable` (ADR-0098), so **every block whose functions depend on the path variable holds that dependence as nodes** and substitutes it, as the polynomial, blend and moving-slice blocks do (ADR-0129): a block that computes from the path variable's value cannot be substituted, and no path of a homotopy with one can finish in the Cauchy endgame.
   - `parallel/` -- Threads and processes.  **MPI is a library of its own, `bertini2_mpi`** (ADR-0099): an algorithm on several processes talks only to a `parallel::ProcessGroup` (rank, size, manager = its rank 0, typed `Broadcast`/`Send`/`Receive`, the manager/worker rounds), never to MPI and never to `parallel::World()`; `MpiProcessGroup` (any communicator, split ones included) and every `#include <mpi.h>` live in `bertini2_mpi`, whose MPI flags are PRIVATE.  Do not put `BERTINI2_HAVE_MPI`, `MPI::MPI_CXX` or an MPI `#ifdef` back into `bertini2`, a header or the bindings: then MPI and non-MPI builds share nothing again.  Wheels build with `ENABLE_MPI=OFF`; Python MPI (`solve(communicator=comm)`) needs a source build against mpi4py's MPI (`bertini.parallel.have_mpi()`).  `test_process_groups` runs under `mpirun -n 4`.
   - `nag_algorithms/` -- Higher-level algorithms (zero-dim solve; numerical irreducible decomposition is *framework scaffolding* -- not yet implemented, its `Solve()` throws).  **A solve returns its result, and the solver holds none** (ADR-0115): `Solve()` / `RunParallel(group)` return a `ZeroDimResult<ComplexT>`, `Run()` a `std::unique_ptr<AnyResult>`; the only result a solver keeps is the partial one of a solve that threw (`HasPartialResult()` / `PartialResult()`, Python `solver.partial_result`, a state named with no verb).  Never put a result accessor back on a solver, never give a result a reference to its solver, and begin every solve with a fresh result (`BeginResult`).  Code that needs a solve's results takes the result (the classic writers do, and `AlgorithmComplete::Result()` carries it).  In Python the one type is `bertini.ZeroDimResult`, read with square brackets: `result.solutions` (the distinct finite solutions) and `result.paths` (every path), whose views (`real`, `nonreal`, `singular`, `nonsingular`; `infinite`, `failed`, `nonsolutions`, `not_selected`) hold the same objects and never renumber, so `solution.index` and `path.index` each mean one thing; facts are attributes; never add a second spelling or a method form, never hand out a loose index, and never reuse the name `solution_index`.  An endpoint (what one path computed) is not a solution (a distinct point one or more paths ended at): `path.solution`, `solution.paths`.  How a path ended is decided only by `HowPathEnded` (`PathEnding`), which the report and the views share; a path the solve was told not to track is `SuccessCode::NotSelected`, and `NeverStarted` means a stop prevented it.  Whether a solve is complete is decided only by `algorithm::IsComplete(metadata, midpath)`: no path `Failed` (never started included), none `NotSelected`, and no crossing left unresolved; `ZeroDimResult::IsComplete()` (Python `result.is_complete`) and `SolveReport::is_complete` both read it, and never get a second definition.  A property is documented by its own docstring and not also in its class's `Attributes` section (Sphinx warns of the duplicate).  **A homotopy solver serves many solves** (ADR-0123): `HomotopySolver(homotopy, target)`, `HomotopySolver(homotopy, target, start, gamma)` (a straight-line homotopy) or `HomotopySolver(parameter_homotopy)` keeps its own copy, compiled once, and each solve is given where its paths start (`Solve(start)`, `Solve(start_set, target_values)`; Python `solver.solve(start, start_parameters=, target_parameters=, settings=)`); never give a solver start points at construction or keep them between solves.  The patch is the homotopy's, drawn once; a random gamma is drawn per solve from a stream keyed by the seed (Python's solve advances the seed chain first; the C++ `Solve` and `retrack` do not).  Settings given to a solve are configs for that solve only.  A result of a member supplies the start values, and `start_parameters=` beside it is refused.  A result says `Parameters()`, `StartParameters()`, `MovedParameters()`, `GammaUsed()`, `StartSystemDigest()` and `Path(i).Start()`; for a homotopy built as a plain system the start facts and the gamma throw (`KnowsItsStart()`, `KnowsItsGamma()`): never return an empty value beside one that means "none".  Every result has `RunId()`, recorded or not, and `WasRecorded()`.  **The endgame is a setting, and a solver holds every setting it runs with** (ADR-0124): `ZeroDimConfig::endgame` (`algorithm::Endgame`; Python `zero_dim.endgame`; classic `endgamenum`) selects it, the solvers are templates on the tracker alone (`HomotopySolver<Tracker, System>`), and the selected endgame lives in a `std::variant` (`endgame::EndgameSelection<Tracker>`) reached with `std::visit`, with no forwarding class in front of it.  The solver's configs are its own, its tracker's and every endgame's; `Set` gives the tracker and the selected endgame theirs, and the solver hands out neither (no `GetTracker`, `GetEndgame`, `get_tracker`, `get_endgame`).  Never add a getter for a solver's parts or a second way to one of its settings; a tracker or an endgame made alone is configured by whoever made it.  A new endgame is one more alternative of the variant and one more value of `algorithm::Endgame`, never a template argument.  **The endgame can be off** (ADR-0125): `Endgame::None` (Python `'none'`, classic `endgamenum: 0`) selects `endgame::NoEndgame`, which tracks to the target time and takes Newton steps there, each measured as the endgames measure convergence, until one is under `final_tolerance`, else `FailedToConverge`; it has no cycle number, and the only thing that justifies it is the caller's knowing that every endpoint is nonsingular, which nothing checks: every document of it says so.  Never give it a condition-number watch or a failure code of its own without a decision, and never let Python's `None` mean it.  A solve whose `max_num_steps * max_step_size` cannot reach the end of a tracking call the solver makes is refused when it starts (`tracking::IsStepBudgetInsufficient`, which can say only "insufficient").  An endpoint at infinity has no user coordinates: `SolutionsUserCoords()` is empty for it (`HasEndpointInUserCoords`), and Python's `path.endpoint` is `None`; never dehomogenize a point at infinity for a user.  **A path's metadata is one struct for each stage that computes it** (ADR-0126, `nag_algorithms/zero_dim_metadata.hpp`): `TrackMetaData` (the track to the endgame boundary), `MidpathMetaData` (the midpath check), `EndgameMetaData` (the endgame), `EndpointMetaData` (what the endpoint says about itself: finite, real, nonsolution; judged from that endpoint alone), `SolutionMetaData` (what grouping every endpoint found: multiplicity, `is_solution_representative`, singular), and `ZeroDimMetaData` is the five for one path (`metadata.endgame.cycle_number`, `metadata.endpoint.is_finite`, `metadata.solution.multiplicity`).  A path is not a solution: never put a solution's fact into a track's, an endgame's or an endpoint's struct, never put a fact that needs other paths into `EndpointMetaData`, and never put a flat struct, or flat aliases in Python, back in front of the five.  A stage's step counts, precision facts and time are its own and a path's totals are functions (`NumSuccessfulSteps()`, `MaxPrecisionUsed()`, `LatestTimeUsed()`); never store a total beside its parts, and never `Reset` the precision recorder at the endgame boundary (`BeginNextStage` keeps the stages adding up to the path).  The postprocessors are free functions with no state that set metadata, named for the stage they follow: `PostProcessMidpath` (one check) and `PostProcessEndgame(result_zd, thresholds)` (in place; copy the result first to keep it; Python `bertini.postprocess_endgame` returns a new result), which is `PostProcessEndpoint(path, endpoint, target, thresholds)` on every path (sets `endpoint`, keeping `is_nonsolution`, which only `ZeroDimSolver` finds, after it) and then `PostProcessEndpointsIntoSolutions(result_zd, thresholds)` (sets `solution`); a path gets its `MidpathMetaData` after the resolve rounds, never during them.  The on-disk path record is still flat, derived from the structs.  No function's name ends in `Of`: the call's parentheses say it.  **Each path sets everything it runs with when it starts** (ADR-0127): the solver's settings, then what `settings_per_path` gives the path (`SettingsPerPath`, the last argument of every `Solve` and `RunParallel`; Python `solve(settings_per_path=[(settings, which)])`), then what the re-tracks of crossed paths tighten, which is a count on the solver (`num_retrack_escalations_`) and never a change to a tracker (`SettingsThePathRunsWith`, `GiveThePathItsSettings`).  A new thing a path runs with goes into `SettingsOfOnePath`; never set it on `tracker_` or `endgame_` once per solve.  `SettingsDuringEndgame` (Python `during_endgame`; optional stepping, Newton, predictor) replaces the tracker's settings at the endgame boundary, and the solver's own configs are the settings before it: never add a `SettingsBeforeEndgame`, and never let a flat `solver.set(predictor=...)` reach `during_endgame`.  `settings_per_path` joins the ask in a slot of its own, present only when some path is given settings; every rank of a group is given the same and the ranks compare them, and none is sent.  The wall-clock budget of a path is `TrackerConfig::max_path_wall_clock_duration`, in no identity and in no canonical text; a tracker made alone does not read it.  A member added to `SettingsForSomePaths` goes into the six places the ADR lists.  **A solve may give each path its own start and target** (ADR-0128): `Solve(start, start_values, target_values)` with a `ParameterValuesPerPath` for each end (Python: a list for `start_parameters` or `target_parameters`, a dict beside it being the same for every path).  Each path sets its values when it starts, after its settings (`GiveThePathItsValues`): on the parameter homotopy its tracker tracks (a thread's own copy), on the endgame's copy, and as the system it ends on; the endgame is given its tracker again, and the tracker is given the auto bounds worked out for the path's homotopy when the solve began (once for each pair of start and target values some path has).  Anything derived from the homotopy and kept between paths is dropped or worked out again there.  Endpoints of one target are grouped into solutions together and two targets are never mixed (`target_of_path_`, read by `PostProcessEndpointsIntoSolutions`); targets are the same when their values are equal as given, exactly (`HaveTheSameValues`): never a tolerance, never by evaluating.  The midpath check compares only paths with the same start and target.  A result says one thing for all only where its paths agree (`HasOneTarget()`, `HasOneStart()`; otherwise `Parameters()`, `TargetSystem()` and the start facts throw), and code that needs a result's coordinates takes `CorrespondingSystem()`, never `TargetSystem()`.  The solve runs on threads only and is not recorded (`NotRecordedForOneSolve`): do not record or recall it before each path's values are in its ask.  **An adaptive-precision bound is a number or auto** (ADR-0116): auto bounds are worked out when each solve starts, from the homotopy with its values, from a stream of their own; the config's identity holds `auto`, the result and the run header the numbers; a homotopy's coefficient bound is taken at t = 1, 3/4, 1/2, 1/4, 0; a tracker's `SetSystem` does not work them out.  `krawczyk.hpp` is the **Krawczyk test** (ADR-0094): an interval certificate that a box holds exactly one root of a square system, or none.  From Python the entry point is `bertini.certify(system, point)` (`python/bertini/_certify.py`), which chooses the box and the precision and returns a certificate whose yes-or-no answers are named `is_...`; `bertini.interval.krawczyk` is the test under it.  `certify` tries **double precision first** (`KrawczykInDouble`: the multiprecision box is rounded outward to doubles and tested, and UniqueRoot is returned only when the image, enclosed back in multiprecision, lies in the box that was asked about; never report the double box, and never drop that containment); a certificate reached in double has `precision` 16 and is otherwise the same object.  It checks the two conditions of Theorem 3.6 of Breiding-Rose-Timme (arXiv:2011.05000) for complex rectangles -- the image lies in the box AND `sqrt(2) * ||1 - Y JF(X)|| < 1` -- which is not the real-interval test ("image in the interior"); do not substitute one for the other, and do not read "same root" from two certified boxes that merely overlap.  The test's two cubic steps are FLINT calls in `interval_mp.hpp`: `MatrixProduct` (an interval matrix product, rigorous) for `Y JF(X)`, and `ApproximateInverse` (floating point, no error bound) for `Y`, which need not be exact; never use the second where an enclosure is needed.  The theorem needs a system analytic on the box, so an interval evaluation watches each function with a branch cut (`log`, `sqrt`, non-integer power, inverse trig): if the enclosure of its operand over the box meets the cut, the test stops Undecided with `undecided_due_to_branch_cut` (`System::IntervalEvaluationMetBranchCut`, #575); a new SLP operation with a branch cut must test its operand in `SLPProgram::Eval` and join `HasBranchCutOperation`'s mask, and a non-holomorphic one must leave every box undecided.  A certificate is only as good as the Jacobian under it: `the_jacobian_the_test_uses_is_the_derivative` checks every kind of function against a difference quotient, and a new node type's `Differentiate` belongs in it.
   - `records/` -- The structured records directory (record schema `b2rec/1`, spec at `docs/records/b2rec-1.md`): durable, self-describing run records with full provenance and resume-by-recall.  `RecordsDirectory` = append-only JSONL `history/` + content-addressed `definitions/` under kind folders (`systems/`, `configs/`, `givens/`, ...); `README.txt` and `INDEX.txt` (written only on request) are derived, rebuildable views, never truth.  **Recording is opt-in for every face, the CLI included, and what a solve does to a directory must not depend on how much is already in it** (ADR-0091): no solve scans the history for a new ask or rebuilds `INDEX.txt`.  Solvers write through the emission seam in `nag_algorithms` (`RecordTo(...)` or the ambient `BERTINI_RECORDS_DIR`); with recording on, a solve is *ensure-answered* -- paths already recorded for an identical ask (system digest + settings digest + seed) are **recalled**, not recomputed.  See ADR-0042..0047 and "Persistent digests" below.  A records **session lasts the whole process**: `RecordsDirectory::Shared()` keeps one instance -- one history file -- per directory per process however many solves attach, and a directory's files close as soon as no solve is using it (ADR-0066).  Do not return it to weak ownership: a parameter sweep then claims a session file per solve and dies after 25 in one second.
   - `io/parsing/` -- Boost.Spirit Qi parsers for classic Bertini input format.  **A classic setting's name lives in one place**, its config's `classic::ClassicNames<Config>` table (`io/classic_settings.hpp`): the settings grammars take their names from it, `classic::WriteClassic` writes from it, and `ClassicSettingsIn` refuses a `CONFIG` name no table has (ADR-0120).  A new setting goes into the table, its grammar and its writer; never a literal in a grammar or a typed-in value in a writer.  `io/json_writer.hpp` renders a System's parts (variable groups, functions, blocks, patches) as JSON for the records archive -- classic syntax is an INPUT/compat format only (it cannot express block structure) and never appears inside records.
   - `blackbox/` -- CLI executable entry point (CMake target `bertini2_exe`, binary named `bertini2`)

2. **`python_bindings/`** -- Boost.Python + eigenpy bindings producing `_pybertini` native module. Each `*_export.cpp` wraps the corresponding C++ subsystem. Depends on `eigenpy` for NumPy/Eigen interop.

3. **`python/bertini/`** -- Pure Python package that wraps `_pybertini` into a user-friendly API. Submodules mirror the C++ structure: `function_tree`, `system`, `tracking`, `endgame`, `parse`, `nag_algorithm`, `multiprec`, etc.

## Persistent Digests -- stable within a release line

Systems and configurations have **stable cross-session identities**: SHA-256 digests over
versioned canonical text encodings (`b2sysenc/<n>` for Systems, ADR-0042; `b2cfgenc/<n>`
for configs, ADR-0043; seeds are rooted per `b2rand/1`, ADR-0044).  Records reference
objects by digest, so equal objects must digest equally across machines and compilers, and
across every build that writes the same encoding version.  **Recall promises what
this build would have computed** (ADR-0090): every ask carries `computed_by`, the library version
and `BehaviorNumber` (`core/include/bertini2/records/producer.hpp`).  **A commit that changes any
numerical result raises `BehaviorNumber`**, and regenerates
`core/test/nag_algorithms/data/behavior.txt` if the reference solves moved; a bit-identical
change does not.  Records of other versions stay readable but are not recalled.  Likewise an
encoding version bump (4.0.0 moved Systems to `b2sysenc/2`, ADR-0059) makes earlier records new asks rather than recalls, and that is the
honest outcome, because a newer algorithm may not compute what the old one did.  The
discipline below stays exactly as strict; what it guarantees is stability *within* a version.
Rules that follow:

- **The canonical texts are digest preimages, never presentation.**  Exact values only
  (doubles as IEEE-754 bit patterns `d64:<16 hex>`, rationals via exact `.str()`, enums by
  fixed name tables).  Human-readable JSON views are *derived* from them and free to
  change only if the transform is invertible.  Never "improve" an encoding for
  readability.
- **Adding a field to a config struct REQUIRES extending its encoder** (they are
  hand-maintained mirrors, like `serialize`), and an identity-affecting encoder change
  REQUIRES, in the same commit: regenerate the golden digest fixture
  (`core/test/data/{config,system}_digest_fixture.txt` -- run the test, it prints
  the new digests) and update the version registry
  (`core/test/data/{config,system}_encoding_versions.txt`).  **At most one encoding
  version per released library version**, so what you do to the registry depends on whether
  its top line has shipped: while a release is unreleased its line is edited **in place**
  (new hash, same token); once it has shipped it is history, and you bump the token and
  append.  The failing test computes the hash and tells you which of the two to do.  Line
  *k* carries version suffix *k*, every line records the release it first shipped in, and
  no two lines may claim the same release.  Tests enforce all of this
  (`core/test/utility/encoding_registry.hpp`, ADR-0061).
- Deliberately excluded from identity: the RNG seed (its own slot in the ask, beside the
  config digest), `ZeroDimConfig::num_threads` (thread count must not change what was
  computed), and all transient eval state.

## Key Dependencies

- **GMP/MPFR/MPC** -- Arbitrary-precision arithmetic (found via custom CMake modules in `cmake/`)
- **FLINT** (>= 3.0; found via `cmake/FindFLINT.cmake`, linked PUBLIC; **required**, with no build option to leave it out, ADR-0075) -- carries Arb, the arbitrary-precision ball arithmetic behind b2's multiprecision interval types, and `double_interval.h` (`di_t`), behind the double ones (#412).  The double intervals round in software: FLINT computes each endpoint in round-to-nearest and moves it outward; never switch the processor's rounding mode or add a compiler flag for it, never replace a `di_fast_` operation by arithmetic of our own, and keep the exact identities with the point zero in `interval_dbl.hpp` (a real box stays real through them).  `info.flint_version()` reports the linked version.  FLINT needs GMP >= 6.2.1 and the manylinux base (AlmaLinux 9) ships 6.2.0, so the Linux deps image builds GMP (fat on x86_64), MPFR, MPC and FLINT from source into `/usr/local`, stripped -- an unstripped `libflint.so` adds ~25 MB to a wheel; the four versions are pinned in `.github/ci-deps-versions.env` and the image tag carries `-flint<version>`.  macOS takes `flint` from Homebrew, Windows `libflint` from conda-forge, the Ubuntu C++ job `libflint-dev` from apt.  FLINT declares its `mpz`/`mpfr` conversions only when `<gmp.h>`/`<mpfr.h>` are included before its headers.  `flint.h` also does `#define __attribute__(x)` (empty) on a compiler without `__GNUC__`, which clang-cl is, and Boost spells `dllimport`/`dllexport` with `__attribute__` there: every Boost header included afterwards lost them (Boost.Test data unresolved at link, `PyInit__pybertini` not exported).  `interval_mp.hpp` undefines the macro after its FLINT includes; any other file that includes a FLINT header does the same, or includes `interval_mp.hpp` instead.
- **Eigen** -- Linear algebra. **Not** pinned in cmake (`find_package(Eigen3)`, no version floor; the bindings' pkg-config says `>= 3.4.0`). In practice the version is coupled to the eigenpy build: the wheels use **Eigen 5.0.1** (`EIGEN_VERSION`), the Eigen conda-forge builds eigenpy 4 against, and every prebuilt bundle carries Eigen's headers beside the eigenpy built against them.  The Linux C++ test job uses Ubuntu's Eigen 3.4.0, which keeps the floor built and tested.  Newer Eigen is welcome -- we *want* upstream improvements -- but it must be matched by an eigenpy built against the same Eigen (they share Eigen types across the binding ABI).
- **Boost** (serialization, filesystem, log, graph, regex, timer, chrono, thread, unit_test_framework, python) -- no minimum version pinned in cmake; `boost_system` is conditionally linked for Boost < 1.89 (header-only from 1.89). Boost.Python is ABI-locked to one CPython version, so it is built **per target Python** -- but this now happens **once, up front, in the prebuilt CI deps** (Linux image / macOS tarballs, ADR-0049), *not* recompiled in every wheel run.
- **eigenpy** -- Eigen/NumPy bridge for Python bindings. **Prebuilt** into the CI deps (image/tarballs), not built-from-source per run, against the chosen Eigen -- eigenpy and bertini must use the *same* Eigen. The version is single-sourced in `.github/ci-deps-versions.env` (`EIGENPY_VERSION`, currently `4.0.0`; ADR-0121).  eigenpy 4 has no release tarball: the recipes build GitHub's archive of its tag against a pinned jrl-cmakemodules (`JRL_CMAKEMODULES_VERSION`), since eigenpy's CMake would otherwise fetch that project's `master`.  The Python floor is 3.12, numpy 2.5's (ADR-0122).  **CI compiles no dependency in a run (ADR-0121):** the wheels take Boost and eigenpy from the prebuilt image and bundles, which `build-ci-image.yml` and `build-macos-deps.yml` build once per bundle (only the ones the `ci-deps` release lacks), Windows and the Python MPI job take theirs from conda-forge, and the Linux C++ tests Ubuntu's Boost.  A missing bundle fails the wheel job, naming the workflow that builds it.  **A wheel is not ABI-coupled to a user's own eigenpy:** `auditwheel`/`delocate` bundle private, renamed copies of eigenpy and Boost.Python (`bertini2.libs/libeigenpy-<hash>.so`, `libboost_python3XX-<hash>.so...`), and Python loads extensions `RTLD_LOCAL`, so a PyPI `eigenpy` in the same process loads its own copies beside ours (verified 2026-09-28: both import orders, no warnings, arrays pass both ways).  Only numpy arrays cross between the two; another library's Boost.Python objects do not convert (a clean `TypeError`).  The coupling that does exist is for **source builds** against shared libraries (conda, Homebrew), which must use the same eigenpy and Eigen as the environment.
- **jrl-cmakemodules** -- CMake helper macros (auto-fetched via FetchContent if not found)

## Build System Notes

- The root `CMakeLists.txt` uses `jrl-cmakemodules` (fetched automatically). It currently only adds `core/` as a subdirectory; `python_bindings/` and `python/` subdirectory calls are commented out (the wheel build via scikit-build-core handles them).
- `pyproject.toml` configures scikit-build-core: wheel packages from `python/bertini/`, build dir is `bld/`.
- **Developing: install b2 into the environment for real** -- `pip install --no-deps --no-build-isolation -e . -Cbuild-dir=build "-Cbuild.targets=_pybertini;bertini2_exe"` -- so `importlib.metadata.version("bertini2")` reports this build's version (ADR-0101; the environment needs `scikit-build-core>=1.2`, since a build without isolation uses the one installed) and the installed `_pybertini` is the one imports load.  The installed metadata keeps the version of the commit it was installed at; run the install again to move it.  One build directory serves both the editable install and direct `cmake --build build` work; after rebuilding bindings, `cmake --install build --prefix <site-packages>/bertini` refreshes the installed copy.  Do not hand-make a `.pth` or a stub `dist-info` to point at the source tree: nothing keeps its version current.
- Cross-platform: Linux builds in a **custom prebuilt manylinux image** (`ghcr.io/bertiniteam/b2-manylinux-deps`, ADR-0049) + `auditwheel`, one image per architecture -- x86_64 on `ubuntu-26.04`, aarch64 on native `ubuntu-26.04-arm` runners (every workflow names its Ubuntu version rather than `ubuntu-latest`, so an image change is a deliberate edit; the Linux C++ test job compiles with the runner's GCC 15) (tag suffix `-aarch64`); both are full matrix members (C++ tests + every wheel); macOS (arm64 on `macos-15` only; Intel macOS is retired, ADR-0080) uses Homebrew + **prebuilt Boost/eigenpy tarballs** (the `ci-deps` release); Windows uses conda-forge (which already ships prebuilt Boost/eigenpy) + clang-cl (MSVC has template compilation issues).
- `-Werror` is disabled globally. `-pedantic` is stripped from flags.

## CI/CD

- `.github/workflows/build_and_test.yml` -- Builds wheels on Ubuntu/macOS/Windows and runs tests. Triggered by pull requests and pushes to `develop`/`main`.  Docs-only changes (`**/*.md`, `python/docs/**`, `Doxyfile`, `VERSION`) are in `paths-ignore` — but beware: for `pull_request` events GitHub evaluates the filter against the PR's **entire** diff, so a docs-only *push to a PR that also carries code* still re-runs CI (and, via the concurrency group, cancels the PR's in-flight run — batch docs commits with code pushes). Only pushes to `develop`/`main` and PRs whose whole diff is docs-only are skipped.  **So end the last commit message of such a push with `[skip ci]`:** GitHub then starts no run for it, and the run in progress carries on.  Use it when everything the push adds is Markdown, docs text or `VERSION`; never when the push also carries code CI has not tested, since that code would go untested until the next push.  A version bump also edits the encoding registries, which tests read, so run `test_records`, `test_system` and `test_nag_algorithms` locally before skipping.  GitHub reads only the HEAD commit's message.  **Never write that phrase in a PR's title or description:** the merge commit copies them, so the merge to `develop` would run no CI at all (it happened with #586).  Say "the skip-CI marker" there instead.  The same goes for a branch's own commits when the PR is **squash-merged**: the repository's squash message is the list of the PR's commit messages, so a marker in any of them lands in develop's HEAD commit (a merge commit takes the PR's title and description instead, and is safe).  Squash-merge a PR that carries one only after deleting the marker from the squash message.  And a PR page shows only the checks of the PR's newest commit, so a pushed commit carrying the marker hides the run in progress from the PR (it is still running, attached to the commit before) until another push runs CI.  Use the marker on a PR for docs pushes that a code push will follow; when a docs push is the last one before merging, let it run, or post a commit status on the new head that links the run (`gh api -X POST repos/<base>/statuses/<sha> -f state=... -f context=... -f target_url=<run>`).  The C++ suite runs twice per platform, with `BERTINI_NUM_THREADS` unset (threaded) and `=1` (serial).  **Two tiers (ADR-0081):** pushes to `develop`/`main`/`integration/**`, tags and `full_matrix` runs build and test every wheel (each OS at Python 3.12-3.15, the list `PYTHON_VERSIONS` in `.github/ci-deps-versions.env`); a PR into those bases runs the C++ tests on every OS but builds one tested wheel per OS (x86_64 Linux 3.12, aarch64 3.13, Windows 3.14, macOS the newest), because GitHub Free allows five concurrent macOS jobs org-wide and a full-matrix PR needed six.  A PR on sensitive or OS-specific code gets the full matrix from the **`full-matrix` label**: adding it starts a full run (`full_matrix_on_label.yml`), and while it stays on, every push to the PR runs full.  Keep few PRs in flight and batch pushes; a version-specific break shows up in the merge's run.  **macOS runners are the scarce resource (ADR-0097):** GitHub often cannot provide one at all, so a PR asks for one (the newest Python's wheel job also runs the macOS C++ tests, after the wheel) and a full run for three (the other wheels two Pythons to a job).  **A tree is tested job by job:** every job that passes records `tested-<tree>-<job>`, and a push to develop/main/`integration/**` builds only the jobs no run has recorded for its tree (after an ordinary PR, the other Pythons' wheels; after a full one, nothing).  Branch pushes queue rather than cancel each other; PR pushes still replace their run.  To drop a branch run you don't want, cancel it, or type the skip-CI marker into the merge's commit message at merge time (never into the PR's title or description).  **Caches (ADR-0097's amendment):** one compiler cache per OS and architecture, shared by every Python and saved by one job per platform (`save_cache`); a weekly scheduled full run keeps develop's caches warm.  Never put the Python version back into a cache key.  Dead caches are deleted as they die (`cache_cleanup.yml`): a closed PR's, and develop's superseded ones (all but the newest of keys that differ only in their trailing hash), so the 10 GB limit evicts nothing live.  **Less for a PR that cannot need it:** a PR that changed only `python/bertini/` or `python/test/` runs no C++ test job, and the labels `ci:linux` and `ci:no-macos` narrow a PR's runs while iterating (read on the next push; take them off before the run that counts).  What they run is recorded job by job, so develop builds the rest after the merge.  MPI and threading are verified per-platform by the CLI identity test: with a fixed `randomseed`, `main_data` must be *byte-identical* across a serial run, a threaded run, and `mpirun -n 2` with one and with two threads per worker, for both start-system families.  **Wheel builds run CONCURRENTLY with the C++ test jobs, not behind them** — they are independent full compiles (prebuilt deps + cibuildwheel vs. Ubuntu's packages + ctest; different ccache namespaces), so the only gate they share is the cheap `doc_lint`. A C++-test failure still fails the run at the workflow level (and blocks publish); it just no longer serializes the wheels behind ~7 min (unix) / ~22 min (windows) of tests. Do **not** re-add `test_cpp_*` to the wheel jobs' `needs`.
- `.github/workflows/doc_lint.yml` -- A cheap wheel-free doc-correctness gate that **the build matrix depends on** (it runs first; if it fails, nothing compiles). Two parallel jobs, one per language — **run both locally before pushing docs/source changes**, or CI will bounce the whole build:
  - **C++ (`bash tools/doclint.sh`)** — needs `doxygen` on PATH (`brew install doxygen`). Two passes: (1) *correctness* — `@param` names must match signatures, no doc blocks on removed signatures, no unresolved `\ref`/`\cite` (zero tolerance); (2) *undocumented ratchet* — the count in `tools/doc_undocumented_baseline.txt` may only **decrease** (currently `0`, so **every new public C++ entity — including each struct data member — needs a Doxygen comment**, e.g. `///< ...`). `bash tools/doclint.sh --update-baseline` locks in a reduction.
  - **Python (`python tools/py_doclint.py`)** — pure-stdlib `ast`, no build/wheel/pip. Same two-pass shape over `python/bertini/**/*.py`: (1) *correctness* — a numpydoc `Parameters` entry naming a parameter absent from the signature fails (zero tolerance); (2) *undocumented ratchet* — undocumented public entities (module / public class / public function / public method; dunders excluded) counted against `tools/py_doc_undocumented_baseline.txt`, may only **decrease**. `python tools/py_doclint.py --update-baseline` locks in a reduction. Only lints the pure-Python layer; native `_pybertini` docstrings (Boost.Python strings in `python_bindings/src/*_export.cpp`) are invisible to a wheel-free tool.
- `.github/workflows/publish.yml` -- Runs on version tags only: a pre-release tag (`v5.0.0rc1`, `.devN`, `aN`, `bN`) publishes to TestPyPI, a release tag (`v5.0.0`) to PyPI, with Sigstore signing and a GitHub Release.  It publishes the wheels of a full build-and-test run and an sdist (`build_sdist`), whose version is checked against the tag.  `set_versions` fails any run of a commit past a release whose `VERSION` was not moved on (`tools/b2_version.py --check`, ADR-0101).  The GitHub release's notes are CHANGELOG.md's top block (between the first two lines of 79 underscores), and a final release **fails in its first job, before anything builds**, unless that block's heading is `## [X.Y.Z] - YYYY-MM-DD` for the tag's version -- so date the entry (replace `unreleased`) before tagging.  `tools/release_notes.py` does the extraction and the check; pull requests do not run it.

### Linux wheel test coverage

Linux wheels are built inside the **custom prebuilt deps image** (`ghcr.io/bertiniteam/b2-manylinux-deps`, an `manylinux_2_34`/AlmaLinux 9 base with Boost+eigenpy baked in; set via `CIBW_MANYLINUX_X86_64_IMAGE` and `CIBW_MANYLINUX_AARCH64_IMAGE`; ADR-0049). The **full pytest suite runs on all three platforms** — on Linux it runs *inside* that container via `CIBW_TEST_COMMAND_LINUX`, on macOS in the job that built the wheel via `CIBW_TEST_COMMAND_MACOS` (after `tools/check_macos_wheel_bundles.py` proves every linked library is bundled; ADR-0083), and on Windows in a separate test job. `mpi4py` is installed in every test env (the image ships OpenMPI).  The Python MPI modules (`python/test/parallel/`) are outside the default run (`norecursedirs`), and the wheels carry no MPI (ADR-0099), so those modules skip against a wheel; they run in a source build with MPI, under `mpirun -n 2` or more.  The default suite is 0-skip on all three platforms.

This was not always so: for a while Linux ran an import smoke test only, because the suite was SIGABRT/SIGSEGV-crashing — a crash *misattributed* to the older `manylinux_2_28` container's MPFR 3.1.6. The real cause is a **version-independent** bug (uninitialized `mpfr`/`mpc` numpy slots), now fixed in the bindings. Do **not** try to fix Linux test crashes by bumping MPFR or the manylinux image (that was tried and does not work) or by building MPFR from source (specifically out of bounds). See `docs/adr/0006-eigenpy-uninitialized-numpy-slot-guards.md` for the fix and `docs/adr/0003-manylinux-no-full-pytest.md` for the (now reversed) smoke-test stopgap and its history.

## Python Bindings — Known Pitfalls

### eigenpy writable Ref + adjacent scalar (ADR-0001)

Never place a writable `Eigen::Ref<Vec<mpc_complex>>` argument **adjacent** to a `mpc_complex const&` scalar argument in a Boost.Python binding. eigenpy's from-Python converter for the writable Ref writes into a static rvalue-converter slot that overlaps with the storage for adjacent `const&` scalars, corrupting them. The corrupted `mpc_complex` then triggers `MPFR_ASSERTN` → SIGABRT.

**Rule:** If a binding takes a writable `Eigen::Ref<Vec<ComplexT>>` and also needs scalar `ComplexT` args, pass the scalars **by value**:

```cpp
// WRONG — start_time/end_time get corrupted
SuccessCode wrap(Eigen::Ref<Vec<ComplexT>> result,
                 ComplexT const& start_time,   // ← adjacent const& scalar
                 ComplexT const& end_time);

// CORRECT — by-value copy is taken before the Ref converter runs
SuccessCode wrap(Eigen::Ref<Vec<ComplexT>> result,
                 ComplexT start_time,           // ← by value
                 ComplexT end_time);
```

Single-argument bindings and read-only `Vec<T> const&` bindings are unaffected. See `docs/adr/0001-eigenpy-writable-ref-scalar-by-value.md`.

### A matrix returns 2-D: double matrices take `MatrixAsArray` (ADR-0104)

eigenpy's converter turns a matrix of one row or one column into a 1-D array (#566); b2 converts
matrices itself (`python_bindings/include/matrix_to_numpy.hpp`).  The multiprecision and interval
types get it by registration (`RegisterMatrixToNumpy<T>()`, before `eigenpy::exposeType<T>()`), so
nothing more is needed for them.  eigenpy owns the `complex128`/`float64` registrations, so **a
binding that returns a double matrix adds `return_value_policy<MatrixAsArray>()`**; without it, a
one-row or one-column result comes back 1-D.  Do not overwrite eigenpy's registry entry instead
(a source build shares it with other modules), and do not reshape results in Python to undo a
collapse.

### A numpy-dtype scalar class defines what it refuses (ADR-0082)

Registering a class as a numpy dtype (`eigenpy::registerNewType`) makes it inherit from `numpy.generic`, and the inherited `float()`, `complex()`, `int()`, `byteswap` and ordering operators reach for casts and ufunc loops the dtype may not have: they segfault or recurse until the stack overflows (issues #348, #389; `a < b` on two intervals did the latter).  Every such class binds each of them explicitly, to convert or to raise `TypeError`.  The interval types (`python_bindings/src/interval_export.cpp`) raise for all of them, and for the reflected power and the truth value, and have no hash: an interval is a set, with no ordering and no conversion to a number.  `==` falls through to numpy's default (False) for any operand type it is not bound for, so bind it for each exact type and raise for a float.  numpy uses any registered cast for an assignment, so an "unsafe" cast from float is a silent one (`a[0] = np.float64(0.1)`): the interval dtypes register none.  Give every method that takes a typed argument a last-resort overload taking `object`, registered first, that raises a `TypeError` in a sentence; without one the caller sees Boost.Python's list of C++ signatures.  A new dtype also takes the hardening of `eigenpy_interaction.hpp` (owned-copy `getitem`, `HardenSetitem`, `HardenDotfunc`, `HardenCopyswap`, `slot_write` in every ufunc loop) whenever its values can own heap memory.

## Architecture Decision Records

`docs/adr/` contains ADRs for load-bearing design decisions — where the *why* would not be obvious from reading the code. Check there before undoing anything that looks strange.

**Assess ADR need as part of every PR — both when opening it and before closing/merging it.** Ask: does this change *make* a load-bearing decision (a non-obvious tradeoff someone might later "helpfully" revert), or does it *supersede/invalidate* an existing ADR? If yes, the ADR belongs in the **same PR** as the change:
- **New decision** → add `docs/adr/NNNN-title.md` (next free number; template in `docs/adr/README.md` — Status/Date/Context/Decision/Consequences) **and** a row in the README index table. Write the *Consequences* as a guardrail ("do not re-add X", "do not move Y back to a .cpp").
- **Supersedes an existing ADR** → set the old one's `**Status:**` to `Superseded by ADR-NNNN` (and annotate its index row `_(superseded by NNNN)_`), then write the new one.
- Bar for a *new* ADR: a reviewer reading only the diff couldn't reconstruct *why*, or the obvious-looking "cleanup" reintroduces a bug the change fixed. Pure mechanics, refactors, and bug fixes with a regression test usually don't need one.

## Conventions

- Whitespace: spaces, four per level (C++, Python, CMake), no tabs, no trailing whitespace, LF,
  one newline at the end of every file -- `.editorconfig` states it and `tools/whitespace_lint.py`
  gates it in CI (zero tolerance; `--fix` rewrites a file to the rule).
- C++ standard: C++17. Headers use `.hpp` extension.
- **Precision (ADR-0111):** `Precision()` reads and `void Precision(n)` changes what the object holds
  now, for every number, container and class; `AtPrecision(x, n)` / `bertini.at_precision` copy, and
  `bertini.precision(x, n)` is in place.  A different operation gets a different name
  (`SyncPrecision`, `WorkingPrecision`, `RaisePrecisionAndRefine`).  Change the ambient precision
  for a scope with a named `ScopedThreadPrecision` / `ScopedDefaultPrecision`, never a hand-written
  save and restore; an entry point leaves the ambient precision as it found it.  Inside a class with
  a member `Precision`, call the free functions as `bertini::Precision` (the member hides them).
- License: GPL v3 with additional terms (see `licenses/`, `core/ADDITIONAL_GPL_TERMS`).
- **Every commit has a version of its own** (ADR-0101): the top-level **`VERSION`** file names the release being worked toward (`X.Y.Z` or `X.Y.Z.devK`), and `tools/b2_version.py` makes a build's version `X.Y.Z.dev<K+N>+g<hash>` (N = first-parent commits since `VERSION` last changed; plain `X.Y.Z` at a `vX.Y.Z` tag; `BERTINI2_VERSION` in the environment wins; `+nogit` where git cannot say).  scikit-build-core uses it as the metadata provider, CMake writes it into the build-time producer header (never a compile definition: it moves every commit), CI computes it once in `set_versions`, and `publish.yml` checks the tag is the computed version.  Records' `computed_by` uses `VERSION`'s content plus `BehaviorNumber`, not the per-commit version.  **Move `VERSION` to the next release right after each release.**  Read at runtime via `importlib.metadata.version("bertini2")`. `VERSION` is in `paths-ignore` so a version-only PR runs no CI.
