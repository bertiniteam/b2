# ADR-0106: C++ tests: one main, a ctest test per suite, labels in the source, test files at -O1, unity batches in CI

**Status:** Accepted
**Date:** 2026-12-24

## Context

The C++ tests were twelve Boost.Test executables grown one directory at a time (#635).  Their
compile was the slowest part of CI (on Windows 14 to 19 minutes for the test executables alone)
and of local iteration, and ctest saw twelve tests, so `ctest --parallel` balanced poorly: the
serial leg waited 32 s for `test_nag_algorithms`, most of whose suites take milliseconds.

Measured on the developer machine (Apple clang, Release, 16 cores), the test files cost
730 CPU-seconds to compile against 178 for the library.  `-ftime-trace` over all 98 of them
put 63% in the frontend (a third of that parsing headers, the rest instantiating templates)
and 37% in the backend.  Most of it was the same work in many files: the Spirit grammar in 20
of them (through an inline `System(std::string)`), an Eigen LU in 70 (through an inline
function in `interval_dbl.hpp`), a Householder QR in 8.  Run time was the smaller cost: the
whole suite runs in about 50 CPU-seconds, two suites of 14 s each being the critical path.

Each executable defined its own `BOOST_TEST_MODULE`, logging fixture and link macros, which
disagreed (`BOOST_ALL_DYN_LINK` in some, `BOOST_TEST_DYN_LINK` in others, nothing in two);
`test_settings` and `test_pool` wrote the same log file.  A stray `template <class TrackerT>`
before `BOOST_AUTO_TEST_SUITE_END()` in `zero_dim.cpp` made the suite's closing registrar a
variable template, never instantiated, so every suite after it nested inside `zero_dim`.

## Decision

- **One main.**  `core/test/utility/test_main.cpp` is the Boost.Test main and the fixtures every
  test executable shares (module named for the executable; a trace log per executable and suite;
  recording off), compiled once and linked by `b2_add_test_executable`.  No test source defines
  `BOOST_TEST_MODULE` or a `DYN_LINK` macro; how Boost.Test links comes from the Boost package.
- **Executables by subsystem, each from a folder of its own.**  `test_classes` (`core/test/classes/`)
  became `test_numbers`, `test_intervals`, `test_symbolics`, `test_system`, `test_start_systems`,
  `test_records`, from `core/test/numbers/` and so on; what they share is in `core/test/utility/`
  (`class_globals`, `eval_helper.hpp`), and the digest fixtures and encoding registries, which
  three executables read, in `core/test/data/`.  A suite holds tests that run together: the 14-s
  `zero_dim` and `threaded_solve` suites became seven and three by theme, so no suite is longer
  than its longest test.
- **A ctest test per top-level suite**, `<executable>/<suite>`, discovered when ctest starts from
  `--list_content=DOT` (`cmake/B2DiscoverTestSuites.cmake`), not listed in CMake.  Discovery runs
  at ctest time rather than build time so that the executables run in the test environment (the
  conda DLLs on Windows' PATH).  `--list_content` ignores `--run_test`, so labels are read from the
  DOT listing.  Each suite's log name comes from ctest (`BERTINI_TEST_LOG_SUFFIX`): Boost.Test's
  runtime parameters cannot be read from outside a shared Boost.Test, whose type ids are
  addresses inside it.
- **Labels in the source.**  A suite's Boost.Test labels become ctest labels.  `ambient_threads`:
  a solve in the suite takes its thread count from `BERTINI_NUM_THREADS`, so the serial and
  threaded legs differ on it.  `slow`: seconds rather than milliseconds (ctest `COST` 100, so it
  starts first).  The person who writes the suite decides, next to the code.
- **Test files at -O1** (`BERTINI2_TEST_OPTIMIZATION`; `/clang:-O1` for clang-cl), the library at
  -O3: 13% less compile CPU and no test slower, because the time is spent in the library.  -O0
  would save 40% but triples the solve-level suites.  Except with AppleClang before 21, where the
  test files keep the library's -O3: built by AppleClang 17 (CI's macos-15) with the tests at -O1,
  test_classic let Spirit's `expectation_failure` escape the grammar's own `on_error` handler, so a
  parse error arrived without its message.  The same tests at -O3 pass there (a run on the fork,
  2026-12-25), and at -O1 they pass with AppleClang 21.
- **What a test file instantiates, the library compiles once** where it can: a heavy function
  used by many files moves to a `.cpp`, or becomes a non-inline template with `extern template`
  declarations for the library's types (ADR-0014's pattern).  Not inline matters: compilers still
  instantiate an inline function under an `extern template` declaration, for inlining.
- **Unity batches in CI** (`BERTINI2_TEST_UNITY_BUILD`, eight files to a translation unit): from
  clean at -j4, every test executable in 449 CPU-seconds instead of 708 (batches of four: 491);
  the heaviest batch peaks at 2.3 GB at either size.  Off by default locally, where a changed test
  file would recompile its whole batch.  So that files can share a translation unit, **each test
  file's body is in a namespace of its own, `<file>_tests`**; the two files that define globals
  for others (`test/utility/class_globals.cpp`, `tracking_basics_test.cpp`) and their `extern` declarations stay
  at global scope.
- **A precompiled header was tried and refused**: with a shared PCH of the heavy headers every
  heavy test file grew by about 6 s, since clang emits in every file the templates the PCH
  instantiated (only clang's `-fpch-codegen` avoids that, and GCC has no equivalent).

## Consequences

- A new suite is a new ctest test with nothing to register.  Every suite must pass alone: a
  suite that needs a precision or a seed sets it.  A new suite whose solves take the ambient
  thread count carries `ambient_threads`; one that takes seconds carries `slow`.
- **Do not** define `BOOST_TEST_MODULE`, `BOOST_TEST_DYN_LINK` or `BOOST_ALL_DYN_LINK` in a test
  source, or put a fixture every executable needs anywhere but `test_main.cpp`.
- **Do not** read Boost.Test runtime parameters (`runtime_config::get`) from test code: with a
  shared Boost.Test it throws `arg_type_mismatch`.
- **Do not** name a ctest test other than `<executable>` or `<executable>/<suite>`: CI's Windows
  crash step reruns `<executable> --run_test=<suite>` from the name.
- **Do not** add a shared precompiled header for the tests without measuring every heavy file on
  each compiler; nor go back to `inline` on a function that has `extern template` declarations.
- **Do not** compile the test files at -O0 to save build time: the solve-level suites slow down
  threefold.
- **Do not** drop the AppleClang-before-21 exception to -O1 while CI's macOS compiler is older:
  what goes wrong there is an answer (a parse error not reported as one), not a time.
- A new test file puts its body in `namespace <file>_tests { ... }`; **do not** add file-scope
  helpers, aliases or `using namespace` outside it, or CI's unity build breaks on a collision
  with whichever file shares its batch.
