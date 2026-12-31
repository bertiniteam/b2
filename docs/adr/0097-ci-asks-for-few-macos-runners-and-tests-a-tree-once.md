# ADR-0097: CI asks for few macOS runners, and tests a tree once

**Status:** Accepted; amended by ADR-0121 (the macOS C++ tests run in the newest Python's wheel job, 3.15; the Linux C++ jobs use Ubuntu's Boost and cache none)
**Date:** 2026-12-24

## Context

#611 collects what CI cost in the days before the 2026-12-24 holiday push.

GitHub often fails to provide a macOS arm64 runner at all.  The macOS jobs of the runs on 2026-12-23 and 24 were cancelled with "The job was not acquired by Runner of type hosted even after multiple attempts ... Due to capacity constraints, jobs targeting macOS arm64 runners may experience longer queue times", after waiting 15 to 35 minutes.  The run then reads "failure", though in most of them every Linux and Windows job had passed.  This is GitHub's hosted pool, not the organization's limit of five macOS jobs (ADR-0081).  Every macOS job a run asks for is one more chance that the run cannot finish.  A run asked for two macOS runners on a pull request (the C++ tests and the 3.14 wheel) and six on a merge (the C++ tests and five wheels).

Speed matters too: silviana is developing quickly and waits on these runs, so the fix cannot be one macOS job doing everything in turn.  A macOS job took about 22 minutes for the C++ tests (5 building Boost from source, 14 compiling, 2 testing) and 8 to 16 for a wheel with its tests.

The same tree was also tested again and again.  Landing a change through an integration branch cost four runs (the PR into the branch, its merge, the PR into develop, its merge), and when the base had not moved, the merge's run tested exactly the tree the PR's run had.  Three merges into develop within an hour cancelled each other's runs part-way (`cancel-in-progress` on every event), so develop finished none of them.

## Decision

**Fewer macOS jobs, none of them long.**

- The macOS C++ tests run in the macOS 3.14 wheel job, after the wheel, rather than in `test_cpp_unix`.  They come after it because their build links MPI, and `open-mpi` must not be installed before cibuildwheel builds the wheel (ADR-0083).  They build against the prebuilt Boost bundle the wheel build has already unpacked into `/tmp/deps-py`, not Boost built from source, which saves about 5 minutes.  They run even when the wheel failed.  The job takes about 30 minutes.
- On a full run, the other four macOS wheels are built two Pythons to a job (3.10 with 3.11, 3.12 with 3.13).  cibuildwheel builds them one after the other, and ccache makes the second compile of the core library cheap.
- A pull request asks for one macOS runner, and a full run for three.  `set_matrix`'s wheel entries carry `python-version` (space-separated), `label` (for artifact and cache names) and `cpp`.  `test_cpp_unix` is Linux only, and its tests are in `tools/ci_cpp_tests.sh`, which the macOS job runs too.

**A tree is tested once.**

- Every successful run that covered a whole tier uploads an artifact named `tested-tree-<git tree hash>-<pr|full>` (job `record_tested_tree`).  A partial run never records: the minimal build, a manual run narrowed to some OSes, or a PR's one-platform subset.
- A push to develop, main or an integration branch looks its tree up in `set_matrix`.
  - **Tested by a full run:** nothing is built.
  - **Tested by a PR-tier run:** only the complement is built.  That is the wheels at the Pythons that run did not build, with two macOS jobs.  There are no C++ tests (they would rerun identical code) and no docs gate.  The result is recorded as `full`.
  - A merge of a PR whose base had not moved since its run has the tree the PR's run tested.
- Tags, PRs, manual runs and calls from other workflows never skip: a release builds everything it publishes.

**Branch pushes queue; PR pushes replace.**  The concurrency group cancels in progress only for `pull_request`.  On develop, main and integration branches, the run in progress finishes and the newest push waits behind it.  GitHub keeps at most one pending run per group, so a burst of merges costs two runs, not several part-runs.  To skip a branch run that is not wanted, cancel it by hand, or type the skip-CI marker into the merge's commit message at merge time (never into the PR's title or description, which the merge commit copies).

**The macOS deps tarballs build only what is missing.**  A `plan` job on Linux lists the bundles the `ci-deps` release lacks for the pinned Boost and eigenpy versions.  Only those are built, so a change to `ci-deps-versions.env` that touches no macOS version asks for no macOS runner.  A change to the recipe changes no asset name: run the workflow by hand with `force`.

**The standalone doc lint triggers only on the paths `build_and_test.yml` ignores** (`Doxyfile`, `doc_resources/**`).  Every other change already runs the lint as that workflow's gate.

## Consequences

- Do not give the macOS C++ tests their own job again, and do not split the macOS wheel jobs back to one Python each, without a reason that outweighs a runner GitHub may not provide.  Do not put all five macOS Pythons, or the wheels and the C++ tests of several Pythons, in one job: that trades the runner for an hour on the critical path.
- Do not install `open-mpi` before the macOS cibuildwheel step to let the C++ tests go first (ADR-0083).
- Do not let a partial run record a tree, and do not let a tag or a PR skip on a record.  A recorded tree means the whole tier passed on exactly that content, workflows included (they are part of the tree).
- Caches on develop are refreshed only by the runs that build.  A complement run still saves its wheel caches, but the C++ test caches on develop age until a push that was not tested before.  That is accepted: a cold ccache is a slower run, never a wrong one.
- Records expire after 30 days, after which a push of that tree simply runs.
- This amends ADR-0081 (the full tier's macOS wheels are batched, and the complement tier is new), ADR-0083 (a merge asks for three macOS runners, a PR for one) and ADR-0074 (an integration branch's merge runs only what its PR did not).
- A run whose only problem was a macOS runner GitHub could not provide still reads "failure".  Telling that apart from a failed test is left for later (#611).

## Amendment (2026-12-24, #629): caches

- **One compiler cache per OS and architecture, not per Python.**  Only the bindings depend on the Python version; the core's compile commands do not, and the core was two-thirds of a cold macOS wheel compile.  Every wheel job restores `ccache-wheels-<os>-<arch>-` (Windows: `ccache-win-wheels-`).  **One job per platform saves it**: `set_matrix` marks the PR tier's job (`save_cache`, `windows_save`), or the platform's first job in a run without it.  The caches hold 1 GB, the core once and every Python's bindings.  Per-Python caches, five saves a run, had grown to about 7 GB of Windows entries alone and pushed the repository past GitHub's 10 GB.  The Windows cache at 400 MB was 110% full and evicting its own entries mid-build (77% hits).
- **The Linux C++ jobs cache the Boost they build**, keyed on the Boost version, the runner and `gcc -dumpfullversion`: 3+ minutes a run.
- **A weekly full run of develop** (Sundays 03:17 UTC, `schedule`).  A push whose tree a PR run tested builds only the other Pythons' wheels, so without it develop never saves the macOS 3.14 wheel's or the macOS C++ tests' caches, and caches expire after 7 days unused.  Weekly, not nightly: it asks for three macOS runners.
- **A tree is tested job by job** (replacing the whole-run record above).  Every job that passes uploads `tested-<tree>-<job>`: `cpp-<os>` (each C++ test job; `cpp-macos-15` from the macOS C++ step), `wheel-<os>-<label>` (a Linux or macOS wheel job, whose tests run inside it), `winwheel-<python>` (a Windows wheel's test job), `pympi`, `docs`.  A push to a branch asks for each job's record and builds only the jobs with none; with none left, nothing builds.  silviana: count every job that ran successfully.  So the merge of a PR builds exactly what the PR's runs did not: the other Pythons' wheels after an ordinary PR; only the two macOS pairs GitHub had no runner for, after a run like PR #626's; the C++ tests after a Python-only PR; macOS and Windows after one labelled `ci:linux`.  This also removes a bug: the whole-run record trusted `needs.*.result`, which reported a matrix job as passed when two of its entries had been cancelled.  A schedule, a tag, a PR or a manual run never skips.
- **A pull request that changed only `python/bertini/` or `python/test/` runs no C++ test job** (Linux, macOS or Windows): the C++ cannot have changed.  Its wheels, their Python suites, the Python MPI job and the docs still run.
- **The labels `ci:linux` (Linux only) and `ci:no-macos` (everything but macOS)** narrow a PR's runs for a quick loop while iterating.  A label is read on the PR's next push.
- What such a run passes is recorded job by job like any other, so the merge's run on develop builds only the rest.  A job records only its own pass: never record a job that did not run.
- Do not put the Python version back into a compiler-cache key, and do not let every wheel job save.
- **Dead caches are deleted as soon as they are dead** (`cache_cleanup.yml`).  A closed PR's caches, which only that PR could restore, go when it closes; after each develop run, of develop's entries whose keys differ only in their trailing commit or file hash, all but the newest go, since a restore by prefix takes the newest.  On 2026-12-24 the repository held 11.3 GB in 132 caches, over the 10 GB past which GitHub evicts least recently used entries, develop's live ones included; 102 of them (8.2 GB) were of this kind.  A key without such a suffix (the Boost caches) and the newest entry of a kind are never deleted.
