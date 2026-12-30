# ADR-0121: CI compiles no dependency in a run; each prebuilt bundle is built once

**Status:** Accepted; amended by ADR-0122 (Pythons 3.12-3.15, `requires-python` `>= 3.12`; the PR picks are x86_64 Linux 3.12, aarch64 3.13, Windows 3.14, macOS the newest)
**Date:** 2026-12-30

## Context

ADR-0049 moved Boost, Boost.Python and eigenpy out of the wheel jobs, into a Linux image and macOS
tarballs built by their own workflows.  Some compiling of dependencies stayed in the runs anyway:

- the macOS wheel job built Boost and eigenpy from source whenever the bundle it asked for was
  missing, which is every run after a version bump until someone rebuilt the bundles, on the scarce
  macOS runners (ADR-0097);
- the Linux C++ test job built Boost from source and cached it, keeping a cache entry per Boost
  version, runner and compiler;
- the image workflow rebuilt the bundle of every (architecture, Python) whenever it ran, so adding
  one Python rebuilt all ten.

Moving to Python 3.15 (#627) and to eigenpy 4 (#559) at once raised the question of where the
binaries come from.  What exists, on 2026-12-30:

- conda-forge has eigenpy 4.0.0 for Python 3.11 to 3.15 on every platform b2 builds for, built
  against Eigen 5.0.1 and Boost 1.90, and none for Python 3.10;
- Homebrew has eigenpy 4.0.0, Eigen 5.0.1 and Boost 1.92, for its one Python (3.15);
- PyPI's eigenpy wheels (the only manylinux-compatible binaries) stop at eigenpy 3.13.0 and
  Python 3.14;
- eigenpy 4.0.0 publishes no release tarball, and its CMake fetches jrl-cmakemodules' `master`
  branch unless given a copy.

conda-forge's Linux binaries need a newer libstdc++ than manylinux_2_34 allows, so they cannot go
into a wheel that auditwheel accepts; a macOS wheel built from them would carry conda's libc++.
So the manylinux and macOS wheels need Boost.Python and eigenpy compiled for them, once per Python.

## Decision

1. **No job of `build_and_test.yml` compiles a dependency.**  The Linux and macOS wheels take Boost
   and eigenpy from the prebuilt image and bundles; Windows and the Python MPI job take them from
   conda-forge; the Linux C++ test job takes Boost from Ubuntu (26.04 ships 1.90, the pinned
   version, and a step fails if the two ever differ).  A macOS wheel job whose bundle is missing
   fails, naming the workflow that builds it.

2. **Each prebuilt bundle is built once.**  Every (architecture, Python) bundle, Linux and macOS
   alike, is an asset of the `ci-deps` prerelease named by what it was built from
   (`deps-mlx2_34-<arch>-<cpXY-cpXY>-boost<B>-eigen<E>-eigenpy<EP>.tar.gz`,
   `deps-macos15-arm64-<cpXY>-boost<B>-eigen<E>-eigenpy<EP>.tar.gz`).  A `plan` job on a Linux
   runner lists the assets the release lacks, and only those are built.  The Linux image is then
   assembled from the release's bundles.  Adding a Python builds that Python's bundles; a version
   bump builds each bundle once.  A recipe change renames nothing, so it is followed by a run with
   `force`.

3. **One list of Pythons and versions**, `.github/ci-deps-versions.env`: `PYTHON_VERSIONS`
   (3.11 to 3.15), `EIGEN_VERSION` 5.0.1, `EIGENPY_VERSION` 4.0.0, `JRL_CMAKEMODULES_VERSION`
   2.4.0, Boost 1.90.0 and the number libraries.  The image workflow, the macOS workflow and
   `set_matrix` read the Python list from it; `environment-win.yml` pins the same versions.
   Python 3.10 is dropped (no eigenpy 4 for it, and it reached its end of life in October 2026),
   and `requires-python` is `>= 3.11`.

4. **eigenpy 4 is built from GitHub's archive of its tag, against the pinned jrl-cmakemodules**
   (`-DJRL_CMAKEMODULES_SOURCE_DIR`), never against a fetch of `master`.  b2's own root
   `CMakeLists.txt` fetches the same tag when no jrl-cmakemodules is installed; it fetched the
   default branch, so every wheel configured against that day's `master`.

5. **A bundle carries the Eigen its eigenpy was built against.**  The macOS bundle holds Eigen's
   headers at `EIGEN_VERSION` (the image has them in `/usr/local`), and the wheel job no longer
   installs Homebrew's Eigen, which moves when Homebrew does.  Eigen 5 is installed headers only
   (`-DEIGEN_BUILD_BLAS=OFF -DEIGEN_BUILD_LAPACK=OFF`, tests and docs off): otherwise its install
   step looks for BLAS and LAPACK libraries nothing built, and fails.

6. **The Linux C++ test job keeps Ubuntu's Eigen 3.4.0**, while the wheels, the macOS C++ tests and
   Windows use Eigen 5: one job keeps the oldest Eigen b2 accepts built and tested.

## Consequences

- A version bump or a new Python needs the image workflow and the macOS workflow to have run
  before the wheel jobs can pass.  Both run on a push to develop or an `integration/**` branch
  that changes the versions file (the macOS one now on integration branches too, as ADR-0074 has
  it).  For a pull request from a fork, push its branch to `bertiniteam/b2` under any other name
  and dispatch both workflows on it first: what they publish is named by its contents, so the
  pull request's run finds it, and the run after the merge builds nothing again.  The macOS
  workflow asks for one macOS runner per missing bundle, once.
- **Do not put a from-source fallback back into a wheel job**, or a Boost build into the C++ test
  jobs: a missing bundle is a loud failure that names its workflow, not a run that compiles Boost
  on a scarce runner.  Do not make the image workflow rebuild bundles the release holds, or let
  eigenpy's CMake or b2's own fetch jrl-cmakemodules' `master`; move the tag in
  `CMakeLists.txt` with `JRL_CMAKEMODULES_VERSION`.
- Do not install Homebrew's `eigen` (or `eigen@3`) for a macOS wheel or the macOS C++ tests: the
  Eigen in the bundle is the one its eigenpy was built against.
- Do not move the Linux C++ test job to Eigen 5 without another job keeping 3.4 tested, or raise
  the pkg-config floor of the bindings instead.
- Supersedes ADR-0049's macOS fallback ("build-from-source fallback if it's absent"); the rest of
  ADR-0049 stands.  ADR-0081's pull-request picks are now x86_64 Linux 3.11, aarch64 Linux 3.13,
  macOS the newest Python, Windows 3.12, and ADR-0097's macOS C++ tests run in the newest Python's
  wheel job.
