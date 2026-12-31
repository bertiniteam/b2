# `b2-manylinux-deps` — prebuilt Boost + eigenpy for the wheel matrix

The Linux wheel jobs used to recompile **Boost.Python + eigenpy in every run** — the
bulk of the ~hour CI. `libboost_python3X` is ABI-locked per CPython, so it can't just be
built once and shared inside a single run. This image bakes it (and eigenpy) **once per
CPython**, so wheel builds just link against prebuilt libraries.

## Why an image, not `actions/cache`

The GitHub **Actions cache is 10 GB/repo with LRU eviction**; Boost+eigenpy prefixes
across (OS × Python) overrun it and thrash. A **GHCR image** lives in a *separate*
package-storage quota (unbounded for public images) and the runner layer-caches the pull,
so it sidesteps the ceiling entirely.

## The ABI contract (load-bearing)

Prebuilt `libboost_python` must match, exactly: the manylinux glibc/libstdc++ ABI, the
CPython ABI, the Boost version, and the Eigen/eigenpy it links. A mismatch is not a build
error — it's a runtime `SIGABRT`/`SIGSEGV` (this repo has that history, ADR-0006). So:

- The image **tag encodes the toolchain key**:
  `boost<BOOST>-eigen<EIGEN>-eigenpy<EIGENPY>-flint<FLINT>-mlx2_34` (`-aarch64` appended for
  the aarch64 image).
- The versions are also stamped as image **labels** (`org.bertini.*`).
- **Main CI pins the exact key** (never `:latest`), computed from the same versions file.
  Bump a version → new tag → new image; until that image is pushed, the wheel job's pull
  fails loudly, so a stale image can never be silently consumed.

## The complete build+test env

The image is the whole Linux env, factored and assembled once — not just the C++ deps:

- `/opt/deps/<cpXY-cpXY>/` — Boost (incl. `libboost_python3X`) + eigenpy for that CPython.
- `/usr/local/` — Eigen headers (CPython-independent).
- **OpenMPI** (`/usr/lib64/openmpi`, on `PATH`) — so `pip install mpi4py` builds in the
  wheel *test* venv, which **un-skips the MPI tests** (`test_mpi_zerodim.py`,
  `test_doc_example_scripts.py`). Toward the 0-skiptests goal.
- **ccache** and a **pinned patchelf 0.17.2.1** — moved off `CIBW_BEFORE_ALL_LINUX`.

Main CI (`build_and_test.yml`) then sets, per active Python tag:
`CMAKE_PREFIX_PATH=/opt/deps/<tag>` and `LD_LIBRARY_PATH=/opt/deps/<tag>/lib:...`;
`CIBW_BEFORE_ALL_LINUX` collapses to ~nothing and `CIBW_BEFORE_BUILD_LINUX` drops from
"compile Boost+eigenpy" to a no-op. Python test deps stay in `CIBW_TEST_REQUIRES_LINUX`
(cibuildwheel's test phase is an isolated venv, so it re-pip-installs them — cheap for
pure-Python deps; `mpi4py` now *builds* because OpenMPI is present).

## Building / publishing

Built and pushed by `.github/workflows/build-ci-image.yml` → `ghcr.io/bertiniteam/b2-manylinux-deps`.
Triggers: a push to `develop` touching `docker/manylinux-deps/**`, or manual dispatch.
It **must run in `bertiniteam/b2`** (its token can only push to that org's GHCR).

**Built once per bundle (ADR-0121).** Each (architecture, CPython) Boost+eigenpy bundle is
built once and kept as an asset of the `ci-deps` prerelease, named by what it was built from:
`deps-mlx2_34-<arch>-<cpXY-cpXY>-boost<B>-eigen<E>-eigenpy<EP>.tar.gz`.  A `plan` job lists
the bundles the release lacks; the build **matrix** builds only those (one runner each, inside
the manylinux container via `docker run`, using `build-python-deps.sh`) and uploads them.  A
final `assemble-and-push` job fetches every bundle of its architecture from the release into
`deps/` and builds the assembly `Dockerfile`, which installs the system layer (GMP, MPFR, MPC,
FLINT, Eigen's headers, OpenMPI) and unpacks the bundles.  So adding a Python builds that
Python's two bundles alone, and a version bump builds each bundle once.  A recipe change
renames nothing: after one, dispatch the workflow with `force`.  `deps/` is gitignored
(populated only in CI).

**Versions and Pythons** are single-sourced in `.github/ci-deps-versions.env`
(`PYTHON_VERSIONS`, `BOOST_VERSION`, `EIGEN_VERSION`, `EIGENPY_VERSION`,
`JRL_CMAKEMODULES_VERSION`, and the number libraries').  eigenpy 4 has no release tarball:
`build-python-deps.sh` builds GitHub's archive of its tag against the pinned
jrl-cmakemodules (eigenpy's own CMake would fetch that project's `master`).

**One-time setup:** after the first push, make the package **public** in the org's
Packages settings so any CI (incl. fork PRs) can pull it without auth. (Owner action —
GHCR package visibility is a package setting, not something CI can flip.)

## Follow-ups (not yet done)

- **Size:** Boost headers (~200 MB) are duplicated per Python for recipe fidelity. A
  later pass can install the CPython-independent headers + non-python libs once and keep
  only `libboost_python` + eigenpy per Python, shrinking the image several-fold.
- macOS has the same arrangement without a container (`build-macos-deps.yml`, bundles on
  the same release); Windows takes its libraries from conda-forge.
