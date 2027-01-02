# ADR-0101: Every commit has a version of its own

**Status:** Accepted
**Date:** 2026-12-24

## Context

The version was one line in the top-level `VERSION` file, read as is by scikit-build-core and CMake.  It moved only when someone edited it, so every build between edits reported the same version: `4.1.0.dev1` covered about 41 commits on develop, and `5.0.0.dev1` had covered 17 merges by 2026-12-24 (#623).  A package could not ask for a minimum build of develop, and a result could not say which build produced it.

The full version also reached C++ as `BERTINI2_VERSION_FULL`, a PUBLIC compile definition on `bertini2`.  So it sat on every file's command line: a version that moved with every commit would recompile everything and miss the compiler cache on every commit.  ADR-0097 and ADR-0099 had just been made to avoid exactly that.

Records name what computed an answer, `computed_by`, and recall needs it to match (ADR-0090).  With the full version in it, recall would stop working across any two commits, even those whose results are bit-identical.

## Decision

**`tools/b2_version.py`** (standard library only) gives a build's version.

- **`VERSION` names the release being worked toward**, `X.Y.Z` or `X.Y.Z.devK`.  It is edited once per cycle, right after a release, to the next one.
- At a commit tagged `vX.Y.Z` the version is `X.Y.Z`; at a pre-release tag of it (`vX.Y.Zrc1`), the tag's version.
- Anywhere else it is `X.Y.Z.dev<K+N>+g<hash>`.
  - K is `VERSION`'s own dev number, so moving `VERSION` never makes builds sort below earlier ones.
  - N counts the commits on the first-parent line since `VERSION` last changed: about one per merge into develop.  This was chosen over counting every commit since the last release tag: those numbers are large, and the one thing they bought was ordering for builds from GitHub downloads.
  - `.dirty` is added to the local part when tracked files have uncommitted changes.
- **`BERTINI2_VERSION`** in the environment wins over everything, used as given.
- Where git cannot say (no `.git`, or a shallow clone), in order:
  - an sdist's `PKG-INFO`;
  - `.git_archival.txt`, which `git archive` and GitHub's downloads stamp with the commit (`export-subst`), giving `X.Y.Z.devK+nogit.g<hash>`;
  - `X.Y.Z.devK+nogit`.

  silviana chose a `nogit` version over refusing to build: a hard stop asks people for a version they will not know, and they give up.

**Where it is used:**

- **scikit-build-core** asks it for the wheel's version, through the standard `[[tool.dynamic-metadata]]` table: `provider = { path = "tools", module = "b2_version" }`.  That table replaced `[tool.scikit-build.metadata]`, deprecated in scikit-build-core 1.2, so the build needs `scikit-build-core>=1.2` (`pyproject.toml`'s `build-system.requires`, and `environment-win.yml` for the Windows build without isolation).
- **CMake** asks it at build time, in `cmake/GenerateProducerInfo.cmake`, which writes `BERTINI2_BUILD_VERSION`, `BERTINI2_RELEASE_LINE` and the commit into a generated header.  A wheel build passes scikit-build-core's version through, so the two cannot disagree.  Only `src/version.cpp` and `src/records/producer.cpp` include that header.  `bertini::Version()` is no longer inline, and `BERTINI2_VERSION_FULL` is gone.
- **CI** computes the version once, in `set_versions` with the full history, and passes it to every build as `BERTINI2_VERSION`, into the Linux container too.
- **`publish.yml`** checks that the tag is the version computed at that commit.
- **`build_docs.yml`** deploys only when the computed version is a plain `X.Y.Z`.
- **The docs** show the public part of the version; the commit is in the footer.

**`computed_by` is `<release line>/<BehaviorNumber>`**, as `5.0.0/23`: the release being worked toward, the `X.Y.Z` of `VERSION` whatever follows it, not the per-commit version.  `VERSION`'s dev number is only the base a build's number is counted from, and no build has it, so it is not in `computed_by`.  Commits that leave results alone share recalled answers, a commit that changes them raises `BehaviorNumber`, and the producer still records the full version and the commit.

## Consequences

- Two builds of different commits report different versions, rising along develop, and the version names the commit.  `bertini.__version__`, `bertini.info.version()`, `bertini2 --version`, the splash and records all agree.
- **Do not put the version back on the command line as a compile definition.**  It changes with every commit.  Only the two files that include the generated header recompile when it moves.
- **Do not put the per-commit version into `computed_by`.**  Recall would never cross a commit.  A behaviour change is marked by `BehaviorNumber`, as before.
- After a release, move `VERSION` to the next release (`5.1.0` or `5.1.0.dev0`).  Until then, builds read `5.0.0.devN`, which sorts below the release just made.  A release no longer needs `VERSION` edited to `X.Y.Z` first: the tag `vX.Y.Z` makes the version.  Since #629, `set_versions` fails any run of a commit past the release's tag while `VERSION` still names it (`tools/b2_version.py --check`), so this cannot go unnoticed.  Releases also publish an sdist (`publish.yml`, `build_sdist`), which carries its version.
- Versions with a local part (`+g…`) cannot go to PyPI.  Only tag builds are published, and they have none.
- A build from a GitHub download sorts at the start of its cycle (`+nogit.g<hash>`), and names its commit.
- Pinned by `tools/test_b2_version.py`, which runs in CI's cheap gate (`doc_lint.yml`, `tools_tests`, which also runs the other `tools/` tests, never run before).
