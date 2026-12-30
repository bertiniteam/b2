# ADR-0081: Pull requests build one wheel per OS; merges build them all

**Status:** Accepted; amended by ADR-0097 (macOS wheels batched, the complement tier) ADR-0121 (Pythons 3.11-3.15) and ADR-0122 (Pythons 3.12-3.15; the PR picks are x86_64 Linux 3.12, aarch64 3.13, Windows 3.14, macOS the newest)
**Date:** 2026-12-21

## Context

A pull request into `develop`, `main` or an integration branch ran the full matrix: the C++ tests on four platforms, and a wheel for every Python from 3.10 to 3.14 on each of x86_64 Linux, aarch64 Linux, macOS and Windows, each wheel then tested.  #551's run was 34 jobs, six of them on macOS.

GitHub's Free plan, which the `bertiniteam` organization is on, runs at most five macOS jobs at once across the whole organization, and a limited number of jobs in total.  The repository is public, so the minutes cost nothing; the cost is waiting.  On 2026-12-21 five runs were in flight together (develop, `integration/intervals`, #551, #557, #560): jobs waited up to about 70 minutes for a runner, and a single PR's six macOS jobs were already more than the cap.  A larger plan would raise the limits, but this is a volunteer project and that is not affordable.

silviana fixes many bugs through many small PRs and means to keep doing so ("i am going to absolutely keep doing pr's.  i'm fixing tons of bugs.  so this is a barrier to me being able to complete my work.  either i do many issues in one PR, or i make CI changes").  Batching issues into one PR would give up what the PRs are for: each change documented and reviewed on its own, and bisectable later.

## Decision

`set_matrix` sorts a run into one of two tiers.

- **Full**: a push to `develop`, `main` or an integration branch, a tag (publishing calls this workflow from a tag), or a manual run with `full_matrix`.  Every wheel: each OS at every Python, every wheel tested, as before.
- **Pull request**: the C++ tests on every OS, as before, but one wheel per OS, at a Python spread so a PR still covers the oldest and newest: x86_64 Linux at 3.11 (the wheel the docs build installs), aarch64 Linux at 3.10, macOS at 3.14, Windows at 3.12.  Each is tested as before.

A PR on sensitive or OS-specific code can ask for the full tier with the **`full-matrix` label**.  Adding the label starts a full run by itself: `full_matrix_on_label.yml` listens for `labeled` events, and its one job, which runs only for that label, calls `build_and_test.yml` with `full_matrix: true`.  While the label stays on, `set_matrix` also gives the PR's ordinary runs (each push) the full tier.  Removing it starts and stops nothing; the next push gets the PR tier again.  The trigger is in its own file because a `labeled` trigger on `build_and_test.yml` would start a run for every label, and through the concurrency group cancel the PR's run in progress.  A manual `workflow_dispatch` with `full_matrix` cannot reach a branch on a fork, so for fork PRs the label is the way.

`set_matrix` emits the (os, python-version) pairs (`wheels`), the macOS subset for the host-runner wheel tests (`macos_wheels`), and the Windows Python list (`windows_python`); the wheel and wheel-test jobs read those instead of their own lists.  A PR into any other base still gets the one-platform subset, now with one Windows wheel instead of five.

## Consequences

- A PR run is about a dozen jobs instead of 34, two or three of them macOS, so several PRs can be in flight without queueing behind each other.
- A failure that shows only for one OS at one Python version passes the PR and surfaces in the merge's run on the base branch, to be fixed by the next PR.  The correctness tests are C++ and still run on every OS on every PR; the wheel jobs mainly prove that packaging and the bindings build.
- Do not put the full matrix back on pull requests to catch version-specific breaks early; label the PR that needs it `full-matrix`.
- Do not move the `labeled` trigger into `build_and_test.yml`: every label would then restart the PR's CI.
- The labelled run shares the PR's concurrency group (it is `build_and_test.yml` with the PR's head ref), so it should replace the PR's partial run in progress; this was not yet observed when the ADR was written.
- Do not take the full matrix off pushes to `develop`, `main` or integration branches: those runs build every wheel that ships and save the caches PRs restore.
- Keep the x86_64 Linux PR wheel at the Python `docs_gate` downloads (3.11), or change both together.
- ADR-0074's rule stands: an integration branch's PRs get the same tier as `develop`'s.
