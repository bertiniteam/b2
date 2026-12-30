# ADR-0118: Every wheel carries the license of everything in it

**Status:** Accepted
**Date:** 2026-12-30

## Context

A wheel of Bertini 2 is a binary distribution of Bertini 2 and of the libraries auditwheel, delocate
and delvewheel bundle into it: GMP, MPFR, MPC, FLINT, Boost (Boost.Python among them) and eigenpy,
on Windows also the GCC runtime, winpthreads and the Microsoft C++ runtime; Eigen and mimalloc are
compiled in.  Their licenses ask that their texts, and for MIT and BSD their copyright lines, go with
copies of the binaries.  The wheels up to 4.0.0 carried no license text at all, not even Bertini 2's
own, and `pyproject.toml` stated no license; `licenses/dependency_licenses`, from 2016, named
neither MPC, FLINT, eigenpy nor mimalloc.  The tools that bundle the libraries do not bring their
licenses with them.

## Decision

1. **`pyproject.toml` states Bertini 2's license and lists the license files (PEP 639):**
   `license = "GPL-3.0-or-later AND LicenseRef-Bertini2-Additional-Terms"` (every source header
   says "version 3, or any later version"; the additional terms of section 7 are
   `licenses/BERTINI2_ADDITIONAL_GPL_TERMS`), and `license-files` takes everything in `licenses/`
   and `licenses/third_party/`.  scikit-build-core (>= 1.2, already the floor) writes Metadata 2.4
   and puts the files in every wheel's `dist-info/licenses/`.
2. **The expression names Bertini 2's own license, not the bundled ones'.**  The metadata is static,
   shared by the sdist (which bundles nothing) and by wheels that bundle different things per
   platform; the bundled libraries' licenses are in their texts and in the notices.
3. **`licenses/THIRD_PARTY_NOTICES.md` is the list of what a wheel contains**: each library, where
   its source is, its license, the file with the text, and which wheels contain it.  It is kept by
   hand.  Texts shared by several libraries are in `licenses/` under plain names (`GPL-3.0.txt`,
   `LGPL-3.0.txt`, `MPL-2.0.txt`, `BSL-1.0.txt`); texts that carry a project's copyright lines are
   in `licenses/third_party/`, copied verbatim from the project at the version CI builds.
4. **A test of the installed package** (`python/test/distribution/license_files_test.py`) checks the
   expression, that every listed file is installed and not empty, and that every file the notices
   name is among them; it runs against every wheel CI tests.

## Consequences

- A library a wheel newly contains (a new dependency, or one the bundling tools newly pick up, as the
  Windows wheels did winpthreads) needs its row in the notices and, if its license has copyright
  lines, its text in `licenses/third_party/`, in the same change.  The test catches a text the
  notices name and the wheel lacks; it cannot catch a library the notices forget, so look at a
  wheel's contents (`unzip -l`) when the dependencies change.
- Do not drop `license-files` or narrow its globs, and do not move license texts out of `licenses/`.
- Do not put the bundled libraries' licenses into `license`: they differ per platform and the sdist
  has none of them.
- A library dropped from the wheels (as MPI was, ADR-0099) leaves the notices in the same change.
