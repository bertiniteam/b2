# ADR-0122: The complex dtypes define ndarray .real and .imag; numpy 2.5 and Python 3.12 are the floors

**Status:** Accepted
**Date:** 2026-12-30

## Context

On an array of `complex_mp`, numpy's `.real` returned the complex values themselves and `.imag`
returned zeros, with no error (#307).  `ndarray.real` / `.imag` were C getsets gated on
`PyArray_ISCOMPLEX`, a check against numpy's three built-in complex type numbers, and no dtype
from outside numpy could change that.  ADR-0051 §6 defended every spelling it could reach: a
`Solution` overrode the two attributes, `bertini._numpy_guard` made `np.real` / `np.imag` /
`np.angle` raise, and the raw attributes on a self-built array stayed wrong, documented and
pinned by a test.  ADR-0064 built the matplotlib refusal of complex data on the same fact.

numpy 2.5.0 (numpy PR #30984, merged 2026-03-29; unchanged in 2.6.0) gave every DType two slots,
`real_meth` and `imag_meth`, which `ndarray.real` / `.imag` consult: with no slot set the old
behaviour stands (the array itself, zeros); with one set, numpy resolves the loop's descriptors
and either makes a view (when the method reports a view offset) or calls the internal
`numpy._core.umath.real` / `imag` ufunc and returns its result read-only.  An extension fills the
slots with the public `PyUFunc_AddLoopsFromSpecs` (C API 2.4) under the loop names `"real"` and
`"imag"`, and it accepts the DTypes of legacy (eigenpy-registered) user types.  The stated
purpose of the change was to "allow complex dtypes not defined inside NumPy" (it closes numpy
gh-1740).  Our pinning test went on passing, because the slots stay empty until a dtype fills
them.

numpy 2.5 requires Python 3.12.

## Decision

1. **The bindings register a "real" and an "imag" loop** for `complex_mp` (to `real_mp`) and
   `complex_iv_mp` (to `real_iv_mp`): `eigenpy::RegisterComplexParts<ComplexT, RealT>()` in
   `python_bindings/include/eigenpy_interaction.hpp`, called after both types are registered.
   The loop reads through `value_or_zero` and writes through `slot_write`, as every loop on these
   dtypes does (ADR-0006, ADR-0051 §7), and declares `NPY_METH_REQUIRES_PYAPI`, because eigenpy's
   dtypes carry `NPY_NEEDS_PYAPI` and every other loop on them holds the GIL.

2. **The parts are copies, never views.**  The loop reports no view offset, so numpy calls it and
   returns a read-only array, and `a.imag = ...` raises `TypeError`.  A view would alias the mpfr
   limbs inside each complex entry, the hazard of ADR-0031.

3. **numpy 2.5 is the floor, and so Python 3.12 is.**  `pyproject.toml` requires `numpy>=2.5`
   (to run and to build) and `requires-python >= 3.12`; the bindings compile with
   `NPY_TARGET_VERSION=NPY_2_5_API_VERSION`, so importing them under an older numpy fails with
   numpy's own message, and CMake refuses to configure against older numpy headers.  CI builds
   Python 3.12-3.15 (`PYTHON_VERSIONS`), and ADR-0081's pull-request picks become x86_64 Linux
   3.12 (the docs wheel), aarch64 3.13, Windows 3.14 and macOS the newest, one Python each.  The
   floor rather than a runtime check, because a Python on which pip cannot install numpy 2.5
   could only ever get the old, wrong attributes: keeping it would mean keeping the guard and
   testing two behaviours to serve versions that cannot have the right one.  Python 3.10 had
   reached its end of life (October 2026) and numpy had already left 3.11.

4. **What the guard keeps is `np.angle`.**  It decides whether its input is complex by
   `issubclass(dtype.type, np.complexfloating)`, which our scalar type cannot satisfy, and dies
   inside `arctan2`; `bertini._numpy_guard` makes it raise a `TypeError` naming
   `bertini.multiprec.arg`.  `np.real` / `np.imag` are no longer wrapped, and `Solution` no
   longer overrides `.real` / `.imag`.

5. **The matplotlib refusal of complex data stays** (ADR-0064): drawing a complex value would
   show its real part and call it the data.  What changes is the advice, `scatter(z.real,
   z.imag)`, and the reason the refusal is not also a trap-catcher: `z.real` no longer arrives at
   the axis complex.

## Consequences

- **Do not put the `np.real` / `np.imag` guard or `Solution`'s overrides back**, and do not steer
  users to `bertini.real` / `bertini.imag` as the only correct spelling: `.real` and `.imag` are
  correct.  `bertini.real` / `imag` remain for scalars, lists, and a writable result.
- **Do not return the parts as views** (do not set a view offset in the loop): see ADR-0031.
- **Do not lower the numpy floor below 2.5 or the Python floor below 3.12** without a way to get
  the parts right on the older numpy.
- A new complex dtype gets `RegisterComplexParts` for its real counterpart, or its arrays'
  `.real` / `.imag` are wrong again.
- numpy calls these ufuncs internal; the registration names `"real"` / `"imag"` are matched as
  strings in `PyUFunc_AddLoopsFromSpecs`.  If a numpy release moves them, registration fails at
  import (the call raises), and `TestNdarrayRealImag` in
  `python/test/classes/numpy_ufuncs_test.py` fails.
- Supersedes ADR-0051 §6 (component access defended at every reachable spelling); amends
  ADR-0064's reasoning (the refusal stands) and ADR-0121's Python range and ADR-0081's picks.
