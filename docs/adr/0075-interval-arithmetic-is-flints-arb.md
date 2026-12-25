# ADR-0075: Interval arithmetic is FLINT's: Arb through a thin wrapper, and FLINT's double intervals for double polynomials

**Status:** Accepted (amended 2026-12-21 and 2026-12-23; the second amendment replaces the Boost.Interval rectangle, the hardware rounding mode and the plan to make FLINT optional; amended by ADR-0111: `Precision` rounds an interval outward, `WorkingPrecision` sets only the working precision, and both refuse 0)
**Date:** 2026-11-03

## Context

A point's accuracy is a scalar carried beside it, produced by whichever step last touched it, and nothing propagates it; measured on the Whitney umbrella against exact ground truth, the claimed error bars were wrong by 19 to 30 orders of magnitude (#412).  Every downstream same-point decision consumes the bar, never the value.  A rigorous enclosure removes the whole category: two points are the same, or provably not, with no constant to tune.  The concrete need is Krawczyk certification of points in the cellular decomposition work, including singular points certified through their deflated systems, which needs multiprecision.

Interval evaluation of a system and its Jacobian needs an interval scalar type that the SLP can evaluate in.  b2's scalar universe was closed at `{complex_dbl, complex_mp}` (ADR-0014).  The candidates for the multiprecision type:

- **Our own interval type over MPFR's directed rounding.**  Rejected outright by silviana: she wrote her own complex type early, and ripped it out the moment Boost.Multiprecision gained complex numbers; the rounding and the transcendental enclosures would be ours to get right, forever.
- **MPFI through Boost.Multiprecision's `mpfi_float` and `complex_adaptor`.**  Boost 1.88's `complex_adaptor` chooses formulas by the sign of the real or imaginary part (`eval_sqrt`, `eval_tan`, and `eval_abs` computes `re*re + im*im`, which for an interval straddling zero is not an enclosure of a square), so for a box across a branch cut it returns a box that does not enclose the image: wrong, not loose.  Fixing that is writing complex interval arithmetic ourselves.  MPFI also has no Windows build on conda-forge.
- **C-XSC.**  A complex double interval type with rigorous functions, but among the slowest interval libraries in published comparisons, with no conda-forge package.
- **FLINT 3, which carries Arb** (`arb_t` real balls, `acb_t` complex rectangles of balls).  Rigorous enclosures for every operation the SLP emits, branch cuts included (a box across a cut comes back wide or non-finite, never wrong); on conda-forge for all five wheel platforms, in Homebrew and in apt; Johansson's measurements put a real ball multiply at about one MPFR multiply, and a complex ball multiply at a quarter to a half of MPC's point multiply, since MPC pays for correct rounding.  There is no maintained C++ wrapper (arbxx was archived in 2024 when Arb merged into FLINT) and no Boost.Multiprecision backend.

The spike (draft PR #516, results in the b2_fun notes of 2026-11-01) built FLINT into every CI route and measured: on five platforms, `acb` at equal precision costs 0.23 to 0.83 of b2's non-rigorous `complex_mp`, mostly 0.3 to 0.6, so interval evaluation in mp is faster than today's point evaluation in mp.  A complex rectangle of `Boost.Interval<double>` with the rounding mode set once per evaluation costs 7 to 10 times `complex_dbl` on Linux and macOS Intel, 19 on Windows and 30 on Apple Silicon, and 4 to 6 times less than `acb` at 53 bits; with Boost's default per-operation rounding switch it costs 55 to 591 times `complex_dbl`.

## Decision

Two interval types, mirroring b2's dbl/mp pair.

- `real_iv_mp` / `complex_iv_mp` wrap FLINT's `arb_t` / `acb_t` in a thin C++ class of ours that manages lifetime and forwards every operation to FLINT.  No arithmetic, rounding or transcendental enclosure is ours.  Any precision, every SLP operation.
- _(Replaced by the amendment of 2026-12-23: the double intervals are FLINT's `di_t`, with rounding in software.)_  `real_iv_dbl` / `complex_iv_dbl`: `boost::numeric::interval<double>` for the real part, and a complex rectangle of two of them by the textbook formulas, every step a Boost real-interval operation.  Polynomial arithmetic only: the transcendental functions are not defined (Boost's rely on libm, which does not promise directed rounding), and an SLP containing one refuses double-interval evaluation and points to the mp type.  The rounding mode is set once around a whole evaluation, never per operation.

FLINT is therefore a dependency of the library: `FindFLINT.cmake`, linked PUBLIC into `bertini2`; the Linux deps image builds GMP (6.3.0, fat on x86_64; FLINT needs >= 6.2.1 and AlmaLinux 9 ships 6.2.0), MPFR, MPC and FLINT from source into `/usr/local`, stripped, FLINT configured with `--build=<arch>-pc-linux-gnu` so that it runs on every CPU of its architecture, with the versions pinned in `.github/ci-deps-versions.env` and `-flint<version>` in the image tag; macOS takes Homebrew's `flint`, Windows conda-forge's `libflint`.  `FlintVersion()` and its export `info.flint_version` are the reference that keeps FLINT linked into the Python extension (a static `libbertini2` drops what nothing references, and the wheel repair tools then bundle nothing).  `test_flint` asserts, on every platform, the facts b2 relies on: enclosure of products and quotients, a non-finite ball from division by a ball around zero, exact `mpfr` <-> `arf` conversion, one GMP shared with b2, a zero-filled `acb` being an exact zero, and the Boost rectangle enclosing Arb's evaluation.

The work lives on `integration/intervals` (ADR-0074) until it has earned its merge.  _(Replaced by the amendment of 2026-12-23: FLINT stays a required dependency.  The sentence here said that before the work reaches `develop`, FLINT becomes a build option, default off.)_

## Consequences

- Do not write interval rounding or transcendental enclosures of our own; do not adopt MPFI through `complex_adaptor`; do not use `std::complex<interval<double>>` (unspecified by the standard, and libc++'s Annex G code branches on sign).
- Do not switch the FPU rounding mode, per operation or per evaluation: the double intervals round in software (amendment of 2026-12-23, which replaces "one `save_state` scope around an SLP evaluation").
- Do not give the double interval type transcendental functions; the mp type is the answer for those.
- Do not run Eigen's pivoting decompositions on interval matrices (pivot choice compares magnitudes, meaningless for intervals); Krawczyk needs only products, with the approximate inverse computed in point arithmetic.
- Do not drop `info.flint_version` or the `FlintVersion()` reference: the wheels would silently stop carrying FLINT on Windows and Linux.
- Do not ship an unstripped `libflint.so` in the image: it adds about 25 MB to every Linux wheel.
- Do not drop `--build` from FLINT's configure in the image.  FLINT has no run-time choice of CPU code (GMP's `--enable-fat` has no FLINT counterpart): left to itself, configure names the image-build runner's CPU model and compiles for it alone.  The first image was built on a Zen 5 runner with `-march=znver5`, and its wheels died with "Illegal instruction" on the first many-limb integer on an older CPU.  The generic x86_64 build gives up FLINT's AVX2 FFT and its ADX assembly, which matter for integers of thousands of digits, not at the precisions b2 works in.  The Dockerfile fails the build if configure chooses any CPU flag but aarch64's `-march=armv8-a`.
- FLINT declares its `mpz`/`mpfr` conversions only when `<gmp.h>`/`<mpfr.h>` are included before its headers; include them first.
- The 4.0.0 precedent for the numpy dtypes still holds: `slot_write` for every output of the mp types (mantissas above 128 bits live on the heap, so numpy's memcpy of element 0 aliases them); a zero-filled slot needs no guard for a FLINT-backed type.

## Amendment (2026-12-21): the multiprecision wrapper's contract

`core/include/bertini2/interval_mp.hpp` defines `real_iv_mp` and `complex_iv_mp`.  Choices a later change could undo without noticing what breaks:

- **Precision follows `real_mp`.**  A value carries a working precision in decimal digits, converted to bits by Boost's own `digits10_2_2`, so an interval and a `real_mp` at the same digits work at the same bits.  A result takes the larger operand precision, and the in-place forms (`AddInPlace(out, a, b)`, ...) follow the same rule, so the SLP's in-place loop and the operators agree.  Setting a precision does not round the value.
- **A stored precision of 0 means the thread's precision at the time of use.**  That is what makes zero-filled memory (numpy's new buffers, ADR-0006) a valid value, an exact zero at the current precision.  Do not replace it with a nonzero sentinel or store the thread precision at zero-fill time; there is no constructor call then.
- **`==` means certainly equal**, Arb's `arb_eq`/`acb_eq`: both operands are the same single point.  `!=` is its negation, "not certainly equal".  Eigen's matrix-vector product needs `==` (it asks whether a scaling factor's imaginary part is zero), and this meaning keeps that check conservative.  Do not redefine `==` as identical representation (`identical` is that) or as overlap (`overlaps` is that).
- **No ordering**, no `<`, `>`, `<=`, `>=`, which is what keeps Eigen's pivoting decompositions from compiling on interval matrices.  A test asserts it.
- **Conversions into an interval are explicit, and none lead out**: points are held exactly, rationals and decimal strings enclosed; a point comes back only through `mid`, `lower`, `upper` or `rad`, which return exact `real_mp`/`complex_mp`.  Do not add an implicit conversion to a point type.
- **Serialization stores Arb's exact dump** (`arb_dump_str`), never a decimal rendering.
- ADR-0014's closed universe is untouched until the SLP and the System evaluate over the interval types (the next phase); its amendment comes with that change.

## Amendment (2026-12-23): the double intervals are FLINT's `di_t`, rounding is in software, and FLINT is required

Three decisions of silviana's on 2026-12-23, when the double interval type came to be written.  They replace parts of the Decision above, which are marked there.

**Rounding is in software.**  The original design held the processor in one directed rounding mode for a whole evaluation, which needs the compiler to be told that the rounding mode matters (`-frounding-math` and its kin, different on every compiler, and not fully honoured by all of them).  silviana did not want the correctness of a certificate to rest on compiler flags.  So an endpoint is computed in the ordinary round-to-nearest mode and then moved outward, and no rounding mode is ever switched.

**The double intervals are FLINT's own** (`flint/double_interval.h`, the type `di_t`, in FLINT since 3.0), not Boost.Interval.  FLINT's `di_fast_add`, `di_fast_sub`, `di_fast_mul`, `di_fast_div` and `di_fast_sqr` do exactly that: round to nearest, then move each end outward by a few units in the last place (`_di_below`, `_di_above`), valid whether or not the operation was exact.  Boost.Interval takes a rounding policy, and a software one fits its design, but we would have written it: thirteen functions that are the rounding, the one part where a mistake is a false certificate, and the Consequences above already say not to write interval rounding of our own.  With `di_t` none of the rounding is ours, the conversions to and from the multiprecision intervals are FLINT's too (`arb_get_di`, `arb_set_di`), and the library and its author are the ones the multiprecision intervals already rest on, which keeps the interval arithmetic in one place.  `core/include/bertini2/interval_dbl.hpp` defines `real_iv_dbl` over `di_t` and `complex_iv_dbl` as a rectangle of two.

What is ours in that header, and why each is not rounding of our own:

- the complex rectangle by the textbook formulas, every step one of FLINT's real operations;
- comparisons and set queries, which read endpoints;
- the square root: the processor's square root of each endpoint, which IEEE 754 requires to be correctly rounded, moved outward by FLINT's `_di_below` and `_di_above`, whose contract is a bound for any real number that rounds to the double given;
- the identities with the point zero (`x + 0` is `x`; `0 * x` is `0` for a finite `x`; `0 / x` is `0` for an `x` clear of zero; the square and the root of `0`), returned exactly.  They are identities, not computations.  Without them FLINT's outward step makes `0 * x` an interval a subnormal wide, the imaginary part of a product of real rectangles stops being exactly zero, and no root could be certified real in double arithmetic.

The price of software rounding is width: every result is a few units in the last place wider at each end than the tightest interval, even when the operands are exact.  It matters only at the margin, where a root that double precision cannot certify is certified in multiple precision.

**FLINT is a required dependency, on `develop` too.**  The dependency list is already long, and this one buys certification, which should always be there.  There is no build option and there will be none: a library that may or may not certify, two builds to keep working, and guards around every use of an interval are a cost with nothing bought.  This replaces the sentence above and the corresponding one in ADR-0074.

**No double interval types in Python.**  They are internal: `bertini.certify` tries double precision first and returns the same certificate, its box and enclosure as `complex_iv_mp`, either way.  A numpy dtype for a new number type is weeks of hardening (ADR-0082's binding notes) for a type nobody needs to hold.

Guardrails added by this amendment:

- Do not replace FLINT's `di_fast_` operations by arithmetic of our own, and do not "tighten" them by dropping the outward step when an operation looks exact.
- Do not switch the rounding mode, and do not add a compiler flag for it.
- Do not give the double intervals a transcendental function from the C library: it promises no rounding direction.  A system that uses one is evaluated over the multiprecision intervals (`System::HasTranscendentalOperation` says which).
- Do not remove the exact identities with the point zero as "special cases": certifying a real root in double depends on them.
- Do not make FLINT optional.
- `test_flint` asserts the facts about `di_t` this rests on, on every platform: the outward step on an exact result, the rounding mode untouched, infinite ends for a quotient by an interval holding zero and for a NaN, outward conversion to and from a ball.
