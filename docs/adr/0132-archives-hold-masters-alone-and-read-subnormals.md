# ADR-0132: An archive holds a holder's master coefficients alone, and every text archive b2 reads takes a subnormal double as its value

**Status:** Accepted
**Date:** 2027-01-01

## Context

A `System` holding a slice whose constant term was about 6.9e-312 could be written to a text archive but not read back on macOS, so `copy.deepcopy` and `pickle` of it failed with `RuntimeError: input stream error` (#708).  b2-real met it in every slice worker that moved through such a slice.

Two things combined:

- **The working copies were archived.**  The holders of coefficients -- `LinearFormsBlock`, `ProductsOfLinearsBlock`, `RandomizationBlock` and `Patch` -- archived their double and multiprecision working copies beside their masters.  The master held the constant exactly; its double working copy held it as a subnormal.  The working copies are derived: each is the master converted or rounded once (ADR-0071's amendment, #673), and loading already rounded them again.
- **libc++ refuses a subnormal double.**  Boost's text archive reads a number with `is >> t` and throws `archive_exception::input_stream_error` when the stream fails [Boost, `basic_text_iprimitive.hpp`].  libc++'s `std::num_get` sets `failbit` when `strtod` reports `ERANGE` [LLVM 39012], and C leaves it to the implementation whether `strtod` reports `ERANGE` when a result underflows to a subnormal [C11, `strtod`].  libc++ does, so a subnormal is read as a failure.  A six-line program reading `"6.91847157418193474e-312"` from an `std::istringstream` shows it with Xcode's clang 21.  libstdc++ does not use `ERANGE` for underflow [LLVM 39012]; MSVC's library was not checked.

Any archived double can be that small, not only a slice's: a patch coefficient, another block's, a setting.

## Decision

- **A holder archives its master coefficients alone** (Boost class version 1 of each of the four).  Loading makes the double and multiprecision working copies from the master (`BuildWorking`, `Patch::BuildWorkingCoefficients`), as construction does; the interval copies are made at the first evaluation over intervals, as before.  An archive of version 0 still loads: its working copies are read and dropped [Boost, Class Versioning].
- **Every text archive b2 reads is a `bertini::TextIArchive`** (`text_archive.hpp`): Boost's `text_iarchive` over a stream imbued with `SubnormalReadingNumGet`, a `std::num_get` whose floating-point reads convert with `strtod` in the "C" locale and take an underflowing result (a subnormal, or zero) for the value, failing only on a value too large for the type.  Boost's archive keeps the stream's locale and adds only a codecvt facet [Boost, `basic_text_iprimitive.ipp`], so the facet reaches every number it reads; serialization functions are still instantiated for `text_iarchive`, so registrations and exports do not change.  The stream gets its locale back when the archive is destroyed.  The Python pickles (`System`, `Patch`, the NID data, the multiprecision numbers and intervals) and `LoadSystemUnified` use it.
- Binary archives (MPI's process groups, the path observers) store a double's bytes and are not affected.
- Nothing computed changes: the working copies loaded are the ones the master gives, which is what loading gave before, so no `BehaviorNumber` moves.

## Consequences

- Do not archive a working copy, or anything else derived from what is archived: make it on load.  A new holder of coefficients archives its master and makes its working copies on load, as these four do.
- Do not read a text archive with `boost::archive::text_iarchive` in b2's library or bindings; use `bertini::TextIArchive`.  A test may write with `text_oarchive` and must read an archive that can hold a double with `TextIArchive`.
- Do not replace `SubnormalReadingNumGet`'s conversion by the default `std::num_get`, or decide underflow by `errno` alone: a subnormal is a value, and `ERANGE` on underflow is the implementation's choice [C11, `strtod`].
- When a holder's archived fields change again, raise its class version and keep reading the versions before it; `core/test/data/archives_v0/` holds archives written before this change (with the script that wrote them), and `an_archive_written_before_708_still_loads` reads them.

## Sources

- [Boost] Boost 1.92, `boost/archive/basic_text_iprimitive.hpp` (`load(T&)`: `if(is >> t) return;` else `archive_exception::input_stream_error`) and `boost/archive/impl/basic_text_iprimitive.ipp` (the constructor imbues `archive_locale`, the stream's locale with a `codecvt_null` facet added); read in the installed headers.
- [Boost, Class Versioning] Boost.Serialization tutorial, "Class Versioning", and `BOOST_CLASS_VERSION` in the serialization traits reference, https://www.boost.org/latest/libs/serialization/doc/tutorial.html.
- [C11] ISO/IEC 9899:2011, the specification of `strtod`: when a result underflows, whether `errno` acquires `ERANGE` is implementation-defined (the wording quoted in GCC's libstdc++ commit r13-3609, "Improve ERANGE behavior for fallback FP std::from_chars", 2022).
- [LLVM 39012] LLVM Bugzilla 39012, "ostream writes a double that istream can't read" (2018): libc++ sets `failbit` reading a subnormal such as `1e-320`, which libstdc++ reads; https://lists.llvm.org/pipermail/llvm-bugs/2018-September/068368.html.
