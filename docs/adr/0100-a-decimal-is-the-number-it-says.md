# ADR-0100: A decimal is the number it says

**Status:** Accepted
**Date:** 2026-12-24

## Context

A decimal written in an input, `0.37` in a classic file or `bertini.coefficient('0.37')` in
Python, became a `node::Complex`: a binary float rounded at the precision current when it was read.
A system read at 16 digits and refined at 70 therefore converged, confidently, to the root of a
system 1e-17 away from the one written (#490).  Evaluating at a higher precision later cannot
recover the decimal, because the node no longer holds it.  Bertini 1 reads `0.37` as 37/100.

## Decision

- **A decimal numeral is the exact rational it names**: `0.37` is 37/100, `2e-3` is 1/500, in the
  classic parser (`ExactNumeralFunctor`) and in `bertini.coefficient`, both through the one reader,
  `node::Rational::ExactDecimal` (`Rational.from_decimal` in Python), so they cannot disagree.
- An integer numeral is an `Integer`, read as decimal: a leading zero is not GMP's octal mark.
  In Python an integer string is one too (`coefficient('7') == coefficient(7)`), so a system
  written in Python and one read from a file are the same nodes and have one digest.
- A decimal's exponent may be at most 10000 in size (`Rational::MaxDecimalExponent`).  Its exact value has that many digits; beyond it the numeral is
  refused at once, where computing it would stall on a typo.  Python reads it through the same
  function, so the limit is stated once.
- A multiprecision value (`complex_mp`, `real_mp`) given as a coefficient stays the binary number
  it holds.  Only text is read as a decimal.
- A `Rational` constant rounds correctly to double (checked over 3000 decimals) and is enclosed
  exactly by an interval, so no evaluation is worse for it.

## Consequences

- **Do not make a decimal string or literal a `Complex` (binary) node again**, for speed or for
  printing.  The value must not depend on the precision of the moment it was read.
- Systems with decimal coefficients have new content digests, so records made before this change
  are new asks, not recalls.  `BehaviorNumber` rose to 4 because the same input text now computes
  something different.
- Decimals print as fractions (`37/100`), since the node is a `Rational`.
- A new way of reading numbers from text (another parser, a settings value that becomes a
  coefficient) reads decimals exactly too.
