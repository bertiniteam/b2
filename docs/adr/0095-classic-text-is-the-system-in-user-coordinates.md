# ADR-0095: Classic text is the system in user coordinates

**Status:** Accepted
**Date:** 2026-12-24

## Context

A solver homogenizes a system and patches it: each affine variable group gets a homogenizing
variable, `HOM_VAR_0` and so on, every function becomes homogeneous in the group and that variable,
and a patch adds a random linear equation per group.  These are the internal coordinates of
ADR-0013, which already reports a solve's points in user coordinates by default.

The classic writer (`classic::SystemToClassic`, Python's `System.to_classic_input()`) wrote a
homogenized system's functions as they stood, with `HOM_VAR_0` in them, under declarations that
did not declare it, so its own parser refused the text (#545).  Classic syntax cannot say that a
variable group is affine but homogenized, or declare a patch: Bertini 1 homogenizes and patches a
system itself.  A `hom_variable_group` says only that every function is homogeneous in that group;
it is not the same problem as a homogenized affine group, since its points are never divided out
and none is at infinity.  The writer also put out every affine group before every projective one
and left out ungrouped variables, so a system declared in another order parsed back with another
variable ordering.

## Decision

- **Classic text is the system in user coordinates.**  Its variable groups are written in the
  order they were declared (`System::VariableGroupDeclarationOrder`), and its functions as the user
  wrote them (`System::NaturalFunctionsInUserCoordinates`): for a homogenized system, the functions
  as they stood before the first homogenization, which `Homogenize()` already keeps for the
  user-coordinate Jacobian.  The homogenizing variables and the patch are not written.
- **Parsing the text back gives the system in user coordinates**: the same variables in the same
  order and functions that evaluate the same, bit for bit.  It is not the homogenized or patched
  object: the homogenizing variables' names and the patch's coefficients are internal, and the
  canonical encoding (`CanonicalEncodingText`, `canonical_encoding()`) keeps them exactly.
- **A system whose user coordinates are unknown is refused.**  A function added after homogenizing
  may be written in either coordinates, so `NaturalFunctionsInUserCoordinates` raises
  `InvalidOperation` rather than guess, and the writer with it.

## Consequences

- Do not write `HOM_VAR_*` or a patch into classic text, and do not write a homogenized group as a
  `hom_variable_group`: each states a different problem from the one the user posed.
- Do not write variable groups grouped by kind; walk the declaration order.
- Writing a system in internal coordinates may be wanted later.  It would be a separate, explicit
  request with its own form, never the default, which stays what a user expects (ADR-0013's house
  style).
