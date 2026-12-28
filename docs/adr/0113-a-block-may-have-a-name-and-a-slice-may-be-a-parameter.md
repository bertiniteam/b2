# ADR-0113: A block may have a name, a slice may be a parameter of a System, and the System adds the slice

**Status:** Accepted
**Date:** 2026-12-28

## Context

ADR-0112 made a parameter a role a `Variable` has in a `System`.  The parameter homotopies the
numerical irreducible decomposition needs move something else: a slice.  Moving a witness set, a
monodromy loop, the trace test, the membership test and each move of a regeneration level are one
operation, in which the equations stay as they are and one slice's coefficients change to
coefficients that were just computed.  A slice is evaluated by a `LinearFormsBlock`, outside the
compiled program, so the parameter values of ADR-0112, which are inputs of the program, do not
reach it.

Several questions came with that.

*What stands for the parameter?*  A parameter symbol is an object that a dict of values is keyed
by.  A slice in a system was a block with no name and no handle.

*Must a block be named to be addressed?*  A default name taken from the block's kind makes two
slices added the plain way clash, and makes `Concatenate` of two systems that each hold a slice
fail; a regeneration level holds two.  A name that is required leads to names nobody wanted to
choose.

*Who adds the slice?*  `slice.add_to(system)` returned nothing, where the other adds returned
the system, a count or nothing.

## Decision

**A structured block may be given a name, and never has to be.**  The four structured block
classes derive from `blocks::OptionallyNamed`.  A block has a name only when somebody gave it
one, so any number of unnamed blocks sit in one system and combine freely.  The polynomial block,
which holds the system's functions and is made by the system, has no name.  A system refuses a
block name that another of its blocks or one of its variables has, and refuses a variable whose
name one of its blocks has, where the add is asked for.  The name is part of the system's content.

**A block's kind is not its name, and is known at compile time.**  Each block class has
`static constexpr std::string_view kind`, and the block contract requires it.  The free functions
`blocks::BlockName` are gone.

**A slice may be a parameter of a system.**  `System::AddSliceAsParameter(slice)` adds its linear
forms with their coefficients as a parameter.  The slice it is added with is the parameter's
first value, so the system is a member at once.  `Specialize` and `SetParameterValues` give it
another slice, through `ParameterValues`, by `LinearFormsBlock::SetCoefficients`, which replaces
the master coefficients and derives every working copy again.  A value is checked where it is
given: a slice of the system's variables, in their order, with the parameter's number of linear
forms.  In a homogenized system the value's constant terms are folded onto the homogenizing
variable, as the slice's were when it was added.

**`SliceParameter` stands for it.**  A system hands these out (`SliceParameters()`,
`SliceParameterNamed(name)`), and `ParameterValues` is keyed by them.  One that has a name is
that name, in whatever system: a family, a member, a homotopy built from them.  One without a
name is its place among the system's slice parameters.  It knows the variables and the number of
linear forms of its values, and its values are slices and nothing else: no bare matrix is a
parameter value.

**Two digests, as for symbols.**  `ContentDigest()` holds a slice parameter's coefficients.
`ParameterizedSystemDigest()` holds its name, its flag and its shape, and no coefficients, so two
members that differ in the slice are one family (`IsSameFamily`).  The encoding without the
values is a digest preimage only: it is not a system and does not decode to one.

**The system adds the slice.**  `System::AddSlice(slice, name, is_parameter)` is the full form.
It has no default arguments, because a string literal converts to `bool` before it converts to
`std::string`, so with a `(slice, bool)` overload `AddSlice(slice, "L")` would add an unnamed
parameter.  Four functions say what is meant and call it: `AddSlice(slice)`,
`AddSlice(slice, name)`, `AddSliceAsParameter(slice)`, `AddSliceAsParameter(slice, name)`.
`Slice::AddTo` is removed.

**In Python every add returns the system**, and the slice is added by the system:
`system.add(slice, name='L', is_parameter=True)`.  `name=` and `is_parameter=` are accepted when
one slice is added.  `system.parameters` holds the parameter symbols and then the slice
parameters: `system.parameters.L` for a named one, `system.parameters[0]` for one without a name.
`Slice.add_to` is removed.

## Consequences

- Do not give a block a default name, and do not require one.  A default makes two plain adds,
  and `Concatenate` of two sliced systems, fail.
- Do not add a `(slice, bool)` overload of `AddSlice`, or default arguments to the full form.
- Do not accept a matrix as the value of a slice parameter.  A `Slice` carries its variables,
  which is what the check at `Specialize` compares.
- The name and the parameter flag are members of the block, so that every copy of a block
  (`Concatenate`, a system's copy, an archive, the decoder) carries them.  A block class with a
  hand-written copy constructor or copy assignment copies its `OptionallyNamed` base in them, and
  every block class archives `name_`.
- Only a linear-forms block can be a parameter.  A new kind of block parameter needs its own
  handle type whose values are of its kind, a line in the two encodings, and a setter that derives
  the working copies again from the new master.
- An unnamed slice parameter is identified by its place, so a handle taken before two systems
  are combined is taken again from the result.
- `MakeHomotopy` and `MakeMovingHomotopy` copy their operands with their blocks, names and flags
  as they are.  The parameter homotopy, in which the homotopy itself has the slice as a parameter
  with a start and a target value, is a later decision.
- The encoding change is an edit in place of the unreleased `b2sysenc/3` line (ADR-0061): every
  structured block writes its name, and a linear-forms block its flag.  No reference solve moved,
  so `BehaviorNumber` is unchanged.
