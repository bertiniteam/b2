# ADR-0113: A block may have a name, every slice of a System is a parameter of it, and the System adds the slice

**Status:** Accepted
**Date:** 2026-12-29

## Context

ADR-0112 made a parameter a role a `Variable` has in a `System`.  The parameter homotopies the
numerical irreducible decomposition needs move something else: a slice.  Moving a witness set, a
monodromy loop, the trace test, the membership test and each move of a regeneration level are one
operation, in which the equations stay as they are and one slice's coefficients change to
coefficients that were just computed.  A slice is evaluated by a `LinearFormsBlock`, outside the
compiled program, so the parameter values of ADR-0112, which are inputs of the program, do not
reach it.

Several questions came with that.

*Which slices are parameters?*  A flag at the add (`is_parameter`) was built first.  It left a
slice already in a system with no way to become a parameter, and a conversion needs to point at
a slice that has no handle.  A slice exists to take on coefficients; it is never anything else.

*What stands for the slice in a system?*  A parameter symbol is an object that a dict of values is
keyed by.  A `Slice` has its coefficients in it, as a number has its value: it cannot say which
slice of a system it is for, least of all after that slice has been given other coefficients, and
a slice with no value yet has none to be recognized by.  One type for both would also need one
`==` to answer two questions, "the same place?" and "the same coefficients?".

*Must a block be named to be addressed?*  A default name taken from the block's kind makes two
slices added the plain way clash, and makes `Concatenate` of two systems that each hold a slice
fail; a regeneration level holds two.  A name that is required leads to names nobody wanted to
choose.

*Are all linear rows slices?*  Linear forms show up in a system in three ways: stacked as a slice,
stacked as equations of the problem, and multiplied into a product of linears.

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

**Every slice of a system is a parameter of it.**  `System::AddSlice(slice)` adds a slice; the
slice it is added with is its first value.  `Specialize` and `SetParameterValues` give it another
slice, through `ParameterValues`, by `LinearFormsBlock::SetCoefficients`, which replaces the
master coefficients and derives every working copy again.  A value is checked where it is given:
a slice of the system's variables, in their order, with the same number of linear forms.  In a
homogenized system the value's constant terms are folded onto the homogenizing variable, as the
slice's were when it was added.  There is no flag in the interface.

**What the linear forms are is said by how they are added.**  `AddSlice` makes a slice.
`AddBlock(LinearFormsBlock)` (Python `add_linear`, `add_linear_forms`) adds linear equations of
the problem: their coefficients stay, and they are not among the system's slices.  A product of
linears is another block and is fixed.  The two stacked kinds are one block class; the block
carries the mark (`LinearFormsBlock::IsParameter`), set by the function that added it.

**A slice may have no value yet.**  `System::AddSliceOfDimension(dimension)` adds a number of
linear forms over the system's variables with no coefficients, as a parameter symbol may be added
before it has a value.  Until it is given a slice, `HasEveryParameterValue()` is false and the
block refuses to be evaluated or to hand over coefficients.  It is the family of the system that
was built with a slice from the start.

**`SliceValuedParameter` stands for a slice of a system.**  It is to a `Slice` what a `Variable`
with the parameter role is to a number: it has no coefficients in it, and takes a `Slice` as its
value.  A system hands these out (`Slices()`, `SliceNamed(name)`), and `ParameterValues` is keyed
by them.  One that has a name is that name, in whatever system: a family, a member, a homotopy
built from them.  One without a name is its place among the system's slices.  Two are equal when
they are the same place; two `Slice`s are compared for their coefficients.  It knows the variables
and the number of linear forms of its values, and its values are slices and nothing else: no bare
matrix is a parameter value.

**Two digests, as for symbols.**  `ContentDigest()` holds a slice's coefficients, or that it has
none yet.  `ParameterizedSystemDigest()` holds its name, the mark and its shape, and no
coefficients, so two members that differ in the slice are one family (`IsSameFamily`).  The
encoding without the values is a digest preimage only: it is not a system and does not decode to
one.

**A homogenized system does not remember a slice's rows.**  `Homogenize` keeps the functions as
they were written, for the system's form in user coordinates.  A slice's rows are left out of
what is kept, and are written from the value the slice has when the form is asked for.  So a
member of a homogenized family has its own slice there, a family that was homogenized after
beginning with another slice is the same family, a slice with no value can be homogenized, and a
slice added to a system that is already homogenized has a known form in user coordinates.

**The system adds the slice**, and `&` puts things together.  `Slice::AddTo` is removed.
`top & bottom` is the slice with the forms of both, and for two systems the system with the
functions of both (`Concatenate`); the points on the result are the points on both.  A `Slice`
has no `+`: it would be read as adding coefficients, as concatenating, or as translating.
`Slice::Translated(v)` is the slice moved by a vector, with the same directions.

**In Python every add returns the system.**  `system.add(slice, name='L')` adds a slice and
`system.add_slice(dimension=2, name='L')` one with no value yet.  `system.slices` holds the
system's slices, `system.slices.L` for a named one and `system.slices[0]` by place, each with
`value`, the `Slice` it holds now.  `system.parameters` holds the parameter symbols only.

## Consequences

- Do not give a block a default name, and do not require one.  A default makes two plain adds,
  and `Concatenate` of two sliced systems, fail.
- Do not bring back a flag that says whether a slice is a parameter.  Every slice is one; rows
  whose coefficients stay are added as linear forms.
- Do not make a `Slice` its own handle, or let one be a key of `ParameterValues`.  A value cannot
  say where it goes.
- Do not accept a matrix as the value of a slice.  A `Slice` carries its variables, which is what
  the check at `Specialize` compares.
- Do not give `Slice` a `+`.
- The name and the mark are members of the block, so that every copy of a block (`Concatenate`, a
  system's copy, an archive, the decoder) carries them.  A block class with a hand-written copy
  constructor or copy assignment copies its `OptionallyNamed` base in them, and every block class
  archives `name_`.
- `LinearFormsBlock::Coefficients()` throws for a slice with no value.  A reader of a block's
  shape asks `NumFunctions()` and `NumColumns()`.  A new reader of a system as a whole either
  handles a slice with no value or lets that refusal through; it never reads zeros in its place.
- Do not put a slice's rows back into what `Homogenize` remembers.  They would be the rows of
  one member, in every member and in the family's digest.
- Only a linear-forms block can be a parameter.  A new kind of block parameter needs its own
  handle type whose values are of its kind, a line in the two encodings, and a setter that derives
  the working copies again from the new master.
- An unnamed slice is identified by its place, so a handle taken before two systems are combined
  is taken again from the result.
- `System::LinearFormsAsSlices()` (it was `Slices()`) still gives every linear-forms block as a
  `Slice`, a slice of the system or not.  `Slices()` now gives the system's slices, as handles.
- `MakeHomotopy` and `MakeMovingHomotopy` copy their operands with their blocks, names and marks
  as they are.  The parameter homotopy, in which the homotopy itself has the slice as a parameter
  with a start and a target value, is a later decision.
- The encoding change is an edit in place of the unreleased `b2sysenc/3` line (ADR-0061): every
  structured block writes its name, and a linear-forms block its mark and, for a slice with no
  value, `novalue` and its shape.  No reference solve moved, so `BehaviorNumber` is unchanged.
