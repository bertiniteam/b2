# ADR-0112: A parameter is a role a variable has in a System, and its value is an input of the compiled program

**Status:** Accepted; amended 2027-01-01 (what keys the ask of a parameter homotopy solve)
**Date:** 2026-12-28

## Context

A parameter homotopy solves one member of a family of systems from the solutions of another.
Until now b2 had no family: a member was made by building a whole new `System` with the
parameter's value written into its coefficients.  Measured on a documented sweep (dense quadrics
in 5 variables, 50 members), each member cost a new target, a new homotopy, a new compiled
program and a new records definition, and nothing was shared between the members.

`System` did hold two things called parameters.  `explicit_parameters_` was a list of named
expressions, "functions of the path variable only".  `implicit_parameters_` was a group of
variables.  Both were stored, digested and archived, and nothing evaluated either: the Python
bindings for them were commented out with the note "Has no impact on anything".  The classic
parser filled them from `parameter` and from `implicit_parameter`, a keyword Bertini 1 does not
have.

Two questions had to be answered before parameters could do anything.

*Is a parameter a kind of symbol, or a role a symbol has?*  A symbol's part differs from system
to system: the value of a projection is a parameter of a slice family and an unknown of a
critical-point system.  With a `Parameter` type, moving a symbol between those systems means
rebuilding every expression that mentions it.  The path variable already works the other way: it
is a `Variable` that one system gives the path-variable role.

*Where does a parameter's value live?*  The SLP is the sole evaluator (ADR-0027), split into an
immutable, shared `SLPProgram` and a per-copy `SLPMemory`.  A program's constants are part of its
content, so a value written in as a constant makes every member a different program.

Thanks to Irem Portakal for helpful conversations about variables, parameters, and roles.

## Decision

**A parameter is a `Variable` with the parameter role in a `System`.**  `AddParameter(variable)`
and `AddParameters(group)` give the role, `Parameters()` lists the parameters in the order they
were added.  A variable has one role in a system: group member, ungrouped, homogenizing, path
variable or parameter.  A second role is refused where it is asked for, at the add.

**Every variable in a function has a role, and that is checked where the system is read as a
whole.**  Functions and variables are added in any order, so adding a function checks nothing.
`BlocksOfTheWholeSystem()` makes the check and returns the blocks, and the functions that read
the system as a whole (degrees, polynomiality, homogeneity, differentiation and so compilation)
take the blocks from it.  They have no check of their own to remember, and a function written
later gets the check by using the same accessor.  A variable with no role is refused by name.

**Degrees are in the variables.**  A parameter counts as a coefficient.

**A parameter's value is given to the system and is an input of the compiled program.**
`Specialize(values)` returns a copy with values; `SetParameterValues` sets them in place.  The
parameters stay parameters: the result is the same functions over the same symbols, and it shares
the compiled program.  Both may name only some of the parameters, and either may be repeated.
`HasEveryParameterValue()` says whether the system can be evaluated, and evaluating one that
cannot be raises, naming the parameter that has no value.  A member holds no reference to the
family it came from or to its siblings.

- The SLP has a third input bank, after the variables and the path variable.  The values are in
  the memory, not the program, so every member of a family shares one interned program.
- Parameters are frozen inputs of the tape (ADR-0027's freeze set is now the constants and the
  parameters).  What depends only on constants and parameters is computed once per set of
  values, and setting the values marks those results stale in every number family.
- The polynomial block keeps the values as well as the program's memory, because compiling again
  makes a program with fresh memory.

**A value is an `ExactNumber`.**  `ExactNumber` holds an integer, a rational, a multiprecision
literal, pi or e, and gives its value at any precision.  An integer and a rational are exact at
every precision; a literal is the binary number it was given as, at the precision it arrived
with.  A value is never rounded in place: each working copy, at each precision and for each
number family, is made from the exact number.  The program's constants are the same thing, so
`ConstantRecipe` is renamed `ExactConstant` and is an `ExactNumber` with a slot;
`ExactParameterValue` is the same for a parameter.  In Python a value follows `to_symbolic`'s
rules (ADR-0105): an `int`, a `Fraction` or an exact string is held exactly, and a float is
refused.

**Two digests.**  `ContentDigest()` includes the parameter values.  It is what the records' ask,
recall, `IsSame` and the interning of systems use, so two members are two systems to all of them.
`ParameterizedSystemDigest()` leaves the values out and is the same for every member of a
family; for a system without parameters the two are equal.  `IsSameFamily(other)` compares the
second.  In the canonical encoding the parameters are a `parameters` line and a
`parametervalues` line, with `-` for a parameter that has no value.

**Systems that are merged carry their parameters.**  `Concatenate` and `+=` put two systems'
functions into one, so they take the operands' parameters and values too
(`AdoptParametersOf`), and refuse one parameter that the operands give two different values.

**The old parameters are removed.**  `implicit_parameters_` became `parameters_`.
`explicit_parameters_`, `AddParameter(named expression)`, `AddImplicitParameter(s)` and
`NumImplicitParameters` are gone: such a parameter is a named subexpression, which needs no
storage in the system (ADR-0028).

**Classic text.**  `parameter p;` with a defining line is a named expression, as before.  With no
defining line it declares a parameter, which is how Bertini 1 writes the parameters of its
parameter homotopy mode.  The parser binds the name to a variable at the declaration, since it
cannot know which of the two it will be, and a defining line binds it to the named expression in
its place.  `implicit_parameter` is no longer a keyword.  The writer writes a family's
`parameter` declaration and refuses a system whose parameters have values, because classic text
has no place for a value.

## Consequences

- **Do not write a parameter's value into the program.**  A constant is part of a program's
  content.  A value in the content makes every member its own program again, compiled and
  interned anew, which is the cost this decision removed.
- **Do not take the values out of `ContentDigest()`.**  Recall would hand the second member of a
  family the first member's answer, and the system intern table would return one member for
  another.  What is filed once per family is filed by `ParameterizedSystemDigest()`.
- **Do not round a value in place**, and do not hold one as a multiprecision number when it was
  given as a rational.  Each working copy comes from the `ExactNumber`, as a constant's does.
- **Do not give a function that reads the system as a whole its own role check, and do not let
  one read `blocks_` directly.**  It takes the blocks from `BlocksOfTheWholeSystem()`.
- **Do not add a role check to `AddFunction`.**  People add functions before variable groups.
- **A new holder of a system's state that a member differs in** follows the polynomial block:
  it keeps what it was given and hands it on whenever its evaluator is rebuilt.
- A system whose functions mention a variable with no role is now refused by `Degrees()`,
  `IsPolynomial()` and `IsHomogeneous()` as well as by evaluation.  Before, the first three read
  such a variable as a constant.
- `MakeHomotopy` and `MakeMovingHomotopy` do not carry their operands' parameters to the
  homotopy they return; each operand keeps its own values.  The parameter homotopy, which needs
  the homotopy itself to have parameters, is a later decision.
- The encoding change is an edit in place of the unreleased `b2sysenc/3` line (ADR-0061).  No
  reference solve moved, so `BehaviorNumber` is unchanged.

## Amendment (2027-01-01): what keys the ask of a parameter homotopy solve

`ContentDigest()` no longer keys the ask of a solve of a family's parameter homotopy.  That ask names the homotopy by its digest with no values (`ParameterHomotopy::ParameterizedHomotopyDigest()`, whose definition is filed once under `definitions/parameter_homotopies/`) and the start values and target values by the digests of their canonical text (`ParameterValues::ContentDigest()`, or one digest for the values of each path), with gamma as stated and its value in slots of their own.  Two members are still two asks, and recall still cannot hand one member another's answer; no system with its values is filed for such a solve.  The ask of a `ZeroDimSolver` and of a homotopy given as a system is keyed by `ContentDigest()` as before.
