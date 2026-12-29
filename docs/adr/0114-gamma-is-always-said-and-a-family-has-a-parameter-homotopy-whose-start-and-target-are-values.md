# ADR-0114: A homotopy's gamma is always said, and a family has a parameter homotopy whose start and target are values

**Status:** Accepted
**Date:** 2026-12-29

## Context

ADR-0112 and ADR-0113 made a family: a system whose parameters, symbols and slices, take values
while the compiled program stays one.  What moves a solution from one member of a family to
another is a homotopy in which only the parameters change.  Before this, such a path was built
by hand each time, as a straight-line homotopy between two whole systems: a new system, a new
compiled program and a new solver for every start and target.  The numerical irreducible
decomposition does little else: moving a witness set, a monodromy loop, the trace test, the
membership test and each move of a regeneration level are one family, with many a start and target.

Three things in the way of that were decided at once.

*Gamma had a default.*  `MakeHomotopy` and `straight_line_homotopy` drew a random gamma when none
was given.  That is right when the start is not a member of the target's family, and wrong
between two members of one family, where the path wanted is the segment in parameter space.  The
wrong one fails silently: the paths are tracked, along another curve.

*`projectivize=True` gave up without saying.*  For systems that are not polynomial, or with a
block that cannot be homogenized, the Python builder built the homotopy over the coordinates as
given and returned it as if it had done what was asked.

*There were two builders for one construction.*  `MakeHomotopy(target, start)` deforms every row.
`MakeMovingHomotopy(fixed, start_moving, end_moving)` holds some rows and deforms the rest.  The
first is the second with nothing held, the names did not say so, and they took their a start and a target in
opposite orders.

## Decision

**Gamma is always said.**  A builder takes a `Gamma` and has no default for it: `Gamma::None()`,
the straight segment, with no gamma anywhere in the arithmetic; `Gamma::Random()`; or
`Gamma::Value(g)`.  `Value(1)` is `None()`, so the two are one homotopy with one identity, and
`Value(0)` is refused.  In Python a builder takes `gamma='none'`, `'random'` or a number, and
leaving it out raises with what to choose.  The zero-dim solver, which builds its own homotopy
from a start system it made, says `Gamma::Random()`.

**One straight-line builder.**  `MakeStraightLineHomotopy(target, start, gamma)` deforms every
row, and `MakeStraightLineHomotopy(target, start, fixed, gamma)` holds the rows of `fixed`.  The
target and the start are in that order in both, which is Python's.  `MakeHomotopy` and `MakeMovingHomotopy` are
gone, and so are the Python functions `make_homotopy` and `make_moving_homotopy`.

**`projectivize` raises when it cannot be done.**  Systems that are projective already are taken
as they are.  Anything else that cannot be homogenized is refused with the reason, and the
message names the other choice.

**A family has a parameter homotopy, and it is an object.**  `MakeParameterHomotopyProjectivized`
and `MakeParameterHomotopyAsGiven` return a `ParameterHomotopy`, which holds the family, the
homotopy as a `System` with a path variable (`AsSystem()`, what a tracker is given), and which of
the homotopy's own parameters is each family parameter's start and target.  There is no bool for
the coordinates in C++: each of the two functions says which it makes.  In Python it is
`bertini.parameter_homotopy(family, gamma=..., projectivize=True)`.

**The start and the target are values.**  A parameter homotopy is built once for a family and a gamma, and each
use gives it a start and a target with `SetStartAndTarget(start, target)`, or `Specialize` for a copy.  The start gives
every parameter a value: each symbol, and each slice whole.  The target names what moves.  What
it does not name is held at its start value, and so is what it names with the value it has at
the start.  A linear form of a slice is named with `L.Rows({k})`, in Python `L[k]`.  A copy shares
the compiled program and has its own start and target, so a solver gives each thread a copy and sets the
start and target on it; this is the place ADR-0071 asks for.

**What is held and what moves is decided by comparing the values as given, exactly.**  Two exact
numbers are the same when they are the same number, however each is held: an integer, the
rational of its value and the multiprecision number of its value are one.  Two rows of a slice
are the same when every coefficient is.  There is no tolerance and no evaluation.  If nothing
moves, `SetStartAndTarget` refuses: every path would stand still, and the cause is a forgotten target.
`WhatMoves()` says which symbols and which rows of which slices move.

**A symbol follows a curve; a moving row of a slice is a blend.**  A symbol `s` is replaced in the
functions by `(gamma*t*s0 + (1-t)*s1) / (gamma*t + (1-t))`, or `t*s0 + (1-t)*s1` with no gamma, so
at every time the homotopy is a member of the family, however the symbol enters.  A row of a
slice that moves is `gamma*t*(row at the start) + (1-t)*(row at the target)`: the same line in
the family up to a scale on the row, bounded by its start and target, with no division.  A row that is
the same at both ends is evaluated as itself, with no gamma and a zero time derivative.  A slice
of a parameter homotopy is one block, `blocks::MovingLinearFormsBlock`, that holds both ends and
homogenizes them as a linear-forms block does.

**A random gamma is a value, like the start and target.**  `Gamma::None()` and a stated gamma are part of the
homotopy as built.  With `Gamma::Random()` the homotopy has a gamma that whoever draws it gives
with `SetGamma`; a solver will draw it from its seed.  So a family has two compiled homotopies
for each choice of coordinates, one with a gamma and one without, and every stated or drawn
gamma shares the first.  A stated gamma that is a negative real number is refused for a family
with parameter symbols, whose curve would divide by zero on the way.

**A parameter that no function mentions is refused** where the homotopy is built, as is a system
with nothing to move and a system that is a homotopy already.

**An integer index on a `Slice` gives a slice of one form** (an amendment to ADR-0033, made with
this), so a linear form taken out of a slice is the kind of thing that goes back in.

## Consequences

- Do not give any homotopy builder a default gamma, in C++ or in Python.  `straight_line_homotopy`
  draws a random gamma when it is built and reports the number as `.gamma`; a parameter homotopy
  leaves a random gamma to be given with the start and target.  The difference is deliberate, and visible on
  the two objects.
- Do not let `projectivize` fall back to the coordinates as given.
- Do not add a tolerance to the comparison that decides what moves, and do not replace it by an
  evaluation of the homotopy.  A value rounded to another precision is another number and moves.
- Do not blend a held row.  With a gamma, a blended row that does not move is scaled by
  `gamma*t + (1-t)`, which shrinks to `|cos(theta/2)|` mid-path for `gamma = e^{i*theta}`.
- Do not write a moving row of a slice as the curve its coefficients follow.  That form divides by
  `gamma*t + (1-t)`.  A user who wants it builds a homotopy with parameters of their own.
- The symbols' curve does divide by `gamma*t + (1-t)`.  A gamma on the negative real axis is
  refused for a family with parameter symbols, at the build and at `SetGamma`.
- `ParameterHomotopy` is a friend of `System`: it replaces a family's slice blocks and sets their
  start and target.  It is the only thing that makes a `MovingLinearFormsBlock`, and nothing else sets
  one's start, target or gamma.
- A new block type joins the `Block` variant, the canonical encoding and its decoder
  (`movinglinforms`), the JSON summary, and the expansion to expression nodes.  It is not
  evaluated over intervals: a homotopy is tracked, and what is certified is the system at its
  end.  `SubstitutePathVariable` refuses a system that has one.
- A parameter symbol mentioned only inside a randomized block is refused (`NotSupported`): the
  substitution of a symbol by its curve does not reach into a randomization's operand.  Make the
  parameter homotopy of the system before it is randomized.
- A projectivized parameter homotopy's patch is drawn when the homotopy is built.  A patch per
  solve, drawn from the solve's seed, comes with the solver that sets the start and target.
- The homotopy has no form in user coordinates: what `Homogenize` remembered of the family's
  functions is dropped from it.
- The encoding change is an edit in place of the unreleased `b2sysenc/3` line (ADR-0061).  The
  zero-dim solver's gamma is drawn where it was, so no reference solve moved and `BehaviorNumber`
  is unchanged.
