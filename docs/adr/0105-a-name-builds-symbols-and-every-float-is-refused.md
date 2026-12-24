# ADR-0105: A math name builds symbols, numbers go to numpy, and every float is refused

**Status:** Accepted
**Date:** 2026-12-24

## Context

`bertini.sin` and the other elementary functions dispatched on their argument: given a node they
built a node, given anything else they computed a number with numpy.  So `bertini.sqrt(2)` was
`np.float64(1.414...)`, and `bertini.sqrt(2) * x` failed at the multiplication, far from the cause
(#537).  Which of two things a name did depended on whether its argument happened to be a node,
something a reader of `sqrt(2)/2 * x` does not think about, and nearly always the caller was
building a system.  `bertini.symbolics.sqrt(2)` failed differently, with a C++ signature error
(#528).  `bertini.operators` gathered the polymorphic functions and the numeric helpers into one
star-import, and the hyperbolics, which have no node, were numeric only.

Floats had been refused as coefficients since the first expression layer (June 2026), with the
question of accepting "provably exact" floats (`2.0`, `1j`) deferred twice (#339, #451).  Any such
rule makes acceptance depend on rounding: `0.1*10` is accepted and `0.1*3` refused, and a value
computed by a library function (`np.cos(np.pi)`) can pass on one machine and fail on another,
because libm and numpy builds differ in the last bit.  Meanwhile the operators did not consult the
rule at all: `2.0 * x` raised Python's bare "unsupported operand type(s)", `x ** Fraction(1, 2)`
silently became a float exponent through `Fraction.__rpow__`, and `x += 1` was a C++ signature
error.

## Decision

- **`sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `exp`, `log` and `sqrt` always build a node**, at
  the top level, in `bertini.symbolics` and in `bertini.operators` (one function under three
  names).  An exact number becomes its exact node first, so `bertini.sqrt(2)` is the exact square
  root of two; a numpy array or list gives an object array of nodes.
- **Numbers are evaluated with numpy** (`np.sin(real_mp('0.5'))`), which keeps every digit of a
  multiprecision number through its registered loops, and is complete where no list of ours
  would be (doubles, complex numbers, the multiprecision types, arrays; `log10`, `power`, ...).
  `bertini.multiprec` keeps no `sin`, `exp` or the like (they are in `multiprec._elementary`,
  for bertini's own use: on a `real_mp` they gave a `complex_mp`); it keeps the component
  helpers (`abs`, `arg`, `real`, `imag`, `conj`, `polar`), whose names build no symbol.  `bertini.operators` is the symbolic
  vocabulary only (the nine functions, `E`, `Pi`, `I`); the numeric helpers that fill numpy's gaps
  (`bertini.real`, `imag`, `abs`, `arg`, `conj`, `round`, `sum`, `norm`, `is_real`) stay at the
  top level and leave `operators`.  The hyperbolics leave bertini; numpy has them.
- **Every float is refused**, Python or numpy, real or complex, including those that hold their
  number exactly (`2.0`, `0.5`, `1j`).  The message is a sentence: what was refused and where,
  why (the float's true binary value when it is not the decimal it prints as), and an exact
  spelling to write instead, one the place that refused it accepts (`2`, `bertini.I`,
  `Fraction(1, 10)`, `bertini.Pi` for `math.pi`; a decimal string, or `bertini.to_symbolic('0.1')`
  for an operator, which takes no strings).  The digits Python prints are used as a hint, never
  as a value.
- **One rule, at one place**: `_coefficients._to_symbolic` turns an exact number into its node and
  refuses everything else; `to_symbolic`, the elementary functions, the operators of a node
  (`symbolics._operand`) and `Node.subs` (whose C++ calls it) all go through it.  `int`/`int_mp`
  become `Integer` at any size, `Fraction`/`rational_mp`/`decimal.Decimal` `Rational`, an exact
  string `Integer` or `Rational` (ADR-0103, read reduced, a zero denominator refused),
  `real_mp`/`complex_mp` `Complex`; a `bool`, a NaN and an infinity are refused.  **An integral
  rational is an `Integer`** (`'4/2'`, `Fraction(4, 2)`, `Decimal('2')` are the node `2`), and an
  integral exponent builds the polynomial `IntegerPower`, from Python and from the classic parser
  (`x^2.0`) alike.
- **A multiprecision number is the binary number it holds**, at its own precision: a `real_mp`,
  a `complex_mp`, and a sympy `Float` (what `to_sympy` makes of a `Complex` node), which
  `from_sympy` takes exactly rather than through its decimal text at the current precision.
- **`bertini.to_symbolic` replaces `bertini.coefficient` and `bertini.coefficients`**: one
  function for a number and for an array, named for what it returns.
- **When a float is all you have, the call says so**: `to_symbolic(v, accept_floats=True)` takes
  each float or complex at its binary value, exactly, as a `Rational` (`0.1` is
  3602879701896397/36028797018963968), the same at every precision.  It is the one way in, and
  every refusal ends by naming it (a setting stored as an exact rational names `Fraction(v)`).
  The damage is isolated to the call that asked for it; a caller may wrap it in a shorter name of
  their own.

## Consequences

- Do not make a math name dispatch on its argument again, and do not give a numeric function a
  name that also builds a symbol.  A numeric helper bertini needs goes where numpy cannot reach
  (as `bertini.real` does), under a name with no symbolic meaning.
- Do not accept any float without `accept_floats=True`, however exactly it holds its number: no
  rule about exactness, no tolerance, no "integral floats are fine", no global switch.  Improve
  the message instead.  A new place that takes a
  number for an expression goes through `_to_symbolic` (or `_float_refusal` for its message).
- The operators are Python wrappers set on `AbstractNode` over the bound C++ operators.  The
  in-place operators keep their own bindings (`s += x` extends a sum, `s + x` nests it, and the two
  give different nodes and digests); do not route them through the binary ones.
- Before Python 3.12, `Fraction(1, 2) ** x` reaches the node as the float `0.5`
  (`Fraction.__pow__` converts itself), and is refused; the exact spelling there is
  `to_symbolic(Fraction(1, 2)) ** x`.  `rational_mp(1, 2) ** x` works on every version.
- Code that used `bertini.sin(number)` for a number uses `np.sin(number)`; `bertini.coefficient(v)`
  and `bertini.coefficients(A)` are `bertini.to_symbolic(v)` and `bertini.to_symbolic(A)`.
