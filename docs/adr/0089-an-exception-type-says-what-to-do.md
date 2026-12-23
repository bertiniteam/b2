# ADR-0089: An exception's type says what to do about it

**Status:** Accepted
**Date:** 2026-12-23

## Context

Of the core's 223 `throw`s, 191 were plain `std::runtime_error`, so the message was the only way to
tell a wrong argument from a bug in b2 (#591).  `bertini.solve` searched a message for the words
"under-determined" to decide what to tell the user.

## Decision

b2 throws types of its own (`common/error.hpp`), one for each thing the person who sees the error can
do about it:

| type | what to do | in Python, also a |
|---|---|---|
| `InvalidArgument` | pass a different argument | `ValueError` |
| `InvalidOperation` | do something else to the object first, or use another | |
| `UnsuitableSystem` | use a different system or method | `ValueError` |
| `ParseError` | fix the text or file | `ValueError` |
| `NotSupported` | wait: b2 cannot do it yet | `NotImplementedError` |
| `InternalError` | report a bug | |
| `NumericalError` | nothing: the numbers failed | `ArithmeticError` |

- **All derive from `bertini::Error`, which is a `std::runtime_error`.**  Most of these throws were
  that already, so most code that catches it still works.  They do not derive from
  `std::invalid_argument` as well: with two `std::exception` bases, `catch (std::exception const&)`
  is ambiguous and catches nothing.
- **Python classes have two bases,** `bertini.Error` (a `RuntimeError`) and the builtin that Python
  code would expect.
- **An index outside its range stays a `std::out_of_range`,** an `IndexError` in Python.
- **`InvalidArgument` or `InvalidOperation`?**  If the thing at fault was passed in, it is the
  argument.  If it is the object the call was made on, it is the operation.  The operation is called
  invalid, not the state: nothing is wrong with the object.
- **`UnsuitableSystem` wins over both** when the reason is mathematical (not square, not polynomial,
  under-determined, rank-deficient), because no other argument and no earlier call would help.
- **`Error` itself** is for the few that fit nothing, such as an error relayed from another MPI rank.

## Consequences

- Do not throw `std::runtime_error`, `std::invalid_argument` or `std::logic_error` in the core or the
  bindings.  Choose by what the reader can do, not by where in the code it happened.
- Do not use an `assert` to check what a caller passed.  A release build leaves it out: a block of
  linear forms of the wrong width gave wrong values that way (#593).
- Do not decide anything by an error's message.  If a caller needs to know more than the type says,
  ask the object, as `bertini.solve` does.
- `NumericalError` fails one path of a solve (ADR-0088); no other type here may be added to
  `IsNumericalError`.
- C++ code that caught `std::invalid_argument` or `std::logic_error` from b2 has to catch the new type.
