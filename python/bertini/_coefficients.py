# This file is part of Bertini 2.
#
# python/bertini/_coefficients.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/_coefficients.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/_coefficients.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Exact numbers into expressions: :func:`to_symbolic`, and the one rule behind it.

The single home for turning exact values into function-tree *nodes* (:func:`to_symbolic`, and
through it the elementary functions and the arithmetic operators of a node) and into
multiprecision coefficient *matrices* (the private ``_exact_to_mpfr`` / ``_coerce_mpfr_matrix``
used by the ``System`` block methods).

**Every float is refused** (ADR-0105).  Python ints (including numpy integers) and bertini nodes
work directly inside numpy arithmetic, so an *integer* matrix needs nothing special.  For any other
number use :func:`to_symbolic`, which accepts ``fractions.Fraction``, exact strings (``'2.5'``
decimal or ``'3/4'`` rational), and bertini multiprecision values.  A Python or numpy ``float``
or ``complex`` is refused, even one that holds its number exactly, in a sentence that names an
exact spelling of the number it most likely stands for.
"""

import math
import re
from decimal import Decimal
from fractions import Fraction

import numpy as np

# the node classes come from the extension module, not from bertini.symbolics: symbolics builds its
# elementary functions and its operators on this module, so it imports this one, not the reverse
from bertini._pybertini.function_tree.symbol import Integer, Rational, Complex
from bertini import multiprec as _mp
from bertini._pybertini.function_tree import AbstractNode as _AbstractNode

# ASCII digits only: \d also matches other scripts' digits, which the readers below do not take
_INTEGER = re.compile(r'[+-]?[0-9]+')
_FRACTION = re.compile(r'([+-]?[0-9]+)/([+-]?[0-9]+)')


def _read_fraction(text):
    """The exact rational ``'p/q'`` names, reduced: ``'4/2'`` is 2, as ``Fraction(4, 2)`` is.  Raises
    ``ZeroDivisionError`` for a zero denominator and ``ValueError`` for text that is not one."""
    m = _FRACTION.fullmatch(text.strip())
    if not m:
        raise ValueError(f"cannot read {text!r} as an exact number; write a fraction of integers "
                         "('37/100'), a decimal ('0.37'), or an integer")
    return Fraction(int(m.group(1)), int(m.group(2)))      # ZeroDivisionError for '1/0'


def _read_decimal(text):
    """The exact ``Rational`` node a decimal numeral names (``'0.37'`` is 37/100), read by the
    classic parser's own reader, so both agree, the limit on the exponent included.  Raises
    ``bertini.ParseError`` (a ``ValueError``) for text that is not one."""
    return Rational.from_decimal(text.strip())


_FLOAT_TYPES = (float, complex, np.floating, np.complexfloating)


def _is_float(value):
    """Is ``value`` a binary floating-point number -- a Python or numpy float or complex?"""
    return isinstance(value, _FLOAT_TYPES)


def _narrow(x):
    """Is ``x`` a numpy float narrower than a double (float32, float16)?"""
    return isinstance(x, np.floating) and np.finfo(x.dtype).bits < 64


def _shown(x):
    """``x`` as Python prints it: ``0.1``, not numpy's ``np.float64(0.1)``; a float32 as numpy
    prints it, ``0.1``, not as the double it widens to."""
    if _narrow(x):
        return str(x)
    return repr(complex(x) if isinstance(x, (complex, np.complexfloating)) else float(x))


def _decimal_text(x):
    """The shortest decimal that reads back as ``x`` in its own type -- what Python (or numpy, for
    a float32) prints for it."""
    return str(x) if _narrow(x) else repr(float(x))


def _holds_its_decimal(x):
    """Does the float ``x`` hold exactly the decimal it prints as (0.5 does, 0.1 does not)?"""
    return Fraction(_decimal_text(x)) == Fraction(float(x))


def _real_spellings(x, text_ok=True):
    """Exact spellings of a finite real double ``x``, as ``(spelling, what it means)`` pairs.
    Without ``text_ok`` (an operand of an operator, where a string is not a number), the decimal
    string is spelled through :func:`to_symbolic`."""
    text = _decimal_text(x)
    x = float(x)
    if x == math.pi:
        return [('bertini.Pi', 'pi')]
    if x == math.e:
        return [('bertini.E', 'e')]
    if x.is_integer() and _holds_its_decimal(x):
        return [(str(int(x)), None)]          # 2.0 is 2; but 1e23 is not 10**23, so not here
    exact = Fraction(text)
    out = [(f"'{text}'" if text_ok else f"bertini.to_symbolic('{text}')", None)]
    if 1 < exact.denominator <= 1000 and len(str(exact.numerator)) <= 20:
        out.append((f"Fraction({exact.numerator}, {exact.denominator})", None))
    # a short fraction that rounds to this double, as 1/3 rounds to 0.3333333333333333
    nearby = Fraction(x).limit_denominator(1000)
    if nearby != exact and nearby.denominator > 1 and float(nearby) == x:
        out.append((f"Fraction({nearby.numerator}, {nearby.denominator})", str(nearby)))
    return out


def _complex_spelling(z):
    """An exact spelling of the finite complex double ``z``: of the decimals its parts print as."""
    re_, im = float(z.real), float(z.imag)
    if re_.is_integer() and im.is_integer() and _holds_its_decimal(re_) and _holds_its_decimal(im):
        re_, im = int(re_), int(im)
        if im == 0:
            return str(re_)
        i_term = {1: 'bertini.I', -1: '-bertini.I'}.get(im, f'{im}*bertini.I')
        if re_ == 0:
            return i_term
        sign, i_term = ('-', i_term[1:]) if i_term.startswith('-') else ('+', i_term)
        return f'{re_} {sign} {i_term}'
    parts = [str(Fraction(_decimal_text(p))) for p in (re_, im)]
    return f"bertini.symbolics.Rational('{parts[0]}', '{parts[1]}')"


_FLOAT_ESCAPE = ("If a float is all you have, bertini.to_symbolic(v, accept_floats=True) uses its "
                 "binary value exactly.")


def _float_refusal(value, where, text_ok=True, escape=_FLOAT_ESCAPE):
    """The ``TypeError`` for a float met ``where`` an exact value is wanted, in a sentence that
    says why, and names an exact spelling of the number the float most likely stands for.
    ``text_ok`` says whether an exact string would be accepted there (it is not by an operator);
    ``escape`` is the sentence that says what to do when a float is all the caller has.

    bertini refuses every float, with no exception for those that hold their number exactly
    (``2.0``, ``0.5``, ``1j``): one rule with no exceptions is the same on every machine and
    for every computed value, which a rule about exactness is not (see ADR-0105).
    """
    is_complex = isinstance(value, (complex, np.complexfloating))
    kind = type(value).__name__
    kind = f'numpy {kind}' if isinstance(value, np.generic) else f'Python {kind}'
    head = f"refusing the {kind} {_shown(value)} {where}"

    parts = [complex(value).real, complex(value).imag] if is_complex else [float(value)]
    if not all(math.isfinite(p) for p in parts):
        return TypeError(f"{head}: it is not a finite number.")

    if is_complex:
        exact = all(_holds_its_decimal(p) for p in parts)
        spelling = _complex_spelling(complex(value))
        fix = (f"Write {spelling} instead." if exact else
               f"Write {spelling} to mean {_shown(value)} exactly.")
    else:
        x = float(value)
        exact = _holds_its_decimal(value)
        spellings = _real_spellings(value, text_ok)
        plain = [s for s, meaning in spellings if meaning is None]
        meant = [(s, m) for s, m in spellings if m is not None]
        if exact or x in (math.pi, math.e):
            fix = f"Write {' or '.join(plain or [s for s, _ in meant])} instead."
        else:
            fix = f"Write {' or '.join(plain)} to mean {_decimal_text(value)} exactly"
            fix += ''.join(f", or {s} to mean {m}" for s, m in meant) + "."

    if exact:
        why = ("bertini refuses every float, even one like this that holds its number exactly, "
               "so that one rule covers them all")
    elif not is_complex and float(value) in (math.pi, math.e):
        why = (f"a float holds only 53 binary digits of {'pi' if float(value) == math.pi else 'e'}, "
               "and would cap the precision of everything computed from it")
    else:
        inexact = value if not is_complex else next(p for p in parts if not _holds_its_decimal(p))
        digits = f"{Decimal(float(inexact)):.25g}"
        why = (f"a float is a binary number, and {_decimal_text(inexact)} is really "
               f"{digits}..., so bertini cannot know which number you meant")
    return TypeError(f"{head}: {why}.  {fix}  {escape}")


def _to_symbolic(value, where):
    """The exact function-tree node for ``value``, or a ``TypeError`` that says ``where`` it was
    refused.  The rule behind :func:`to_symbolic`, the elementary functions and the operators."""
    if isinstance(value, _AbstractNode):
        return value
    if isinstance(value, bool):
        # bool is a subclass of int; refuse it explicitly rather than coercing True -> 1.
        raise TypeError(f"refusing the bool {value!r} {where}: a bool is not a number")
    if isinstance(value, (int, np.integer, _mp.int_mp)):
        return Integer(int(value))
    if isinstance(value, (Fraction, _mp.rational_mp)):
        exact = Fraction(str(value))
        # an integral rational is the integer, as '4/2' and Decimal('2') are: one node for 2
        return Integer(exact.numerator) if exact.denominator == 1 else Rational(str(exact))
    if isinstance(value, str):
        if '/' in value:
            exact = _read_fraction(value)
            return Integer(exact.numerator) if exact.denominator == 1 else Rational(str(exact))
        if _INTEGER.fullmatch(value.strip()):
            # from the digits, as the classic parser reads them: int() would refuse more than
            # 4300 of them (sys.set_int_max_str_digits).  Decimal, so leading zeros go: the
            # string constructor reads '08' as octal (ADR-0103).
            text = value.strip()
            digits = text.lstrip('+-').lstrip('0') or '0'
            return Integer(('-' if text.startswith('-') and digits != '0' else '') + digits)
        try:
            node = _read_decimal(value)         # '0.37' -> 37/100, exactly
        except ValueError as e:
            raise ValueError(f"cannot read {value!r} as an exact number ({e}); write a decimal "
                             "('0.37'), a fraction ('37/100'), or a complex_mp for a complex "
                             "value") from None
        # an integral decimal is the integer, as '7/1' and 7 are: '7.0' is the node 7.  Asked of
        # decimal.Decimal, which needs no digit string (1e-10000's has more than Python writes).
        try:
            d = Decimal(value.strip())
        except ArithmeticError:
            return node
        return Integer(int(d)) if d == d.to_integral_value() else node
    if isinstance(value, Decimal):
        # a decimal.Decimal is the decimal it says, exactly, as a decimal string is
        if not value.is_finite():
            raise TypeError(f"refusing the Decimal {value} {where}: it is not a finite number")
        exact = Fraction(value)
        return Integer(exact.numerator) if exact.denominator == 1 else Rational(str(exact))
    if isinstance(value, (_mp.real_mp, _mp.complex_mp)):
        parts = (value.real, value.imag) if isinstance(value, _mp.complex_mp) else (value,)
        if not all(np.isfinite(p) for p in parts):
            raise TypeError(f"refusing the {type(value).__name__} {value} {where}: it is not a "
                            "finite number")
        return Complex(value)
    if _is_float(value):
        raise _float_refusal(value, where)
    if isinstance(value, (list, tuple, np.ndarray)):
        raise TypeError(f"cannot use a {type(value).__name__} {where}: it is not a number (an "
                        "array of numbers given to to_symbolic must be rectangular)")
    raise TypeError(f"cannot use {type(value).__name__} {where}: it is not a number")


def _binary_value(value):
    """The exact node for the binary value of a float or complex: what ``accept_floats`` gives."""
    parts = [complex(value).real, complex(value).imag] if isinstance(
        value, (complex, np.complexfloating)) else [float(value)]
    if not all(math.isfinite(p) for p in parts):
        raise TypeError(f"refusing the float {_shown(value)} by to_symbolic: it is not a finite "
                        "number, so it has no exact value")
    exact = [str(Fraction(p)) for p in parts]         # the double's value, digit for digit
    return Rational(*exact)


def to_symbolic(value, accept_floats=False):
    """The exact symbolic form of a number, or of an array of numbers: a node, or an object array
    of nodes.

    Given an expression, returns it unchanged.  Given a number, returns its exact node:

    * an ``int`` (numpy integers included) or ``int_mp`` -> ``Integer``;
    * a ``fractions.Fraction`` or ``rational_mp`` -> ``Rational``;
    * an exact string -> ``Integer`` or ``Rational``: ``'7'``, ``'3/4'``, or a decimal, which is the
      number it says (``'0.37'`` is 37/100 and ``'2.5e-3'`` is 1/400, exact at every precision, as
      Bertini 1 and the classic parser read it; b2#490);
    * a ``real_mp`` or ``complex_mp`` -> ``Complex``, the binary number it holds, at its own
      precision (printed, it shows every digit stored: ``complex_mp('0.3')`` prints as
      ``0.2999...``).

    Given a numpy array or a (nested) list, returns an object array of the same shape, one node
    per entry -- the way to bring a non-integer matrix into the function tree::

        >>> from fractions import Fraction
        >>> import numpy as np
        >>> import bertini
        >>> _ = bertini.to_symbolic('2.5')                         # exact decimal string
        >>> _ = bertini.to_symbolic(Fraction(3, 4))                # a fractions.Fraction
        >>> _ = bertini.to_symbolic(bertini.complex_mp('0.1'))     # a multiprecision value
        >>> A = bertini.to_symbolic([['5/2', 1], [0, 3]])          # a matrix of nodes
        >>> A.shape
        (2, 2)

    Integer arrays do not need it: numpy ``int * Variable`` already builds ``Integer`` nodes.
    An exact *complex* number is a ``symbolics.Rational`` with real and imaginary parts,
    ``bertini.symbolics.Rational('3/5', '4/5')``, or ``3 + 4*bertini.I``.

    A Python or numpy ``float`` or ``complex`` is refused with ``TypeError``, even ``2.0``, and
    the message names an exact spelling (ADR-0105).

    Parameters
    ----------
    value : number, expression, or array_like
        What to make symbolic.
    accept_floats : bool, optional
        For when a float is all you have -- measured data, or numbers another package computed.
        ``True`` takes each float or complex at its binary value, exactly: ``0.1`` becomes the
        ``Rational`` 3602879701896397/36028797018963968, the number the double holds, at every
        precision.  Exact numbers are unaffected.  Off by default, so that a float reaches an
        expression only where the code says so::

            >>> M = bertini.to_symbolic(np.array([[0.5, 0.1]]), accept_floats=True)
            >>> M[0, 0], M[0, 1]
            (Rational('1/2'), Rational('3602879701896397/36028797018963968'))
    """
    def one(v):
        if accept_floats and _is_float(v):
            return _binary_value(v)
        return _to_symbolic(v, "by to_symbolic")

    if isinstance(value, (np.ndarray, list, tuple)):
        arr = np.asarray(value, dtype=object)
        out = np.empty(arr.shape, dtype=object)
        for i, v in np.ndenumerate(arr):
            out[i] = one(v)
        return out
    return one(value)


def _exact_to_rational(value):
    """Convert a single exact value to a multiprec.rational_mp (refusing Python floats).

    The exact-rational sibling of :func:`_exact_to_mpfr`, for the settings that are stored as
    exact rationals rather than as floating-point: a sample ladder's ratio, a homotopy's times.
    Accepts a ``rational_mp``, an ``int``, a ``fractions.Fraction`` and an exact string.

    Both string spellings work and both are exact -- ``'1/2'`` and ``'0.5'`` give the same
    rational -- which is worth doing here because ``rational_mp`` itself reads only the fraction
    spelling and rejects ``'0.5'`` outright.  A decimal is read by the classic parser's reader, so it
    becomes the rational it literally denotes, never a rounded binary float (b2#364, b2#490).
    """
    rational_mp = _mp.rational_mp
    if isinstance(value, rational_mp):
        return value
    if isinstance(value, bool):
        raise TypeError("a bool is not a valid exact value")
    if isinstance(value, (int, np.integer, _mp.int_mp)):
        return rational_mp(str(int(value)))
    if isinstance(value, (Fraction, str)):
        try:
            if isinstance(value, str) and '/' not in value:
                return _read_decimal(value).value_real()
            frac = Fraction(value)
        except (ValueError, ZeroDivisionError) as e:
            raise TypeError(
                f"cannot read {value!r} as an exact rational; write it as a fraction "
                "('1/2'), a decimal ('0.5'), or an int"
            ) from e
        return rational_mp(f"{frac.numerator}/{frac.denominator}")
    if _is_float(value):
        raise _float_refusal(value, "where an exact rational is wanted",
                             escape="If a float is all you have, fractions.Fraction(v) is its "
                                    "binary value exactly.")
    raise TypeError(f"cannot use {type(value).__name__} as an exact rational")


def _exact_to_mpfr(value):
    """Convert a single exact value to a multiprec.complex_mp (refusing Python floats).

    Mirrors :func:`to_symbolic`'s exact-only rule, but produces a multiprecision *value*
    (for a coefficient matrix) rather than a function-tree node.  Accepts the same exact
    spellings as :func:`to_symbolic`, including a bertini constant *node* -- e.g. a
    ``symbolics.Complex`` -- so a value good enough for :func:`to_symbolic` is good enough
    here too (issue #326).
    """
    # A function-tree constant node (as to_symbolic() / Complex() / Integer() / Rational()
    # produce): accept it, the symmetric partner to the complex_mp case below.  A Complex node
    # carries a full-precision complex_mp directly; any other constant node is evaluated (it
    # holds no variables).  This closes the gap where a complex_mp was accepted but the Complex
    # *node* wrapping the same value was not (issue #326).
    if isinstance(value, _AbstractNode):
        if isinstance(value, Complex):
            return _mp.complex_mp(value.value())
        try:
            return _mp.complex_mp(value.eval())
        except Exception as e:
            raise TypeError(
                "cannot use a non-constant node as a coefficient (it still contains "
                f"variables): {value!r}"
            ) from e
    if isinstance(value, (_mp.real_mp, _mp.complex_mp)):
        return _mp.complex_mp(value)
    if isinstance(value, bool):
        raise TypeError("a bool is not a valid coefficient")
    if isinstance(value, (int, np.integer, _mp.int_mp)):
        return _mp.complex_mp(str(int(value)))
    if isinstance(value, (Fraction, _mp.rational_mp)):
        value = Fraction(str(value))
        return _mp.complex_mp(str(value.numerator)) / _mp.complex_mp(str(value.denominator))
    if isinstance(value, str):
        if '/' in value:
            exact = _read_fraction(value)
            return _mp.complex_mp(str(exact.numerator)) / _mp.complex_mp(str(exact.denominator))
        return _mp.complex_mp(value)
    if _is_float(value):
        raise _float_refusal(value, "as a coefficient")
    raise TypeError(f"cannot use {type(value).__name__} as a coefficient")


def _coerce_mpfr_matrix(coefficients, context):
    """Coerce a (possibly nested list / numpy) array of exact values to an mpfr_complex matrix.

    Returns ``(numpy_object_matrix, num_rows, num_cols)``.  Refuses Python floats.
    """
    rows = [list(r) for r in coefficients]
    if not rows:
        raise ValueError(f"{context} must have at least one row")
    ncol = len(rows[0])
    M = np.empty((len(rows), ncol), dtype=_mp.complex_mp)
    for i, row in enumerate(rows):
        if len(row) != ncol:
            raise ValueError(f"{context} is ragged (rows of differing length)")
        for j, entry in enumerate(row):
            M[i, j] = _exact_to_mpfr(entry)
    return M, len(rows), ncol


def _coerce_mpfr_vector(values, context):
    """Coerce a 1-D sequence of exact values to an mpfr_complex vector.

    Returns ``(numpy_object_vector, length)``.  Refuses Python floats (same exact-value
    contract as :func:`_coerce_mpfr_matrix`).
    """
    entries = list(values)
    if not entries:
        raise ValueError(f"{context} must have at least one entry")
    v = np.empty(len(entries), dtype=_mp.complex_mp)
    for i, entry in enumerate(entries):
        v[i] = _exact_to_mpfr(entry)
    return v, len(entries)
