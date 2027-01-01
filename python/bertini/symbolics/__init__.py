# This file is part of Bertini 2.
#
# python/bertini/symbolics/__init__.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/symbolics/__init__.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/symbolics/__init__.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The symbolic expression system for building polynomial systems -- a FLAT namespace.

Renamed from ``function_tree`` (the underlying C++ module keeps that name).  Everything lives
directly here, with no ``.symbol`` / ``.operator`` / ``.root`` sub-levels:

* symbols -- :class:`Variable`, :class:`Complex`, :class:`Integer`, :class:`Rational`, ``E``, ``Pi``
* operator node types -- :class:`Sum`, :class:`Mult`, :class:`Power`, :class:`Sqrt`, ... (for
  inspecting/walking expression trees)
* roots -- :class:`NamedExpression`
* determinants -- :func:`determinant`, :func:`minors` and :class:`MinorExpander`, for matrices of
  expressions (the first two are also ``bertini.determinant`` and ``bertini.minors``)

plus :func:`variables` and :class:`VariableGroup`, and the elementary functions :func:`sin`,
:func:`cos`, :func:`tan`, :func:`asin`, :func:`acos`, :func:`atan`, :func:`exp`, :func:`log` and
:func:`sqrt`, which always build nodes (an exact number becomes its node first; a float is
refused).  The same functions are ``bertini.sin`` and so on.
"""

from bertini._pybertini import function_tree as _pybft
from bertini._pybertini.container import VariableGroup

# Flatten: pull the top-level utilities and every node type from symbol/operator/root up to here.
from bertini._pybertini.function_tree import *          # noqa: F401,F403  (sin, cos, canonicalize, ...)
from bertini._pybertini.function_tree.symbol import *   # noqa: F401,F403  (Variable, Complex, E, Pi, ...)
from bertini._pybertini.function_tree.operator import * # noqa: F401,F403  (Sum, Mult, Power, ...)
from bertini._pybertini.function_tree.root import *     # noqa: F401,F403  (NamedExpression, ...)
# determinants and minors of matrices of expressions (ADR-0131): the documented Python functions
# over the native ones the star import brought in
from bertini._calculus import determinant, minors        # noqa: F401

# The top-level `import *` dragged the C++ sub-submodule objects in as names (symbol/operator/root);
# drop them so this namespace stays flat.  `AbstractNode` stays public -- it is the base every node
# inherits, so isinstance-based tree walking can spell it from the flat namespace.  The finer-grained
# abstract bases exist in C++ only and are not part of the public surface, so they are dropped.
_HIDDEN = {'symbol', 'operator', 'root',
           'AbstractSymbol', 'AbstractNamedSymbol', 'AbstractNumber', 'AbstractOp',
           # constants factories superseded by the bertini.E / bertini.Pi / bertini.I constants
           'make_e', 'make_i', 'make_pi',
           # Differential is an internal differentiation artifact, not a user-facing symbol
           'Differential'}
for _n in _HIDDEN:
    globals().pop(_n, None)
del _n

import numpy as _np
from fractions import Fraction as _Fraction

from bertini._pybertini.function_tree.operator import Sqrt as _Sqrt
from bertini import _coefficients
from bertini import multiprec as _mp


# --- the elementary functions: always symbolic (#537) ------------------------------------------
# Each builds a node.  An exact number becomes its exact node first (#528), so sqrt(2) is the
# exact square root of two, and a float is refused with the coefficient rule's message.  To
# evaluate a number, use numpy: np.sqrt(real_mp(2)), np.sin(mp_array).  ADR-0105.

def _elementary(name, build, meaning):
    where = f"as the argument of {name}"

    def f(x):
        if isinstance(x, AbstractNode):
            return build(x)
        if isinstance(x, _np.ndarray) and x.ndim == 0:
            return f(x[()])
        if isinstance(x, (_np.ndarray, list, tuple)):
            a = _np.asarray(x, dtype=object)
            out = _np.empty(a.shape, dtype=object)
            for i, v in _np.ndenumerate(a):
                out[i] = f(v)
            return out
        return build(_coefficients._to_symbolic(x, where))

    f.__name__ = f.__qualname__ = name
    f.__module__ = __name__
    f.__doc__ = f"""The symbolic {meaning} of ``x``: always a node, never a number.

    ``x`` is an expression, or an exact number, which becomes its exact node first: an ``int``,
    a ``fractions.Fraction``, an exact string such as ``'0.5'`` or ``'1/3'``, or a bertini
    multiprecision number (``int_mp``, ``rational_mp``, ``real_mp``, ``complex_mp``).  A numpy
    array or a list gives an object array of nodes, one per entry.  A Python or numpy float is
    refused, as everywhere an expression is built.

    To evaluate it at a number instead, use numpy, which keeps the multiprecision types:
    ``np.{_NUMPY_NAMES.get(name, name)}(bertini.real_mp('0.5'))``.
    """
    return f


_NUMPY_NAMES = {'asin': 'arcsin', 'acos': 'arccos', 'atan': 'arctan'}


def _install_numpy_methods():
    """numpy applies np.sin to an object array by calling each entry's ``sin()`` method, so a node
    has one, for each of these functions, under numpy's name: ``np.sin(array_of_nodes)`` is an
    array of nodes, as ``bertini.sin(array_of_nodes)`` is."""
    for name in ('sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'exp', 'log', 'sqrt'):
        fn = globals()[name]
        setattr(AbstractNode, _NUMPY_NAMES.get(name, name), lambda self, _fn=fn: _fn(self))

sin = _elementary('sin', _pybft.sin, 'sine')
cos = _elementary('cos', _pybft.cos, 'cosine')
tan = _elementary('tan', _pybft.tan, 'tangent')
asin = _elementary('asin', _pybft.asin, 'arcsine')
acos = _elementary('acos', _pybft.acos, 'arccosine')
atan = _elementary('atan', _pybft.atan, 'arctangent')
exp = _elementary('exp', _pybft.exp, 'exponential, base e,')
log = _elementary('log', _pybft.log, 'natural logarithm')
sqrt = _elementary('sqrt', _Sqrt, 'square root')


_install_numpy_methods()


# --- the arithmetic operators: exact operands, floats refused in a sentence ---------------------
# The bindings take a node, an int, a rational_mp and a real_mp or complex_mp.  Here the other exact
# numbers join them (an int_mp is its int, a Fraction its Rational, and x / rational_mp works), and
# a float is refused with the coefficient rule's message instead of Python's bare "unsupported
# operand type(s)".  Everything else reaches the binding as before.

# the bindings take an int as a C `int`; a larger one is passed as its Integer node (#638)
_C_INT = range(-2**31, 2**31)


def _operand(other, symbol):
    """The operand the binding gets for ``other``, by the one rule (``_coefficients._to_symbolic``):
    an int it takes as a C int stays an int, a larger one is its Integer node, a rational is its
    Rational node (an integral exponent an int, so x**Fraction(4, 2) is the IntegerPower x**2), a
    bool and a float are refused, and anything else is left for the binding to accept or not."""
    where = "as an exponent" if symbol == '**' else f"as an operand of {symbol}"
    if _coefficients._is_float(other):
        raise _coefficients._float_refusal(other, where, text_ok=False)
    if isinstance(other, bool):
        return _coefficients._to_symbolic(other, where)          # refuses it, as to_symbolic does
    if isinstance(other, (int, _np.integer, _mp.int_mp)):
        other = int(other)
        return other if other in _C_INT else _coefficients._to_symbolic(other, where)
    if isinstance(other, (_Fraction, _mp.rational_mp)):
        exact = _Fraction(str(other))
        if symbol == '**' and exact.denominator == 1:
            return _operand(int(exact), symbol)     # an integral exponent is the int: x**Fraction(4, 2) is x**2
        return _coefficients._to_symbolic(exact, where)
    if isinstance(other, (_mp.real_mp, _mp.complex_mp)):
        _coefficients._to_symbolic(other, where)       # refuses a NaN or an infinity, as to_symbolic does
    return other


def _symbolic_operands(name, symbol):
    bound = AbstractNode.__dict__[name]
    # the bindings have no reflected node-with-node operator (node + node is the forward one), so
    # a reflected operand that becomes a node is put on the left of the forward operator
    forward = AbstractNode.__dict__[name.replace('__r', '__', 1)] if name.startswith('__r') else None

    def op(self, other):
        if isinstance(other, AbstractNode) or (type(other) is int and other in _C_INT):
            return bound(self, other)
        other = _operand(other, symbol)
        if forward is not None and isinstance(other, AbstractNode):
            return forward(other, self)
        return bound(self, other)

    op.__name__ = op.__qualname__ = name
    op.__doc__ = bound.__doc__
    return op


def _symbolic_in_place(name, symbol):
    # The in-place bindings take only a node (so `x += 1` was a C++ signature error), and they
    # build a different node from the binary operator's (s += x extends the sum s; s + x nests
    # it), so they are kept, and an exact number becomes its node first.
    bound = AbstractNode.__dict__[name]
    where = f"as an operand of {symbol}="

    def op(self, other):
        if isinstance(other, AbstractNode):
            return bound(self, other)
        if isinstance(other, (str, _np.ndarray, list, tuple)):
            # not a number: as for the binary operators, so `s += array` falls back to `s + array`,
            # entry by entry, and `s += 'x'` is Python's own TypeError
            return NotImplemented
        if _coefficients._is_float(other):
            raise _coefficients._float_refusal(other, where, text_ok=False)
        return bound(self, _coefficients._to_symbolic(other, where))

    op.__name__ = op.__qualname__ = name
    op.__doc__ = bound.__doc__
    return op


for _name, _symbol in [('__add__', '+'), ('__radd__', '+'), ('__sub__', '-'), ('__rsub__', '-'),
                       ('__mul__', '*'), ('__rmul__', '*'),
                       ('__truediv__', '/'), ('__rtruediv__', '/'), ('__pow__', '**')]:
    setattr(AbstractNode, _name, _symbolic_operands(_name, _symbol))
for _name, _symbol in [('__iadd__', '+'), ('__isub__', '-'), ('__imul__', '*'),
                       ('__itruediv__', '/')]:
    setattr(AbstractNode, _name, _symbolic_in_place(_name, _symbol))
del _name, _symbol


def _rpow(self, other):
    """``other ** self``: a number raised to an expression, as the classic parser reads ``2^x``.
    The base is an exact number made into its node (a float is refused); there was no reflected
    power, so ``2**x`` was a TypeError (#639).  Before Python 3.12, ``Fraction(1, 2) ** x`` arrives
    here as the float 0.5 (``Fraction.__pow__`` converts itself first) and is refused; write
    ``to_symbolic(Fraction(1, 2)) ** x``, or use a ``rational_mp``."""
    if isinstance(other, str):
        return NotImplemented
    if _coefficients._is_float(other):
        raise _coefficients._float_refusal(other, "as the base of **", text_ok=False)
    return _coefficients._to_symbolic(other, "as the base of **") ** self


AbstractNode.__rpow__ = _rpow


def random_real():
    """A random real number as a constant node (a real :class:`Complex` leaf, imaginary part 0).

    The always-symbolic shortcut for ``bertini.random_real(symbolic=True)`` -- a random real
    *coefficient* to drop straight into an expression, at the current default precision (set
    ``bertini.default_precision`` first for more digits).  For a precision-independent *exact*
    random constant use :meth:`Rational.rand_real` instead.
    """
    from bertini.random import random_real as _rr
    return _rr(symbolic=True)


def random_complex():
    """A random complex number as a constant node (a :class:`Complex` leaf).

    The always-symbolic shortcut for ``bertini.random_complex(symbolic=True)`` -- a random complex
    *coefficient* to drop straight into an expression, at the current default precision (set
    ``bertini.default_precision`` first for more digits).  For a precision-independent *exact*
    random constant use :meth:`Rational.rand` instead.
    """
    from bertini.random import random_complex as _rc
    return _rc(symbolic=True)


VariableGroup.__str__ = lambda vg: '[{}]'.format(','.join([str(v) for v in vg]))


def _variablegroup_matmul(self, coefficients):
    """``vg @ coeffs`` -- the single linear-combination node sum_i vg[i]*coeffs[i].

    ``coeffs`` is a length-``len(vg)`` 1-D iterable/array of exact values (see
    :func:`bertini.to_symbolic`; Python floats are refused) or function-tree nodes.  Handy for a
    projection / linear functional: ``pi = vg @ bertini.random_vector(len(vg), real=True)``.
    """
    import numpy as _np
    from bertini._coefficients import _to_symbolic
    from bertini._pybertini.function_tree import AbstractNode as _AbstractNode

    c = _np.asarray(coefficients, dtype=object).ravel()
    if c.size != len(self):
        raise ValueError(
            "vg @ coeffs: expected {} coefficients (one per variable) but got {}"
            .format(len(self), c.size))
    terms = [var * (coef if isinstance(coef, _AbstractNode) else _to_symbolic(coef, "in VariableGroup @"))
             for var, coef in zip(self, c)]
    result = terms[0]
    for t in terms[1:]:
        result = result + t
    return result


VariableGroup.__matmul__ = _variablegroup_matmul


def variables(base, indices=None, fmt='{base}{index}'):
    """Make a list of Variables.

    Two forms:

    ::

        # explicit names -- pass a list/tuple of names as the sole argument:
        x, y, z = bertini.variables(['x', 'y', 'z'])

        # integer-indexed -- a name prefix + a count (or an iterable of indices):
        v = bertini.variables('v', 3)          # -> [v0, v1, v2]

    Parameters
    ----------
    base : str or iterable of str
        A name prefix (with ``indices``), OR -- when ``indices`` is omitted -- an iterable of the
        explicit variable names.
    indices : int or iterable of int, optional
        An int ``n`` (shorthand for ``range(n)``) or any iterable of ints.  Omit to use the
        explicit-names form.
    fmt : str
        ``str.format`` template using ``{base}`` and ``{index}``; default ``'{base}{index}'``
        gives ``x0, x1, x2, ...``.

    Returns a ``list[Variable]``.  Wrap in a VariableGroup if desired::

        pb.VariableGroup(pb.variables('x', 5))
    """
    from bertini._pybertini.function_tree.symbol import Variable
    # explicit-names form: variables(['x', 'y', 'z'])
    if indices is None:
        if isinstance(base, str):
            raise TypeError(
                "variables('x') needs a count or indices, e.g. variables('x', 3); to name variables "
                "explicitly pass a list of names, e.g. variables(['x', 'y', 'z'])")
        return [Variable(name) for name in base]
    if isinstance(indices, int):
        indices = range(indices)
    return [Variable(fmt.format(base=base, index=i)) for i in indices]


__all__ = list(dict.fromkeys(
    [n for n in dir(_pybft) if n not in _HIDDEN]
    + [n for n in dir(_pybft.symbol) if n not in _HIDDEN]
    + [n for n in dir(_pybft.operator) if n not in _HIDDEN]
    + [n for n in dir(_pybft.root) if n not in _HIDDEN]
    + ['VariableGroup', 'variables', 'random_real', 'random_complex',
       'sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'exp', 'log', 'sqrt']))
