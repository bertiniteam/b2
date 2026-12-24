# This file is part of Bertini 2.
#
# python/test/classes/operators_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/operators_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this file.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team

"""The symbolic math vocabulary (#537, #528, ADR-0105).

bertini.sin and the rest always build a node: an exact number becomes its exact node first, and a
float is refused in a sentence that names an exact spelling.  The arithmetic operators follow the
same rule.  Numbers are evaluated with numpy, never by these names.
"""

import math
import re
from fractions import Fraction

import numpy as np
import pytest

import bertini as pb
import bertini.multiprec as mp
import bertini.operators as ops
from bertini.multiprec import complex_mp, real_mp, int_mp, rational_mp
from bertini._pybertini.function_tree import AbstractNode
from bertini.symbolics import Integer, Rational, IntegerPower

NAMES = ('sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'exp', 'log', 'sqrt')


def _value(node):
    """A constant node's value, as a Python complex."""
    return complex(node.eval())


class TestAlwaysSymbolic:
    """Each elementary function builds a node, whatever exact thing it is given."""

    @pytest.mark.parametrize("name", NAMES)
    @pytest.mark.parametrize("arg", [
        2, np.int64(2), Fraction(1, 3), '0.5', '1/3', int_mp(2), rational_mp(1, 3),
        real_mp('0.5'), complex_mp('0.5', '0.25')],
        ids=lambda a: type(a).__name__)
    def test_an_exact_number_gives_a_node(self, name, arg):
        assert isinstance(getattr(pb, name)(arg), AbstractNode)

    @pytest.mark.parametrize("name", NAMES)
    def test_an_expression_gives_a_node(self, name):
        x = pb.Variable('x')
        assert isinstance(getattr(pb, name)(x), AbstractNode)

    @pytest.mark.parametrize("name", NAMES)
    def test_one_function_under_every_name(self, name):
        assert getattr(pb, name) is getattr(pb.symbolics, name) is getattr(ops, name)

    def test_sqrt_of_two_is_exact(self):
        # the issue's own case (#528): sqrt(2)/2 is exact data, and it multiplies a variable
        x = pb.Variable('x')
        half_root = pb.sqrt(2) / 2
        assert isinstance(half_root * x, AbstractNode)
        assert _value(half_root) == pytest.approx(math.sqrt(2) / 2)

    def test_spellings_of_one_number_give_one_node(self):
        # nodes are interned, so equal exact arguments are the same node
        assert pb.sin('0.5') == pb.sin(Fraction(1, 2)) == pb.sin(rational_mp(1, 2)) == pb.sin('1/2')
        assert pb.sqrt(int_mp(2)) == pb.sqrt(2)

    def test_arrays_and_lists_map_entry_by_entry(self):
        x, y = pb.variables(['x', 'y'])
        out = pb.sin(np.array([x, 2], dtype=object))
        assert out.shape == (2,) and out[0] == pb.sin(x) and out[1] == pb.sin(2)
        out = pb.exp([[x, y], [1, Fraction(1, 2)]])
        assert out.shape == (2, 2) and out[1, 1] == pb.exp(Fraction(1, 2))


class TestFloatsAreRefused:
    """Every float, the exact ones included, in a sentence that says how to write the number."""

    @pytest.mark.parametrize("name", NAMES)
    @pytest.mark.parametrize("arg", [0.1, 2.0, 1j, np.float64(0.5), np.complex128(1j)],
                             ids=repr)
    def test_by_every_function(self, name, arg):
        with pytest.raises(TypeError, match=f"as the argument of {name}"):
            getattr(pb, name)(arg)

    def test_inside_an_array(self):
        with pytest.raises(TypeError, match="refusing the"):
            pb.sqrt(np.array([0.5]))

    @pytest.mark.parametrize("value, spelling", [
        (2.0, "Write 2 instead"),
        (-3.0, "Write -3 instead"),
        (0.5, "Write '0.5' or Fraction(1, 2) instead"),
        (0.1, "Write '0.1' or Fraction(1, 10) to mean 0.1 exactly"),
        (1 / 3, "or Fraction(1, 3) to mean 1/3"),
        (math.pi, "Write bertini.Pi instead"),
        (math.e, "Write bertini.E instead"),
        (1j, "Write bertini.I instead"),
        (-2j, "Write -2*bertini.I instead"),
        (3 - 4j, "Write 3 - 4*bertini.I instead"),
        (0.5 + 0.25j, "Write bertini.symbolics.Rational('1/2', '1/4') instead"),
        (float('nan'), "not a finite number"),
        (float('inf'), "not a finite number"),
    ], ids=repr)
    def test_the_message_names_an_exact_spelling(self, value, spelling):
        with pytest.raises(TypeError, match=re.escape(spelling)):
            pb.to_symbolic(value)

    def test_the_message_says_why(self):
        with pytest.raises(TypeError, match=r"0.1 is really 0.1000000000000000055511151"):
            pb.to_symbolic(0.1)
        with pytest.raises(TypeError, match="even one like this that holds its number exactly"):
            pb.to_symbolic(2.0)

    @pytest.mark.parametrize("value", [0.1, 0.5, 2.0, 1 / 3, 1j, 3 - 4j, 0.5 + 0.25j, math.pi,
                                       1e-20], ids=repr)
    def test_what_the_message_says_to_write_works(self, value):
        # an operator's message names a spelling the operator takes (a string is not one), and
        # to_symbolic's names one that to_symbolic takes
        x = pb.Variable('x')
        for build, call in ((lambda v: x * v, lambda: x * value),
                            (pb.to_symbolic, lambda: pb.to_symbolic(value))):
            with pytest.raises(TypeError) as refusal:
                call()
            spellings = re.findall(r"Write (.*?) (?:instead|to mean)|, or (.*?) to mean",
                                   str(refusal.value))
            spellings = [s for pair in spellings for s in pair if s]
            assert spellings
            for text in spellings:
                for one in text.split(' or '):
                    one = one.replace('bertini.', 'pb.')
                    assert isinstance(build(eval(one)), AbstractNode), one


class TestOperators:
    """The arithmetic operators take every exact number, and refuse every float the same way."""

    @pytest.mark.parametrize("other", [Fraction(1, 3), rational_mp(1, 3), int_mp(3), np.int64(3),
                                       3, real_mp('0.5'), complex_mp(1, 2)],
                             ids=lambda a: type(a).__name__)
    @pytest.mark.parametrize("op", ['+', '-', '*', '/'])
    def test_exact_numbers_on_either_side(self, other, op):
        x = pb.Variable('x')
        for expr in (f"x {op} other", f"other {op} x"):
            assert isinstance(eval(expr), AbstractNode), expr

    def test_a_fraction_is_its_rational(self):
        x = pb.Variable('x')
        assert x * Fraction(1, 3) == x * rational_mp(1, 3)
        assert x ** Fraction(1, 2) == x ** rational_mp(1, 2)     # never silently a float

    def test_an_integral_rational_exponent_is_an_integer_power(self):
        x = pb.Variable('x')
        assert isinstance(x ** Fraction(4, 2), IntegerPower)
        assert x ** Fraction(4, 2) == x ** 2
        assert (x ** rational_mp(2, 1)).is_polynomial()

    def test_an_int_mp_is_its_int(self):
        x = pb.Variable('x')
        assert x * int_mp(3) == x * 3 and int_mp(3) + x == 3 + x

    @pytest.mark.parametrize("value", [2.0, 0.1, 1j, np.float64(0.5)], ids=repr)
    @pytest.mark.parametrize("op", ['+', '-', '*', '/', '**'])
    def test_floats_refused_on_either_side(self, value, op):
        x = pb.Variable('x')
        where = "as an exponent" if op == '**' else "as an operand of"
        with pytest.raises(TypeError, match=f"refusing the .*{where}"):
            eval(f"x {op} value")
        if op != '**':
            with pytest.raises(TypeError, match="refusing the"):
                eval(f"value {op} x")

    def test_in_place_operators(self):
        x, y = pb.variables(['x', 'y'])
        s = x + y
        s += x                       # extends the sum, as before
        assert str(s) == 'x+y+x'
        z = x
        z += 1                       # was a C++ signature error
        z *= Fraction(1, 3)
        z /= int_mp(2)
        assert isinstance(z, AbstractNode)
        with pytest.raises(TypeError, match=r"as an operand of \+="):
            z += 0.5
        with pytest.raises(TypeError):
            z += 'x'                 # a string is not a number, as for +


class TestNumbersGoToNumpy:
    """Numeric evaluation is numpy's job; these names never compute a number."""

    def test_numpy_evaluates_multiprecision(self):
        v = real_mp('0.5')
        assert np.sin(v) == mp.sin(v)
        out = np.cos(np.array([real_mp('0.25'), real_mp('0.5')]))
        assert out.dtype == np.dtype(real_mp) and out[0] == mp.cos(real_mp('0.25'))
        assert np.sinh(v) == mp.sinh(v)

    def test_no_hyperbolics_in_bertini(self):
        for name in ('sinh', 'cosh', 'tanh', 'asinh', 'acosh', 'atanh'):
            assert not hasattr(pb, name) and not hasattr(ops, name), name


class TestStarImportSurface:
    def test_star_import_gives_the_symbolic_vocabulary(self):
        ns = {}
        exec("from bertini.operators import *", ns)
        assert set(n for n in ns if not n.startswith('__')) == set(NAMES) | {'E', 'Pi', 'I'}

    def test_from_bertini_star_never_shadows_builtins(self):
        ns = {}
        exec("from bertini import *", ns)
        assert 'abs' not in ns
        assert 'round' not in ns
        assert 'sum' not in ns
