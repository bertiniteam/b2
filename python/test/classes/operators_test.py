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
import sys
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

    def test_a_large_float_is_spelled_as_its_decimal_not_its_binary_value(self):
        # 1e23 the double is 99999999999999991611392, which is not what anyone typed
        with pytest.raises(TypeError) as refusal:
            pb.to_symbolic(1e23)
        assert "'1e+23'" in str(refusal.value)
        assert "Write 99999999999999991611392" not in str(refusal.value)

    def test_a_float32_is_spelled_as_numpy_prints_it(self):
        with pytest.raises(TypeError) as refusal:
            pb.to_symbolic(np.float32(0.1))
        message = str(refusal.value)
        assert "numpy float32 0.1 " in message and "Write '0.1'" in message
        assert "0.1000000014901161" in message        # what the float32 really holds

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


class TestWhenAFloatIsAllYouHave:
    """The way in for a float, said at the call site: its binary value, exactly."""

    def test_accept_floats_takes_the_binary_value(self):
        assert pb.to_symbolic(0.1, accept_floats=True) == Rational('3602879701896397/36028797018963968')
        assert Fraction(str(pb.to_symbolic(0.1, accept_floats=True))) == Fraction(0.1)
        assert pb.to_symbolic(3 - 4j, accept_floats=True) == Rational('3', '-4')
        assert pb.to_symbolic(np.float64(0.5), accept_floats=True) == Rational('1/2')

    def test_accept_floats_on_an_array(self):
        x, y = pb.variables(['x', 'y'])
        data = np.random.default_rng(0).random((2, 2))
        A = pb.to_symbolic(data, accept_floats=True)
        assert A.shape == (2, 2)
        assert all(Fraction(str(A[i])) == Fraction(data[i]) for i in np.ndindex(2, 2))
        assert isinstance((A @ np.array([x, y], dtype=object))[0], AbstractNode)

    def test_accept_floats_leaves_exact_numbers_alone(self):
        x = pb.Variable('x')
        assert pb.to_symbolic([2, '0.1', x], accept_floats=True).tolist() == \
            [pb.to_symbolic(2), pb.to_symbolic('0.1'), x]

    @pytest.mark.parametrize("value", [float('nan'), float('inf'), complex(1, float('inf'))],
                             ids=repr)
    def test_accept_floats_refuses_what_has_no_value(self, value):
        with pytest.raises(TypeError, match="not a finite number"):
            pb.to_symbolic(value, accept_floats=True)

    def test_every_refusal_names_the_way_in(self):
        x = pb.Variable('x')
        for call in (lambda: x * 0.1, lambda: pb.sin(0.5), lambda: pb.to_symbolic(2.0)):
            with pytest.raises(TypeError, match=re.escape("accept_floats=True")):
                call()

    def test_a_multiprecision_number_from_a_float(self):
        # real_mp had no float constructor: a C++ signature error (#528's rule).  It holds the
        # double's binary value, as complex_mp(0.1) does; an int still takes the integer path.
        assert real_mp(0.1) == real_mp(np.float64(0.1))
        assert Fraction(str(pb.to_symbolic(real_mp(0.1)))) != Fraction(1, 10)
        assert real_mp(0.1) == complex_mp(0.1).real

    @pytest.mark.parametrize("n", [2**31, -2**40, 2**62 + 1, 2**70 + 1])
    def test_a_multiprecision_number_from_a_big_int(self, n):
        # a Python int of 2**31 or more raised OverflowError in real_mp and complex_mp
        pb.default_precision(40)
        assert int(real_mp(n)) == n
        assert int(complex_mp(n).real) == n
        z = complex_mp(n, -n)
        assert int(z.real) == n and int(z.imag) == -n

    def test_a_complex128_array_casts_to_complex_mp(self):
        a = np.array([1 + 2j, 0.5j]).astype(complex_mp)
        assert a.dtype == np.dtype(complex_mp)
        assert complex(a[0]) == 1 + 2j and complex(a[1]) == 0.5j
        with pytest.raises(TypeError):
            np.array([1 + 2j]).astype(real_mp)     # no cast drops an imaginary part silently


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

    def test_a_bool_is_refused_as_everywhere(self):
        x = pb.Variable('x')
        for call in (lambda: x + True, lambda: True * x, lambda: x ** True, lambda: pb.sqrt(True),
                     lambda: pb.to_symbolic(True)):
            with pytest.raises(TypeError, match="bool"):
                call()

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
        assert np.sin(v) == mp._elementary.sin(v).real
        out = np.cos(np.array([real_mp('0.25'), real_mp('0.5')]))
        assert out.dtype == np.dtype(real_mp) and out[0] == mp._elementary.cos(real_mp('0.25')).real
        assert np.sinh(v) == mp._elementary.sinh(v).real

    def test_multiprec_offers_no_elementary_function(self):
        # one name, one meaning: bertini.sin builds a symbol, so multiprec has no numeric sin
        for name in ('sin', 'cos', 'tan', 'asin', 'acos', 'atan', 'sinh', 'cosh', 'tanh',
                     'asinh', 'acosh', 'atanh', 'exp', 'log', 'sqrt'):
            assert not hasattr(mp, name), name
        for kept in ('abs', 'arg', 'real', 'imag', 'conj', 'polar'):
            assert hasattr(mp, kept), kept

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


class TestIntegersOfAnySize:
    """An integer is exact at any size, however it arrives (#638): the bindings took it as a C
    `int` and overflowed from 2**31 on, and since #628 an integer string did too."""

    # each side of a C int, of a long long (where MpzFromPythonInt changes path), and far past
    SIZES = [2**31 - 1, 2**31, -2**31, -2**31 - 1, 10**12, -3 * 10**10,
             2**63 - 1, 2**63, -2**63, -2**63 - 1, 2**64 + 1, 10**40, -10**40]

    @pytest.mark.parametrize("n", SIZES)
    def test_to_symbolic(self, n):
        for spelling in (n, str(n), int_mp(n)):
            node = pb.to_symbolic(spelling)
            assert isinstance(node, Integer) and int(node.value()) == n, spelling

    @pytest.mark.parametrize("n", [np.int64(2**31), np.int64(-2**31 - 1), np.int64(2**63 - 1),
                                   np.int64(-2**63), np.uint64(2**64 - 1)], ids=repr)
    def test_numpy_integers(self, n):
        assert int(pb.to_symbolic(n).value()) == int(n)
        assert int(Integer(n).value()) == int(n)       # the node's own constructor too

    def test_a_string_of_more_digits_than_python_will_read(self):
        digits = '9' * 5000              # int() refuses more than 4300 (sys.set_int_max_str_digits)
        node = pb.to_symbolic(digits)
        assert isinstance(node, Integer) and str(node.value()) == digits
        assert pb.to_symbolic('-' + digits) == Integer('-' + digits)

    def test_the_other_node_constructors(self):
        x = pb.Variable('x')
        assert pb.symbolics.Complex(2**31, 0).value().real == pb.real_mp(2**31)
        assert pb.symbolics.Complex(2**31).value().real == pb.real_mp(2**31)
        assert Rational(2**40, 3, 0, 1) == Rational(f'{2**40}/3')
        with pytest.raises(OverflowError, match="must fit a C int"):
            IntegerPower(x, 2**31)
        with pytest.raises(TypeError, match=r"Integer\(\) takes an int or a string of digits"):
            Integer(Fraction(1, 2))

    @pytest.mark.parametrize("n", SIZES)
    def test_the_node_constructors(self, n):
        assert int(Integer(n).value()) == n
        assert Rational(n) == Rational(str(n))

    @pytest.mark.parametrize("n", SIZES)
    def test_an_integral_rational_exponent_of_any_size(self, n):
        x = pb.Variable('x')
        for exponent in (Fraction(n), rational_mp(str(n)), n):
            power = x ** exponent
            assert power == x ** pb.to_symbolic(n)
            assert isinstance(power, IntegerPower) == (n in range(-2**31, 2**31))

    @pytest.mark.parametrize("n", SIZES)
    def test_operators_and_functions(self, n):
        x = pb.Variable('x')
        big = pb.to_symbolic(n)
        assert x + n == x + big and n + x == big + x
        assert x * n == x * big and n * x == big * x
        assert x - n == x - big and x / n == x / big
        assert pb.sqrt(n) == pb.sqrt(big)
        z = x
        z += n
        assert z == x + big

    def test_the_classic_parser_agrees(self):
        # the parser reads integers exactly, and builds the node Python builds (#639)
        x = pb.Variable('x')
        parsed = pb.parse.system(
            "variable_group x;\nfunction f;\nf = 33000000000*x^2 - 1000000000000;\n").function(0)
        assert parsed == 33000000000 * x**2 - 10**12
        assert parsed == pb.to_symbolic('33000000000') * x**2 - pb.to_symbolic('1000000000000')
        negative = pb.parse.system(
            "variable_group x;\nfunction f;\nf = -10000000000000000000*x;\n").function(0)
        assert negative.to_classic() == (-10**19 * x).to_classic()


class TestPowersGroup:
    """Bertini 1, and so the classic parser, reads x^2^3 as (x^2)^3; Python reads x**2**3 as
    x**(2**3).  Run on Bertini 1, 2026-12-25: x^2^3 - 64 has 6 solutions and x^3^2 - 1 has 6, so
    its ^ groups to the left.  b2 writes nested powers with parentheses, so its text is never
    ambiguous."""

    def test_the_classic_parser_groups_to_the_left_as_bertini_1_does(self):
        x = pb.Variable('x')
        parsed = pb.parse.system("variable_group x;\nfunction f;\nf = x^2^3;\n").function(0)
        assert parsed == (x**2)**3 and parsed.degree() == 6
        assert x**2**3 == x**8                     # Python's own grouping, to the right

    def test_written_text_says_which(self):
        x, y = pb.variables(['x', 'y'])
        for f in (x ** (2 ** y), (x ** 2) ** y, (x ** 2) ** 3):
            back = pb.parse.system(f"variable_group x, y;\nfunction f;\nf = {f.to_classic()};\n")
            assert back.function(0) == f, f.to_classic()


class TestTheParserAndPythonBuildOneTree:
    """The same expression is one node whether the classic parser read it or Python built it
    (#639): the parser made x^2 a general Power, Python an IntegerPower, so the two systems had
    different digests and neither recalled the other's records."""

    @pytest.mark.parametrize("text, python", [
        ("x^2", "x**2"), ("3*x^2", "3*x**2"), ("x^2 - 7", "x**2 - 7"), ("x^2*y", "x**2*y"),
        ("x^2 + y^2", "x**2 + y**2"), ("x^3*y^2 - 2*x*y + 1", "x**3*y**2 - 2*x*y + 1"),
        ("(x + y)^2", "(x + y)**2"), ("x^0", "x**0"), ("x^(2)", "x**2"),
        ("2^x", "2**x"), ("x^y", "x**y"), ("x - 7", "x - 7"), ("x/2", "x/2"), ("-x", "-x"),
    ])
    def test_one_node(self, text, python):
        x, y = pb.variables(['x', 'y'])
        parsed = pb.parse.system(f"variable_group x, y;\nfunction f;\nf = {text};\n").function(0)
        assert parsed == eval(python), (text, repr(parsed))

    def test_one_digest(self):
        x = pb.Variable('x')
        parsed = pb.parse.system("variable_group x;\nfunction f;\nf = x^2 - 7;\n")
        built = pb.System()
        built.add_variable_group(pb.VariableGroup([x]))
        built.add_function(x**2 - 7)
        assert parsed.content_digest() == built.content_digest()

    def test_an_integer_node_exponent_is_an_integer_power(self):
        x = pb.Variable('x')
        assert isinstance(x ** Integer(2), IntegerPower)
        assert x ** Integer(2) == x ** 2
        assert not isinstance(x ** Integer(2**40), IntegerPower)    # too big for an int: a Power

    def test_a_number_raised_to_an_expression(self):
        x = pb.Variable('x')
        assert isinstance(2 ** x, AbstractNode)
        assert (2**40) ** x == pb.to_symbolic(2**40) ** x
        assert rational_mp(1, 2) ** x == Rational('1/2') ** x
        with pytest.raises(TypeError, match="as the base of"):
            2.0 ** x

    @pytest.mark.skipif(sys.version_info < (3, 12),
                        reason="before 3.12, Fraction ** x is float(Fraction) ** x: bertini sees "
                               "a float, and the exact spelling is to_symbolic(Fraction(1, 2)) ** x")
    def test_a_fraction_raised_to_an_expression(self):
        x = pb.Variable('x')
        assert Fraction(1, 2) ** x == Rational('1/2') ** x

    def test_a_negative_power_of_a_constant_is_a_coefficient(self):
        # 2**-1 * x is a polynomial of degree 1, however the 2**-1 is made; only a negative
        # power of something with a variable is not a polynomial
        x, z = pb.variables(['x', 'z'])
        for coefficient in (pb.to_symbolic(10) ** -6, pb.Pi ** -1, pb.sqrt(2) ** -2,
                            pb.to_symbolic(2) ** pb.to_symbolic(-1)):
            term = coefficient * x
            assert term.degree() == 1 and term.degree(z) == 0 and term.is_polynomial(), coefficient
        parsed = pb.parse.system("variable_group x;\nfunction f;\nf = x*2^-1;\n").function(0)
        assert parsed.degree() == 1 and parsed.is_polynomial()
        assert (x ** -2).degree(z) == 0 and (x ** -2).degree(x) == -1          # constant in z
        assert not (x ** -2 + z).is_polynomial() and (x ** -2 + z).degree(z) == 1


class TestTheSecondReview:
    """Rough edges a second review of #640 found."""

    def test_a_string_fraction_is_read_reduced_and_checked(self):
        x = pb.Variable('x')
        with pytest.raises(ZeroDivisionError):
            pb.to_symbolic('1/0')
        with pytest.raises(ZeroDivisionError):
            x + pb.to_symbolic('0/0')
        assert pb.to_symbolic('4/2') == pb.to_symbolic(Fraction(4, 2)) == pb.to_symbolic(2)
        assert pb.to_symbolic('-6/4') == Rational('-3/2')
        for bad in ('1.5/2', '1/2/3', '\u0661\u0662', '1/x'):
            with pytest.raises(ValueError):
                pb.to_symbolic(bad)

    def test_an_integral_rational_is_the_integer(self):
        x = pb.Variable('x')
        assert isinstance(pb.to_symbolic(Fraction(4, 2)), Integer)
        assert isinstance(pb.to_symbolic(rational_mp(6, 3)), Integer)
        assert x ** Rational('4/2') == x ** 2
        parsed = pb.parse.system("variable_group x;\nfunction f;\nf = x^2.0;\n").function(0)
        assert parsed == x ** 2

    def test_a_decimal_is_the_decimal_it_says(self):
        from decimal import Decimal
        assert pb.to_symbolic(Decimal('0.1')) == pb.to_symbolic('0.1') == Rational('1/10')
        assert pb.to_symbolic(Decimal('3')) == pb.to_symbolic(3)
        with pytest.raises(TypeError, match="not a finite number"):
            pb.to_symbolic(Decimal('NaN'))

    def test_a_multiprecision_number_that_is_not_finite_is_refused(self):
        x = pb.Variable('x')
        for bad in (real_mp('nan'), real_mp('inf'), complex_mp(real_mp('nan'), real_mp(0))):
            with pytest.raises(TypeError, match="not a finite number"):
                pb.to_symbolic(bad)
            with pytest.raises(TypeError, match="not a finite number"):
                x * bad

    def test_a_ragged_array_says_so(self):
        with pytest.raises(TypeError, match="rectangular"):
            pb.to_symbolic([[1, 2], [3]])

    def test_complex_messages_spell_the_decimals(self):
        with pytest.raises(TypeError) as refusal:
            pb.to_symbolic(complex(1e23, 0))
        assert '99999999999999991611392 ' not in str(refusal.value).split('Write')[1]
        with pytest.raises(TypeError) as refusal:
            pb.to_symbolic(complex(0.5, 1 / 3))
        assert "to mean (0.5+0.3333333333333333j) exactly" in str(refusal.value)
        with pytest.raises(TypeError) as refusal:
            pb.to_symbolic(1e23)
        assert ", 1)" not in str(refusal.value)            # no Fraction(N, 1)

    def test_gamma_follows_the_rule(self):
        import copy
        x, y = pb.variables(['x', 'y'])

        def over_xy(f):
            s = pb.System()
            s.add_variable_group(pb.VariableGroup([x, y]))
            s.add_function(f)
            s.homogenize()
            return s

        start, end = over_xy(x - 2), over_xy(y - 3)
        for gamma in (Fraction(1, 2), np.int64(3), rational_mp(2, 3)):
            built = pb.nag_algorithm.straight_line_homotopy(copy.deepcopy(end), copy.deepcopy(start),
                                                            gamma=gamma)
            assert built.homotopy.num_functions() == 1
        with pytest.raises(TypeError, match="as gamma"):
            pb.nag_algorithm.straight_line_homotopy(end, start, gamma=0.5)

    def test_in_place_with_an_array_is_entry_by_entry(self):
        x = pb.Variable('x')
        s = x
        s += np.array([1, 2])
        assert isinstance(s, np.ndarray) and s.tolist() == [x + 1, x + 2]

    def test_a_variable_group_product_names_itself(self):
        vg = pb.VariableGroup(pb.variables(['x', 'y']))
        with pytest.raises(TypeError, match="in VariableGroup @"):
            vg @ [0.5, 1]

    def test_numpy_functions_on_arrays_of_nodes(self):
        x, y = pb.variables(['x', 'y'])
        out = np.sin(np.array([x, y], dtype=object))
        assert out.tolist() == [pb.sin(x), pb.sin(y)]
        assert np.arcsin(np.array([x], dtype=object))[0] == pb.asin(x)
        assert pb.sin(np.array(x, dtype=object)) == pb.sin(x)        # a 0-d array is its entry

    def test_a_degree_too_large_for_an_int_is_refused_not_wrapped(self):
        x, y = pb.variables(['x', 'y'])
        for big in (x ** (2**40), (x * y) ** (2**40), (x ** 2) ** (2**30)):
            with pytest.raises(pb.NotSupported, match="does not fit an int"):
                big.degree()
        parsed = pb.parse.system("variable_group x;\nfunction f;\nf = x^99999999999;\n").function(0)
        with pytest.raises(pb.NotSupported):
            parsed.degree()
        assert (x ** (2**30)).degree() == 2**30                     # the largest still fine
