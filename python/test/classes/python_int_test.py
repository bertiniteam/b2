# This file is part of Bertini 2.
#
# python/test/classes/python_int_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/python_int_test.py is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this file.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Python ints of any size into and out of the exact multiprecision types.

A Python int has no fixed size.  ``int_mp`` and ``rational_mp`` are arbitrary precision, so a
Python int of any size must construct them exactly, and ``int()`` must give it back exactly.

Two limits used to cut that short.  The constructors were bound as taking a C ``int``, so anything
past 2**31 raised ``OverflowError`` -- from a type whose point is having no such limit.  And the
way back went through decimal digits, which CPython refuses to read or write beyond 4300 of them.
Both directions go through the integer's bytes now; nothing is turned into text.
"""

import pytest

import bertini
from bertini import int_mp, rational_mp, real_mp, complex_mp
from bertini.interval import real_iv_mp, complex_iv_mp


# around every boundary a fixed-size integer has, and far past all of them
EDGES = [0, 1, -1, 7, -7,
         2**31 - 1, 2**31, 2**31 + 1, -2**31, -2**31 - 1,
         2**32 - 1, 2**32, 2**62, 2**63 - 1, 2**63, 2**63 + 1, -2**63, -2**63 - 1,
         2**64 - 1, 2**64, 2**64 + 1, -2**64,
         10**30, -(10**30), 2**521 - 1,                 # a Mersenne prime: every bit set
         2**4096, -(2**4096) + 1,                       # a power of two and its neighbour
         10**4299, 10**4300, 10**5000 + 7, -(3**12000)]  # on, at and past CPython's 4300-digit limit

# named by sign and size: pytest cannot print the big ones either
EDGE_NAMES = [f"{'minus_' if v < 0 else ''}{v.bit_length()}_bits_{k}" for k, v in enumerate(EDGES)]


@pytest.mark.parametrize("value", EDGES, ids=EDGE_NAMES)
def test_int_mp_takes_any_python_int_and_gives_it_back(value):
    n = int_mp(value)
    assert int(n) == value
    if abs(value) < 10**4000:
        assert n == int_mp(str(value))          # agrees with the text route, where text is allowed
    assert int(n + int_mp(1)) == value + 1
    assert int(n * n) == value * value


@pytest.mark.parametrize("value", EDGES, ids=EDGE_NAMES)
def test_rational_mp_takes_any_python_int_alone_or_as_numerator_and_denominator(value):
    assert int(rational_mp(value)) == value
    assert rational_mp(value) == rational_mp(int_mp(value))

    denominator = 2**70 + 1                              # itself past a machine word
    q = rational_mp(value * denominator, denominator)    # reduces to value
    assert q == rational_mp(value)
    assert int(q) == value

    if value != 0:
        inverse = rational_mp(1, value)
        assert inverse * rational_mp(value) == rational_mp(1)


@pytest.mark.parametrize("value", EDGES, ids=EDGE_NAMES)
def test_the_interval_types_take_any_python_int_exactly(value):
    x = real_iv_mp(value)
    assert x.is_exact() and x.contains(rational_mp(value)) and not x.contains(rational_mp(value + 1))
    z = complex_iv_mp(value, -value)
    assert z.is_exact() and z.real.contains(rational_mp(value)) and z.imag.contains(rational_mp(-value))


def test_bools_are_the_ints_they_are():
    assert int(int_mp(True)) == 1 and int(int_mp(False)) == 0
    assert rational_mp(True, 2) == rational_mp(1, 2)


def test_small_ints_still_take_every_path_they_did():
    assert int_mp(5) == int_mp("5") and int_mp(-5) == int_mp("-5")
    assert rational_mp(6, 4) == rational_mp("3/2")
    assert rational_mp(0, 5) == rational_mp(0)
    assert int_mp(int_mp(9)) == int_mp(9)


def test_a_zero_denominator_is_still_refused():
    with pytest.raises(Exception):
        rational_mp(1, 0)
    with pytest.raises(Exception):
        rational_mp(10**40, 0)


@pytest.mark.parametrize("not_an_int", [1.5, "x", None, [1], 1 + 2j])
def test_what_is_not_an_int_is_not_taken_for_one(not_an_int):
    if not_an_int == "x":
        with pytest.raises(Exception):
            int_mp(not_an_int)
        return
    with pytest.raises(TypeError):
        int_mp(not_an_int)
    with pytest.raises(TypeError):
        rational_mp(not_an_int, 3)


def test_an_integer_as_an_index_at_any_size():
    items = list(range(10))
    assert items[int_mp(3)] == 3 and items[int_mp(-1)] == 9
    with pytest.raises(IndexError):
        items[int_mp(10**30)]
    assert range(10**40)[int_mp(10**39)] == 10**39


def test_truncating_a_big_real_to_an_int_is_exact_past_the_digit_limit():
    bertini.default_precision(6000)
    value = 10**5000 + 123456789
    x = real_mp("1e5000") + real_mp("123456789")        # exact at 6000 digits
    assert int(x) == value
    assert int(-x) == -value
