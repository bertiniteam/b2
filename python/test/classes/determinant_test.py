# This file is part of Bertini 2.
#
# python/test/classes/determinant_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/determinant_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/classes/determinant_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Determinants and minors of matrices of expressions: bertini.determinant, bertini.minors and
bertini.symbolics.MinorExpander (ADR-0131)."""

from fractions import Fraction
from itertools import combinations

import numpy as np
import pytest

import bertini as pb
from bertini.symbolics import MinorExpander, AbstractNode


def _values(matrix, point):
    """The matrix evaluated at ``point`` (a dict of variable -> value), as complex numbers."""
    return np.array([[complex(e.eval(point)) if e.variables() else complex(e.eval())
                      for e in row] for row in matrix])


def _system():
    x, y, z = pb.variables(['x', 'y', 'z'])
    s = pb.System()
    s.add_variable_group([x, y, z])
    s.add_functions([x * y - z, x**2 + y**2 + z**2 - 1, x + y + z])
    return s, (x, y, z)


POINT_VALUES = (0.3 + 0.2j, -0.7 + 0.1j, 1.1 - 0.4j)


def test_the_determinant_of_a_systems_jacobian():
    s, (x, y, z) = _system()
    point = dict(zip((x, y, z), POINT_VALUES))
    det = pb.determinant(s.symbolic_jacobian())
    assert isinstance(det, AbstractNode)
    expected = np.linalg.det(_values(s.jacobian(), point))
    assert abs(complex(det.eval(point)) - expected) < 1e-12
    # the list of rows and the numpy array give the same node
    assert pb.determinant(s.jacobian()) == det


def test_a_two_by_two_determinant():
    x, y = pb.variables(['x', 'y'])
    det = pb.determinant([[x, y], [y, x]])
    assert complex(det.eval({x: 3, y: 2})) == 5


def test_exact_numbers_are_entries_and_floats_are_refused():
    x = pb.Variable('x')
    det = pb.determinant([[x, 1], [Fraction(1, 2), '3']])
    assert complex(det.eval({x: 2})) == 5.5
    with pytest.raises(TypeError, match='float'):
        pb.determinant([[x, 0.5], [1, x]])


def test_minors_come_with_their_rows_and_columns_in_order():
    x = np.array(pb.variables('a', 12), dtype=object).reshape(3, 4)
    point = {v: complex(0.1 * k + 1, 0.05 * k * k - 0.3) for k, v in enumerate(x.ravel())}
    found = pb.minors(x, 2)
    expected_order = [(r, c) for r in combinations(range(3), 2) for c in combinations(range(4), 2)]
    assert [(rows, cols) for rows, cols, _ in found] == expected_order
    values = _values(x, point)
    for rows, cols, minor in found:
        assert abs(complex(minor.eval(point)) - np.linalg.det(values[np.ix_(rows, cols)])) < 1e-12


def test_a_minor_that_is_zero_is_left_out():
    x, y = pb.variables(['x', 'y'])
    found = pb.minors([[x, y, 0], [x, y, y]], 2)
    # columns 0 and 1 cancel (x*y - y*x)
    assert [(rows, cols) for rows, cols, _ in found] == [((0, 1), (0, 2)), ((0, 1), (1, 2))]


def test_an_expander_keeps_what_it_built():
    a = np.array(pb.variables('a', 16), dtype=object).reshape(4, 4)
    expander = MinorExpander(a)
    assert (expander.num_rows, expander.num_cols) == (4, 4)
    det = expander.determinant()
    # a dense 4 x 4: 2^4 - 1 minors, 4 * 2^3 - 4 products
    assert (expander.minors_built, expander.products) == (15, 28)
    assert expander.determinant() == det
    assert (expander.minors_built, expander.products) == (15, 28)
    # a minor on the last rows was built on the way, whatever kind of integer names it
    built = expander.minors_built
    expander.minor((2, 3), (np.int64(0), 1))
    assert expander.minors_built == built
    assert len(expander.minors_of_size(3)) == 16


def test_a_submatrix_is_the_same_node_in_a_bigger_matrix():
    s, (x, y, z) = _system()
    J = s.jacobian()
    bigger = np.vstack([np.array([[x, y, z]], dtype=object), J])
    bigger = np.hstack([np.array([[x], [y], [z], [x + y]], dtype=object), bigger])
    assert MinorExpander(bigger).minor((1, 2, 3), (1, 2, 3)) == pb.determinant(J)


def test_what_is_not_a_matrix_is_refused():
    x, y = pb.variables(['x', 'y'])
    with pytest.raises(TypeError, match='single expression'):
        pb.determinant(x)
    with pytest.raises(ValueError, match='2-D'):
        pb.determinant([x, y])
    with pytest.raises(ValueError, match='2-D'):
        pb.determinant(np.array([x, y], dtype=object))
    with pytest.raises(ValueError, match='square'):
        pb.determinant([[x, y]])
    with pytest.raises(ValueError, match='one length'):
        pb.determinant([[x, y], [x]])
    expander = MinorExpander([[x, y], [y, x]])
    with pytest.raises(ValueError, match='increasing'):
        expander.minor((1, 0), (0, 1))
    with pytest.raises(ValueError, match='as many rows as columns'):
        expander.minor((0, 1), (0,))
