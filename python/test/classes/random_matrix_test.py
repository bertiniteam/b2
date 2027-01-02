# This file is part of Bertini 2.
#
# python/test/classes/random_matrix_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/random_matrix_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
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

"""Random matrices from bertini.random: linear-coefficient / projection / slice / patch building blocks."""

import numpy as np
import pytest

import bertini as pb
from bertini.symbolics import AbstractNode


def _as_complex(M):
    return np.array([[complex(e) for e in row] for row in M])


@pytest.mark.parametrize("draw", [pb.random.real_bounded_modulus, pb.random.real_box, pb.random.real_unit,
                                  pb.random.complex_bounded_modulus, pb.random.complex_box,
                                  pb.random.complex_unit])
def test_shape_is_the_one_asked_for(draw):
    assert draw((1, 3)).shape == (1, 3)          # a matrix of one row is still a matrix
    assert draw((3, 1)).shape == (3, 1)
    assert draw((2, 4)).shape == (2, 4)
    assert draw(0).shape == (0,)
    assert draw((2, 0)).shape == (2, 0)


@pytest.mark.parametrize("bad, error", [(-1, ValueError), ((2, -1), ValueError), (2.0, TypeError),
                                        (True, TypeError), ("3", TypeError), ((2, 1.5), TypeError)])
def test_a_size_that_is_not_a_shape_is_refused(bad, error):
    with pytest.raises(error, match="size"):
        pb.random.complex_box(bad)


def test_orthonormal_complex_rows_are_conjugate_orthonormal():
    pb.random.seed(7)
    M = _as_complex(pb.random.complex_orthonormal(3, 3))
    assert np.allclose(M @ M.conj().T, np.eye(3), atol=1e-10)


def test_orthonormal_real_is_real_orthogonal():
    pb.random.seed(11)
    M = _as_complex(pb.random.real_orthonormal(4, 4))
    assert np.allclose(M.imag, 0)
    assert np.allclose(M @ M.T, np.eye(4), atol=1e-10)


def _distinct_columns(M):
    return len({tuple(np.round(M[:, j], 10)) for j in range(M.shape[1])})


def test_wide_real_orthonormal_matrix_has_distinct_columns():
    """A real orthonormal matrix used to be QR-factored from a seed of signs (+-1), and a tall
    matrix of signs has only 2^thin distinct rows: a 3 x 5 real draw had 3 distinct columns, an
    8 x 4908 one had 256, and randomizing a deflated system down to square with such a matrix
    produced a SINGULAR square system at a point where the deflated Jacobian had full rank."""
    pb.random.seed(11)
    M = _as_complex(pb.random.real_orthonormal(3, 5))
    assert np.allclose(M.imag, 0)
    assert np.allclose(M @ M.T, np.eye(3), atol=1e-10)
    assert _distinct_columns(M.real) == 5
    # the deflation-sized case (#401: built at its own shape, not cut from a 4908 x 4908 square),
    # and a check that no column is another's negative either
    R = _as_complex(pb.random.real_orthonormal(8, 4908)).real
    assert _distinct_columns(R) == 4908
    assert _distinct_columns(np.hstack([R, -R])) == 2 * 4908


def test_wide_real_orthonormal_matrix_randomizes_a_full_rank_jacobian_to_full_rank():
    """The consumer that found it: R @ J must stay rank 3 for a 5 x 3 J of full rank."""
    pb.random.seed(42)
    J = np.array([[0.0, 0.0, 0.0], [4 / 3, 0.0, 0.0], [0.0, -2.0, 0.0], [0.0, 0.0, 0.0],
                  [0.31, -0.57, 1.0]])
    for _ in range(20):
        R = _as_complex(pb.random.real_orthonormal(3, 5)).real
        s = np.linalg.svd(R @ J, compute_uv=False)
        assert s[-1] > 1e-6 * s[0], s


def test_bounded_modulus_entries():
    pb.random.seed(3)
    M = pb.random.complex_bounded_modulus((2, 3))          # complex, bounded modulus
    assert M.shape == (2, 3)
    assert all(0 < abs(complex(e)) <= 2 ** 0.25 + 1e-9 for e in M.ravel())


def test_units_have_modulus_one():
    pb.random.seed(5)
    M = pb.random.complex_unit((3, 2))
    assert all(abs(abs(complex(e)) - 1) < 1e-12 for e in M.ravel())


def test_real_units_are_plus_or_minus_one():
    pb.random.seed(9)
    M = pb.random.real_unit((2, 3))
    assert M.dtype == pb.multiprec.real_mp
    assert all(e == 1 or e == -1 for e in M.ravel())


def test_a_real_draw_is_of_a_real_type():
    pb.random.seed(13)
    for draw in (pb.random.real_bounded_modulus, pb.random.real_box, pb.random.real_unit):
        assert isinstance(draw(), pb.multiprec.real_mp)
        assert draw((2, 2)).dtype == pb.multiprec.real_mp
    for draw in (pb.random.complex_bounded_modulus, pb.random.complex_box, pb.random.complex_unit):
        assert isinstance(draw(), pb.multiprec.complex_mp)
        assert draw((2, 2)).dtype == pb.multiprec.complex_mp


def test_symbolic_returns_coefficient_nodes():
    pb.random.seed(17)
    M = pb.random.complex_bounded_modulus((1, 3), symbolic=True)
    assert M.shape == (1, 3)
    assert all(isinstance(e, AbstractNode) for e in M.ravel())
    # the nodes combine with a variable to build an expression
    x = pb.Variable('x')
    expr = M[0, 0] * x
    assert isinstance(expr, AbstractNode)


def test_reproducible_under_seed():
    pb.random.seed(123)
    a = pb.random.complex_bounded_modulus((2, 2))
    pb.random.seed(123)
    b = pb.random.complex_bounded_modulus((2, 2))
    assert all(complex(p) == complex(q) for p, q in zip(a.ravel(), b.ravel()))


def test_projection_row_stacks_onto_a_jacobian():
    """A projection is a linear functional (zero constant); its gradient row is a random (1, n) row."""
    pb.random.seed(21)
    x, y, z = pb.Variable('x'), pb.Variable('y'), pb.Variable('z')
    J = pb.jacobian([x * y, x - z], [x, y, z])             # (2, 3)
    pi = pb.random.complex_bounded_modulus((1, 3), symbolic=True)             # (1, 3) coefficient nodes
    M = np.vstack([J, pi])
    assert M.shape == (3, 3)
    assert all(isinstance(e, AbstractNode) for e in M.ravel())
