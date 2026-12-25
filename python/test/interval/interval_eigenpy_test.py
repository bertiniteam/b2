# This file is part of Bertini 2.
#
# python/test/interval/interval_eigenpy_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/interval/interval_eigenpy_test.py is distributed in the hope that it will be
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

"""Interval arrays across the numpy / Eigen boundary (bertiniteam/b2#412).

Every native function that takes or returns a vector or a matrix does so through eigenpy's
converters: numpy to Eigen on the way in, Eigen to numpy on the way out, element by element.
These tests send each of the four containers (vector and matrix, real and complex) through and
back in every memory layout numpy can hand over -- C and Fortran order, strided, reversed,
transposed, read-only, zero-sized, one row, one column -- and check that what comes back is
entry for entry what went in.

The round trip goes through ``_pybertini.interval.at_working_precision(container, digits)``, which
copies the container in, sets the working precision of each entry (which rounds nothing) and
returns it.
"""

import numpy as np
import pytest

import bertini
from bertini import complex_mp, real_mp, rational_mp
from bertini.interval import real_iv_mp, complex_iv_mp
from bertini import interval
from bertini._pybertini import interval as native

R, C = real_iv_mp, complex_iv_mp
HEAP_DIGITS = 120            # above 128 bits a midpoint lives on the heap, not in the slot


def q(numerator, denominator=1):
    return rational_mp(numerator, denominator)


def entry(kind, k):
    """A distinct interval for position k: an enclosure of (k+1)/(k+7), wide enough to tell apart."""
    saved = bertini.default_precision()
    bertini.default_precision(HEAP_DIGITS)
    try:
        re = R(q(k + 1, k + 7))
        if kind is R:
            return re
        return C(re, R(q(-(k + 2), k + 5)))
    finally:
        bertini.default_precision(saved)


def matrix(kind, rows, cols):
    a = np.empty((rows, cols), dtype=kind)
    for i in range(rows):
        for j in range(cols):
            a[i, j] = entry(kind, i * cols + j)
    return a


def vector(kind, n):
    return np.array([entry(kind, k) for k in range(n)]) if n else np.empty((0,), dtype=kind)


def same_entries(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return a.size == b.size and all(x.identical(y) for x, y in zip(a.ravel(), b.ravel()))


KINDS = [R, C]


# ---- vectors ----

@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("n", [1, 2, 5, 17])
def test_a_vector_survives_the_round_trip(kind, n):
    v = vector(kind, n)
    back = native.at_working_precision(v, HEAP_DIGITS)
    assert back.dtype == np.dtype(kind) and back.shape == (n,)
    assert same_entries(back, v)
    assert native.precision(v) == HEAP_DIGITS


@pytest.mark.parametrize("kind", KINDS)
def test_a_vector_in_any_layout_arrives_in_order(kind):
    base = vector(kind, 12)
    layouts = {
        "every other": base[::2],
        "reversed": base[::-1],
        "reversed every third": base[::-3],
        "a middle slice": base[3:9],
        "a column of a matrix": matrix(kind, 4, 3)[:, 1],
        "a row of a matrix": matrix(kind, 4, 3)[2, :],
        "a row of a Fortran matrix": np.asfortranarray(matrix(kind, 4, 3))[2, :],
        "a diagonal": np.diagonal(matrix(kind, 4, 4)),
        "fancy indexed": base[[7, 0, 7, 3]],
    }
    for name, view in layouts.items():
        back = native.at_working_precision(view, HEAP_DIGITS)
        assert back.shape == view.shape, name
        assert same_entries(back, view), name
    # and the source is untouched by all of it
    assert same_entries(base, vector(kind, 12))


@pytest.mark.parametrize("kind", KINDS)
def test_the_returned_vector_owns_its_entries(kind):
    v = vector(kind, 4)
    back = native.at_working_precision(v, HEAP_DIGITS)
    back[0] = kind(9)
    back += back
    assert same_entries(v, vector(kind, 4))
    del v
    e = entry(kind, 1)
    assert back[1].identical(e + e)


@pytest.mark.parametrize("kind", KINDS)
def test_a_read_only_vector_is_accepted(kind):
    v = vector(kind, 3)
    v.flags.writeable = False
    assert same_entries(native.at_working_precision(v, HEAP_DIGITS), v)
    sys_ok = interval.rad(v)
    assert sys_ok.shape == (3,)


# ---- matrices ----

@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("shape", [(2, 2), (3, 2), (2, 5), (4, 4), (5, 1), (7, 3)])
def test_a_matrix_survives_the_round_trip_entry_for_entry(kind, shape):
    m = matrix(kind, *shape)
    back = np.asarray(native.at_working_precision(m, HEAP_DIGITS))
    assert back.dtype == np.dtype(kind)
    if shape[1] == 1:
        # eigenpy takes a one-column array for a vector, so the vector comes back
        assert back.shape == (shape[0],)
        back = back.reshape(shape)
    assert back.shape == shape
    for i in range(shape[0]):
        for j in range(shape[1]):
            assert back[i, j].identical(m[i, j]), (i, j)


@pytest.mark.parametrize("kind", KINDS)
def test_a_matrix_in_any_layout_arrives_with_rows_and_columns_in_place(kind):
    base = matrix(kind, 6, 5)
    layouts = {
        "C order": np.ascontiguousarray(base),
        "Fortran order": np.asfortranarray(base),
        "transposed": base.T,
        "transposed Fortran": np.asfortranarray(base).T,
        "every other row": base[::2],
        "every other column": base[:, ::2],
        "rows reversed": base[::-1],
        "columns reversed": base[:, ::-1],
        "both reversed and strided": base[::-2, ::-3],
        "an inner block": base[1:4, 2:5],
        "a block of the transpose": base.T[1:4, 2:5],
        "fancy rows": base[[5, 0, 2]],
    }
    for name, view in layouts.items():
        back = np.asarray(native.at_working_precision(view, HEAP_DIGITS))
        assert back.shape == view.shape, name
        for i in range(view.shape[0]):
            for j in range(view.shape[1]):
                assert back[i, j].identical(view[i, j]), (name, i, j)
    assert same_entries(base, matrix(kind, 6, 5))


@pytest.mark.parametrize("kind", KINDS)
def test_a_matrix_with_one_row_or_one_column_keeps_its_shape(kind):
    """A matrix comes back 2-D whatever its size (#566, ADR-0104).  A one-column array is taken for
    a vector on the way in, so it comes back a vector from the native function; the public
    precision() gives it its column back."""
    row = matrix(kind, 1, 4)
    back = native.at_working_precision(row, HEAP_DIGITS)
    assert back.shape == (1, 4) and same_entries(back, row)
    assert interval.at_precision(row, HEAP_DIGITS).shape == (1, 4)

    column = matrix(kind, 4, 1)
    back = np.asarray(native.at_working_precision(column, HEAP_DIGITS))
    assert back.shape == (4,) and same_entries(back, column)
    assert interval.at_precision(column, HEAP_DIGITS).shape == (4, 1)

    one = matrix(kind, 1, 1)                      # one column too
    assert np.asarray(native.at_working_precision(one, HEAP_DIGITS)).shape == (1,)
    assert same_entries(native.at_working_precision(one, HEAP_DIGITS), one)
    assert interval.at_precision(one, HEAP_DIGITS).shape == (1, 1)


@pytest.mark.parametrize("kind", KINDS)
def test_the_returned_matrix_owns_its_entries(kind):
    m = matrix(kind, 3, 3)
    back = np.asarray(native.at_working_precision(m, HEAP_DIGITS))
    back[0, 0] = kind(9)
    back *= back
    assert same_entries(m, matrix(kind, 3, 3))
    e = entry(kind, 5)
    assert back[1, 2].identical(e * e)        # e * e: one object times itself, as the loop sees it
    assert back[1, 2].overlaps(entry(kind, 5) * entry(kind, 5))


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("shape", [(0,), (0, 0), (0, 3), (3, 0)])
def test_zero_sized_containers_cross_without_a_crash(kind, shape):
    empty = np.empty(shape, dtype=kind)
    back = interval.at_precision(empty, 50)
    assert back.shape == shape and back.dtype == np.dtype(kind)
    with pytest.raises(ValueError, match="empty"):
        interval.precision(empty)
    try:
        native.at_working_precision(empty, 50)          # whatever eigenpy makes of it, it is not a crash
    except (RuntimeError, TypeError, ValueError):
        pass


# ---- what does not cross ----

@pytest.mark.parametrize("kind", KINDS)
def test_arrays_of_other_things_do_not_pass_for_interval_containers(kind):
    for stranger in (np.array([1.5, 2.5]), np.array([1 + 2j]), np.array(["a", "b"]), np.array([None, None]),
                     np.zeros((2, 2)), np.zeros((2, 2, 2), dtype=kind)):
        with pytest.raises(Exception):
            native.at_working_precision(stranger, 30)
    with pytest.raises(TypeError, match="takes an interval or an array of intervals"):
        interval.precision(np.array([1.5, 2.5]), 30)
    with pytest.raises(TypeError, match="takes an interval or an array of intervals"):
        interval.precision("0.1")


def test_a_real_container_is_not_taken_for_a_complex_one_or_the_reverse():
    reals, boxes = vector(R, 3), vector(C, 3)
    assert native.at_working_precision(reals, 40).dtype == np.dtype(R)
    assert native.at_working_precision(boxes, 40).dtype == np.dtype(C)
    assert np.asarray(native.at_working_precision(matrix(R, 2, 2), 40)).dtype == np.dtype(R)
    assert np.asarray(native.at_working_precision(matrix(C, 2, 2), 40)).dtype == np.dtype(C)


# ---- the public precision() ----

@pytest.mark.parametrize("kind", KINDS)
def test_precision_reads_and_copies_at_every_rank(kind):
    scalar = entry(kind, 0)
    assert interval.precision(scalar) == HEAP_DIGITS
    lowered = interval.at_precision(scalar, 40)
    assert lowered.precision == 40 and lowered.contains(scalar) and scalar.precision == HEAP_DIGITS

    for a in (vector(kind, 5), matrix(kind, 3, 4), matrix(kind, 2, 6).reshape(2, 3, 2), matrix(kind, 1, 4)):
        assert interval.precision(a) == HEAP_DIGITS
        b = interval.at_precision(a, 40)
        assert b.shape == a.shape and b.dtype == a.dtype
        assert all(e.precision == 40 for e in b.ravel())
        assert all(y.contains(x) for x, y in zip(a.ravel(), b.ravel()))   # each rounded outward
        assert all(e.precision == HEAP_DIGITS for e in a.ravel())    # and the argument is untouched


@pytest.mark.parametrize("kind", [R, C])
def test_precision_and_working_precision_change_the_array_itself(kind):
    a = matrix(kind, 2, 3)
    before = a.copy()
    assert interval.working_precision(a, 40) is None
    assert all(e.precision == 40 for e in a.ravel())
    assert same_entries(a, before)                                  # nothing was rounded

    b = before.copy()
    assert interval.precision(b, 40) is None
    assert all(e.precision == 40 for e in b.ravel())
    assert all(y.contains(x) for x, y in zip(before.ravel(), b.ravel()))   # rounded outward
    assert not same_entries(b, before)

    copy = interval.at_working_precision(before, 40)
    assert same_entries(copy, before) and all(e.precision == 40 for e in copy.ravel())
    assert all(e.precision == HEAP_DIGITS for e in before.ravel())   # the copies leave it alone

    one = entry(kind, 0)
    interval.working_precision(one, 40)
    assert one.precision == 40 and one.identical(entry(kind, 0))


def test_max_precision_of_intervals():
    a = vector(R, 3)
    b = interval.at_precision(vector(R, 2), 200)
    assert interval.max_precision(a) == HEAP_DIGITS
    assert interval.max_precision([a, b]) == 200
    assert interval.max_precision([R("0.1", 50), R("0.2", 80)]) == 80
    assert interval.max_precision(R("0.1", 50)) == 50


def test_precision_of_a_list_and_of_a_zero_filled_array():
    assert interval.precision([R("0.1", 50), R("0.2", 50)]) == 50
    fresh = np.zeros(3, dtype=C)
    assert interval.precision(fresh) == bertini.default_precision()
    bertini.default_precision(77)
    assert interval.precision(fresh) == 77            # an unwritten slot follows the default
    pinned = interval.at_precision(fresh, 40)
    bertini.default_precision(30)
    assert interval.precision(pinned) == 40


# ---- through the System, which is where these containers are used ----

def two_by_three_system():
    """Two functions of three variables: the Jacobian is 2 x 3, not square."""
    x, y, z = bertini.Variable("x"), bertini.Variable("y"), bertini.Variable("z")
    s = bertini.System()
    s.add_variable_group(bertini.VariableGroup([x, y, z]))
    s.add_functions([x * y - z, x + 2 * y + 3 * z])
    return s


def test_a_jacobian_that_is_not_square_comes_back_with_rows_and_columns_in_place():
    sys = two_by_three_system()
    point = np.array([complex_mp(2), complex_mp(3), complex_mp(5)])
    J = sys.eval_jacobian(interval.box(point, 0))
    assert J.shape == (2, 3)
    expected = [[3, 2, -1], [1, 2, 3]]                 # [y, x, -1] and [1, 2, 3] at (2, 3, 5)
    for i in range(2):
        for j in range(3):
            assert J[i, j] == expected[i][j], (i, j)
    # the multiprecision Jacobian agrees entry for entry, so the layout is the same
    J_mp = sys.eval_jacobian(point)
    assert all(J[i, j] == J_mp[i, j] for i in range(2) for j in range(3))


def test_a_jacobian_with_one_row_keeps_its_entries():
    x, y, z = bertini.Variable("x"), bertini.Variable("y"), bertini.Variable("z")
    s = bertini.System()
    s.add_variable_group(bertini.VariableGroup([x, y, z]))
    s.add_functions([x * y * z])
    point = np.array([complex_mp(2), complex_mp(3), complex_mp(5)])
    J = np.atleast_2d(np.asarray(s.eval_jacobian(interval.box(point, 0))))
    assert J.shape == (1, 3)
    assert [J[0, j] == v for j, v in enumerate([15, 10, 6])] == [True] * 3
    F = s.eval(interval.box(point, 0))
    assert F.shape == (1,) and F[0] == 30


def test_a_box_in_any_layout_reaches_the_system_in_order():
    sys = two_by_three_system()
    point = np.array([complex_mp(2), complex_mp(3), complex_mp(5)])
    B = interval.box(point, "1e-3")
    expected = sys.eval(B)
    grid = np.empty((3, 3), dtype=C)
    grid[:, 1] = B                                     # the box as a column of a matrix
    padded = np.empty(7, dtype=C)
    padded[1::2] = B                                   # and strided through a longer array
    for name, view in {"a column": grid[:, 1], "a Fortran column": np.asfortranarray(grid)[:, 1],
                       "strided": padded[1::2], "reversed twice": B[::-1][::-1],
                       "read-only": np.lib.stride_tricks.as_strided(B, writeable=False)}.items():
        assert same_entries(sys.eval(view), expected), name
        assert same_entries(sys.eval_jacobian(view), sys.eval_jacobian(B)), name
    # reversed once is a different box: x and z trade places
    swapped = sys.eval(B[::-1])
    assert swapped[0].contains(complex_mp(13)) and not swapped[0].overlaps(expected[0])


def test_results_from_the_system_can_go_straight_back_in():
    """Eigen to numpy and numpy to Eigen in one loop: an output array is a valid input array."""
    sys = two_by_three_system()
    B = interval.box(np.array([complex_mp(2), complex_mp(3), complex_mp(5)]), "1e-3")
    J = sys.eval_jacobian(B)
    F = sys.eval(B)
    step = J.T @ F                                     # 3 entries, built by numpy from Eigen's output
    assert step.shape == (3,) and step.dtype == np.dtype(C)
    again = sys.eval(step)
    assert again.shape == (2,) and interval.is_finite(again).all()
    assert same_entries(native.at_working_precision(J, 30), J)
