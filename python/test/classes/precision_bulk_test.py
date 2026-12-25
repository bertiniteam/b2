"""The precision of numbers and of whole arrays: bertini.precision and bertini.at_precision (#119).

Each mp number carries its own precision.  ``bertini.precision(x)`` reads it (an array's is that
of its first entry); ``bertini.precision(x, n)`` rounds ``x`` itself, every entry, and returns
None, as ``x.precision = n`` does for one number; ``bertini.at_precision(x, n)`` returns a rounded
copy and leaves ``x`` alone.
"""

import numpy as np
import pytest

import bertini as pb
from bertini.multiprec import complex_mp, real_mp

# the autouse conftest fixture resets default precision to this baseline before each test
BASELINE = 30


def _complex_vec():
    return np.array([complex_mp('1'), complex_mp('2'), complex_mp('3')])


def _complex_mat():
    return np.array([[complex_mp('1'), complex_mp('2')],
                     [complex_mp('3'), complex_mp('4')]])


def test_get_precision_vector_and_matrix():
    assert pb.precision(_complex_vec()) == BASELINE
    assert pb.precision(_complex_mat()) == BASELINE
    assert pb.precision(np.array([real_mp('1'), real_mp('2')])) == BASELINE
    assert pb.precision(np.array([[real_mp('1'), real_mp('2')],
                                  [real_mp('3'), real_mp('4')]])) == BASELINE
    assert pb.precision(complex_mp('1')) == BASELINE


def test_at_precision_is_a_copy_and_leaves_the_original_alone():
    v = _complex_vec()
    w = pb.at_precision(v, 80)
    assert pb.precision(w) == 80          # the copy is rounded
    assert pb.precision(v) == BASELINE    # the original is untouched
    assert w.dtype == np.dtype(complex_mp)
    assert all(e.precision == 80 for e in w)


def test_precision_with_digits_changes_the_array_itself():
    v = _complex_vec()
    assert pb.precision(v, 80) is None
    assert all(e.precision == 80 for e in v)


def test_precision_with_digits_changes_a_matrix_itself_and_keeps_its_shape():
    M = _complex_mat()
    pb.precision(M, 100)
    assert M.shape == (2, 2)
    assert all(M[i, j].precision == 100 for i in range(2) for j in range(2))
    N = pb.at_precision(M, 40)
    assert N.shape == (2, 2) and pb.precision(N) == 40 and pb.precision(M) == 100


def test_precision_of_a_number_is_set_in_place_and_at_precision_copies_it():
    x = real_mp('0.1')
    y = pb.at_precision(x, 60)
    assert y.precision == 60 and x.precision == BASELINE
    assert pb.precision(x, 60) is None
    assert x.precision == 60


def test_rounding_down_rounds_once_as_the_number_setter_does():
    pb.default_precision(60)
    v = np.array([real_mp(1) / real_mp(3)])
    expected = real_mp(1) / real_mp(3)
    expected.precision = 20
    pb.precision(v, 20)
    assert v[0] == expected and v[0].precision == 20


def test_a_list_is_set_entry_by_entry_and_a_tuple_is_refused():
    values = [real_mp('1'), real_mp('2')]
    pb.precision(values, 45)
    assert all(e.precision == 45 for e in values)
    with pytest.raises(TypeError):
        pb.precision((real_mp('1'),), 45)


def test_an_empty_array_has_no_precision_to_read_but_can_be_set():
    empty = np.empty((0,), dtype=complex_mp)
    with pytest.raises(ValueError):
        pb.precision(empty)
    pb.precision(empty, 40)
    assert pb.at_precision(empty, 40).shape == (0,)


def test_round_trip_precision():
    v = _complex_vec()
    pb.precision(v, 90)
    pb.precision(v, BASELINE)
    assert pb.precision(v) == BASELINE


def test_top_level_and_submodule_are_the_same():
    # bertini.precision and bertini.at_precision are the hoisted bertini.multiprec functions
    assert pb.precision is pb.multiprec.precision
    assert pb.at_precision is pb.multiprec.at_precision


def test_max_precision_makes_a_solves_mixed_precision_solutions_alike():
    # a solve returns each solution at the precision of its endpoint (#656), so solutions can come
    # back at different precisions; max_precision and precision make them alike without losing digits
    low = np.array([real_mp('1'), real_mp('2')])
    high = pb.at_precision(np.array([real_mp('3'), real_mp('4')]), 70)
    points = [low, np.empty((0,), dtype=real_mp), high]
    assert pb.max_precision(points) == 70
    assert pb.max_precision(low) == BASELINE and pb.max_precision(real_mp('1')) == BASELINE
    pb.precision(points, pb.max_precision(points))
    assert all(e.precision == 70 for p in points for e in p)
    with pytest.raises(ValueError):
        pb.max_precision([])


def test_a_double_has_one_precision():
    # a double solve's points are doubles: they read 16, and keep it (#119)
    points = [np.array([1.5 + 2j, 0.5]), np.array([3.0, 4.0])]
    assert pb.precision(points[0]) == 16 and pb.max_precision(points) == 16
    assert pb.precision(1.5) == 16
    pb.precision(points, 16)
    assert pb.at_precision(points[1], 16) is not points[1]
    with pytest.raises(ValueError):
        pb.precision(points, 30)
    with pytest.raises(ValueError):
        pb.at_precision(1.5, 30)


def test_a_list_of_arrays_is_changed_in_place_not_replaced():
    a = np.array([real_mp('1'), real_mp('2')])
    values = [a, real_mp('3')]
    pb.precision(values, 45)
    assert values[0] is a and all(e.precision == 45 for e in a)
    assert values[1].precision == 45
