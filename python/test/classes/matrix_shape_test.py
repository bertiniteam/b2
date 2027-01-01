#This file is part of Bertini 2.
#
#python/test/classes/matrix_shape_test.py is free software: you can redistribute it and/or modify
#it under the terms of the GNU General Public License as published by
#the Free Software Foundation, either version 3 of the License, or
#(at your option) any later version.
#
#python/test/classes/matrix_shape_test.py is distributed in the hope that it will be useful,
#but WITHOUT ANY WARRANTY; without even the implied warranty of
#MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#GNU General Public License for more details.
#
#You should have received a copy of the GNU General Public License
#along with python/test/classes/matrix_shape_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
# Copyright(C) Bertini2 Development Team
#
# See <http://www.gnu.org/licenses/> for a copy of the license,
# as well as COPYING.  Bertini2 is provided with permitted
# additional terms in the b2/licenses/ directory.

"""A matrix comes back from C++ as a 2-D array whatever its size, a vector as a 1-D one (#566,
ADR-0104); and eval_jacobian / eval_time_derivative take the points eval takes (#556).

eigenpy's own converter flattens a matrix with exactly one row or exactly one column, so the
Jacobian of one function in three variables and that of three functions in one variable both came
back with shape (3,).  b2 converts matrices itself."""

import numpy as np
import pytest

import bertini as pb
from bertini.multiprec import complex_mp, real_mp
from bertini.interval import complex_iv_mp


def _system(functions, variables, path_variable=None):
    s = pb.System()
    s.add_variable_group(pb.VariableGroup(list(variables)))
    if path_variable is not None:
        s.add_path_variable(path_variable)
    s.add_functions(functions)
    return s


# A point of each kind eval_jacobian takes: double, multiprecision, and an interval box.
POINT_KINDS = {
    "complex128": lambda values: np.array(values, dtype=complex),
    "complex_mp": lambda values: np.array([complex_mp(v) for v in values], dtype=complex_mp),
    "complex_iv_mp": lambda values: np.array([complex_iv_mp(complex_mp(v)) for v in values]),
}


def _time(kind, value):
    return {"complex128": complex(value),
            "complex_mp": complex_mp(value),
            "complex_iv_mp": complex_iv_mp(complex_mp(value))}[kind]


def _expected_dtype(kind):
    return np.dtype({"complex128": complex, "complex_mp": complex_mp, "complex_iv_mp": complex_iv_mp}[kind])


def _shaped_systems():
    x, y, z = pb.Variable('x'), pb.Variable('y'), pb.Variable('z')
    return [
        # (functions, variables, the Jacobian's shape)
        ([x * y * z], (x, y, z), (1, 3)),                 # one row
        ([x**2, 3 * x, x - 1], (x,), (3, 1)),             # one column
        ([x**2], (x,), (1, 1)),
        ([x * y, x + y], (x, y), (2, 2)),
        ([x * y, x + y, x - y], (x, y), (3, 2)),
        ([x * y * z, x + y + z], (x, y, z), (2, 3)),
    ]


@pytest.mark.parametrize("kind", POINT_KINDS)
@pytest.mark.parametrize("case", range(len(_shaped_systems())))
def test_a_jacobian_has_one_row_per_function_and_one_column_per_variable(kind, case):
    functions, variables, shape = _shaped_systems()[case]
    s = _system(functions, variables)
    point = POINT_KINDS[kind]([2, 3, 4][:len(variables)])

    J = s.eval_jacobian(point)
    assert J.shape == shape
    assert J.dtype == _expected_dtype(kind)

    values = s.eval(point)                               # a vector stays a vector
    assert values.shape == (len(functions),)


@pytest.mark.parametrize("kind", POINT_KINDS)
def test_the_one_row_and_the_one_column_jacobian_are_not_each_others_transpose(kind):
    """The case np.atleast_2d got wrong: three functions of x is a column, not a row."""
    x = pb.Variable('x')
    s = _system([x**2, 3 * x, x - 1], (x,))
    J = s.eval_jacobian(POINT_KINDS[kind]([2]))
    expected = [4, 3, 1]                                 # d/dx of x^2, 3x, x - 1 at x = 2
    for i, e in enumerate(expected):
        entry = J[i, 0]
        if kind == "complex_iv_mp":
            assert entry.contains(complex_mp(e))
        else:
            assert abs(complex(entry) - e) < 1e-12


@pytest.mark.parametrize("kind", POINT_KINDS)
def test_a_jacobian_with_a_path_variable_keeps_its_shape(kind):
    x, y, t = pb.Variable('x'), pb.Variable('y'), pb.Variable('t')
    h = _system([(x**2 + y**2 - 1) * (1 - t) + (x - y) * t], (x, y), path_variable=t)
    point, time = POINT_KINDS[kind]([2, 3]), _time(kind, "0.5")
    assert h.eval_jacobian(point, time).shape == (1, 2)
    assert h.eval(point, time).shape == (1,)
    assert h.eval_time_derivative(point, time).shape == (1,)


def test_a_jacobian_at_the_values_already_set_keeps_its_shape():
    x, y, z = pb.Variable('x'), pb.Variable('y'), pb.Variable('z')
    s = _system([x * y * z], (x, y, z))
    s.eval(POINT_KINDS["complex_mp"]([2, 3, 4]))
    assert s.eval_jacobian().shape == (1, 3)


# ---- #556: eval_jacobian and eval_time_derivative take what eval takes ----

def test_eval_jacobian_and_eval_time_derivative_take_an_object_array_of_complex_mp():
    """The reproduction of #556, which raised Boost.Python's ArgumentError."""
    x, t = pb.Variable('x'), pb.Variable('t')
    h = _system([(x**2 - 1) * (1 - t) + (x**2 - 4) * t], (x,), path_variable=t)
    point = np.array([complex_mp(2)], dtype=object)
    time = complex_mp(real_mp('0.5'))

    assert complex(h.eval(point, time)[0]) == 1.5
    assert complex(h.eval_jacobian(point, time)[0, 0]) == 4
    assert complex(h.eval_time_derivative(point, time)[0]) == -3

    a, b = pb.Variable('a'), pb.Variable('b')
    s = _system([a**2 + b**2 - 1], (a, b))
    q = np.array([complex_mp(1), complex_mp(0)], dtype=object)
    assert complex(s.eval(q)[0]) == 0
    J = s.eval_jacobian(q)
    assert J.shape == (1, 2)
    assert [complex(J[0, j]) for j in range(2)] == [2, 0]


def test_eval_jacobian_takes_a_list_of_complex_mp():
    a, b = pb.Variable('a'), pb.Variable('b')
    s = _system([a * b, a - b], (a, b))
    J = s.eval_jacobian([complex_mp(2), complex_mp(3)])
    assert J.shape == (2, 2)
    assert [[complex(J[i, j]) for j in range(2)] for i in range(2)] == [[3, 2], [1, -1]]


# ---- every other matrix the bindings return ----

@pytest.mark.parametrize("shape", [(3,), (1,), (1, 3), (3, 1), (1, 1), (2, 3)])
def test_a_multiprecision_array_through_precision_keeps_its_shape(shape):
    for scalar in (complex_mp, real_mp):
        m = np.array([scalar(i) for i in range(int(np.prod(shape)))], dtype=scalar).reshape(shape)
        back = pb.multiprec.at_precision(m, 50)
        assert back.shape == shape
        assert pb.multiprec.precision(back) == 50


@pytest.mark.parametrize("shape", [(1, 3), (3, 1), (1, 1)])
def test_a_random_orthonormal_matrix_has_the_shape_asked_for(shape):
    assert pb.random.complex_orthonormal(*shape).shape == shape


def test_the_coefficients_of_a_one_form_slice_are_a_row():
    x, y = pb.Variable('x'), pb.Variable('y')
    coefficients = pb.Slice.from_coefficients([[2, 3, 1]], [x, y]).coefficients()
    assert coefficients.shape == (1, 3)


def _track_one_variable(collector):
    from bertini.tracking import amp_config_from
    y, t = pb.Variable('y'), pb.Variable('t')
    homotopy = _system([y - t], (y,), path_variable=t)
    tracker = pb.AMPTracker(homotopy)
    tracker.setup(pb.Predictor.Euler, 1e-5, 1e5, pb.tracking.SteppingConfig(), pb.tracking.NewtonConfig())
    tracker.precision_setup(amp_config_from(homotopy))
    tracker.add_observer(collector)
    end = np.zeros(1, dtype=complex_mp)
    tracker.track_path(end, complex_mp(1), complex_mp(0), np.array([complex_mp(1)]))
    tracker.remove_observer(collector)


def test_the_path_data_of_a_one_variable_path_is_a_column_per_coordinate():
    collector = pb.tracking.observers.amp.PathDataCollector(tangents=True)
    _track_one_variable(collector)
    n = len(collector)
    assert n > 1
    # the native methods, under the Python class's
    native = pb.tracking.observers.amp.PathDataCollector.__mro__[1]
    assert native.points(collector).shape == (n, 1)
    assert native.tangents(collector).shape == (n, 1)
    assert native.diagnostics(collector).shape == (n, 4)
    assert collector.points().shape == (n, 1)
    assert collector.tangents().shape == (n, 1)
    assert collector.diagnostics().shape == (n, 4)


def test_an_empty_path_data_collector_has_empty_matrices():
    collector = pb.tracking.observers.amp.PathDataCollector()
    assert collector.points().shape == (0, 0)
    assert collector.tangents().shape == (0, 0)
    assert collector.diagnostics().shape == (0, 4)


@pytest.mark.parametrize("scalar", [complex_mp, real_mp])
def test_a_decomposition_solves_a_vector_to_a_vector_and_a_matrix_to_a_matrix(scalar):
    """eigenpy binds solve() for a matrix right-hand side and takes a 1-D b for one column; the
    wrapper in bertini.linalg gives a 1-D x for a 1-D b, as numpy.linalg.solve does."""
    A = np.array([[scalar(2), scalar(1)], [scalar(1), scalar(3)]], dtype=scalar)
    b = np.array([scalar(3), scalar(5)], dtype=scalar)
    for decomposition in (pb.linalg.lu(A), pb.linalg.qr(A), pb.linalg.svd(A)):
        assert decomposition.solve(b).shape == (2,)
        assert decomposition.solve(b.reshape(2, 1)).shape == (2, 1)
        B = np.array([[scalar(1), scalar(0), scalar(2)], [scalar(0), scalar(1), scalar(4)]], dtype=scalar)
        assert decomposition.solve(B).shape == (2, 3)
    assert pb.linalg.lu(A).inverse().shape == (2, 2)
    one_row = np.array([[scalar(3), scalar(4)]], dtype=scalar)
    assert pb.linalg.svd(one_row).matrixV().shape[0] == 2
    assert pb.linalg.svd(one_row).matrixU().shape == (1, 1)


def test_a_randomization_to_one_function_has_a_one_row_matrix():
    x, y = pb.Variable('x'), pb.Variable('y')
    s = _system([x**2 - 1, y**2 - 1, x * y - 1], (x, y))
    assert s.randomize(codimension=1).randomization_matrix().shape == (1, 3)
