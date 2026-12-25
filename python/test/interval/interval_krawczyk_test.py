# This file is part of Bertini 2.
#
# python/test/interval/interval_krawczyk_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/interval/interval_krawczyk_test.py is distributed in the hope that it will be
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

"""The Krawczyk test from Python (bertiniteam/b2#412): ``bertini.interval.krawczyk``.

The theorem's content is tested in C++ (core/test/nag_algorithms/krawczyk.cpp).  These tests are
about the Python face: what comes back and in what types, what the wrapper accepts for the box,
the center and the matrix, and what it refuses and how.
"""

import numpy as np
import pytest

import bertini
from bertini import System, VariableGroup, complex_mp, real_mp, rational_mp
from bertini.symbolics import Variable
from bertini.interval import (real_iv_mp, complex_iv_mp, box, krawczyk,
                              KrawczykResult, KrawczykVerdict)
from bertini import interval
from bertini.tracking import SuccessCode


def rect(re_lower, re_upper, im_lower, im_upper):
    """A complex rectangle with the given bounds (floats, held exactly)."""
    return complex_iv_mp(real_iv_mp(real_mp(repr(re_lower)), real_mp(repr(re_upper))),
                         real_iv_mp(real_mp(repr(im_lower)), real_mp(repr(im_upper))))


def segment(lower, upper):
    """A real segment as a complex box: the imaginary part is exactly zero."""
    return complex_iv_mp(real_iv_mp(real_mp(repr(lower)), real_mp(repr(upper))))


def system_in(names, make_functions):
    variables = [Variable(name) for name in names]
    s = System()
    s.add_variable_group(VariableGroup(variables))
    s.add_functions(make_functions(*variables))
    return s


def square_minus_three():
    return system_in('x', lambda x: [x**2 - 3])


def circle_and_hyperbola():
    """Roots (1,2), (2,1), (-1,-2), (-2,-1), all regular."""
    return system_in('xy', lambda x, y: [x**2 + y**2 - 5, x * y - 2])


def holds(z, re, im=0):
    """Whether a complex interval certainly holds the number re + i im (ints or rational_mp)."""
    return bool(z.real.contains(re) and z.imag.contains(im))


def disjoint(a, b):
    return not all(interval.overlaps(a, b))


PLUS = [rect(1.7265625, 1.7421875, -0.0078125, 0.0078125)]
MINUS = [rect(-1.7421875, -1.7265625, -0.0078125, 0.0078125)]


# ---- what comes back ----

def test_the_two_roots_of_x_squared_minus_three_get_disjoint_certified_boxes():
    s = square_minus_three()
    at_plus, at_minus = krawczyk(s, PLUS), krawczyk(s, MINUS)
    assert at_plus.is_certified_unique_root and at_minus.is_certified_unique_root
    assert disjoint(np.array(PLUS), np.array(MINUS))
    assert disjoint(at_plus.image, at_minus.image)
    assert interval.contains(np.array(PLUS), at_plus.image).all()


def test_the_result_and_its_types():
    result = krawczyk(square_minus_three(), PLUS)
    assert isinstance(result, KrawczykResult)
    assert result.verdict == KrawczykVerdict.UniqueRoot
    assert isinstance(result.image, np.ndarray)
    assert result.image.dtype == np.dtype(complex_iv_mp)
    assert result.image.shape == (1,)
    assert isinstance(result.contraction_bound, real_mp)
    assert 0 < result.contraction_bound < 1
    assert result.code == SuccessCode.Success
    assert (result.is_certified_unique_root, result.is_certified_no_root, result.is_undecided) == (True, False, False)
    assert repr(result).startswith("KrawczykResult(verdict=UniqueRoot, contraction_bound=")


def test_the_three_verdicts_are_three_values():
    assert len({KrawczykVerdict.UniqueRoot, KrawczykVerdict.NoRoot, KrawczykVerdict.Undecided}) == 3
    assert interval.KrawczykVerdict is KrawczykVerdict


def test_a_box_far_from_every_root_is_certified_empty():
    s = square_minus_three()
    far = [rect(9.5, 10.5, -0.5, 0.5)]
    result = krawczyk(s, far)
    assert result.is_certified_no_root and not result.is_certified_unique_root and not result.is_undecided
    assert result.verdict == KrawczykVerdict.NoRoot
    assert disjoint(np.array(far), result.image)


def test_a_box_holding_both_roots_is_undecided():
    result = krawczyk(square_minus_three(), [rect(-2, 2.5, -0.5, 0.75)])
    assert result.is_undecided
    assert result.verdict == KrawczykVerdict.Undecided
    assert result.code == SuccessCode.Success


def test_a_double_root_is_undecided():
    s = system_in('x', lambda x: [x**2])
    result = krawczyk(s, [rect(-0.0078125, 0.015625, -0.015625, 0.0078125)])
    assert result.is_undecided
    assert holds(result.image[0], 0)


def test_four_roots_of_two_equations():
    s = circle_and_hyperbola()
    boxes = []
    for root in [(1, 2), (2, 1), (-1, -2), (-2, -1)]:
        b = np.array([rect(root[0] - 0.0078125, root[0] + 0.01171875, -0.009765625, 0.005859375),
                      rect(root[1] - 0.01171875, root[1] + 0.00390625, -0.00390625, 0.0078125)])
        result = krawczyk(s, b)
        assert result.is_certified_unique_root
        assert result.image.shape == (2,)
        assert holds(result.image[0], root[0]) and holds(result.image[1], root[1])
        boxes.append(b)
    for a in range(4):
        for b in range(a + 1, 4):
            assert disjoint(boxes[a], boxes[b])


def test_a_singular_jacobian_at_the_midpoint_is_reported():
    result = krawczyk(square_minus_three(), [rect(-2, 2, -1, 1)])
    assert result.is_undecided
    assert result.code == SuccessCode.MatrixSolveFailure
    assert result.image.shape == (0,)
    assert result.contraction_bound == real_mp("inf")


def test_a_box_that_is_not_finite_is_undecided():
    everything = complex_iv_mp(1) / complex_iv_mp(real_iv_mp(real_mp(-1), real_mp(1)))
    assert not everything.is_finite()
    result = krawczyk(square_minus_three(), [everything])
    assert result.is_undecided
    assert result.image.shape == (0,)


# ---- what the box may be ----

def test_the_box_may_be_a_list_or_an_array():
    s = square_minus_three()
    from_list = krawczyk(s, PLUS)
    from_array = krawczyk(s, np.array(PLUS))
    from_tuple = krawczyk(s, tuple(PLUS))
    assert from_list.is_certified_unique_root and from_array.is_certified_unique_root and from_tuple.is_certified_unique_root
    assert from_list.image[0].identical(from_array.image[0])
    assert from_list.image[0].identical(from_tuple.image[0])


def test_the_box_from_interval_box():
    s = square_minus_three()
    assert krawczyk(s, box([complex_mp("1.732", "0")], "1e-2")).is_certified_unique_root
    # one box, not in a list, for a system in one variable is not a box of the system
    with pytest.raises(TypeError, match="krawczyk tests a box"):
        krawczyk(s, box(complex_mp("1.732", "0"), "1e-2"))


def test_a_box_of_real_intervals_certifies_a_real_root_and_the_image_is_real():
    s = square_minus_three()
    for real_box in ([real_iv_mp(real_mp("1.71875"), real_mp("1.75"))],
                     np.array([real_iv_mp(real_mp("1.71875"), real_mp("1.75"))]),
                     [segment(1.71875, 1.75)]):
        result = krawczyk(s, real_box)
        assert result.is_certified_unique_root
        assert result.image[0].imag == 0


def test_a_box_of_two_variables_written_as_a_column_is_accepted():
    s = circle_and_hyperbola()
    column = np.array([[rect(0.9921875, 1.01171875, -0.009765625, 0.005859375)],
                       [rect(1.98828125, 2.00390625, -0.00390625, 0.0078125)]])
    assert column.shape == (2, 1)
    assert krawczyk(s, column).is_certified_unique_root


@pytest.mark.parametrize("not_a_box", [
    [1.7, ], [complex_mp("1.7", "0")], np.array([1.7]), np.array([complex_mp("1.7", "0")]), 1.7, "1.7", None,
], ids=["float list", "complex_mp list", "float array", "complex_mp array", "float", "str", "None"])
def test_a_box_that_is_not_made_of_intervals_is_refused(not_a_box):
    with pytest.raises(TypeError, match="krawczyk tests a box"):
        krawczyk(square_minus_three(), not_a_box)


def test_a_float_among_the_intervals_of_a_box_is_refused():
    with pytest.raises(TypeError, match="not a float"):
        krawczyk(circle_and_hyperbola(), [rect(0.9921875, 1.01171875, -0.009765625, 0.005859375), 2.0])


def test_a_square_array_of_intervals_is_not_a_box():
    grid = np.array([[PLUS[0], PLUS[0]], [PLUS[0], PLUS[0]]])
    with pytest.raises(TypeError, match="krawczyk tests a box"):
        krawczyk(circle_and_hyperbola(), grid)


# ---- the center and the matrix ----

def test_a_test_worked_by_hand():
    # f = x^2 - 3 on [1.5, 2], c = 1.75, Y = 1/4:  1 - Y * 2X = [0, 0.25],  K = [1.671875, 1.796875]
    result = krawczyk(square_minus_three(), [segment(1.5, 2)], center=[1.75], Y=[[0.25]])
    assert result.is_certified_unique_root
    assert real_mp("0.35355339") < result.contraction_bound < real_mp("0.35355340")
    assert result.image[0].real.contains(rational_mp("1671875/1000000"))
    assert result.image[0].real.contains(rational_mp("1796875/1000000"))
    assert result.image[0].real.rad < real_mp("0.0625001")


def test_containment_alone_does_not_certify():
    # Y = 1/16: the image [1.54296875, 1.94921875] is in [1.5, 2], and sqrt(2) * 0.8125 >= 1
    the_box = np.array([segment(1.5, 2)])
    result = krawczyk(square_minus_three(), the_box, center=[1.75], Y=[[0.0625]])
    assert interval.contains(the_box, result.image).all()
    assert real_mp("1.149") < result.contraction_bound < real_mp("1.15")
    assert result.is_undecided


@pytest.mark.parametrize("center, Y", [
    ([1.75], [[0.25]]),
    ((1.75,), ((0.25,),)),
    (np.array([1.75]), np.array([[0.25]])),
    ([complex_mp("1.75", "0")], [[complex_mp("0.25", "0")]]),
    ([real_mp("1.75")], [[real_mp("0.25")]]),
    (np.array([complex_mp("1.75", "0")]), np.array([[complex_mp("0.25", "0")]])),
    ([1.75 + 0j], [[0.25 + 0j]]),
    ([np.float64(1.75)], [[np.float32(0.25)]]),
    ([[1.75]], [[0.25]]),
    (np.array([[1.75]]), np.array([[0.25]])),
], ids=["floats", "tuples", "float arrays", "complex_mp", "real_mp", "complex_mp arrays", "complex",
        "numpy scalars", "center as a row", "center as a 1 by 1 array"])
def test_the_center_and_the_matrix_in_every_shape_a_caller_writes(center, Y):
    result = krawczyk(square_minus_three(), [segment(1.5, 2)], center=center, Y=Y)
    assert result.is_certified_unique_root
    assert real_mp("0.35355339") < result.contraction_bound < real_mp("0.35355340")


def test_an_integer_center_and_matrix_are_exact():
    # A = [1 2; 3 4] with its exact inverse: 1 - Y A is exactly zero and the image is the root itself
    s = system_in('xy', lambda x, y: [x + 2 * y - 5, 3 * x + 4 * y - 6])
    the_box = [rect(-4.5, -3.25, -0.5, 0.75), rect(4.25, 5, -0.25, 0.5)]
    result = krawczyk(s, the_box, center=[-4, 5], Y=[[-2, 1], [1.5, -0.5]])
    assert result.is_certified_unique_root
    assert result.contraction_bound == 0
    assert result.image[0] == -4
    assert result.image[1] == complex_mp("4.5", "0")


def test_integers_are_taken_exactly_whether_python_or_numpy():
    # x^2 - 4 on a box around 2, center the integer 2 and Y the reciprocal of the derivative there
    s = system_in('x', lambda x: [x**2 - 4])
    the_box = [rect(1.984375, 2.0234375, -0.01171875, 0.015625)]
    for two in (2, np.int64(2), np.int32(2)):
        result = krawczyk(s, the_box, center=[two], Y=[[0.25]])
        assert result.is_certified_unique_root
        assert holds(result.image[0], 2)
    # an integer past a machine word neither overflows nor wraps around: it is the number it is,
    # and as a center it is refused as outside the box
    with pytest.raises(RuntimeError, match="the center is not in the box"):
        krawczyk(s, the_box, center=[2**70 + 1], Y=[[0.25]])


def test_a_float_center_does_not_lower_the_precision_of_the_test():
    # f = x^2/3 - 4/3: the constants are enclosed at the working precision.  The box is at 80
    # digits and of radius 1e-50; the center and the matrix are plain floats, made at the default
    # precision, which is lower.
    from bertini.symbolics import Rational
    s = system_in('x', lambda x: [x**2 * Rational('1/3') - Rational('4/3')])
    the_box = interval.at_precision(box([complex_mp("2", "0")], "1e-50"), 80)
    assert the_box[0].precision == 80
    assert bertini.default_precision() < 80
    assert krawczyk(s, the_box).is_certified_unique_root
    result = krawczyk(s, the_box, center=[2.0], Y=[[0.75]])
    assert result.is_certified_unique_root
    assert result.image[0].real.rad < real_mp("1e-70")


def test_the_center_and_the_matrix_come_together():
    s = square_minus_three()
    with pytest.raises(TypeError, match="together, or neither"):
        krawczyk(s, PLUS, center=[1.734375])
    with pytest.raises(TypeError, match="together, or neither"):
        krawczyk(s, PLUS, Y=[[0.2890625]])


def test_a_center_that_is_not_one_dimensional_is_refused():
    two = circle_and_hyperbola()
    two_box = [rect(0.9375, 1.0625, -0.0625, 0.0625), rect(1.9375, 2.0625, -0.0625, 0.0625)]
    with pytest.raises(TypeError, match="the center is one-dimensional"):
        krawczyk(two, two_box, center=[[1, 2], [1, 2]], Y=[[-0.25, 0.5], [0.5, -0.25]])
    with pytest.raises(TypeError, match="the center is one-dimensional"):
        krawczyk(square_minus_three(), PLUS, center=1.734375, Y=[[0.2890625]])


@pytest.mark.parametrize("not_a_system", ["x^2 - 3", None, 3, [1, 2]], ids=["str", "None", "int", "list"])
def test_something_that_is_not_a_system_is_refused_in_a_sentence(not_a_system):
    with pytest.raises(TypeError, match="krawczyk tests a bertini.System, not a"):
        krawczyk(not_a_system, PLUS)
    with pytest.raises(TypeError, match="krawczyk tests a bertini.System, not a"):
        krawczyk(not_a_system, PLUS, center=[1.734375], Y=[[0.2890625]])


def test_a_matrix_that_is_not_two_dimensional_is_refused():
    s = square_minus_three()
    with pytest.raises(TypeError, match="two-dimensional"):
        krawczyk(s, PLUS, center=[1.734375], Y=[0.2890625])
    with pytest.raises(TypeError, match="two-dimensional"):
        krawczyk(s, PLUS, center=[1.734375], Y=0.2890625)


def test_a_bool_a_string_or_a_rational_is_not_a_point():
    s = square_minus_three()
    # a bool beside a float is still a bool, not the 1.0 numpy would make of it
    two = circle_and_hyperbola()
    two_box = [rect(0.9375, 1.0625, -0.0625, 0.0625), rect(1.9375, 2.0625, -0.0625, 0.0625)]
    with pytest.raises(TypeError, match="the center holds numbers, not a bool"):
        krawczyk(two, two_box, center=[True, 2.0], Y=[[-0.25, 0.5], [0.5, -0.25]])
    with pytest.raises(TypeError, match="the matrix Y holds numbers, not a bool"):
        krawczyk(two, two_box, center=[1, 2], Y=[[True, 0.5], [0.5, -0.25]])
    with pytest.raises(TypeError, match="the center holds numbers, not a bool"):
        krawczyk(s, PLUS, center=np.array([True]), Y=[[0.2890625]])
    with pytest.raises(TypeError, match="the center holds points"):
        krawczyk(s, PLUS, center=[rational_mp("111/64")], Y=[[0.2890625]])
    with pytest.raises(TypeError, match="not a bool"):
        krawczyk(s, PLUS, center=[True], Y=[[0.2890625]])
    with pytest.raises(TypeError, match="the matrix Y holds points"):
        krawczyk(s, PLUS, center=[1.734375], Y=[["0.2890625"]])


def test_sizes_that_do_not_match_are_refused():
    s = circle_and_hyperbola()
    the_box = [rect(0.9375, 1.0625, -0.0625, 0.0625), rect(1.9375, 2.0625, -0.0625, 0.0625)]
    Y = [[-0.25, 0.5], [0.5, -0.25]]
    with pytest.raises(RuntimeError, match="the box has 1 coordinates but the system has 2 variables"):
        krawczyk(s, the_box[:1])
    with pytest.raises(RuntimeError, match="the center has 1 coordinates but the box has 2"):
        krawczyk(s, the_box, center=[1], Y=Y)
    with pytest.raises(RuntimeError, match="the matrix Y is 1 by 1"):
        krawczyk(s, the_box, center=[1, 2], Y=[[1]])
    with pytest.raises(RuntimeError, match="the matrix Y is 2 by 3"):
        krawczyk(s, the_box, center=[1, 2], Y=[[1, 0, 0], [0, 1, 0]])


def test_a_center_outside_the_box_is_refused():
    with pytest.raises(RuntimeError, match="the center is not in the box"):
        krawczyk(square_minus_three(), [rect(1.5, 2, -0.25, 0.25)], center=[2.5], Y=[[0.25]])


def test_any_matrix_gives_a_sound_answer():
    # x^2 - 4 on a box holding the root 2 and not -2: never "no root", and the image holds 2
    s = system_in('x', lambda x: [x**2 - 4])
    the_box = [rect(1, 3.5, -0.75, 0.5)]
    for y in [0.25, -0.25, 1, 100, 0, 0.1875 + 0.3125j, -1j]:
        for c in [1, 2.25, 3.5, 2.25 - 0.75j, 1 + 0.5j]:
            result = krawczyk(s, the_box, center=[c], Y=[[y]])
            assert not result.is_certified_no_root
            assert holds(result.image[0], 2)


# ---- systems ----

def test_a_system_that_is_not_square_is_refused():
    tall = system_in('x', lambda x: [x**2 - 3, x**3 - 3 * x])
    with pytest.raises(RuntimeError, match="requires a SQUARE system"):
        krawczyk(tall, [rect(1.5, 2, -0.25, 0.25)])


def test_a_system_with_a_path_variable_is_refused():
    x, t = Variable('x'), Variable('t')
    s = System()
    s.add_variable_group(VariableGroup([x]))
    s.add_path_variable(t)
    s.add_function(x**2 - 3 * t)
    with pytest.raises(RuntimeError, match="path variable"):
        krawczyk(s, [rect(1.5, 2, -0.25, 0.25)])


def test_a_homogenized_and_patched_system_certifies_in_its_homogeneous_coordinates():
    s = square_minus_three()
    s.homogenize()
    s.auto_patch()
    # some root of the patched system: x = +-sqrt(3) h on the patch, found by Newton from a generic point
    root, code, _, _ = bertini.newton_refine(s, [complex_mp("0.6", "0.1"), complex_mp("0.9", "-0.2")], tolerance=1e-25)
    assert code == bertini.SuccessCode.Success
    result = krawczyk(s, box(root, "1e-10"))
    assert result.is_certified_unique_root
    assert not result.is_undecided_due_to_branch_cut
    # the two coordinates are h and x in some order, and x^2 = 3 h^2 for what is certified
    a, b = result.image
    assert holds(a * a - 3 * b * b, 0) or holds(b * b - 3 * a * a, 0)
    assert a.real.rad < real_mp("1e-15") and b.real.rad < real_mp("1e-15")


def test_a_randomized_system_certifies():
    over = system_in('xy', lambda x, y: [x**2 + y**2 - 5, x * y - 2, x + y - 3])
    squared = bertini.randomize(over)
    result = krawczyk(squared, [rect(0.998046875, 1.0029296875, -0.001953125, 0.0029296875),
                                rect(1.9970703125, 2.001953125, -0.0029296875, 0.001953125)])
    assert result.is_certified_unique_root
    assert holds(result.image[0], 1) and holds(result.image[1], 2)
    with pytest.raises(RuntimeError, match="requires a SQUARE system"):
        krawczyk(over, [rect(0.9375, 1.0625, -0.0625, 0.0625), rect(1.9375, 2.0625, -0.0625, 0.0625)])


def test_a_singular_point_certifies_on_its_deflated_system():
    # the double cone x^2 + y^2 - z^2 and its gradient, squared by fixed integer combinations
    def functions(x, y, z):
        f, fx, fy, fz = x**2 + y**2 - z**2, 2 * x, 2 * y, -2 * z
        return [1 * f + 2 * fx + 3 * fy + 5 * fz,
                7 * f + 11 * fx + 13 * fy + 17 * fz,
                19 * f + 23 * fx + 29 * fy + 31 * fz]
    s = system_in('xyz', functions)
    around = box([complex_mp("1e-7", "2e-7"), complex_mp("-2e-7", "1e-7"), complex_mp("5e-8", "-3e-7")], "1e-6")
    result = krawczyk(s, around)
    assert result.is_certified_unique_root
    assert all(holds(z, 0) for z in result.image)


# name of the function, a box around the root of f(x) = 1 that is clear of the function's cut, and
# a box across the cut
_cut_functions = [
    ("log", (2.703125, 2.734375, -0.015625, 0.015625), (-2.25, -1.75, -0.25, 0.25)),        # root e
    ("sqrt", (0.96875, 1.03125, -0.03125, 0.03125), (-2.25, -1.75, -0.25, 0.25)),           # root 1
    ("asin", (0.8359375, 0.84765625, -0.0078125, 0.0078125), (1.75, 2.25, -0.25, 0.25)),    # root sin 1
    ("acos", (0.53125, 0.546875, -0.0078125, 0.0078125), (1.75, 2.25, -0.25, 0.25)),        # root cos 1
    ("atan", (1.546875, 1.5703125, -0.0078125, 0.0078125), (-0.25, 0.25, 1.75, 2.25)),      # root tan 1
]


@pytest.mark.parametrize("name, clear, across", _cut_functions)
def test_a_function_with_a_branch_cut_certifies_its_root_away_from_the_cut(name, clear, across):
    function = getattr(bertini.symbolics, name)
    s = system_in('x', lambda x: [function(x) - 1])
    result = krawczyk(s, [rect(*clear)])
    assert not result.is_undecided_due_to_branch_cut
    assert result.is_certified_unique_root
    assert result.image[0].real.rad < real_mp("1e-2")


@pytest.mark.parametrize("name, clear, across", _cut_functions)
def test_a_box_across_a_branch_cut_is_undecided_and_says_so(name, clear, across):
    function = getattr(bertini.symbolics, name)
    s = system_in('x', lambda x: [function(x) - 1])
    result = krawczyk(s, [rect(*across)])
    assert result.is_undecided_due_to_branch_cut
    assert result.is_undecided and not result.is_certified_unique_root and not result.is_certified_no_root
    assert len(result.image) == 0
    assert result.code == bertini.SuccessCode.Success
    center = [complex((across[0] + across[1]) / 2, (across[2] + across[3]) / 2)]
    supplied = krawczyk(s, [rect(*across)], center=center, Y=[[1]])
    assert supplied.is_undecided_due_to_branch_cut and supplied.is_undecided


def test_a_box_that_touches_a_cut_at_an_edge_is_undecided_due_to_it_and_one_beside_it_is_not():
    s = system_in('x', lambda x: [bertini.symbolics.log(x) - 1])
    assert krawczyk(s, [rect(-2, -1, 0, 1)]).is_undecided_due_to_branch_cut          # the lower edge lies on the cut
    assert krawczyk(s, [rect(0, 1, -0.125, 0.125)]).is_undecided_due_to_branch_cut   # the branch point on the left edge
    assert not krawczyk(s, [rect(-2, -1, 0.5, 1)]).is_undecided_due_to_branch_cut
    assert not krawczyk(s, [rect(0.0625, 1, -4, 4)]).is_undecided_due_to_branch_cut


def test_polynomial_systems_are_never_undecided_due_to_a_branch_cut():
    assert not krawczyk(square_minus_three(), [rect(1.5, 2, -0.25, 0.25)]).is_undecided_due_to_branch_cut
    assert not krawczyk(square_minus_three(), [rect(-9, -8, -0.25, 0.25)]).is_undecided_due_to_branch_cut
    assert not krawczyk(circle_and_hyperbola(), [rect(-1, 1, -1, 1), rect(-1, 1, -1, 1)]).is_undecided_due_to_branch_cut


def test_the_false_certificate_the_cut_detection_prevents():
    """log(x) = i (pi + 1/1000) has no solution; around -1 the conditions of the test would hold."""
    s = system_in('x', lambda x: [bertini.symbolics.log(x) - complex_mp("0", "3.1425926535897932")])
    result = krawczyk(s, [rect(-1.0625, -0.9375, -0.0625, 0.0625)], center=[-1], Y=[[-1]])
    assert result.is_undecided_due_to_branch_cut and result.is_undecided
    assert krawczyk(s, [rect(-1.0625, -0.9375, -0.0625, 0.0625)]).is_undecided_due_to_branch_cut


def test_an_integer_power_written_as_a_rational_is_an_integer_power():
    # x**Rational('2/1') builds the IntegerPower x**2 (#639), which has no cut: both roots certify
    from bertini.symbolics import Rational
    s = system_in('x', lambda x: [x**Rational('2/1') - 4])
    for root, box in ((2, rect(1.984375, 2.0234375, -0.01171875, 0.015625)),
                      (-2, rect(-2.0234375, -1.984375, -0.01171875, 0.015625))):
        result = krawczyk(s, [box])
        assert result.is_certified_unique_root and holds(result.image[0], root)


def test_a_general_power_with_an_integer_exponent_certifies_away_from_the_negative_reals():
    # a Power node made as such is taken through the logarithm, so its root at -2 sits on the cut
    from bertini.symbolics import Power, Rational
    s = system_in('x', lambda x: [Power(x, Rational('2/1')) - 4])
    result = krawczyk(s, [rect(1.984375, 2.0234375, -0.01171875, 0.015625)])
    assert result.is_certified_unique_root and holds(result.image[0], 2)
    assert krawczyk(s, [rect(-2.0234375, -1.984375, -0.01171875, 0.015625)]).is_undecided_due_to_branch_cut


def test_a_fractional_power_certifies_away_from_its_cut_and_an_integer_power_has_none():
    from bertini.symbolics import Rational
    half = system_in('x', lambda x: [x**Rational('1/2') - 2])
    result = krawczyk(half, [rect(3.9375, 4.0625, -0.0625, 0.0625)])
    assert result.is_certified_unique_root and holds(result.image[0], 4)
    assert krawczyk(half, [rect(-4.0625, -3.9375, -0.0625, 0.0625)]).is_undecided_due_to_branch_cut
    cube = system_in('x', lambda x: [x**3 + 8])
    result = krawczyk(cube, [rect(-2.01171875, -1.9921875, -0.005859375, 0.009765625)])
    assert result.is_certified_unique_root and not result.is_undecided_due_to_branch_cut


def test_exponential_and_quotient_systems_certify():
    exponential = system_in('x', lambda x: [bertini.symbolics.exp(x) - 2])
    result = krawczyk(exponential, [rect(0.6875, 0.703125, -0.0078125, 0.0078125)])
    assert result.is_certified_unique_root
    assert result.image[0].real.lower < real_mp("0.693147180559945309417232121458")
    assert result.image[0].real.upper > real_mp("0.693147180559945309417232121459")
    quotient = system_in('x', lambda x: [1 / x - 2])
    assert krawczyk(quotient, [rect(0.4921875, 0.50390625, -0.00390625, 0.0078125)]).is_certified_unique_root
    assert krawczyk(quotient, [rect(-0.25, 0.75, -0.25, 0.25)]).is_undecided      # the pole is in the box


def test_a_transcendental_system():
    s = system_in('x', lambda x: [bertini.symbolics.sin(x)])
    result = krawczyk(s, [rect(3.125, 3.15625, -0.015625, 0.015625)])
    assert result.is_certified_unique_root
    # pi lies between these two decimals, so an interval reaching below one and above the other holds it
    assert result.image[0].real.lower < real_mp("3.14159265358979323846264338327")
    assert result.image[0].real.upper > real_mp("3.14159265358979323846264338328")
    assert result.image[0].real.rad < real_mp("1e-3")


# ---- sameness ----

def test_an_image_inside_another_certified_box_means_the_same_root():
    s = square_minus_three()
    one = np.array([rect(1.7265625, 1.734375, -0.00390625, 0.00390625)])
    other = np.array([rect(1.73046875, 1.7421875, -0.0078125, 0.001953125)])
    at_one, at_other = krawczyk(s, one), krawczyk(s, other)
    assert at_one.is_certified_unique_root and at_other.is_certified_unique_root
    assert interval.contains(other, at_one.image).all()
    assert interval.contains(one, at_other.image).all()


# ---- precision ----

@pytest.mark.parametrize("precision", [30, 50, 80], indirect=True)
def test_the_test_runs_at_the_precision_of_the_box(precision):
    s = square_minus_three()
    root, code, achieved, _ = bertini.newton_refine(s, [complex_mp("1.7", "0")], tolerance=10.0 ** (5 - precision))
    assert code == SuccessCode.Success
    radius = "1e-%d" % (precision - 12)
    result = krawczyk(s, box(root, radius))
    assert result.is_certified_unique_root
    assert result.image[0].precision == precision
    assert result.image[0].real.rad < real_mp("1e-%d" % (precision - 8))


def test_new_numbers_are_at_the_callers_precision_after_a_test_at_another_precision():
    s = square_minus_three()
    before = bertini.default_precision()
    high = interval.at_precision(np.array(PLUS), before + 40)
    result = krawczyk(s, high)
    assert result.is_certified_unique_root
    assert result.image[0].precision == before + 40
    assert complex_mp("1.5", "0").precision == before
    assert bertini.default_precision() == before


def test_a_system_first_compiled_by_the_test_leaves_the_precision_alone():
    # A system that has never been evaluated is compiled by its first use.  Whether that first use
    # is a test at the precision in force or at another, with the matrix computed or supplied, the
    # default precision and the precision of new numbers are as they were.
    before = bertini.default_precision()
    high = interval.at_precision(np.array(PLUS), before + 40)
    for the_box in (PLUS, high):
        assert krawczyk(square_minus_three(), the_box).is_certified_unique_root
        assert (bertini.default_precision(), complex_mp("1.5", "0").precision) == (before, before)
        krawczyk(square_minus_three(), the_box, center=[1.734375], Y=[[0.2890625]])
        assert (bertini.default_precision(), complex_mp("1.5", "0").precision) == (before, before)


def test_the_same_test_twice_gives_the_same_box_bit_for_bit():
    s = circle_and_hyperbola()
    the_box = [rect(0.9921875, 1.01171875, -0.009765625, 0.005859375),
               rect(1.98828125, 2.00390625, -0.00390625, 0.0078125)]
    first = krawczyk(s, the_box)
    bertini.newton_refine(s, [complex_mp("1.001", "0"), complex_mp("1.999", "0")])
    krawczyk(s, [rect(2.9375, 3.0625, -0.0625, 0.0625), rect(0.4375, 0.5625, -0.0625, 0.0625)])
    second = krawczyk(s, the_box)
    assert first.verdict == second.verdict
    assert first.contraction_bound == second.contraction_bound
    assert all(a.identical(b) for a, b in zip(first.image, second.image))
