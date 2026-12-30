# This file is part of Bertini 2.
#
# python/test/classes/parameter_homotopy_of_a_family_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/parameter_homotopy_of_a_family_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/classes/parameter_homotopy_of_a_family_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The homotopy between two members of a family, from Python: making one, giving it its start and target,
what is held and what moves, what is refused, and a path tracked along one."""

from fractions import Fraction

import numpy as np
import pytest

import bertini
from bertini import nag_algorithm


class Sliced:
    """A quadric surface in three variables with a slice of two linear forms, named L."""

    def __init__(self):
        self.x, self.y, self.z = bertini.variables(['x', 'y', 'z'])
        self.variables = [self.x, self.y, self.z]
        self.witness_slice = bertini.Slice.from_coefficients(
            [[Fraction(1, 3), Fraction(6, 5), Fraction(-2, 3), Fraction(1, 2)],
             [Fraction(-9, 8), Fraction(2, 5), Fraction(4, 5), Fraction(-3, 7)]], self.variables)
        self.another_linear = bertini.Slice.from_coefficients(
            [[Fraction(-2, 7), Fraction(3, 4), Fraction(13, 11), Fraction(8, 9)]], self.variables)
        self.far_slice = bertini.Slice.from_coefficients(
            [[Fraction(7, 8), Fraction(-1, 2), Fraction(2, 9), Fraction(-5, 6)],
             [Fraction(1, 6), Fraction(11, 9), Fraction(-3, 4), Fraction(5, 7)]], self.variables)
        self.family = bertini.System().add_variable_group(self.variables).add_function(
            self.x**2 + self.y*self.z - 2*self.x + 3).add(self.witness_slice, name='L')
        self.L = self.family.slices.L


@pytest.fixture
def sliced():
    return Sliced()


class WithSymbols:
    """A family in two parameter symbols, one of which enters nonlinearly."""

    def __init__(self):
        self.x, self.y, self.a, self.b = bertini.variables(['x', 'y', 'a', 'b'])
        self.family = (bertini.System().add_variable_group([self.x, self.y]).add_parameters([self.a, self.b])
                       .add_function(self.x**2 + self.a*self.y - self.b**2)
                       .add_function(self.a*self.x*self.y + self.b - 1))
        self.start = {self.a: Fraction(3, 7), self.b: Fraction(-5, 4)}
        self.target = {self.a: Fraction(8, 9), self.b: Fraction(2, 11)}


@pytest.fixture
def symbols():
    return WithSymbols()


POINT3 = np.array([complex(0.71, -0.33), complex(-1.27, 0.58), complex(0.46, 0.95)])
POINT2 = np.array([complex(0.71, -0.33), complex(-1.27, 0.58)])


def coefficients(a_slice):
    return np.asarray(a_slice.coefficients())


# ---- making one ----

def test_a_family_has_a_parameter_homotopy_with_no_start_and_target_yet(sliced):
    homotopy = bertini.parameter_homotopy(sliced.family, gamma='none', projectivize=False)
    assert isinstance(homotopy, bertini.ParameterHomotopy)
    assert homotopy.gamma == 'none'
    assert not homotopy.is_projectivized
    assert not homotopy.has_start_and_target() and not homotopy.has_every_value()
    assert homotopy.family.content_digest() == sliced.family.content_digest()
    assert homotopy.system.have_path_variable()
    assert repr(homotopy) == "<parameter homotopy of a family with 1 slice, gamma none, as given: no start and target yet>"
    with pytest.raises(bertini.InvalidOperation, match="has no start and target yet"):
        homotopy.system.eval(POINT3, 0.5)
    with pytest.raises(bertini.InvalidOperation, match="no start and target yet"):
        homotopy.moving_parameters()


def test_gamma_is_always_said_and_says_what_it_is(sliced):
    with pytest.raises(TypeError, match="parameter_homotopy needs a gamma, and has no default"):
        bertini.parameter_homotopy(sliced.family)
    assert bertini.parameter_homotopy(sliced.family, gamma='random').gamma == 'random'
    assert bertini.parameter_homotopy(sliced.family, gamma=1).gamma == 'none'
    stated = bertini.parameter_homotopy(sliced.family, gamma=Fraction(3, 5))
    assert str(stated.gamma) == '3/5'
    with pytest.raises(TypeError, match="True or False"):
        bertini.parameter_homotopy(sliced.family, gamma='none', projectivize='no')


def test_projectivized_is_the_default_and_leaves_the_family_alone(sliced):
    homotopy = bertini.parameter_homotopy(sliced.family, gamma='none')
    assert homotopy.is_projectivized
    assert homotopy.system.num_variables() == 4 and homotopy.system.is_homogeneous()
    assert not sliced.family.is_homogeneous() and sliced.family.num_variables() == 3
    assert "projectivized" in repr(homotopy)


def test_a_family_that_cannot_be_projectivized_says_so():
    x, y, a = bertini.variables(['x', 'y', 'a'])
    family = (bertini.System().add_variable_group([x, y]).add_parameter(a)
              .add_function(bertini.exp(x) + a*y).add_function(x*y - a))
    with pytest.raises(bertini.UnsuitableSystem, match="cannot be projectivized"):
        bertini.parameter_homotopy(family, gamma='none')
    assert bertini.parameter_homotopy(family, gamma='none', projectivize=False).system.num_variables() == 2


# ---- its start and target ----

def test_with_no_gamma_it_is_the_start_member_at_one_and_the_target_member_at_zero(sliced):
    L = sliced.L
    one_path = bertini.parameter_homotopy(sliced.family, gamma='none', projectivize=False).specialize(
        start={L: sliced.witness_slice}, target={L: sliced.far_slice})
    assert one_path.has_start_and_target() and one_path.has_every_value()
    at_start = sliced.family.specialize({L: sliced.witness_slice}).eval(POINT3)
    at_target = sliced.family.specialize({L: sliced.far_slice}).eval(POINT3)
    assert np.allclose(one_path.system.eval(POINT3, 1.0), at_start, rtol=0, atol=1e-14)
    assert np.allclose(one_path.system.eval(POINT3, 0.0), at_target, rtol=0, atol=1e-14)
    # the homotopy it was made from still has no start and target
    assert str(one_path.moving_parameters()) == "moving: rows 0, 1 of the slice 'L'"


def test_a_symbol_follows_its_curve_and_the_other_is_held(symbols):
    homotopy = bertini.parameter_homotopy(symbols.family, gamma='none', projectivize=False)
    one_path = homotopy.specialize(start=symbols.start, target={symbols.b: symbols.target[symbols.b]})
    moving = one_path.moving_parameters()
    assert [s.name for s in moving.symbols] == ['b'] and moving.rows_of_slices == {}
    assert repr(moving) == "moving: b"

    t = 0.3
    b_here = Fraction(3, 10)*symbols.start[symbols.b] + Fraction(7, 10)*symbols.target[symbols.b]
    member = symbols.family.specialize({symbols.a: symbols.start[symbols.a], symbols.b: b_here})
    assert np.allclose(one_path.system.eval(POINT2, t), member.eval(POINT2), rtol=0, atol=1e-13)


def test_the_start_and_target_parameters_state_every_parameter(symbols):
    homotopy = bertini.parameter_homotopy(symbols.family, gamma='none', projectivize=False)
    one_path = homotopy.specialize(start=symbols.start, target={symbols.b: symbols.target[symbols.b]})
    a, b = symbols.a, symbols.b
    assert str(one_path.start_parameters[a]) == '3/7' and str(one_path.start_parameters[b]) == '-5/4'
    assert str(one_path.target_parameters[a]) == '3/7'          # not named by the target, so held
    assert str(one_path.target_parameters[b]) == '2/11'
    with pytest.raises(bertini.InvalidOperation, match="no start and target yet"):
        homotopy.start_parameters


def test_the_start_and_target_systems_are_the_homotopy_at_one_and_at_zero(sliced):
    L = sliced.L
    one_path = bertini.parameter_homotopy(sliced.family, gamma='none').specialize(
        start={L: sliced.witness_slice}, target={L: sliced.far_slice})
    lifted = one_path.target_system.homogenize_point(POINT3)
    assert not one_path.target_system.have_path_variable()
    assert np.allclose(one_path.system.eval(lifted, 0.0), one_path.target_system.eval(lifted), rtol=0, atol=1e-14)
    assert np.allclose(one_path.system.eval(lifted, 1.0), one_path.start_system.eval(lifted), rtol=0, atol=1e-14)
    assert (coefficients(one_path.target_parameters[L]) == coefficients(sliced.far_slice)).all()


def test_naming_a_row_and_stating_the_whole_slice_are_one_homotopy(sliced):
    L = sliced.L
    homotopy = bertini.parameter_homotopy(sliced.family, gamma='none', projectivize=False)
    whole_target = sliced.witness_slice[:1] & sliced.another_linear
    by_the_row = homotopy.specialize(start={L: sliced.witness_slice}, target={L[-1]: sliced.another_linear})
    by_a_range = homotopy.specialize(start={L: sliced.witness_slice}, target={L[1:]: sliced.another_linear})
    by_the_whole = homotopy.specialize(start={L: sliced.witness_slice}, target={L: whole_target})
    assert by_the_row.system.content_digest() == by_the_whole.system.content_digest()
    assert by_a_range.system.content_digest() == by_the_whole.system.content_digest()

    moving = by_the_row.moving_parameters()
    assert moving.symbols == [] and moving.rows_of_slices == {L: [1]}
    assert str(moving) == "moving: row 1 of the slice 'L'"

    # the held row is the family's row at every time, exactly
    in_the_family = sliced.family.eval(POINT3)
    for t in (1.0, 0.52, 0.0):
        assert by_the_row.system.eval(POINT3, t)[1] == in_the_family[1]


def test_rows_of_a_slice_are_named_by_indexing_its_handle(sliced):
    L = sliced.L
    last = L[-1]
    assert isinstance(last, bertini.SliceValuedParameter)
    assert last.is_part() and last.part_rows() == [1] and last.dimension() == 1
    assert repr(last) == "<row 1 of slice-valued parameter L: 1 linear form in x, y, z>"
    assert last == L[1] and last == L[1:] and last != L and last.whole() == L
    assert hash(last) == hash(L[1:]) and {last: 'kept'}[L[1]] == 'kept'
    assert L[[1, 0]].part_rows() == [1, 0]
    assert np.array_equal(coefficients(last.value), coefficients(sliced.witness_slice[1]))
    with pytest.raises(IndexError):
        L[2]
    with pytest.raises(TypeError, match="already to some rows"):
        last[0]
    with pytest.raises(TypeError):
        iter(L)

    # a row is given another value in a member of the family, too
    member = sliced.family.specialize({L[0]: sliced.another_linear})
    assert np.array_equal(coefficients(member.slices.L.value),
                          coefficients(sliced.another_linear & sliced.witness_slice[1]))


# ---- what is refused ----

def test_the_start_states_everything_and_nothing_moving_is_refused(sliced, symbols):
    L = sliced.L
    homotopy = bertini.parameter_homotopy(sliced.family, gamma='none', projectivize=False)
    start = {L: sliced.witness_slice}
    with pytest.raises(bertini.InvalidArgument, match="nothing moves"):
        homotopy.specialize(start=start, target={})
    with pytest.raises(bertini.InvalidArgument, match="nothing moves"):
        homotopy.specialize(start=start, target={L: sliced.witness_slice})
    with pytest.raises(bertini.InvalidArgument, match="it has none for the slice 'L'"):
        homotopy.specialize(start={}, target={L: sliced.far_slice})
    with pytest.raises(bertini.InvalidArgument, match="the start gives each slice whole"):
        homotopy.specialize(start={L[0]: sliced.another_linear}, target={L: sliced.far_slice})
    with pytest.raises(bertini.InvalidArgument, match="the target gives one of 1"):
        homotopy.specialize(start=start, target={L: sliced.another_linear})
    with pytest.raises(TypeError, match="is a dict of values keyed by the parameters"):
        homotopy.specialize(start=sliced.witness_slice, target={L: sliced.far_slice})
    with pytest.raises(TypeError, match="Key the value by the system's slice"):
        homotopy.specialize(start={sliced.witness_slice: sliced.witness_slice}, target={L: sliced.far_slice})

    of_symbols = bertini.parameter_homotopy(symbols.family, gamma='none', projectivize=False)
    with pytest.raises(bertini.InvalidArgument, match="it has none for 'b'"):
        of_symbols.specialize(start={symbols.a: 2}, target=symbols.target)
    with pytest.raises(bertini.InvalidArgument, match="nothing moves"):
        of_symbols.specialize(start=symbols.start, target=dict(symbols.start))


def test_a_family_needs_parameters_that_its_functions_mention():
    x, y, a, unused = bertini.variables(['x', 'y', 'a', 'unused'])
    plain = bertini.System().add_variable_group([x, y]).add_function(x**2 + y)
    with pytest.raises(bertini.InvalidArgument, match="no parameters and no slices"):
        bertini.parameter_homotopy(plain, gamma='none', projectivize=False)
    family = (bertini.System().add_variable_group([x, y]).add_parameters([a, unused]).add_function(x**2 + a*y))
    with pytest.raises(bertini.InvalidArgument, match="no function of this system mentions the parameter 'unused'"):
        bertini.parameter_homotopy(family, gamma='none', projectivize=False)


# ---- a random gamma is a value ----

def test_a_random_gamma_is_given_with_the_start_and_target(sliced):
    L = sliced.L
    homotopy = bertini.parameter_homotopy(sliced.family, gamma='random', projectivize=False)
    start_and_target = dict(start={L: sliced.witness_slice}, target={L: sliced.far_slice})
    without = homotopy.specialize(**start_and_target)
    assert without.has_start_and_target() and not without.has_every_value()
    with pytest.raises(bertini.InvalidOperation, match="has no gamma yet"):
        without.system.eval(POINT3, 0.5)

    gamma = bertini.multiprec.complex_mp('0.6', '0.8')
    drawn = homotopy.specialize(gamma=gamma, **start_and_target)
    assert drawn.has_every_value()
    at_start = sliced.family.specialize({L: sliced.witness_slice}).eval(POINT3)
    value = drawn.system.eval(POINT3, 1.0)
    assert abs(value[0] - at_start[0]) < 1e-14                          # the polynomial has no gamma
    assert np.allclose(value[1:], complex(0.6, 0.8)*np.asarray(at_start[1:]), rtol=0, atol=1e-14)

    fixed = bertini.parameter_homotopy(sliced.family, gamma='none', projectivize=False)
    with pytest.raises(bertini.InvalidOperation, match="was not built with a random gamma"):
        fixed.specialize(gamma=gamma, **start_and_target)


# ---- a path tracked along one ----

@pytest.mark.parametrize("gamma", ['none', 'random'])
def test_the_points_on_one_line_are_moved_to_another_line(gamma):
    """A circle cut by a line.  The two points on the first line are tracked, along the parameter
    homotopy of the sliced circle, to the two points on the second."""
    x, y = bertini.variables(['x', 'y'])
    first_line = bertini.Slice.from_coefficients([[1, -2, Fraction(1, 3)]], [x, y])
    second_line = bertini.Slice.from_coefficients([[3, 1, Fraction(-1, 2)]], [x, y])
    family = bertini.System().add_variable_group([x, y]).add_function(x**2 + y**2 - 1).add(first_line, name='line')
    line = family.slices.line

    on_the_first = bertini.solve(family, seed=20261229, show_progress=False).solutions
    assert len(on_the_first) == 2

    homotopy = bertini.parameter_homotopy(family, gamma=gamma, projectivize=False)
    start_and_target = dict(start={line: first_line}, target={line: second_line})
    one_path = (homotopy.specialize(**start_and_target) if gamma == 'none'
                else homotopy.specialize(gamma=bertini.multiprec.complex_mp('0.6', '0.8'), **start_and_target))
    target_member = family.specialize({line: second_line})

    solver = nag_algorithm.HomotopySolver(one_path.system, target=target_member)
    result = solver.solve(on_the_first)
    moved = result.paths.endpoints
    assert len(moved) == 2
    for point in moved:
        as_double = np.array([complex(point[0]), complex(point[1])])
        assert abs(second_line.eval(as_double)[0]) < 1e-10
        assert abs(as_double[0]**2 + as_double[1]**2 - 1) < 1e-10
    assert abs(complex(moved[0][0]) - complex(moved[1][0])) > 1e-3      # two different points
