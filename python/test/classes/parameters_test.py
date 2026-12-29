# This file is part of Bertini 2.
#
# python/test/classes/parameters_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/parameters_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/classes/parameters_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Parameters of a System from Python: the role, the values, and what a member is."""

import copy
import pickle
from fractions import Fraction

import numpy as np
import pytest

import bertini


class Family:
    """The unit circle meeting the line 2y = a*x + b, with a and b parameters."""

    def __init__(self):
        self.x, self.y, self.a, self.b = bertini.variables(['x', 'y', 'a', 'b'])
        self.system = bertini.System()
        self.system.add_variable_group([self.x, self.y])
        self.system.add_parameters([self.a, self.b])
        self.system.add_function(self.x**2 + self.y**2 - 1)
        self.system.add_function(2*self.y - self.a*self.x - self.b)

    def with_numbers_written_in(self, a_value, b_value):
        written = bertini.System()
        written.add_variable_group([self.x, self.y])
        written.add_function(self.x**2 + self.y**2 - 1)
        written.add_function(2*self.y - bertini.to_symbolic(a_value)*self.x - bertini.to_symbolic(b_value))
        return written


@pytest.fixture
def family():
    return Family()


POINT = np.array([complex(0.71, -0.33), complex(-1.27, 0.58)])


# ---- the role ----

def test_adding_parameters_returns_the_system():
    x, s, r = bertini.variables(['x', 's', 'r'])
    system = bertini.System()
    assert system.add_parameter(s) is system
    assert system.add_parameters([r]) is system
    assert system.num_parameters() == 2


def test_parameters_are_objects_reached_by_name(family):
    parameters = family.system.parameters
    assert parameters.a is family.a or parameters.a == family.a
    assert parameters['b'] == family.b
    assert parameters[0] == family.a
    assert [p.name for p in parameters] == ['a', 'b']
    assert len(parameters) == 2
    assert dir(parameters) == ['a', 'b']
    assert family.a in parameters
    assert family.x not in parameters
    assert family.system.num_variables() == 2          # a parameter is not a variable of the system


def test_a_name_that_is_not_a_parameter_says_which_are(family):
    with pytest.raises(AttributeError, match="no parameter named 'c'.*a, b"):
        family.system.parameters.c


def test_a_variable_has_one_role(family):
    with pytest.raises(bertini.InvalidArgument, match="'x' already has a role"):
        family.system.add_parameter(family.x)
    with pytest.raises(bertini.InvalidArgument, match="it is a parameter"):
        family.system.add_variable_group([family.a])
    assert family.system.num_parameters() == 2


def test_a_function_mentioning_a_variable_with_no_role_is_refused_by_name():
    x, q = bertini.variables(['x', 'q'])
    system = bertini.System()
    system.add_variable_group([x])
    system.add_function(x**2 - q)              # adding is fine: things are added in any order
    with pytest.raises(bertini.InvalidOperation, match="'q'.*no role"):
        system.eval(np.array([complex(0.4, 0.9)]))
    system.add_parameter(q)
    assert system.specialize(q=3).eval(np.array([complex(0.4, 0.9)])) is not None


def test_degrees_are_in_the_variables(family):
    assert list(family.system.degrees()) == [2, 1]


# ---- values ----

def test_a_family_cannot_be_evaluated_and_says_which_parameter_has_no_value(family):
    assert not family.system.has_every_parameter_value()
    with pytest.raises(bertini.InvalidOperation, match="'a' has no value"):
        family.system.eval(POINT)
    partial = family.system.specialize(a=2)
    assert not partial.has_every_parameter_value()
    with pytest.raises(bertini.InvalidOperation, match="'b' has no value"):
        partial.eval(POINT)


@pytest.mark.parametrize("spelling", ["keywords", "by_object", "by_name"])
def test_a_member_evaluates_as_the_system_with_the_numbers_written_in(family, spelling):
    a_value, b_value = Fraction(3, 7), Fraction(-5, 4)
    if spelling == "keywords":
        member = family.system.specialize(a=a_value, b=b_value)
    elif spelling == "by_object":
        member = family.system.specialize({family.a: a_value, family.b: b_value})
    else:
        member = family.system.specialize({'a': a_value, 'b': b_value})
    assert member.has_every_parameter_value()
    written = family.with_numbers_written_in(a_value, b_value)
    assert np.allclose(member.eval(POINT), written.eval(POINT), rtol=0, atol=1e-13)
    assert np.allclose(member.eval_jacobian(POINT), written.eval_jacobian(POINT), rtol=0, atol=1e-13)


def test_specializing_is_partial_and_repeated_and_leaves_the_family_alone(family):
    member = family.system.specialize(a=2).specialize(b='3/4')
    sibling = member.specialize(b='5/4')
    assert not family.system.has_every_parameter_value()
    values = member.parameter_values()
    assert str(values[family.a]) == '2' and str(values[family.b]) == '3/4'       # held exactly
    assert str(sibling.parameter_values()[family.a]) == '2'
    assert str(sibling.parameter_values()[family.b]) == '5/4'
    assert family.system.parameter_values() == {family.a: None, family.b: None}


def test_values_set_in_place_return_the_system_and_take_effect(family):
    member = family.system.specialize(a=2, b=3)
    before = member.eval(POINT)
    assert member.set_parameter_values(b=5) is member
    after = member.eval(POINT)
    assert abs(complex(after[1]) - complex(before[1]) + 2) < 1e-13     # the second function moved by -(5 - 3)


def test_a_float_is_refused_as_a_parameter_value(family):
    with pytest.raises(TypeError, match="as a parameter value"):
        family.system.specialize(a=0.1)
    with pytest.raises(TypeError, match="as a parameter value"):
        family.system.specialize({family.b: np.float64(2.5)})
    assert not family.system.specialize(a=1).has_every_parameter_value()


def test_a_value_for_something_that_is_not_a_parameter_is_refused(family):
    with pytest.raises(KeyError, match="no parameter or slice named 'x'"):
        family.system.specialize(x=1)
    with pytest.raises(bertini.InvalidArgument, match="'x' is not a parameter"):
        family.system.specialize({family.x: 1})
    with pytest.raises(TypeError, match="no parameter values"):
        family.system.specialize()
    with pytest.raises(TypeError, match="twice"):
        family.system.specialize({family.a: 1}, a=2)


@pytest.mark.parametrize("precision", [60], indirect=True)
def test_a_rational_value_is_exact_at_every_precision(family, precision):
    """A Fraction is not rounded when it is given: the member evaluated at 60 digits is right to 60."""
    member = family.system.specialize(a=Fraction(1, 3), b='2/7')
    mp = bertini.complex_mp
    point = np.array([mp('0.71', '-0.33'), mp('-1.27', '0.58')])
    value = member.eval(point)[1]                        # 2y - a x - b
    expected = 2*point[1] - (mp(1)/mp(3))*point[0] - mp(2)/mp(7)
    assert bertini.abs(value - expected) < bertini.real_mp('1e-57')


def test_an_expression_is_not_a_parameter_value(family):
    with pytest.raises(bertini.InvalidArgument, match="expression"):
        family.system.specialize(a=family.x + 1)


# ---- identity ----

def test_two_members_are_different_systems_of_one_parameterized_system(family):
    first = family.system.specialize(a=2, b=3)
    second = family.system.specialize(a=2, b=5)
    assert first.content_digest() != second.content_digest()
    assert first.parameterized_system_digest() == second.parameterized_system_digest()
    assert first.parameterized_system_digest() == family.system.content_digest()


def test_members_of_one_family_say_so(family):
    member = family.system.specialize(a='3/4', b='-5/2')
    sibling = member.specialize(b='7/3')
    assert member.is_same_family(sibling)
    assert member.is_same_family(family.system)
    assert not member.is_same_family(family.with_numbers_written_in('3/4', '-5/2'))


@pytest.mark.parametrize("copier", [copy.deepcopy, lambda s: pickle.loads(pickle.dumps(s)), lambda s: s.clone()])
def test_a_copy_of_a_member_keeps_its_values(family, copier):
    member = family.system.specialize(a='3/7', b='-5/4')
    twin = copier(member)
    assert twin.has_every_parameter_value()
    assert twin.content_digest() == member.content_digest()
    assert np.allclose(twin.eval(POINT), member.eval(POINT), rtol=0, atol=1e-15)


# ---- solving a member ----

def test_solving_two_members_gives_each_its_own_solutions(family, tmp_path):
    """The records must not hand the second member the first member's answer."""
    answers = []
    for b_value in ('1/2', '-3/4'):
        member = family.system.specialize(a=0, b=b_value)
        result = bertini.solve(member, seed=20261228, directory=str(tmp_path), show_progress=False)
        ys = sorted(complex(p[1]).real for p in result.solutions)
        assert len(ys) == 2
        answers.append(ys)
        for y in ys:
            assert abs(2*y - float(Fraction(b_value))) < 1e-9          # on the line 2y = b
    assert abs(answers[0][0] - answers[1][0]) > 0.1


# ---- the classic parser ----

def test_a_classic_parameter_with_no_defining_line_is_a_parameter(family):
    system = bertini.parse.system("variable_group x, y; parameter s; function f, g; "
                                  "f = x^2 + y^2 - 1; g = 2*y - s;")
    assert [p.name for p in system.parameters] == ['s']
    member = system.specialize(s='1/2')
    assert abs(complex(member.eval(POINT)[1]) - (2*POINT[1] - 0.5)) < 1e-13
