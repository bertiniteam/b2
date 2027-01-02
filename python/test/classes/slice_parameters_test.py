# This file is part of Bertini 2.
#
# python/test/classes/slice_parameters_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/slice_parameters_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/classes/slice_parameters_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The slices of a System from Python: adding one, with a value or without, its handle, its
values, making slices from slices, and what every add returns."""

import copy
import pickle
from fractions import Fraction

import numpy as np
import pytest

import bertini


class Sliced:
    """A quadric surface in three variables, and slices of its space."""

    def __init__(self):
        self.x, self.y, self.z = bertini.variables(['x', 'y', 'z'])
        self.variables = [self.x, self.y, self.z]
        self.witness_slice = bertini.Slice.from_coefficients(
            [[Fraction(5, 7), Fraction(-11, 8), Fraction(4, 9), Fraction(-3, 5)]], self.variables)
        self.another_slice = bertini.Slice.from_coefficients(
            [[Fraction(-2, 7), Fraction(3, 4), Fraction(13, 11), Fraction(8, 9)]], self.variables)
        self.two_forms = bertini.Slice.from_coefficients(
            [[Fraction(1, 3), Fraction(6, 5), Fraction(-2, 3), Fraction(1, 2)],
             [Fraction(-9, 8), Fraction(2, 5), Fraction(4, 5), Fraction(-3, 7)]], self.variables)

    def surface(self):
        """The variables and the one function, with no slice."""
        return bertini.System().add_variable_group(self.variables).add_function(
            self.x**2 + self.y*self.z - 2*self.x + 3)

    def family(self):
        """The surface with the witness slice, named L."""
        return self.surface().add(self.witness_slice, name='L')


@pytest.fixture
def sliced():
    return Sliced()


POINT = np.array([complex(0.71, -0.33), complex(-1.27, 0.58), complex(0.46, 0.95)])


def coefficients(a_slice):
    return np.asarray(a_slice.coefficients())


# ---- adding ----

def test_every_add_returns_the_system():
    x, y, t, s, u, v = bertini.variables(['x', 'y', 't', 's', 'u', 'v'])
    system = bertini.System()
    a_slice = bertini.Slice.from_coefficients([[2, 3, 5]], [x, y])
    assert system.add_variable_group([x, y]) is system
    assert system.add_function(x*y - 1) is system
    assert system.add_functions([x - y, x + 2*y]) is system
    assert system.add_parameter(s) is system
    assert system.add_path_variable(t) is system
    assert system.add(x**2 - y) is system
    assert system.add(a_slice) is system
    assert system.add(a_slice, name='L') is system
    assert system.add_slice(dimension=1) is system
    assert system.add_slice(dimension=2, name='M') is system
    assert system.add_linear([[1, 2]], [x, y], [3]) is system
    assert system.add_linear_forms([[1, 2, 3]]) is system
    assert system.add_products_of_linears([[[1, 2, 3], [4, 5, 6]]]) is system
    assert bertini.System().add_hom_variable_group(bertini.VariableGroup([u, v])) is not None
    projective = bertini.System()
    assert projective.add_hom_variable_group(bertini.VariableGroup([u, v])) is projective


def test_a_slice_adds_itself_to_no_system():
    assert not hasattr(bertini.Slice, 'add_to')


def test_a_slice_has_a_name_only_when_given_one(sliced):
    system = sliced.surface().add(sliced.witness_slice).add(sliced.another_slice)   # two with no name
    assert not system.has_block_named('slice')
    system.add(sliced.two_forms, name='pencil')
    assert system.has_block_named('pencil')
    assert len(system.slices) == 3
    with pytest.raises(bertini.InvalidArgument, match="already has a block named 'pencil'"):
        system.add(sliced.witness_slice, name='pencil')
    with pytest.raises(bertini.InvalidArgument, match="'y' is the name of a variable"):
        system.add(sliced.witness_slice, name='y')


def test_the_other_block_adds_take_a_name(sliced):
    system = sliced.surface()
    system.add_linear([[1, 2, 3]], sliced.variables, [4], name='plane')
    system.add_linear_forms([[1, 2, 3, 4]], name='forms')
    system.add_products_of_linears([[[1, 2, 3, 4], [4, 5, 6, 7]]], name='product')
    assert all(system.has_block_named(n) for n in ('plane', 'forms', 'product'))
    with pytest.raises(bertini.InvalidArgument, match="already has a block named 'plane'"):
        system.add_linear_forms([[1, 2, 3, 4]], name='plane')
    with pytest.raises(TypeError, match="non-empty string"):
        system.add_linear_forms([[1, 2, 3, 4]], name='')


def test_a_name_is_for_one_slice(sliced):
    system = sliced.surface()
    with pytest.raises(TypeError, match="is for one slice"):
        system.add(sliced.witness_slice, sliced.another_slice, name='L')
    with pytest.raises(TypeError, match="is for one slice"):
        system.add(sliced.x - sliced.y, name='L')
    with pytest.raises(TypeError, match="non-empty string"):
        system.add(sliced.witness_slice, name='')
    with pytest.raises(TypeError):
        system.add(sliced.witness_slice, is_parameter=True)      # there is no such flag: every slice is one
    assert system.num_functions() == 1               # nothing refused was added


# ---- the handle ----

def test_a_systems_slice_is_a_slice_valued_parameter(sliced):
    family = sliced.family()
    L = family.slices.L
    assert isinstance(L, bertini.SliceValuedParameter)
    assert L.name == 'L' and L.has_name()
    assert L.dimension() == 1
    assert L.num_variables() == 3
    assert [v.name for v in L.variables()] == ['x', 'y', 'z']
    assert repr(L) == '<slice-valued parameter L: 1 linear form in x, y, z>'
    assert family.slices['L'] == L and family.slices[0] == L
    assert L in family.slices and len(family.slices) == 1
    assert 'L' in dir(family.slices)
    assert repr(family.slices) == '<slices: L>'
    assert family.has_every_parameter_value()        # the slice it was added with is its value
    assert np.array_equal(coefficients(L.value), coefficients(sliced.witness_slice))


def test_a_slice_with_no_name_is_reached_by_its_place(sliced):
    family = sliced.surface().add(sliced.witness_slice)
    L = family.slices[0]
    assert L.name == '' and not L.has_name() and L.place == 0
    assert repr(L) == '<slice-valued parameter: 1 linear form in x, y, z>'
    assert repr(family.slices) == '<slices: a slice with no name>'
    member = family.specialize({L: sliced.another_slice})
    assert np.array_equal(coefficients(member.slices[0].value), coefficients(sliced.another_slice))
    assert np.array_equal(coefficients(L.value), coefficients(sliced.witness_slice))   # the family's own


def test_a_handle_serves_the_family_and_its_members(sliced):
    family = sliced.family()
    member = family.specialize(L=sliced.another_slice)
    # the same place, whatever each of them holds there
    assert family.slices.L == member.slices.L
    assert hash(family.slices.L) == hash(member.slices.L)
    assert {family.slices.L: 1}[member.slices.L] == 1
    assert family.slices.L != sliced.x
    assert not np.array_equal(coefficients(family.slices.L.value), coefficients(member.slices.L.value))


def test_parameter_symbols_are_in_parameters_and_slices_in_slices(sliced):
    s, = bertini.variables(['s'])
    family = sliced.family().add_parameter(s).add_function(sliced.x - s)
    assert [p.name for p in family.parameters] == ['s']
    assert [p.name for p in family.slices] == ['L']
    assert family.parameters.s.name == 's' and family.parameters[0].name == 's'
    with pytest.raises(AttributeError, match="no parameter named 'L'"):
        family.parameters.L
    with pytest.raises(AttributeError, match="no slice named 's'"):
        family.slices.s
    member = family.specialize(s=Fraction(2, 3), L=sliced.another_slice)
    assert member.has_every_parameter_value()
    values = member.parameter_values()
    assert [key.name for key in values] == ['s', 'L']
    assert str(values[s]) == '2/3'
    assert isinstance(values[family.slices.L], bertini.Slice)


def test_linear_rows_added_as_equations_are_not_slices(sliced):
    system = sliced.surface().add_linear([[1, 2, 3]], sliced.variables, [4]).add_linear_forms([[1, 2, 3, 4]])
    assert len(system.slices) == 0
    assert repr(system.slices) == '<no slices>'
    assert len(system.linear_forms_as_slices()) == 2            # their coefficients can still be read
    with pytest.raises(bertini.InvalidArgument, match="is not a slice of this system"):
        system.specialize({sliced.family().slices.L: sliced.another_slice})


# ---- values ----

def test_a_member_evaluates_as_the_system_built_with_that_slice(sliced):
    family = sliced.family()
    built = sliced.surface().add(sliced.another_slice)
    for member in (family.specialize(L=sliced.another_slice),
                   family.specialize({family.slices.L: sliced.another_slice}),
                   family.specialize({family.slices[0]: sliced.another_slice}),
                   family.specialize({'L': sliced.another_slice})):
        assert np.array_equal(member.eval(POINT), built.eval(POINT))
        assert np.array_equal(member.eval_jacobian(POINT), built.eval_jacobian(POINT))
    # the family is unchanged
    assert np.array_equal(family.eval(POINT), sliced.surface().add(sliced.witness_slice).eval(POINT))


def test_a_slice_is_given_in_place(sliced):
    family = sliced.family()
    assert family.set_parameter_values(L=sliced.another_slice) is family
    assert np.array_equal(family.eval(POINT), sliced.surface().add(sliced.another_slice).eval(POINT))


def test_a_systems_slice_takes_a_slice_of_its_own_shape(sliced):
    family = sliced.family()
    with pytest.raises(TypeError, match="takes a Slice as its value"):
        family.specialize(L=coefficients(sliced.another_slice))
    with pytest.raises(TypeError, match="takes a Slice as its value"):
        family.specialize(L=3)
    with pytest.raises(bertini.InvalidArgument, match="takes a slice of 1 linear forms, and was given one of 2"):
        family.specialize(L=sliced.two_forms)
    u, v, w = bertini.variables(['u', 'v', 'w'])
    elsewhere = bertini.Slice.from_coefficients([[1, 2, 3, 4]], [u, v, w])
    with pytest.raises(bertini.InvalidArgument, match="a slice of other variables"):
        family.specialize(L=elsewhere)
    with pytest.raises(KeyError, match="no parameter or slice named 'M'"):
        family.specialize(M=sliced.another_slice)


def test_a_slice_is_a_value_and_not_a_key(sliced):
    """The mistake of keying by the Slice one holds, where the system's slice is meant."""
    family = sliced.family()
    with pytest.raises(TypeError, match=r"Key the value by the system's slice: \{system.slices\[0\]: another_slice\}"):
        family.specialize({sliced.witness_slice: sliced.another_slice})


# ---- a slice with no value yet ----

def test_a_slice_can_be_added_with_no_value_and_given_one_later(sliced):
    family = sliced.surface().add_slice(dimension=1, name='L')
    L = family.slices.L
    assert L.dimension() == 1 and [v.name for v in L.variables()] == ['x', 'y', 'z']
    assert not family.has_every_parameter_value()
    assert family.parameter_values() == {L: None}
    with pytest.raises(bertini.InvalidOperation, match="the slice 'L' has no value yet"):
        L.value
    with pytest.raises(bertini.InvalidOperation, match="the slice 'L' has no coefficients yet"):
        family.eval(POINT)
    assert 'c has no value yet' in str(family)

    member = family.specialize(L=sliced.witness_slice)
    assert member.has_every_parameter_value()
    assert np.array_equal(member.eval(POINT), sliced.family().eval(POINT))
    assert np.array_equal(coefficients(member.slices.L.value), coefficients(sliced.witness_slice))
    # it is the family of the system built with a slice from the start, and that member of it
    assert family.is_same_family(sliced.family())
    assert member.content_digest() == sliced.family().content_digest()
    assert family.content_digest() != member.content_digest()


def test_a_slice_with_no_value_needs_a_dimension(sliced):
    system = sliced.surface()
    with pytest.raises(TypeError):
        system.add_slice()                           # a dimension is always said
    with pytest.raises(TypeError):
        system.add_slice(2)                          # and said by name
    for not_a_dimension in (0, -1, 1.0, True, '2'):
        with pytest.raises(TypeError, match="a positive int"):
            system.add_slice(dimension=not_a_dimension)
    with pytest.raises(TypeError, match="non-empty string"):
        system.add_slice(dimension=1, name='')
    assert len(system.slices) == 0


def test_a_slice_with_no_value_survives_a_copy_and_a_pickle(sliced):
    family = sliced.surface().add_slice(dimension=2, name='pencil')
    for twin in (copy.deepcopy(family), pickle.loads(pickle.dumps(family)), family.clone()):
        assert twin.content_digest() == family.content_digest()
        assert not twin.has_every_parameter_value()
        member = twin.specialize(pencil=sliced.two_forms)
        assert np.array_equal(member.eval(POINT), sliced.surface().add(sliced.two_forms).eval(POINT))


# ---- slices from slices, systems from systems ----

def test_and_puts_two_slices_forms_together(sliced):
    three = sliced.witness_slice & sliced.two_forms
    assert three.dimension() == 3
    assert np.array_equal(coefficients(three), coefficients(sliced.witness_slice.concatenate(sliced.two_forms)))
    assert np.array_equal(coefficients(three[:1]), coefficients(sliced.witness_slice))
    assert np.array_equal(coefficients(three[1:]), coefficients(sliced.two_forms))


def test_one_form_of_a_slice_is_replaced_by_indexing_and_and(sliced):
    three = sliced.witness_slice & sliced.two_forms
    for k in range(3):                               # at either end and in the middle, with no special case
        replaced = three[:k] & sliced.another_slice & three[k+1:]
        assert replaced.dimension() == 3
        for row in range(3):
            expected = coefficients(sliced.another_slice)[0] if row == k else coefficients(three)[row]
            assert np.array_equal(coefficients(replaced)[row], expected)


def test_a_slice_has_no_plus(sliced):
    with pytest.raises(TypeError, match="a Slice has no \\+.*use &.*translated"):
        sliced.witness_slice + sliced.two_forms
    with pytest.raises(TypeError, match="a Slice has no \\+"):
        sliced.witness_slice + [1, 2, 3]
    with pytest.raises(TypeError, match="a Slice has no \\+"):
        [1, 2, 3] + sliced.witness_slice


def test_a_translated_slice_has_the_same_directions_and_holds_the_moved_points(sliced):
    v = [Fraction(2, 7), Fraction(-9, 10), Fraction(3, 5)]
    moved = sliced.two_forms.translated(v)
    before = coefficients(sliced.two_forms)
    assert np.array_equal(coefficients(moved)[:, :3], before[:, :3])
    assert not np.array_equal(coefficients(moved)[:, 3], before[:, 3])
    # the value of the moved slice at x + v is the value of the slice at x
    shifted = POINT + np.array([complex(float(entry)) for entry in v])
    assert np.allclose(moved.eval(shifted), sliced.two_forms.eval(POINT), rtol=0, atol=1e-13)
    # the slice it came from is as it was, and twice v is the next parallel slice
    assert np.array_equal(coefficients(sliced.two_forms), before)
    twice = sliced.two_forms.translated([2*entry for entry in v])
    assert np.allclose(twice.eval(shifted), moved.eval(POINT), rtol=0, atol=1e-13)

    with pytest.raises(ValueError, match="the vector has 2 entries, and the slice is on 3 variables"):
        sliced.two_forms.translated(v[:2])
    with pytest.raises(TypeError):
        sliced.two_forms.translated([0.1, 0.2, 0.3])     # a float is refused, as everywhere


def test_and_puts_two_systems_functions_together(sliced):
    slice_alone = bertini.System().add_variable_group(sliced.variables).add(sliced.witness_slice, name='L')
    both = sliced.surface() & slice_alone
    assert both.content_digest() == sliced.family().content_digest()
    assert both.content_digest() == bertini.system.concatenate(sliced.surface(), slice_alone).content_digest()
    assert len(both.slices) == 1


# ---- identity ----

def test_two_members_are_different_systems_of_one_family(sliced):
    family = sliced.family()
    member = family.specialize(L=sliced.another_slice)
    assert member.content_digest() != family.content_digest()
    assert member.parameterized_system_digest() == family.parameterized_system_digest()
    assert member.is_same_family(family)
    assert not sliced.surface().add(sliced.witness_slice).is_same_family(family)     # that slice has no name
    assert not sliced.surface().add(sliced.two_forms, name='L').is_same_family(family)


def test_a_copy_and_a_pickle_keep_the_slice(sliced):
    member = sliced.family().specialize(L=sliced.another_slice)
    for twin in (copy.deepcopy(member), pickle.loads(pickle.dumps(member)), member.clone()):
        assert twin.content_digest() == member.content_digest()
        assert twin.slices.L == member.slices.L
        assert np.array_equal(twin.eval(POINT), member.eval(POINT))


# ---- solving ----

def test_solving_two_members_gives_each_its_own_solutions(tmp_path):
    """A circle cut by a line: each member's solutions lie on its own line, with recording on, so
    a member is not recalled from the other."""
    x, y = bertini.variables(['x', 'y'])
    circle = bertini.System().add_variable_group([x, y]).add_function(x**2 + y**2 - 1)
    first_line = bertini.Slice.from_coefficients([[1, -2, Fraction(1, 3)]], [x, y])
    second_line = bertini.Slice.from_coefficients([[3, 1, Fraction(-1, 2)]], [x, y])
    family = circle.add(first_line, name='line')

    for line, member in ((first_line, family), (second_line, family.specialize(line=second_line))):
        result = bertini.solve(member, seed=20261228, directory=str(tmp_path), show_progress=False)
        assert len(result.solutions) == 2
        for point in result.solutions:
            as_double = np.array([complex(point[0]), complex(point[1])])
            assert abs(line.eval(as_double)[0]) < 1e-10
