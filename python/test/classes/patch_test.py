# This file is part of Bertini 2.
#
# python/test/classes/patch_test.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/test/classes/patch_test.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/test/classes/patch_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""A system's patch, seen, compared, stored, replaced and built from Python (#672)."""

import copy
import pickle

import numpy as np
import pytest

import bertini
from bertini import Patch
from bertini.multiprec import complex_mp
from bertini.symbolics import Variable


def _system(group_names):
    """A homogenized system on the named variable groups, not yet patched.  One function per variable."""
    s = bertini.System()
    for names in group_names:
        g = bertini.VariableGroup()
        for name in names:
            g.append(Variable(name))
        s.add_variable_group(g)
    variables = [Variable(name) for names in group_names for name in names]
    for ii, v in enumerate(variables):
        s.add_function(v**2 - variables[ii - 1] * v)
    s.homogenize()
    return s


def _patched(group_names, seed):
    s = _system(group_names)
    bertini.random.set_random_seed(seed)
    s.auto_patch()
    return s


def _point(n, seed=7):
    rng = np.random.default_rng(seed)
    return np.array([complex_mp(str(a), str(b)) for a, b in rng.uniform(-1, 1, size=(n, 2))])


TWO_GROUPS = (("x", "y"), ("z",))      # sizes 3 and 2, homogenizing variables included


def test_a_drawn_patch_read_back_equals_itself_and_not_another_seeds():
    p = _patched(TWO_GROUPS, 11).get_patch()
    assert p == _patched(TWO_GROUPS, 11).get_patch()
    assert p == copy.copy(p)
    assert not (p != p)
    assert p != _patched(TWO_GROUPS, 12).get_patch()


def test_a_patch_says_its_structure():
    p = _patched(TWO_GROUPS, 11).get_patch()
    assert p.num_variable_groups == 2
    assert p.variable_group_sizes == [3, 2]
    assert p.num_variables == 5
    assert [len(c) for c in p.coefficients] == [3, 2]
    assert all(isinstance(c, complex_mp) for group in p.coefficients for c in group)
    assert repr(p) == "<Patch: 2 variable groups, of sizes 3, 2>"
    assert "patch 1 has 2 coefficients" in str(p)


def test_a_drawn_patchs_coefficients_keep_the_precision_they_were_drawn_at():
    p = _patched(TWO_GROUPS, 11).get_patch()
    drawn_at = {c.precision for group in p.coefficients for c in group}
    assert drawn_at == {bertini.max_precision_allowed()}


def test_the_coefficients_are_a_copy():
    p = _patched(TWO_GROUPS, 11).get_patch()
    before = copy.copy(p)
    p.coefficients[0][0] = complex_mp(5)
    assert p == before


def test_get_patch_is_a_copy_of_the_systems():
    s = _patched(TWO_GROUPS, 11)
    p = s.get_patch()
    s.set_patch(_patched(TWO_GROUPS, 12).get_patch())
    assert s.get_patch() != p                      # the copy did not follow the system
    assert p == _patched(TWO_GROUPS, 11).get_patch()


@pytest.mark.parametrize("precision", [bertini.DOUBLE_PRECISION_DIGITS, 30, 60])
def test_a_patch_read_from_a_system_evaluates_as_the_systems_patch_rows(precision):
    """The rows a system appends for its patch are the patch's values, digit for digit, at every precision
    -- the patch handed out is the system's, not a rounding of it."""
    s = _patched(TWO_GROUPS, 11)
    p = s.get_patch()
    if precision == bertini.DOUBLE_PRECISION_DIGITS:
        x = np.array([complex(c) for c in _point(5)])
    else:
        bertini.default_precision(precision)
        x = _point(5)
    rows = s.eval(x)[-2:]
    values = p.eval(x)
    assert all(a == b for a, b in zip(values, rows))


def test_set_patch_makes_another_systems_patched_evaluation_agree():
    first = _patched(TWO_GROUPS, 11)
    second = _patched(TWO_GROUPS, 12)
    x = _point(5)
    assert any(a != b for a, b in zip(first.eval(x), second.eval(x)))
    second.set_patch(first.get_patch())
    assert all(a == b for a, b in zip(first.eval(x), second.eval(x)))
    assert second.get_patch() == first.get_patch()


def test_a_patch_built_from_coefficients_evaluates_as_written():
    p = Patch([[1, 2, 3], ["0.5", complex_mp(0, 1)]])
    assert p.variable_group_sizes == [3, 2]
    values = p.eval([1, 1, 1, 2, 3])
    # 1+2+3 - 1 = 5;  0.5*2 + i*3 - 1 = 3i
    assert values[0] == 5 and values[1] == 3j
    mp_values = p.eval(np.array([complex_mp(1)] * 3 + [complex_mp(2), complex_mp(3)]))
    assert mp_values[0] == complex_mp(5) and mp_values[1] == complex_mp(0, 3)


def test_a_built_patch_fits_a_point_rescaled_to_it():
    s = _system(TWO_GROUPS)
    bertini.random.set_random_seed(3)
    s.auto_patch()
    chosen = Patch([[1, 1, 1], [1, -1]])
    s.set_patch(chosen)
    x = s.rescale_point_to_fit_patch(_point(5))
    assert all(abs(complex(v)) < 1e-25 for v in chosen.eval(x))


def test_a_patch_round_trips_through_pickle_exactly():
    p = _patched(TWO_GROUPS, 11).get_patch()
    q = pickle.loads(pickle.dumps(p))
    assert q == p
    assert q.variable_group_sizes == [3, 2]
    assert copy.deepcopy(p) == p


def test_mismatched_variable_groups_are_refused():
    s = _patched(TWO_GROUPS, 11)
    with pytest.raises(bertini.InvalidArgument, match=r"sizes \[3\], but the system's groups have sizes \[3, 2\]"):
        s.set_patch(_patched((("x", "y"),), 11).get_patch())


def test_an_unpatched_system_has_no_patch_to_give_or_replace():
    s = _system(TWO_GROUPS)
    with pytest.raises(bertini.InvalidOperation, match="not patched"):
        s.get_patch()
    with pytest.raises(bertini.InvalidOperation, match="not patched"):
        s.set_patch(_patched(TWO_GROUPS, 11).get_patch())


def test_a_sealed_system_keeps_its_patch():
    s = _patched(TWO_GROUPS, 11)
    s.seal()
    with pytest.raises(bertini.InvalidOperation):
        s.set_patch(_patched(TWO_GROUPS, 12).get_patch())


def test_a_point_of_the_wrong_length_is_refused():
    p = _patched(TWO_GROUPS, 11).get_patch()
    with pytest.raises(bertini.InvalidArgument, match="a point of 4 coordinates for a patch on 5 variables"):
        p.eval([1, 2, 3, 4])


def test_a_group_with_no_coefficients_is_refused():
    with pytest.raises(bertini.InvalidArgument, match="variable group 1 has no coefficients"):
        Patch([[1, 2], []])


def test_a_patch_is_not_hashable():
    with pytest.raises(TypeError):
        hash(Patch([[1, 2]]))
