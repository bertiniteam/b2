# This file is part of Bertini 2.
#
# python/test/zero_dim/start_system_spellings_test.py is free software: you can redistribute it
# and/or modify it under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option) any later version.
#
# python/test/zero_dim/start_system_spellings_test.py is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# python/test/zero_dim/start_system_spellings_test.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Each kind of start system has a short and a long spelling in ``ZeroDimSolver(startsystem=...)``,
and the long one is what a run's record says."""

import json

import pytest

import bertini


def _circle_line():
    x, y = bertini.variables(['x', 'y'])
    return bertini.System().add_variable_group([x, y]).add_function(x**2 + y**2 - 1).add_function(x - y)


@pytest.mark.parametrize('short, long', [('binomial', 'total_degree_binomial'),
                                         ('linearproduct', 'total_degree_linear_product'),
                                         ('mhom', 'mhomogeneous')])
def test_the_word_a_record_writes_makes_the_solver_the_short_word_makes(tmp_path, short, long):
    by_the_short_word = bertini.ZeroDimSolver(_circle_line(), startsystem=short, mptype='double')
    by_the_short_word.record_to(str(tmp_path / short))
    by_the_long_word = bertini.ZeroDimSolver(_circle_line(), startsystem=long, mptype='double')
    by_the_long_word.record_to(str(tmp_path / long))
    one = by_the_short_word.solve(show_progress=False, seed=7)
    other = by_the_long_word.solve(show_progress=False, seed=7)
    assert other.run_id == one.run_id
    for directory, result in ((tmp_path / short, one), (tmp_path / long, other)):
        header = json.loads(bertini.records._run_file(directory, result.run_id).read_text().splitlines()[0])
        assert header['ask']['start_system'] == long
