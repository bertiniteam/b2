# This file is part of Bertini 2.
#
# python/test/classes/subnormal_archive_test.py is free software: you can redistribute it and/or
# modify it under the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later version.
#
# Bertini 2 is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without
# even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# General Public License for more details.
#
#  Copyright(C) Bertini2 Development Team

"""A System whose coefficients are subnormal as doubles copies and pickles (#708, ADR-0132).

A slice's constant term of 6.9e-312 is subnormal as a double.  Its system could be written to an
archive but not read back on macOS (libc++ refuses a subnormal), so ``copy.deepcopy`` and
``pickle`` failed with "input stream error".
"""

import copy
import pickle

import numpy as np
import pytest

import bertini


def _slice_system(constants):
    x, y, z = bertini.variables(['x', 'y', 'z'])
    rows = [[1, -1, -5, constants[0]], [2, '1/3', 1, constants[1]]]
    return bertini.Slice.from_coefficients(rows, bertini.VariableGroup([x, y, z])).as_system()


POINT = np.array([0.3 + 0.2j, -0.7 + 0.1j, 1.1 - 0.4j])


@pytest.mark.parametrize('constants', [('6.9e-312', '-4.2e-315'), ('5e-324', '-5e-324'),
                                       ('1e-300', '0')])
@pytest.mark.parametrize('how', ['deepcopy', 'pickle'])
def test_a_system_with_subnormal_constants_copies(constants, how):
    system = _slice_system(constants)
    other = copy.deepcopy(system) if how == 'deepcopy' else pickle.loads(pickle.dumps(system))
    assert np.array_equal(np.asarray(other.eval(POINT)), np.asarray(system.eval(POINT)))
    # at the origin each form is its constant term, subnormal as a double
    at_origin = np.asarray(other.eval(np.zeros(3, dtype=complex)))
    assert at_origin[0].real == float(constants[0])
    assert at_origin[1].real == float(constants[1])


def test_a_homogenized_patched_system_with_a_subnormal_constant_copies():
    system = _slice_system(('6.9e-312', '-4.2e-315'))
    system.homogenize()
    system.auto_patch()
    other = pickle.loads(pickle.dumps(copy.deepcopy(system)))
    point = np.append(POINT, 0.9 + 0.05j)
    assert np.array_equal(np.asarray(other.eval(point)), np.asarray(system.eval(point)))
