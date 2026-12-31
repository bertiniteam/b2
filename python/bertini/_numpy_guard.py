# This file is part of Bertini 2.
#
# python/bertini/_numpy_guard.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/_numpy_guard.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this file.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team

"""Make ``numpy.angle`` fail in a sentence on multiprecision complex values.

``np.angle`` decides whether its input is complex by asking whether the dtype is one of numpy's
own complex types, which ``complex_mp`` cannot be, and then dies inside ``arctan2`` with an error
that names neither the problem nor the fix.  Importing bertini wraps it: given a multiprecision
complex value, or an array or list of them, it raises a ``TypeError`` pointing at
``bertini.multiprec.arg``; every other input passes straight through to numpy's own function.

``np.real``, ``np.imag`` and the ndarray ``.real`` / ``.imag`` attributes need no guard: the
bindings give the complex dtypes their parts through the dtype slots numpy 2.5 added (#307,
ADR-0122).
"""

import functools as _functools

import numpy as _np

from bertini.multiprec import complex_mp as _complex_mp

_CPLX_MP = _np.dtype(_complex_mp)

_MSG = (
    "numpy.angle() cannot work on the multiprecision complex dtype: it recognises only numpy's "
    "own complex types.  Use bertini.multiprec.arg(x), which takes a number or an array."
)


def _is_complex_mp_anything(val):
    if isinstance(val, _complex_mp):
        return True
    try:
        return _np.asanyarray(val).dtype == _CPLX_MP
    except Exception:
        return False


def _guarded(orig):
    @_functools.wraps(orig)
    def wrapper(val, *args, **kwargs):
        if _is_complex_mp_anything(val):
            raise TypeError(_MSG)
        return orig(val, *args, **kwargs)

    wrapper._bertini_guarded = True
    wrapper._bertini_original = orig
    return wrapper


def install():
    """Wrap ``np.angle``.  Idempotent."""
    if not getattr(_np.angle, "_bertini_guarded", False):
        _np.angle = _guarded(_np.angle)
