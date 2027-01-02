# coding : utf-8
#
# This file is part of Bertini 2.
#
# python/bertini/system/__init__.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/system/__init__.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/system/__init__.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""
Provides utilities for working with systems of functions -- polynomials are intended, although you can work with functions involving things like trig functions, arbitrary powers, etc.

Making a new `System` is the starting point you want, probably some of these things:

::

    sys = bertini.system.System()
    sys.add_function(...)
    sys.add_variable_group(...)

    x = sys.dehomogenize_point(z)

"""

from bertini._pybertini import system as _pybsys

from bertini._pybertini.system import *

# --- unified builder: System.add(*objects) ---
# One fluent verb instead of remembering add_function / add_variable_group: dispatch each
# argument by type.  Returns self for chaining.  Additive -- the explicit methods still work.
import numpy as _np
from bertini._pybertini.function_tree import AbstractNode as _AbstractNode
from bertini._pybertini.container import VariableGroup as _VariableGroup


def _system_add(self, *objects, name=None):
    """Add functions, variable groups and slices to the System, dispatched by type.  Returns the
    system.

    Each argument may be:
      * a function-tree expression (e.g. ``x**2 + y - 1``, or a lone ``Variable``) -> added
        as a function;
      * a :class:`~bertini.VariableGroup` -> added as an affine variable group;
      * a :class:`~bertini.Slice` -> added as a slice of the system;
      * a numpy array / list / tuple of the above -> each element is added (so
        ``sys.add(A @ x - lam*x)``, ``sys.add([f, g])``, and ``sys.add(grp, f, g)`` work).

    Every slice of a system is a parameter of it: the slice it is added with is its first value,
    and :meth:`~bertini.System.specialize` gives it another.  A slice added alone may be named::

        sliced = F.clone().add(witness_slice, name='L')
        L = sliced.slices.L                    # sliced.slices[0] is the same
        elsewhere = sliced.specialize({L: another_slice})

    A slice with no value yet is added with :meth:`~bertini.System.add_slice`.  Projective groups
    still use :meth:`add_hom_variable_group`.  Linear rows that are equations of the problem,
    with coefficients that stay, use :meth:`~bertini.System.add_linear`; they are not slices.

    Parameters
    ----------
    *objects
        What to add.
    name : str, optional
        A name for the slice.  A slice has a name only when given one.  Accepted when one slice
        is added.
    """
    from bertini._pybertini.nag_algorithms import Slice as _Slice
    if name is not None:
        if len(objects) != 1 or not isinstance(objects[0], _Slice):
            raise TypeError("name= is for one slice: add it in a call of its own, "
                            "system.add(slice, name=...)")
        if not isinstance(name, str) or not name:
            raise TypeError("a slice's name is a non-empty string; leave name out for a slice with no name")
        self._add_slice(objects[0], name)
        return self
    for obj in objects:
        if isinstance(obj, _AbstractNode):
            self.add_function(obj)
        elif isinstance(obj, _VariableGroup):
            self.add_variable_group(obj)
        elif isinstance(obj, _Slice):
            self._add_slice(obj, '')              # a slice of the system (#372)
        elif isinstance(obj, (_np.ndarray, list, tuple)):
            for elt in (obj.ravel() if isinstance(obj, _np.ndarray) else obj):
                self.add(elt)
        else:
            raise TypeError(
                f"System.add does not know how to add a {type(obj).__name__}; pass a "
                "function-tree expression, a VariableGroup, a Slice, or an array/list of those"
            )
    return self


System.add = _system_add


_native_system_to_classic_input = System.to_classic_input


def _system_to_classic_input(self, **settings):
    if settings:
        from ..nag_algorithm import _refuse_classic_settings
        _refuse_classic_settings('System', settings)
    return _native_system_to_classic_input(self)


_system_to_classic_input.__doc__ = _native_system_to_classic_input.__doc__
System.to_classic_input = _system_to_classic_input


_native_system_eval = System.eval


from .._points import coerce_point_vector as _eval_argument


def _system_eval(self, *args):
    """Evaluate the system: ``eval()`` at the values already set, ``eval(point)``, or
    ``eval(point, time)`` for a system with a path variable.

    ``point`` may be a numpy array (double or multiprecision) or a plain list/tuple of numbers;
    a list is converted here, so ``sys.eval([0.3, 0.7])`` works instead of failing inside the
    native overload resolution with an argument error (issue #367).  A list holding any
    multiprecision entry evaluates in multiple precision; a list of ordinary numbers in double.
    """
    return _native_system_eval(self, *(_eval_argument(a) for a in args))


_system_eval.__doc__ = (_native_system_eval.__doc__ or "").rstrip() + "\n\n" + _system_eval.__doc__
System.eval = _system_eval


_native_system_eval_jacobian = System.eval_jacobian
_native_system_eval_time_derivative = System.eval_time_derivative


def _system_eval_jacobian(self, *args):
    """Evaluate the Jacobian: ``eval_jacobian()`` at the values already set,
    ``eval_jacobian(point)``, or ``eval_jacobian(point, time)`` for a system with a path variable.

    ``point`` takes every shape :meth:`eval` takes: a numpy array (double, multiprecision or
    interval) or a plain list/tuple, converted here.
    """
    return _native_system_eval_jacobian(self, *(_eval_argument(a) for a in args))


def _system_eval_time_derivative(self, *args):
    """Evaluate the time derivative at ``(point, time)``.

    ``point`` takes every shape :meth:`eval` takes: a numpy array (double, multiprecision or
    interval) or a plain list/tuple, converted here.
    """
    return _native_system_eval_time_derivative(self, *(_eval_argument(a) for a in args))


_system_eval_jacobian.__doc__ = (_native_system_eval_jacobian.__doc__ or "").rstrip() + "\n\n" + _system_eval_jacobian.__doc__
_system_eval_time_derivative.__doc__ = (_native_system_eval_time_derivative.__doc__ or "").rstrip() + "\n\n" + _system_eval_time_derivative.__doc__
System.eval_jacobian = _system_eval_jacobian


def _system_certify(self, point, **options):
    """Prove that there is exactly one root of this system next to a point.

    ``system.certify(point)`` is :func:`bertini.certify` ``(system, point)``: see it for what is
    proved, what is returned and the options.

    Parameters
    ----------
    point : array_like, or a sequence of them
        An approximate solution, or several.
    **options
        ``max_precision`` and ``max_newton_iterations``, passed on.

    Returns
    -------
    bertini.Certificate or list of bertini.Certificate
        As :func:`bertini.certify` returns.
    """
    from bertini._certify import certify
    return certify(self, point, **options)


System.certify = _system_certify
System.eval_time_derivative = _system_eval_time_derivative


def _system_jacobian(self, usercoordinates=True):
    """The symbolic Jacobian of the system, as a 2-D numpy object array of expression nodes.

    ``J[i, j]`` is the partial derivative of function ``i`` with respect to variable ``j`` -- an
    expression tree, not a number (contrast :meth:`eval_jacobian`, which is numeric).  Ready to
    ``numpy.vstack`` onto a coefficient row and ``@`` a vector of variables.

    Parameters
    ----------
    usercoordinates : bool, default True
        When True, differentiate the functions *as authored* (the natural, pre-homogenization
        functions) with respect to the user-declared affine/projective variable groups: the
        solver-added homogenizing variables never appear and patches are omitted.  When False,
        differentiate the functions *as currently stored* (possibly homogenized) with respect to
        the full internal variable ordering (homogenizing variables included), with the patch's
        rows appended when the system is patched.

    Notes
    -----
    For a system that has *already* been homogenized, the user-coordinate Jacobian relies on the
    natural functions snapshotted at homogenization time.  Build the system affinely and call
    ``jacobian`` before homogenizing/solving for the cleanest result.
    """
    rows = self.symbolic_jacobian(usercoordinates)
    return _np.array(rows, dtype=object)


System.jacobian = _system_jacobian


# --- Patch (#672): coefficients and points converted at the seam, and a repr -----------------------
_native_patch_init = Patch.__init__
_native_patch_eval = Patch.eval


def _patch_coefficient_vector(group):
    from bertini._pybertini.multiprec import complex_mp as _complex_mp
    if isinstance(group, _np.ndarray) and group.dtype == _np.dtype(_complex_mp):
        return group
    # a float is taken as the double it is, exactly; a caller who meant a decimal writes the text
    return _np.array([c if isinstance(c, _complex_mp) else _complex_mp(c) for c in group],
                     dtype=_np.dtype(_complex_mp))


def _patch_init(self, coefficients=None):
    """A patch: with no argument an empty one, else one with the given coefficients.

    Parameters
    ----------
    coefficients : list of vectors, optional
        One vector per variable group, in the order of the system's groups, each as long as its group
        (the homogenizing variable included).  An entry may be a ``complex_mp``, a ``real_mp``, a
        Python number (taken as the double it is, exactly) or a decimal string (read at the current
        default precision).
    """
    if coefficients is None:
        _native_patch_init(self)
        return
    if isinstance(coefficients, Patch):
        raise TypeError("Patch(coefficients) takes coefficient vectors; to copy a patch use copy.copy")
    _native_patch_init(self, [_patch_coefficient_vector(g) for g in coefficients])


def _patch_eval(self, point):
    return _native_patch_eval(self, _eval_argument(point))


_patch_eval.__doc__ = ((_native_patch_eval.__doc__ or "").rstrip() + "\n\n" +
                       "The point may be a numpy array (double or multiprecision), or a list or tuple of numbers.")


def _patch_repr(self):
    sizes = self.variable_group_sizes
    if not sizes:
        return '<Patch: empty>'
    groups = '1 variable group' if len(sizes) == 1 else '%d variable groups' % len(sizes)
    return '<Patch: %s, of sizes %s>' % (groups, ', '.join(str(n) for n in sizes))


Patch.__init__ = _patch_init
Patch.eval = _patch_eval
Patch.__repr__ = _patch_repr

# Override C++ submodule reference with the Python wrapper (which has AbstractStartSystem removed).
# Can't use 'from . import start_system': the star import already set that name to the C++ submodule.
import importlib as _importlib
start_system = _importlib.import_module('bertini.system.start_system')
del _importlib

__all__ = dir(_pybsys)
__all__.extend(['start_system'])
