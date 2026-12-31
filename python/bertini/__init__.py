# This file is part of Bertini 2.
#
# python/bertini/__init__.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/__init__.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/__init__.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""
bertini -- Python bindings for Bertini 2
========================================

This code is licensed under the GNU Public License, Version 3, with
additional clauses under section 7 as permitted, to protect the
Bertini name.  See b2/licenses/ for a complete copy of the license,
and the licenses of software upon which Bertini depends.

See the source at https://github.com/bertiniteam/b2
"""


### this __init__.py is strongly inspired by that for GalSim
### https://github.com/GalSim-developers/GalSim

from importlib.metadata import version
__version__ = version("bertini2")

import sys

if sys.platform == "win32":
    from . import _windows_dll_manager as _windows_dll_manager
    _dll_manager = _windows_dll_manager.open_dll_directories()

del sys  # used only for the platform check above; don't leak it into the bertini.* namespace

# put stuff in the bertini namespace

from . import symbolics
from .symbolics import sin, cos, tan, asin, acos, atan, exp, log, sqrt
from .symbolics import canonicalize, monomial_order, MonomialOrder

from . import system
from . import tracking
from . import endgame
from . import parse
from . import classic
from . import logging
from . import nag_algorithm
from . import random
from . import parallel

from . import multiprec
from . import interval

# some convenience assignments
Variable = symbolics.Variable
variables = symbolics.variables
gather_variables = symbolics.gather_variables
VariableGroup = symbolics.VariableGroup
Named = symbolics.NamedExpression            # Named(expr, "a"): a user-named subexpression
System = system.System
default_precision = multiprec.default_precision
max_precision_allowed = multiprec.max_precision_allowed   # the ceiling adaptive precision climbs to, in digits
DOUBLE_PRECISION_DIGITS = multiprec.DOUBLE_PRECISION_DIGITS  # the digits of a double: what a result reached in double precision reports
precision = multiprec.precision                   # read, or set in place, the precision of a number or an array
at_precision = multiprec.at_precision             # a copy of a number or an array at a precision
max_precision = multiprec.max_precision           # the largest precision among numbers, arrays, or a list of them
from ._points import norm_inf, relative_distance, is_distinct_up_to   # points compared as the solve compares them (#304, #670)

# stopping a solve: Ctrl-C does this and raises KeyboardInterrupt; these do it programmatically
from ._pybertini import request_stop, clear_stop_request, stop_requested

# what bertini raises, one class for each thing you can do about it
from ._pybertini import (Error, InvalidArgument, InvalidOperation, UnsuitableSystem, ParseError,
                         NotSupported, InternalError, NumericalError, IncompatibleObserver)

# the multiprecision number types, hoisted to the top level (they also live in bertini.multiprec)
from .multiprec import complex_mp, real_mp, int_mp, rational_mp

# the interval types, hoisted likewise (they also live in bertini.interval)
from .interval import complex_iv_mp, real_iv_mp

# symbolic constants, ready to drop straight into expressions (bertini.E, bertini.Pi, bertini.I)
E = symbolics.E()
Pi = symbolics.Pi()
I = symbolics.Complex(0, 1)                     # imaginary unit -- no dedicated node, a complex leaf

# the everyday classes, hoisted to the top level for tab-completion.  They still live in their
# submodules (nag_algorithm.*, tracking.*); this just spares users the deep path.
from .nag_algorithm import (ZeroDimSolver, HomotopySolver, SolutionPathCollector, Slice, SliceValuedParameter,
                            StartSystemType)
from ._event_log import EventLog
from .system import Patch
from .tracking import (AMPTracker, DoublePrecisionTracker, MultiplePrecisionTracker,
                       SuccessCode, Predictor)

from ._calculus import jacobian
from ._randomize import randomize
from ._refine import newton_refine, NewtonRefineResult
from ._refine import _tracker_newton_refine as _tr
tracking._newton_refine.__doc__ = _tr.__doc__
tracking._newton_refine.__name__ = "newton_refine"
del _tr
from ._certify import certify, certify_same_root, distinct_certified_roots, Certificate, SameRootCertificate
from ._postprocess import postprocess_endgame
# dense linear algebra for the mp types (solve / LU), backed by eigenpy's decompositions
from . import linalg
from .random import random_matrix
from .random import random_vector, random_real, random_complex

# exact numbers (and arrays of them) into nodes; floats refused (ADR-0105)
from ._coefficients import to_symbolic

# the casual records surface: solve / save / load over the structured output directory
from .records import (solve, save, load, annotate, recorded_endpoints, provenance,
                      recording, records_dir, runs, tracks, crossing_checks,
                      provenance_graph, plot_chain, Point, Solution, ZeroDimResult, StartReference)
from . import records

# attach the friendly system-building methods and Slice.from_coefficients (was bertini.linalg.*)
from . import _system_ops as _system_ops
_system_ops.install(system.System)
from . import _parameters as _parameters
_parameters.install(system.System)
from . import _slice_ops as _slice_ops
_slice_ops.install(nag_algorithm.Slice)
from . import _parameter_homotopy as _parameter_homotopy
_parameter_homotopy.install()
from ._parameter_homotopy import parameter_homotopy, MovingParameters
from ._pybertini.system import ParameterHomotopy

# --- sympy interop (#295) ----------------------------------------------------------------------
# Make every function-tree node auto-convert to sympy (the `_sympy_` protocol), so sympy.sympify(node),
# sympy.Matrix(array_of_nodes), and sympy.det(J) work directly.  sympy is an optional dependency; the
# import only happens when the method is actually called (so importing bertini never needs sympy).
def _node_to_sympy(self):
    from bertini.sympy_bridge import to_sympy
    return to_sympy(self)


symbolics.AbstractNode._sympy_ = _node_to_sympy


# `bertini.sympy_bridge` is exposed lazily: accessing it imports the module (which raises a helpful
# ImportError if sympy is missing) without making sympy a hard dependency of `import bertini`.
def __getattr__(name):
    if name == 'sympy_bridge':
        import importlib
        return importlib.import_module('bertini.sympy_bridge')   # import_module avoids re-entering __getattr__
    raise AttributeError("module {!r} has no attribute {!r}".format(__name__, name))


# --- numpy-friendly elementwise helpers for the mp types (#298, #301) --------------------------
# Vectorized real/imag/abs/conj/round/sum/norm/is_real that stay mp-native, riding the native numpy
# ufunc loops on mp-dtype arrays and working element-wise on lists/mixed input (see the
# "Multiprecision numbers and NumPy" docs page, docs/source/numpy.rst).  These are attributes of the
# top-level module (bertini.abs, bertini.real, ...).  The builtin-shadowing names (abs, round, sum) are
# deliberately kept OUT of __all__, so `from bertini import *` never clobbers the Python builtins.
from . import _numpy_helpers as _numpy_helpers

# make np.real/np.imag/np.angle raise (instead of silently returning wrong values)
# on plain mp-complex arrays -- numpy has no user-dtype hook for component access,
# and a crash is better than incorrect values.  See _numpy_guard for the story.
from . import _numpy_guard as _numpy_guard
_numpy_guard.install()

# teach matplotlib to draw mp numbers -- and to refuse complex data at an axis rather
# than draw the real parts and call them the data.  See _matplotlib_bridge for the story.
# Registers whether matplotlib is imported before bertini or after it, and does not
# import matplotlib itself.
from . import _matplotlib_bridge as _matplotlib_bridge
_matplotlib_bridge.install()

# printing an object says what it is and where it has got to, rather than its address
from . import _repr as _repr
_repr.install()

# how far a solve has got, while it is still running.  solve(show_progress=...) is the
# everyday switch; the class is here for a caller who wants to set the redraw interval or
# watch a solver they are driving themselves.
from ._progress import ProgressReport

real = _numpy_helpers.real
imag = _numpy_helpers.imag
conj = _numpy_helpers.conj
arg = _numpy_helpers.arg
norm = _numpy_helpers.norm
is_real = _numpy_helpers.is_real
abs = _numpy_helpers.abs        # noqa: A001  (bertini.abs; not exported via *)
round = _numpy_helpers.round    # noqa: A001
sum = _numpy_helpers.sum        # noqa: A001

# --- the symbolic math vocabulary ----------------------------------------------------------------
# bertini.sin and the rest (bound from symbolics above) always build nodes; numbers are evaluated
# with numpy.  `from bertini.operators import *` gives them with E, Pi and I.  ADR-0105.
from . import operators



# https://stackoverflow.com/questions/44834/what-does-all-mean-in-python
# "a list of strings defining what symbols in a module will be exported when from <module> import * is used on the module"
__all__ = ['solve','save','load','annotate','recorded_endpoints','provenance','recording','records_dir','runs','tracks','crossing_checks','provenance_graph','plot_chain','Point','Solution','ZeroDimResult','StartReference','MovingParameters','records',
           'Variable','variables','gather_variables','VariableGroup','Named','system','System','Patch',
           'jacobian','randomize','linalg','random_matrix','random_vector','random_real','random_complex','to_symbolic',
           'complex_mp','real_mp','int_mp','rational_mp',
           'complex_iv_mp','real_iv_mp','interval',
           'nag_algorithm','default_precision','max_precision_allowed','DOUBLE_PRECISION_DIGITS','precision','at_precision','max_precision','is_distinct_up_to','norm_inf','relative_distance',
           'request_stop','clear_stop_request','stop_requested','ProgressReport',
           'Error','InvalidArgument','InvalidOperation','UnsuitableSystem','ParseError',
           'NotSupported','InternalError','NumericalError','IncompatibleObserver',
           'real','imag','conj','arg','norm','is_real',
           'tracking','endgame','logging','symbolics','parse','multiprec','random','parallel',
           'operators',
           # everyday classes hoisted to the top level
           'ZeroDimSolver','HomotopySolver','SolutionPathCollector','Slice','SliceValuedParameter','ParameterHomotopy','parameter_homotopy','EventLog',
           'AMPTracker','DoublePrecisionTracker','MultiplePrecisionTracker',
           # enums at the root
           'SuccessCode','Predictor','MonomialOrder','StartSystemType',
           # symbolic constants
           'E','Pi','I',
           'sin','cos','tan','asin','acos','atan','exp','log','sqrt',
           'canonicalize','monomial_order']
