# This file is part of Bertini 2.
#
# python/bertini/nag_algorithms/__init__.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/nag_algorithms/__init__.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/nag_algorithms/__init__.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""
nag_algorithms
"""


import numpy as _np

from bertini._pybertini import nag_algorithms as _pybnalag
from bertini._pybertini.nag_algorithms import *

# Ensure tracker classes have gained their .observers attribute (and PathDataCollector),
# which SolutionPathCollector relies on.  No cycle: bertini.tracking does not import this.
from .. import tracking as _tracking

# config structs gain update()/repr/to_dict/...; algorithm classes gain configure().
from ..config import _enhance_all, _enhance_owners
from .._pybertini import (InvalidArgument as _InvalidArgument, InvalidOperation as _InvalidOperation,
                          NotSupported as _NotSupported, UnsuitableSystem as _UnsuitableSystem)

# what homogenizing and patching a system raise when it cannot be written projectively; an
# InternalError is a bug and is not among them
_CANNOT_BE_PROJECTIVE = (_InvalidArgument, _InvalidOperation, _NotSupported, _UnsuitableSystem)
_enhance_all(_pybnalag)
_enhance_owners(_pybnalag)


# --- Slice: a Python sequence of linear forms ----------------------------------------------
#
# A Slice is a stack of linear forms; treat it as a Python sequence, following list semantics:
#   * an integer index selects an ELEMENT -- the i-th form's coefficient VECTOR (a 1-D array);
#     "a single linear form is a vector".  Iterating the slice yields these form vectors.
#   * a Python slice (s[i:j]) selects a SUB-COLLECTION -- a new (sub-)Slice (same type).  A list /
#     tuple of indices likewise selects a sub-Slice (a numpy-flavoured multi-select).
# The whole coefficient matrix is `coefficients()` (always 2-D); see the coefficients wrapper below.
#
# The vector-vs-matrix distinction is thus explicit (element index vs collection slice / matrix
# accessor), never an emergent property of the form count -- which is exactly the eigenpy 1-D
# "collapse" footgun we are insulating callers from.  See docs/adr for the eigenpy shape rule.

# The bound coefficients() is 2-D for every slice (b2 converts matrices itself, ADR-0104), but the
# 2-D shape is this accessor's contract (ADR-0033): the wrapper reshapes to (num_forms,
# num_variables+1) from the dimensions known in C++, so it holds whatever the binding library does.
_slice_coefficients_native = _pybnalag.Slice.coefficients if hasattr(_pybnalag, 'Slice') else None


def _slice_coefficients(self):
    """The augmented coefficient matrix of the slice's linear forms -- **always 2-D**.

    Shape ``(num_forms, num_variables + 1)``: one row per linear form, the trailing column carrying
    each form's constant term.  This holds for a single-form slice too.  The 2-D shape is part of
    *this* accessor's contract -- ours, not the binding's -- so it is stable across binding
    libraries; see ``docs/adr/0033``.  One form's coefficient *vector* is a row of it:
    ``slice.coefficients()[i]``.

    Examples
    --------
    >>> import bertini                                                   # doctest: +SKIP
    >>> import bertini                                                   # doctest: +SKIP
    >>> x, y = bertini.Variable('x'), bertini.Variable('y')             # doctest: +SKIP
    >>> bertini.Slice.from_coefficients([[2, 3, 1]], [x, y]).coefficients().shape  # doctest: +SKIP
    (1, 3)
    """
    import numpy as np
    raw = np.asarray(_slice_coefficients_native(self))
    return raw.reshape(self.dimension(), self.num_variables() + 1)


def _slice_getitem(self, key):
    """Index a slice like a Python sequence of its linear forms.

    Every index gives a Slice: a slice stays a slice.

    * ``slice[i]`` (an integer) -> the i-th linear form, as a Slice of one form.  Iterating
      (``for form in slice``) yields these.
    * ``slice[i:j]`` (a Python slice) -> a Slice of those forms.  A list/tuple of indices
      (``slice[[0, 2]]``) likewise.

    The numbers are asked for by name: :meth:`coefficients` is the matrix, always 2-D, and
    ``slice.coefficients()[i]`` is one form's coefficient vector.  See ``docs/adr/0033``.

    Examples
    --------
    >>> import bertini                                                   # doctest: +SKIP
    >>> x, y = bertini.Variable('x'), bertini.Variable('y')             # doctest: +SKIP
    >>> s = bertini.Slice.from_coefficients([[2, 3, 1], [1, -1, 4]], [x, y])  # doctest: +SKIP
    >>> s[0].dimension()           # the first form, a Slice of one form  # doctest: +SKIP
    1
    >>> s[:1].dimension()          # the same forms, by a range           # doctest: +SKIP
    1
    >>> (s[1] & s[0]).dimension()  # put together again, in another order # doctest: +SKIP
    2
    """
    n = self.dimension()
    if isinstance(key, slice):
        return self.rows(list(range(*key.indices(n))))
    if isinstance(key, (list, tuple)):
        return self.rows([int(k) + n if int(k) < 0 else int(k) for k in key])
    k = int(key)
    if k < 0:
        k += n
    if not (0 <= k < n):
        raise IndexError("slice form index {!r} out of range [0, {})".format(key, n))
    return self.rows([k])                                              # one form, still a Slice


_SLICE_DOC = """A linear slice: a stack of linear forms M [x ; 1] that cuts a positive-dimensional
component down to witness points.  The linear part of a witness set.

A slice is a Python **sequence of its linear forms**:

* ``len(slice)`` -- the number of forms (the slice's dimension).
* ``slice[i]`` (integer) -- the i-th form, as a Slice of one form.  Iterating yields these.
* ``slice[i:j]`` / ``slice[[i, j]]`` -- a Slice of those forms.
* ``top & bottom`` -- the Slice with the forms of both.
* ``slice.coefficients()`` -- the whole augmented coefficient matrix, **always 2-D**
  ``(num_forms, num_variables+1)``; ``slice.coefficients()[i]`` is one form's coefficient vector.

Every index gives a Slice, and the numbers are asked for by name -- so a shape is never inferred
from the form count, and it is stable regardless of the binding library's shape conventions
(docs/adr/0033).

A slice does NOT own homogenization -- the system does.  ``system.add(slice)`` appends the forms
to a system (folding the constant onto the homogenizing variable if the system was homogenized);
``slice.as_system()`` returns a standalone System of just the forms.  Build slices with
``Slice.random_complex`` / ``Slice.random_real`` / ``Slice.from_coefficients`` (or
``bertini.bertini.Slice.from_coefficients`` for exact numpy/list coefficients).
"""

if hasattr(_pybnalag, 'Slice'):
    _pybnalag.Slice.coefficients = _slice_coefficients
    _pybnalag.Slice.__getitem__ = _slice_getitem
    _pybnalag.Slice.__len__ = lambda self: self.dimension()
    try:
        _pybnalag.Slice.__doc__ = _SLICE_DOC
    except (AttributeError, TypeError):
        pass   # some Boost.Python builds make the class docstring read-only; the methods carry docs


# --- Bertini 1 / classic emission -----------------------------------------------------------
#
# A slice's linear forms are ordinary System functions (the classic writer expands the
# LinearFormsBlock), so a slice emits its classic text via its standalone system.  A witness set
# emits its SQUARE system -- the witness set's system with the slice's forms appended
# (concatenate) -- which is what you would track in Bertini 1 for cross-validation.  Like
# System.to_classic_input, these write the system alone; bertini.classic.input_file adds settings.
def _slice_to_classic_input(self, **settings):
    """This slice's linear forms in Bertini 1's classic syntax: the body of an INPUT section, with no
    settings (see System.to_classic_input; bertini.classic.input_file writes a whole file)."""
    _refuse_classic_settings('Slice', settings)
    return self.as_system().to_classic_input()


def _witness_system(self):
    """The square system whose isolated solutions are the witness points: this witness set's system
    with the slice's linear forms appended.  Requires the slice and system to share variables.

    Built by cloning the system (a copy sharing the variable nodes, so the witness set is left
    unmutated) and adding the slice to the clone.  That is homogenization-aware -- if the system was
    homogenized, it folds the slice's constant onto the homogenizing variable so the appended forms
    match the rest of the system -- which plain concatenate (a generic same-structure append) is not."""
    from bertini.system import clone
    sys = clone(self.get_system())
    sys.add(self.get_slice())
    return sys


def _witness_to_classic_input(self, **settings):
    """The witness (square) system in Bertini 1's classic syntax: the body of an INPUT section, with
    no settings (see System.to_classic_input; bertini.classic.input_file writes a whole file)."""
    _refuse_classic_settings('WitnessSet', settings)
    return self.witness_system().to_classic_input()


def _refuse_classic_settings(owner, settings):
    """Refuse settings handed to a to_classic_input, which before 5.0 wrote them into a CONFIG section."""
    if settings:
        raise TypeError(
            "{0}.to_classic_input() writes the system alone since bertini 5.0, and takes no settings "
            "(it was given {1}).  Settings belong to a solver: set them on one, and write a whole "
            "file with bertini.classic.input_file(system, solver).".format(
                owner, ', '.join(sorted(settings))))


def _retired_solver_to_classic_input(self, *args, **kwargs):
    """Retired in 5.0: bertini.classic.input_file(system, solver) writes a whole file."""
    raise AttributeError(
        "{0}.to_classic_input(system) was retired in bertini 5.0.  Write a whole classic file with "
        "bertini.classic.input_file(system, solver), or the solver's settings alone with "
        "solver.to_classic_config().".format(type(self).__name__))


if hasattr(_pybnalag, 'Slice'):
    _pybnalag.Slice.to_classic_input = _slice_to_classic_input


def _plural(n, noun):
    return f"{n} {noun}" if n == 1 else f"{n} {noun}s"


def _witness_repr(self):
    """A concise summary: the component's dimension and degree, and a one-line description of the
    system and slice it carries.  (The slice and system have their own detailed reprs.)"""
    try:
        consistent = 'consistent' if self.is_consistent() else 'INCONSISTENT'
    except Exception:
        consistent = 'consistency unknown'

    lines = ["WitnessSet -- dimension {}, degree {} ({})".format(
        self.dimension(), self.degree(), consistent)]

    try:
        s = self.get_slice()
        lines.append("  slice:  {} on {}".format(
            _plural(s.dimension(), 'linear form'), _plural(s.num_variables(), 'variable')))
    except Exception:
        lines.append("  slice:  <none>")

    try:
        sysm = self.get_system()
        lines.append("  system: {} on {}".format(
            _plural(sysm.num_functions(), 'function'), _plural(sysm.num_variables(), 'variable')))
    except Exception:
        lines.append("  system: <none>")

    return "\n".join(lines)


for _ws_name in dir(_pybnalag):
    if _ws_name.startswith('WitnessSet'):
        _ws_cls = getattr(_pybnalag, _ws_name)
        if isinstance(_ws_cls, type):
            _ws_cls.witness_system = _witness_system
            _ws_cls.to_classic_input = _witness_to_classic_input
            _ws_cls.__repr__ = _witness_repr
            _ws_cls.__str__ = _witness_repr


# --- to_dataframe: a ZeroDim solve as a pandas DataFrame -- the "database of solutions" ---
#
# One ROW per solution (per tracked path): the solution, then one column for each fact about the
# path, then the system.  Once it is a DataFrame, every category and its metadata is a one-line
# filter -- df[df.is_finite], df[df.is_real & ~df.is_singular], df[~df.is_finite] (at infinity).
#
# pandas is an OPTIONAL dependency (mirrors meta_observer's collector-as-DataFrame): the result's
# collections (result.solutions, result.paths.endpoints, result.paths.metadata) are the no-pandas
# path; to_dataframe raises a helpful ImportError if pandas is missing.

# A path's metadata is one object for each stage of the solve, and a table of solutions is flat,
# so each column says where in the metadata it is read, as a dotted name of an attribute.  A
# column whose fact is kept for each stage holds the whole path's, which the metadata itself works
# out (``max_precision_used``, ``latest_time_used`` and the rest), as it did when the metadata was
# one flat object.  The classification flags come first, since they are what you filter on.
_DATAFRAME_COLUMNS_FROM_METADATA = (
    ('path_index', 'path_index'),
    ('is_finite', 'endpoint.is_finite'),
    ('is_real', 'endpoint.is_real'),
    ('is_singular', 'solution.is_singular'),
    ('is_nonsolution', 'endpoint.is_nonsolution'),
    ('crossing_detected', 'midpath.crossing_detected'),
    ('crossing_unresolved', 'midpath.crossing_unresolved'),
    ('num_times_tracked_again', 'midpath.num_times_tracked_again'),
    ('multiplicity', 'solution.multiplicity'),
    ('is_solution_representative', 'solution.is_solution_representative'),
    ('condition_number_internal_coords', 'endgame.condition_number_internal_coords'),
    ('singular_values_internal_coords', 'endgame.singular_values_internal_coords'),
    ('condition_number_user_coords', 'endgame.condition_number_user_coords'),
    ('singular_values_user_coords', 'endgame.singular_values_user_coords'),
    ('function_residual', 'endgame.function_residual'),
    ('newton_residual', 'endgame.newton_residual'),
    ('accuracy_estimate_internal_coords', 'endgame.accuracy_estimate_internal_coords'),
    ('accuracy_estimate_user_coords', 'endgame.accuracy_estimate_user_coords'),
    ('precision_digits', 'endgame.precision_digits'),
    ('accuracy_digits', 'endgame.accuracy_digits'),
    ('cycle_number', 'endgame.cycle_number'),
    ('endgame_success_code', 'endgame.success_code'),
    ('pre_endgame_success_code', 'pre_endgame.success_code'),
    ('latest_time_used', 'latest_time_used'),
    ('precision_changed', 'precision_changed'),
    ('max_precision_used', 'max_precision_used'),
    ('time_of_first_prec_increase', 'time_of_first_prec_increase'),
    ('path_time_seconds', 'time_seconds'),
    ('num_successful_steps', 'num_successful_steps'),
    ('num_failed_steps', 'num_failed_steps'),
    ('latest_path_point', 'latest_path_point'),
    ('wall_clock_limit_seconds', 'pre_endgame.wall_clock_limit_seconds'),
    ('error_message', 'error_message'),
)


def _read_dataframe_column(metadata, where):
    """The value of one column for one path: ``where`` is the dotted name of an attribute of its metadata."""
    value = metadata
    for name in where.split('.'):
        value = getattr(value, name)
    return value


#: The columns of ``ZeroDimResult.to_dataframe``, in order: ``solution``, the whole point in one
#: cell; one column for each fact about the path, read from its metadata; and ``system``, the
#: system the solution is a solution of.
DATAFRAME_COLUMNS = (('solution',)
                     + tuple(column for column, _ in _DATAFRAME_COLUMNS_FROM_METADATA)
                     + ('system',))


# --- observers on each path: observe_paths, observer_types, paths ----------------------------
from . import _path_observers
from ._path_observers import Path, Paths, PathTracks, Track, EndgameTrack, Attempt, ObserverTypes, EventTypes


def _precision_type_of_solver(solver):
    """``'adaptive'``, ``'multiple'`` or ``'double'``: the precision model a bound solver class names."""
    name = type(solver).__name__
    return ('adaptive' if name.endswith('AdaptivePrecision') else
            'multiple' if name.endswith('FixedMultiplePrecision') else 'double')


def _tracker_class(solver):
    """The class of the tracker ``solver`` tracks with, for its precision."""
    from bertini import tracking as _tracking
    return {'adaptive': _tracking.AMPTracker, 'multiple': _tracking.MultiplePrecisionTracker,
            'double': _tracking.DoublePrecisionTracker}[_precision_type_of_solver(solver)]


def _selected_endgame_class(solver):
    """The native class of the endgame ``solver``'s setting ``zero_dim.endgame`` selects, for its precision."""
    import bertini.endgame                          # attaches each native class's observer module
    from bertini._pybertini import endgame as _native_endgames
    precision = {'adaptive': 'AMP', 'multiple': 'FixedMultiple', 'double': 'FixedDouble'}[_precision_type_of_solver(solver)]
    flavor = {'powerseries': 'PowerSeries', 'cauchy': 'Cauchy', 'none': 'No'}[solver.get_config('zero_dim').endgame]
    return getattr(_native_endgames, precision + flavor + 'Endgame')


def _solver_observer_types(self):
    """The observer classes that go with this solver's tracker and its selected endgame, for ``observe_paths``."""
    from .._event_log import EventLog
    return ObserverTypes(tracker=_tracker_class(self)._observers_module,
                         endgame=_selected_endgame_class(self)._observers_module,
                         of_both={'EventLog': EventLog})


def _solver_event_types(self):
    """The event classes this solver's tracker and its selected endgame emit, for telling events apart in an observer."""
    return EventTypes(tracker=_tracker_class(self)._observers_module,
                      endgame=_selected_endgame_class(self)._observers_module)


def _attach_path_observers():
    """Give every solver class observe_paths, stop_observing_paths, observer_types and event_types (idempotent)."""
    for name in dir(_pybnalag):
        if not name.startswith(('ZeroDimSolver', 'HomotopySolver')):
            continue
        cls = getattr(_pybnalag, name)
        if not isinstance(cls, type) or getattr(cls, '_b2_has_path_observers', False):
            continue
        cls.observe_paths = _path_observers._observe_paths
        cls.observe_paths.__name__ = 'observe_paths'
        cls.stop_observing_paths = _path_observers._stop_observing_paths
        cls.stop_observing_paths.__name__ = 'stop_observing_paths'
        cls.observer_types = property(_solver_observer_types)
        cls.event_types = property(_solver_event_types)
        cls.to_classic_input = _retired_solver_to_classic_input
        cls._b2_has_path_observers = True


_attach_path_observers()


# --- solve() returns a ZeroDimResult; partial_result holds what a solve that did not return got to ---
#
# A result belongs to its solve: the solver keeps none of it.  The one thing a solver keeps is the
# result of a solve that did not return, in partial_result, until the next solve begins.
def _describe_solver(cls_name, endgame):
    """A friendly label from a bound solver class name and the endgame its setting selects, e.g.
    ('ZeroDimSolverAdaptivePrecision', 'cauchy') -> 'ZeroDimSolver[cauchy, adaptive precision]'."""
    for kind in ('ZeroDimSolver', 'HomotopySolver'):
        if cls_name.startswith(kind):
            rest = cls_name[len(kind):]
            prec = ('double' if 'Double' in rest else
                    'fixed-multiple' if 'FixedMultiple' in rest else
                    'adaptive' if 'Adaptive' in rest else '?')
            return '{}[{}, {} precision]'.format(kind, endgame, prec)
    return cls_name


def _solver_repr(self):
    """A readable one-line summary of the solver: its kind, its endgame and its precision model."""
    return '<{}>'.format(_describe_solver(type(self).__name__, self.get_config('zero_dim').endgame))


def _solver_partial_result(self):
    """What the last solve had computed when it did not return, or ``None``.

    A solve that returns, and one that was stopped with :func:`bertini.request_stop`, leave this
    ``None``: the result is what ``solve`` returned.  A solve that raised an error, and one that
    was interrupted with Ctrl-C, did not return a result, and the paths that had finished are kept
    here as a :class:`~bertini.records.ZeroDimResult` until the next ``solve`` begins.
    """
    return getattr(self, '_partial_result_of_last_solve', None)


# what a solve's settings_per_path may give, by its name in a settings dict: the attribute of the
# bound entry that takes it
_SETTINGS_A_PATH_MAY_HAVE = {
    'stepping': 'stepping', 'newton': 'newton', 'tracker': 'tracker', 'tolerances': 'tolerances',
    'during_endgame': 'during_endgame', 'endgame': 'endgame_config', 'security': 'security',
    'power_series': 'power_series', 'cauchy': 'cauchy'}


def _settings_for_some_paths(solver, settings_per_path, num_paths):
    """The entries the bound solve takes, made from a solve's ``settings_per_path``.

    Each pair is ``(settings, which)``.  ``settings`` is a dict as :meth:`set_settings` takes; a
    config given as a dict of fields is the solver's own, as it is for this solve, with those
    fields changed.  ``which`` is an iterable of path indices, or a function of a path's index.
    """
    import operator
    from bertini.config import _resolve_config_class, _updated_config, _did_you_mean

    if settings_per_path is None:
        return []
    example = "settings_per_path=[({'stepping': {'max_step_size': '1/100'}}, [3, 5])]"
    entries = []
    for pair in settings_per_path:
        if not isinstance(pair, (tuple, list)) or len(pair) != 2 or not isinstance(pair[0], dict):
            raise TypeError("settings_per_path is a list of pairs (settings, which paths), the settings a dict "
                            "of configs keyed by their names: " + example)
        settings, which = pair
        entry = _pybnalag._SettingsForSomePaths()
        if callable(which):
            entry.paths = [index for index in range(num_paths) if which(index)]
        else:
            try:
                entry.paths = [operator.index(index) for index in which]
            except TypeError:
                raise TypeError("settings_per_path: which paths is a list of path indices, or a function of a "
                                "path's index that says whether the path is one of them: " + example) from None
        for key, value in settings.items():
            if key == 'zero_dim':
                # of the solve's own config, only which endgame finishes a path can differ by path
                if not isinstance(value, dict) or set(value) != {'endgame'}:
                    raise ValueError("settings_per_path: of 'zero_dim', only the endgame can be given to some "
                                     "paths: {'zero_dim': {'endgame': 'cauchy'}}")
                entry.endgame = value['endgame']
                continue
            if key not in _SETTINGS_A_PATH_MAY_HAVE:
                names = sorted(_SETTINGS_A_PATH_MAY_HAVE) + ['zero_dim']
                raise KeyError("settings_per_path: {0!r} is not a config some paths can be given.{1}  These are: "
                               "{2}".format(key, _did_you_mean(key, names), names))
            holder, cls = _resolve_config_class(solver, key)
            if isinstance(value, cls):
                config = value
            elif isinstance(value, dict):
                config = _updated_config(holder, cls, value)
            else:
                raise TypeError("settings_per_path: the value for {0!r} is a {1} or a dict of its fields, "
                                "not a {2}".format(key, cls.__name__, type(value).__name__))
            setattr(entry, _SETTINGS_A_PATH_MAY_HAVE[key], config)
        entries.append(entry)
    return entries


def _solve_and_return_the_result(solver, run_native, settings, show_progress, communicator,
                                 settings_per_path=None, num_paths=0, seed=None):
    """Run one solve and return its :class:`~bertini.records.ZeroDimResult`: the part every solve of
    every solver shares.

    ``settings`` are given to the solver for this solve and taken back afterwards, whatever
    happens, a config name the solver does not have included.  ``settings_per_path`` are read with
    the solve's settings in force, and ``run_native`` is called with the entries made from them.
    With a ``seed`` the solve runs inside the scope of that seed and derives none.  An error, or
    Ctrl-C, keeps what the paths had computed in ``solver.partial_result``.
    """
    if seed is None:
        return _solve_under_the_seed_in_force(solver, run_native, settings, show_progress, communicator,
                                              settings_per_path, num_paths)
    from bertini import random as _random
    with _random._ScopedSolveSeed(int(seed)):
        return _solve_under_the_seed_in_force(solver, run_native, settings, show_progress, communicator,
                                              settings_per_path, num_paths)


def _solve_under_the_seed_in_force(solver, run_native, settings, show_progress, communicator,
                                   settings_per_path, num_paths):
    """What :func:`_solve_and_return_the_result` does once the seed is settled."""
    from bertini.records import ZeroDimResult
    from bertini._progress import watching

    solver._partial_result_of_last_solve = None

    def as_zero_dim_result(bound_result):
        return ZeroDimResult(bound_result, directory=solver.records_path())

    settings_before = None
    if settings:
        if not isinstance(settings, dict):
            raise TypeError("settings is a dict of configs, keyed by their names, as get_settings() gives: "
                            "settings={'endgame': {'final_tolerance': '1e-13'}}")
        settings_before = solver.get_settings()
    try:
        if settings:
            solver.set_settings(settings, strict=True)
        for_some_paths = settings_per_path if _are_bound_entries(settings_per_path) \
            else _settings_for_some_paths(solver, settings_per_path, num_paths)
        with watching(solver, show_progress, communicator=communicator):
            try:
                bound_result, was_interrupted = run_native(for_some_paths)
            except BaseException:
                if solver._has_partial_result():
                    solver._partial_result_of_last_solve = as_zero_dim_result(solver._partial_result())
                raise
            result = as_zero_dim_result(bound_result)
            if was_interrupted:
                # the solve stopped and returned, and its result is kept before the interrupt is raised
                solver._partial_result_of_last_solve = result
                raise KeyboardInterrupt
        return result
    finally:
        if settings_before is not None:
            solver.set_settings(settings_before)


_SOLVE_RETURNS = """
    Returns
    -------
    ZeroDimResult
        What this solve found: its solutions, every path, and what it was asked.  The solver keeps
        none of it: solving again makes another result, and this one outlives the solver.
    """

_SOLVE_ERRORS = """
    A numerical error on one path ends that path, as ``SuccessCode.NumericalError``; any other
    error, such as an exception raised by an observer, stops the solve and is raised from here on
    any number of threads.  The paths that finished are then kept in :attr:`partial_result`, until
    the next ``solve``.  Ctrl-C stops the solve in the same way and raises ``KeyboardInterrupt``.
    A stop asked for with :func:`bertini.request_stop`, or by a wall-clock budget, is not an error:
    the result comes back with ``was_stopped_early`` true.
    """

def _are_bound_entries(settings_per_path):
    """Whether these are entries the bound solve takes as they are, as a solve made from the records gives."""
    return isinstance(settings_per_path, list) and bool(settings_per_path) and all(
        isinstance(entry, _pybnalag._SettingsForSomePaths) for entry in settings_per_path)


_SOLVE_SHARED_PARAMETERS = """
    settings : dict, optional
        Configs for this solve only, in the form :meth:`get_settings` gives and :meth:`set_settings`
        takes: ``{'endgame': {'final_tolerance': '1e-13'}}``, or a config object for a name.  The
        solver's own settings are as they were afterwards; to change them for every solve, use
        ``set`` or ``set_settings``.  An unknown config name raises.
    settings_per_path : list of (dict, which paths), optional
        Settings that some paths of this solve run with in place of the solver's.  Each pair gives
        settings, in the form ``settings`` has, and the paths they are for: a list of path indices,
        or a function of a path's index that says whether the path is one of them::

            solver.solve(settings_per_path=[({'stepping': {'max_step_size': '1/100'}}, [3, 5]),
                                            ({'zero_dim': {'endgame': 'cauchy'}}, lambda i: i % 2 == 1)])

        A config given as a dict of fields is the solver's own, as it is for this solve, with those
        fields changed.  What a path can be given: ``stepping``, ``newton``, ``tracker``,
        ``tolerances``, ``during_endgame``, the endgames' ``endgame``, ``security``,
        ``power_series`` and ``cauchy``, and which endgame finishes it, ``{'zero_dim': {'endgame':
        ...}}``.  What the solve does to its paths together, the midpath check and the grouping of
        endpoints into solutions, reads the solver's settings.  Two pairs may not give one path the
        same config, and an index no path has is refused.  They are part of what the solve is
        asked: its run id is not that of the solve without them.
    communicator : mpi4py communicator, optional
        Solve across the processes of this communicator.  On a rank other than the manager's the
        result is empty.
    show_progress : bool, optional
        Report how far the solve has got.  On by default; it draws nothing unless the solve runs
        past a few seconds and stderr is a terminal.  Pass ``False`` to be certain of silence.
    seed : int, optional
        The seed this solve runs under.  ``solver.solve(seed=k)`` and ``bertini.solve(system,
        seed=k)`` are one spelling with one meaning: the solve runs under exactly that seed and
        derives none, and the master seed (:func:`bertini.random.seed`) and the random
        state are as they were afterwards.  Omitted, the solve derives its seed from the master
        seed and what it is asked, its settings included, so a solve with other settings is
        another run that draws its own random numbers.  Solves asked different things under one
        stated seed draw the same: a ``ZeroDimSolver``'s solves have one start system, one gamma
        and one patch, a ``HomotopySolver``'s one random gamma, and a path with the same key the
        same random streams.  That is how two solves with different settings are compared path
        for path.  With ``communicator``, every rank gives the same seed.
"""


def _zero_dim_solve(self, communicator=None, settings=None, show_progress=True, settings_per_path=None, seed=None):
    # the number of paths is asked only when it is needed: counting them builds the start system of
    # the solve the solver would run now, and a solve with other settings builds its own
    num_paths = self._num_start_points() if settings_per_path and not _are_bound_entries(settings_per_path) else 0
    return _solve_and_return_the_result(
        self, lambda for_some_paths: self._solve(communicator, for_some_paths), settings, show_progress,
        communicator, settings_per_path, num_paths, seed)


_zero_dim_solve.__name__ = 'solve'
_zero_dim_solve.__doc__ = """Solve the system: a path from each point of the start system this solver built.
""" + _SOLVE_ERRORS + """
    Parameters
    ----------""" + _SOLVE_SHARED_PARAMETERS + _SOLVE_RETURNS


def _homotopy_solve(self, start_points, *, start_parameters=None, target_parameters=None,
                    settings=None, settings_per_path=None, communicator=None, show_progress=True, seed=None):
    entries, indices, run_id, values_of_the_result, keys = _the_start(start_points)
    points = _coerce_start_points(entries)
    digits = getattr(self, '_digits_of_its_start_points', None)
    if digits is not None:
        # a fixed multiple-precision tracker starts only from points at its own precision (#119)
        from bertini.multiprec import at_precision as _at_precision
        points = [_at_precision(p, digits) if len(p) else p for p in points]

    if self._is_for_a_parameter_homotopy() and (isinstance(start_parameters, list) or isinstance(target_parameters, list)
                                                or isinstance(values_of_the_result, list)):
        # each path has its own start and target
        family = self._family
        if communicator is not None:
            raise TypeError("a solve that gives each path its own values runs on threads, and not on a group of "
                            "processes: leave communicator out")
        start_of_each_path, target_of_each_path = _the_values_of_each_path(
            family, values_of_the_result, start_parameters, target_parameters, len(points))

        def run_native(for_some_paths):
            return self._solve_parameter_homotopy_with_values_per_path(
                points, indices, run_id, keys, start_of_each_path, target_of_each_path, for_some_paths)
    elif self._is_for_a_parameter_homotopy():
        family = self._family
        start = _the_start_values(family, values_of_the_result, start_parameters)
        if target_parameters is None:
            raise TypeError("this solver's homotopy is a family's parameter homotopy, so each solve says the values "
                            "at its target: solve(start, target_parameters={...})")
        from bertini._parameters import _values_as_lists
        start_lists = _values_as_lists(family, start, "start")
        target_lists = _values_as_lists(family, target_parameters, "target")

        def run_native(for_some_paths):
            return self._solve_parameter_homotopy(points, indices, run_id, keys, *start_lists, *target_lists,
                                                  communicator, for_some_paths)
    else:
        if start_parameters is not None or target_parameters is not None:
            raise TypeError("this solver's homotopy has no parameters, so its solves take no values: solve(start)")

        def run_native(for_some_paths):
            return self._solve_from(points, indices, run_id, keys, communicator, for_some_paths)

    # the solve derives its own seed from what it is asked (ADR-0130): nothing is advanced here
    from bertini.records import _record_where_the_paths_start
    _record_where_the_paths_start(self, entries, points)
    return _solve_and_return_the_result(self, run_native, settings, show_progress, communicator,
                                        settings_per_path, len(points), seed)


_homotopy_solve.__name__ = 'solve'
_homotopy_solve.__doc__ = """Track a path from each start point, and classify where the paths end.

    For a family's parameter homotopy, the solve gives the values at the target, and at the start
    unless the start points come from a result that knows them::

        generic = bertini.solve(family.specialize(s=bertini.random.complex_bounded_modulus()))
        solver  = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
        here    = solver.solve(generic, target_parameters={s: 9})

    Each solve derives its seed from the master seed (:func:`bertini.random.seed`) and
    what it is asked (the homotopy, the values, the settings), and from nothing else.  So each
    member of a sweep has its own random gamma, the same whatever order the sweep takes; the same
    solve asked twice under one master seed is the same run, recalled, resumed or computed again to
    the same bits; a solve from some of another's start points has that solve's gamma, and each
    path the bits it had there; and another master seed gives another run.  A sweep that wants one
    gamma for every member states it, ``bertini.parameter_homotopy(family, gamma=g)``, or states
    one seed for every solve, ``solver.solve(..., seed=k)``, which draws one random gamma for all.

    **Each path with its own start and target.**  When ``start_parameters`` or
    ``target_parameters`` is a list, it has one entry for each start point, in order, and path
    ``k`` goes from its own start values to its own target values.  A dict beside a list is the
    same for every path::

        result = solver.solve(points, start_parameters=[{s: 4}, {s: 9}], target_parameters=[{s: 9}, {s: 16}])
        result.paths[1].parameters          # {s: 16}
        result.paths[1].start_parameters    # {s: 9}
        result.solutions[0].parameters      # a solution is a solution of one member

    Paths with the same target values end on one member of the family, and their endpoints are
    grouped into that member's solutions.  Two targets are never mixed: endpoints of paths with
    different targets are different solutions however close they are.  Targets are the same when
    their values are equal as given, exactly.  ``result.parameters`` raises unless
    ``result.has_one_target``.  Every path's values are tried before any path is tracked.  This
    solve runs on threads (``communicator`` is refused).  It is recorded and recalled as any solve
    is: the run's file says each distinct set of values once, and which homotopy each path runs on.
""" + _SOLVE_ERRORS + """
    Parameters
    ----------
    start_points : ZeroDimResult, solutions, or a list of points
        Where the paths start.  A result's solutions, or a view or slice of them
        (``generic.solutions.real``), say where each came from: ``result.paths[k].start`` is the
        solution path ``k`` started at.  Points given bare are in the coordinates of the system
        they solve, as any solution is.
    start_parameters : dict, or list of dict, optional
        For a parameter homotopy, a value for every parameter of the family at the start, keyed by
        the parameters.  Needed for points given bare, and for a result of a system that is not a
        member of the family.  A result of a member knows the values it was solved at, and giving
        them as well is refused: there is one way to say them.  A list gives each path its own;
        see below.
    target_parameters : dict, or list of dict, optional
        For a parameter homotopy, the values at the end of the paths: what it names moves, and
        what it does not name is held.  Required for a parameter homotopy; refused otherwise.
        A list gives each path its own.""" \
    + _SOLVE_SHARED_PARAMETERS + _SOLVE_RETURNS


def _solve_as_recorded(self, directory, run, show_progress=False, for_some_paths=()):
    """A recorded run tracked again as its run's file says each path runs with (its start point,
    its values and its random stream key), with the settings some of its paths were recorded with:
    what :func:`bertini.records.retrack` runs, inside the scope of the recorded seed.  Not for other
    use."""
    return _solve_and_return_the_result(
        self, lambda entries: self._solve_the_recorded_run(directory, run, entries),
        None, show_progress, None, list(for_some_paths))


def _the_start(start_points):
    """Where the paths start: the points, each one's index in the set it came from, that set's run
    id, the values of the parameters the set was solved at (``None`` for points given bare), and
    the random stream key of each point's path, which for a solution is its representative path's
    key in its result and for an endpoint read from the records its path's (an empty list for
    points given bare)."""
    from bertini.records import ZeroDimResult, Solutions, Solution
    # A frequent mix-up (issue #258): passing the solver whose solutions were wanted.  A solver is
    # not iterable, and listing it would raise a cryptic error naming an opaque class.
    if hasattr(start_points, 'solve') and hasattr(start_points, 'observe_paths'):
        raise TypeError(
            "the start points are points, or a result of a solve, and a {} solver was passed.  Solve "
            "it and pass what it returns:\n"
            "    start_result = start_solver.solve()\n"
            "    solver.solve(start_result, ...)".format(type(start_points).__name__))
    if isinstance(start_points, ZeroDimResult):
        start_points = start_points.solutions
    def keys_of(bound, solutions):
        if any(s._representative_path is None for s in solutions):
            return []
        return [bound._path_random_stream_key(s._representative_path) for s in solutions]
    if isinstance(start_points, Solutions):
        bound = start_points._result
        entries = list(start_points)
        return (entries, [s.index for s in entries], bound.run_id(), bound._parameters(), keys_of(bound, entries))
    entries = list(start_points)
    bounds = {id(getattr(p, '_result', None)) for p in entries}
    if entries and all(isinstance(p, Solution) and p._result is not None for p in entries) and len(bounds) == 1:
        bound = entries[0]._result      # solutions of one result, listed by hand
        return (entries, [s.index for s in entries], bound.run_id(), bound._parameters(), keys_of(bound, entries))
    if entries and all(isinstance(p, Solution) and p._recorded_run is not None for p in entries) \
            and len({p._recorded_run for p in entries}) == 1:
        # solutions read from one run's answers (recorded_solutions): each knows its index and its
        # key there, as a solution of the result does, so the start is said as it would be from the
        # result itself
        values = None
        if entries[0]._recorded_parameters is not None:
            targets = {p._recorded_target for p in entries}
            values = entries[0]._recorded_parameters if len(targets) == 1 else [p._recorded_parameters for p in entries]
        return (entries, [p.index for p in entries], entries[0]._recorded_run, values, [p._recorded_key for p in entries])
    if entries and all(isinstance(p, Solution) and p._recorded_key is not None for p in entries):
        # endpoints read from the records (recorded_endpoints): each knows the key of its path's
        # random streams, which its new path keeps, and for a run of a family's parameter homotopy
        # its member's values, one set for all when they ended on one member, and otherwise one for
        # each point.  The start is said by the points, since an endpoint has no index among a
        # run's solutions.
        values = None
        if all(p._recorded_parameters is not None for p in entries):
            targets = {p._recorded_target for p in entries}
            values = entries[0]._recorded_parameters if len(targets) == 1 else [p._recorded_parameters for p in entries]
        return (entries, [], '', values, [p._recorded_key for p in entries])
    return (entries, [], '', None, [])


def _the_start_values(family, values_of_the_result, start_parameters):
    """The values at the start of a parameter homotopy solve: the result's, when the start points
    are solutions of a member of the family, and otherwise the ones given."""
    parameters_of_the_family = list(family.parameters) + list(family.slices)
    if values_of_the_result is None:
        if start_parameters is None:
            raise TypeError("these start points are given bare, so the solve needs the values they solve: "
                            "solve(points, start_parameters={...}, target_parameters={...})")
        return start_parameters
    known = [p for p in parameters_of_the_family if p in values_of_the_result]
    if not known:          # a result of a system that is not a member of this family
        if start_parameters is None:
            raise TypeError("these start points are solutions of a system that is not a member of this family, so "
                            "the solve needs the values of the family's parameters they solve: start_parameters={...}")
        return start_parameters
    missing = [p for p in parameters_of_the_family if p not in values_of_the_result]
    if missing:
        raise ValueError("these start points are solutions of a system with values for some of this family's "
                         "parameters and not for " + ", ".join(_name_of_a_parameter(p) for p in missing))
    if start_parameters is not None:
        raise TypeError("these start points are solutions of a member of this family, and their result knows the "
                        "values it was solved at (" + ", ".join(f"{_name_of_a_parameter(p)} = {values_of_the_result[p]}"
                                                                for p in family.parameters)
                        + "); leave start_parameters out")
    return {p: values_of_the_result[p] for p in parameters_of_the_family}


def _the_values_of_each_path(family, values_of_the_result, start_parameters, target_parameters, num_paths):
    """The start and the target of each path of a solve that gives each path its own, as the bound
    solve takes them: two lists with one entry for each path.

    A list says one for each path, in path order; a dict says the same for every path.  The start
    may be left out when the start points are solutions of a member of the family, whose result
    knows the values, and is then the same for every path."""
    from bertini._parameters import _values_as_lists
    example = ("solve(points, start_parameters=[{s: 4}, {s: 9}], target_parameters=[{s: 9}, {s: 16}]): a list "
               "has one entry for each path, and a dict is the same for every path")
    if target_parameters is None:
        raise TypeError("this solver's homotopy is a family's parameter homotopy, so each solve says the values "
                        "at its target.  " + example)

    def for_each_path(values, which_end):
        if isinstance(values, dict):
            return [values] * num_paths
        if not isinstance(values, list):
            raise TypeError(f"the {which_end} values are a dict, the same for every path, or a list of dicts, "
                            f"one for each path.  {example}")
        if len(values) != num_paths:
            raise ValueError(f"there are {num_paths} start points and {len(values)} {which_end} values: a list "
                             "gives one for each path")
        return values

    if isinstance(values_of_the_result, list):
        # endpoints of a recorded solve with a target for each path: each knows its member's values
        if start_parameters is not None:
            raise TypeError("these start points are endpoints of a recorded solve, and each knows the values of the "
                            "member it ended on; leave start_parameters out")
        starts = [_the_start_values(family, values, None) for values in values_of_the_result]
    elif isinstance(start_parameters, list):
        if values_of_the_result is not None and any(
                p in values_of_the_result for p in list(family.parameters) + list(family.slices)):
            raise TypeError("these start points are solutions of a member of this family, and their result knows "
                            "the values it was solved at; leave start_parameters out")
        starts = for_each_path(start_parameters, "start")
    else:
        starts = [_the_start_values(family, values_of_the_result, start_parameters)] * num_paths
    targets = for_each_path(target_parameters, "target")
    return ([_values_as_lists(family, start, "start") for start in starts],
            [_values_as_lists(family, target, "target") for target in targets])


def _name_of_a_parameter(parameter):
    """A parameter symbol's name, or a slice's: its name, or its place among the slices."""
    if hasattr(parameter, 'has_name'):
        return f"the slice '{parameter.name}'" if parameter.has_name() else f"slice {parameter.place}"
    return str(parameter)


def _attach_result_and_solve():
    """Give every solver its solve, which returns a ZeroDimResult, and partial_result (idempotent)."""
    for name in dir(_pybnalag):
        if not name.startswith(('ZeroDimSolver', 'HomotopySolver')):
            continue
        cls = getattr(_pybnalag, name)
        if not isinstance(cls, type) or getattr(cls, '_b2_has_result', False):
            continue
        if name.startswith('HomotopySolver'):
            cls.solve = _homotopy_solve
            cls._solve_as_recorded = _solve_as_recorded
        else:
            cls.solve = _zero_dim_solve
        cls.partial_result = property(_solver_partial_result)
        cls.__repr__ = _solver_repr
        cls._b2_has_result = True


_attach_result_and_solve()


def _result_of_the_completed_solve(self):
    """What the solve that is completing found, a :class:`~bertini.records.ZeroDimResult` of its own.

    It is a copy, which the observer may keep after the solve returns: the solve returns another
    result, equal to it.  ``None`` when the solve is ending on an error.
    """
    bound_result = self._result()
    if bound_result is None:
        return None
    from bertini.records import ZeroDimResult
    return ZeroDimResult(bound_result, directory=self.solver().records_path())


_pybnalag.observers.AlgorithmComplete.result = _result_of_the_completed_solve
_pybnalag.observers.AlgorithmComplete.result.__name__ = 'result'


# --- ZeroDimSolver: a friendly factory over the bound ZeroDimSolver<endgame x precision> classes ---

# Each bound solver class is named ZeroDimSolver<Precision>: neither the start system nor the endgame
# is part of the type.  The precision picks the class; the start system is chosen at construction
# (default total_degree_binomial, else a factory), and the endgame is a setting of the solver,
# zero_dim.endgame, whose spellings the keyword accepts are these.
_ZD_ENDGAMES = {
    'cauchy': 'cauchy',
    'powerseries': 'powerseries', 'power_series': 'powerseries', 'pseg': 'powerseries',
    'none': 'none',
}
_ZD_PRECISIONS = {
    'double': 'DoublePrecision', 'dbl': 'DoublePrecision', 'fixed_double': 'DoublePrecision',
    'multiple': 'FixedMultiplePrecision', 'mp': 'FixedMultiplePrecision',
    'fixed_multiple': 'FixedMultiplePrecision', 'multiprecision': 'FixedMultiplePrecision',
    'adaptive': 'AdaptivePrecision', 'amp': 'AdaptivePrecision',
}
# string -> the StartSystemType enum value name on _pybnalag (the C++ blackbox::type::Start).
_ZD_START_SYSTEMS = {
    'totaldegreebinomial': 'total_degree_binomial', 'binomial': 'total_degree_binomial', 'tdb': 'total_degree_binomial',
    'totaldegreelinearproduct': 'total_degree_linear_product', 'linearproduct': 'total_degree_linear_product', 'tdlp': 'total_degree_linear_product',
    'mhom': 'mhomogeneous', 'mhomogeneous': 'mhomogeneous', 'multihomogeneous': 'mhomogeneous',
}


def _zd_select(value, table, kind):
    key = str(value).strip().lower().replace('-', '_')
    frag = table.get(key) or table.get(key.replace('_', ''))
    if frag is None:
        raise ValueError("ZeroDimSolver: unknown {} {!r}; choose from {}"
                         .format(kind, value, sorted({k for k in table})))
    return frag


def _infer_start_system(system):
    """Pick the start system from the system's variable-group structure.

    Mirrors the C++ blackbox ``InferStartType`` (core/.../blackbox/switches_zerodim.hpp): a single
    affine variable group with no homogeneous/projective groups is the 1-homogeneous case; anything
    else -- two or more variable groups, or any homogeneous group -- is multihomogeneous (a
    total-degree start would be the wrong, over-counting choice there).

    The single-affine-group case infers ``total_degree_binomial`` -- the default: it is as reliable
    as the linear-product total-degree start and faster, so it stays the default for 1-homogeneous /
    1-affine systems.  See core/.../nag_algorithms/common/policies.hpp.
    """
    if system.num_variable_groups() == 1 and system.num_hom_variable_groups() == 0:
        return 'binomial'
    return 'mhom'


def _endgame_setting(endgame):
    """The value of ``zero_dim.endgame`` a constructor's ``endgame`` keyword names, in its one canonical
    spelling.  The endgame that is off is the string ``'none'``; Python's ``None`` is refused, so that a
    value left out never turns the endgame off."""
    if not isinstance(endgame, str):
        raise TypeError("endgame is a string, 'powerseries', 'cauchy' or 'none' (the endgame off), not {!r}"
                        .format(endgame))
    return _zd_select(endgame, _ZD_ENDGAMES, 'endgame')


def _select_endgame(solver, endgame):
    """Set ``solver``'s setting ``zero_dim.endgame`` from a constructor's ``endgame`` keyword."""
    which = _endgame_setting(endgame)
    solver.set_settings({'zero_dim': {'endgame': which}})


def _precision_model(mptype, precision):
    """Resolve the precision *model* (mptype) and the integer *digit count* (precision).

    ``mptype`` is the precision MODEL (``'double'`` / ``'multiple'`` / ``'adaptive'``);
    ``precision`` is the integer number of digits, or None.  A **string** ``precision`` is the old,
    confusing model-selector alias -- honored as ``mptype`` with a ``DeprecationWarning`` for one
    release.  Returns ``(mptype, digits)``; see :func:`_build_at_precision` for how the digits are
    used.
    """
    import warnings
    if isinstance(precision, str):
        warnings.warn(
            "precision={0!r} as a precision-MODEL is deprecated and will be removed: pass "
            "mptype={0!r} for the model, and reserve precision= for an integer number of digits."
            .format(precision), DeprecationWarning, stacklevel=3)
        return precision, None
    return mptype, (None if precision is None else int(precision))


def _build_at_precision(digits, build):
    """``build()`` with the default precision at ``digits`` (if given), and put back afterwards.

    The solver takes its precision from the default precision at construction and keeps it; the
    caller's default precision is not the solver's business, so it is what it was (#119).
    """
    if digits is None:
        return build()
    import bertini
    was = bertini.default_precision()
    bertini.default_precision(digits)
    try:
        return build()
    finally:
        bertini.default_precision(was)


def ZeroDimSolver(system, *, endgame='powerseries', mptype='adaptive', startsystem='infer',
                  precision=None, settings=None, **field_settings):
    """Construct a zero-dim solver by name, with friendly defaults.

    ``ZeroDimSolver(system)`` is the power-series endgame in adaptive precision with the start system
    **inferred from the system's variable-group structure** -- total degree for a single affine group,
    multihomogeneous otherwise -- so a multi-group (e.g. eigenvalue) system gets MHom automatically
    rather than an over-counting total-degree start.  Override any piece with a string::

        ZeroDimSolver(system, endgame='cauchy', mptype='amp', startsystem='mhom')

    Config settings may be applied at construction (via ``set``) so no separate ``set()`` is needed
    before solving -- either as a dict (``ZeroDimSolver(sys, settings={'final_tolerance': 1e-13})``)
    or by keyword (``ZeroDimSolver(sys, final_tolerance=1e-13)``).  For one solve only, give configs to
    ``solve(settings=...)``.

    The solver draws nothing when it is made.  Each solve derives its seed from the master seed and
    what it is asked (the system, the start system and the settings), and builds its start system,
    gamma and patch from streams of that seed; a solver that solves again under the same seed keeps
    what it built.  So two solvers of one system under one master seed are one run, and a recorded
    solve files the system and nothing the seed makes again.  Solves asked different things, one
    with other settings for example, derive different seeds and build different homotopies;
    ``solve(seed=k)`` states one seed for each of them, and then they have one start system, one
    gamma and one patch.

    Parameters
    ----------
    system : the polynomial :class:`~bertini.System` to solve.
    endgame : ``'powerseries'`` (default, matching Bertini 1; ADR-0058), ``'cauchy'``, or ``'none'``,
        which tracks to t = 0 and sharpens there with Newton's method (ADR-0125): the solver's
        setting ``zero_dim.endgame``, which a solve's ``settings=`` may change for that solve.
        Use ``'none'`` only when you know that every endpoint is nonsingular: that knowledge is
        the only thing that justifies it, and the solver does not check it.  Python's ``None``
        is refused.
    mptype : the precision MODEL -- ``'double'``, ``'multiple'``, or ``'adaptive'`` (``'amp'``, the default).
    precision : the number of DIGITS (an ``int``) the solver works at -- meaningful for
        ``'multiple'``/``'adaptive'`` (``'double'`` is always 16).  Omitted, the solver takes the
        default precision.  Either way the default precision is left as it is.  A *string* here is
        the deprecated old spelling of ``mptype`` and warns.
    startsystem : ``'infer'`` (default -- choose from the variable-group structure, matching the
        C++ blackbox), or one of the three kinds, each with a short and a long spelling:
        ``'binomial'`` or ``'total_degree_binomial'``, ``'linearproduct'`` or
        ``'total_degree_linear_product'``, and ``'mhom'`` or ``'mhomogeneous'``.  The long
        spelling is what a run's record says (its ask's ``start_system``), and either spelling
        makes the same solver.  To run from a homotopy you built yourself with given start
        points, use :class:`HomotopySolver` / :func:`straight_line_homotopy` instead (their
        construction needs the homotopy and start points, not just a system).

    Returns a solver; ``.solve()`` returns the result, and the result has the solutions, as for any
    zero-dim solver.

    Examples
    --------
    The default is the power-series endgame in adaptive precision, with the start system inferred;
    strings pick the rest:

        >>> import bertini
        >>> from bertini.nag_algorithm import ZeroDimSolver
        >>> x = bertini.Variable('x')
        >>> sys = bertini.System()
        >>> _ = sys.add_variable_group(bertini.VariableGroup([x]))    # every add returns the system
        >>> _ = sys.add_function(x * x - 1)
        >>> type(ZeroDimSolver(sys)).__name__
        'ZeroDimSolverAdaptivePrecision'
        >>> cauchy = ZeroDimSolver(sys, endgame='cauchy', mptype='double', startsystem='mhom')
        >>> type(cauchy).__name__, cauchy.get_settings()['zero_dim'].endgame
        ('ZeroDimSolverDoublePrecision', 'cauchy')
        >>> solver = ZeroDimSolver(sys)
        >>> result = solver.solve(show_progress=False)
        >>> result
        ZeroDimResult(2 solutions)
        >>> len(result.solutions)
        2
    """
    mptype, digits = _precision_model(mptype, precision)
    start_key = str(startsystem).strip().lower().replace('-', '_').replace('_', '')
    # user-homotopy can't be built from a system alone -- point at the right entry point.
    if start_key in ('user', 'userhomotopy'):
        raise ValueError(
            "ZeroDimSolver does not build the homotopy solver, which is made from a homotopy and not "
            "from a system alone: build the homotopy with bertini.parameter_homotopy or "
            "nag_algorithm.straight_line_homotopy and solve it with "
            "bertini.HomotopySolver(homotopy).solve(start_points).")
    if start_key == 'infer':
        startsystem = _infer_start_system(system)
    # the solver class encodes only the precision; the start system is a constructor choice, and the
    # endgame a setting.  The endgame keyword is checked before anything is built.
    _endgame_setting(endgame)
    cls = getattr(_pybnalag, 'ZeroDimSolver' + _zd_select(mptype, _ZD_PRECISIONS, 'mptype'))
    start_enum = getattr(_pybnalag.StartSystemType,
                         _zd_select(startsystem, _ZD_START_SYSTEMS, 'startsystem'))
    # Every start system is built through its explicit factory.  (Previously total_degree
    # short-circuited to the default constructor, which silently substituted the *default* start
    # system -- the facade quirk that made startsystem='totaldegree' secretly solve the default.)
    solver = _build_at_precision(digits, lambda: cls(system, _pybnalag.start_system_factory(start_enum)))
    _select_endgame(solver, endgame)
    # config fields as a dict (settings={...}) and/or by keyword, applied at construction so a one-line
    # ZeroDimSolver(sys, final_tolerance=1e-13) needs no separate set() before solve().
    combined = dict(settings or {}, **field_settings)
    if combined:
        solver.set(**combined)
    return solver


# --- HomotopySolver: track a homotopy YOU built, from start points YOU have ----------------------
#
# The continuation primitive: given a homotopy with a path variable and a list of start points,
# track each path through the endgame and classify the endpoints.  This is the SAME machinery the
# zero-dim solve uses, with the homotopy + start points supplied rather than generated.

_HOMOTOPY_SOLVER_CLASSES = {
    'double':   'HomotopySolverDoublePrecision',
    'multiple': 'HomotopySolverFixedMultiplePrecision',
    'adaptive': 'HomotopySolverAdaptivePrecision',
}


class _HomotopySolverHolder:
    """A thin holder around a bound HomotopySolver.

    The underlying solver keeps *references* to the homotopy, the target system, and the start
    system, so this holder retains all three to keep them alive, and forwards every attribute
    and method (``solve``, ``partial_result``, ``set_settings``, ...) to the wrapped solver.
    """

    def __init__(self, solver, *kept_alive):
        object.__setattr__(self, '_solver', solver)
        object.__setattr__(self, '_kept_alive', kept_alive)

    def __getattr__(self, name):
        return getattr(object.__getattribute__(self, '_solver'), name)

    def __repr__(self):
        # special methods bypass __getattr__, so delegate the friendly repr explicitly
        return repr(object.__getattribute__(self, '_solver'))


def _coerce_start_point_coordinate(entry, which_point, which_coordinate):
    """One start-point coordinate, as a ``complex_mp`` the native layer accepts.

    Start points are *transported values* (the tracker refines them), so anything that IS a
    number is welcome: multiprecision scalars, Python/numpy numerics, and CONSTANT symbolic
    nodes (evaluated).  An expression still containing variables is not a number, and gets a
    math error saying so; anything else gets a TypeError naming the accepted kinds.
    """
    from bertini._pybertini.multiprec import complex_mp as _complex_mp, real_mp as _real_mp
    from bertini._pybertini.function_tree import AbstractNode as _AbstractNode

    if isinstance(entry, _complex_mp):
        return entry
    if isinstance(entry, _real_mp):
        return _complex_mp(entry)
    if isinstance(entry, _AbstractNode):
        vars_inside = [str(v) for v in entry.variables()]
        if vars_inside:
            raise ValueError(
                "start point {} coordinate {}: a start point must be a NUMBER, but this "
                "coordinate is a symbolic expression still containing the variable(s) {} -- "
                "evaluate or substitute it down to a constant first"
                .format(which_point, which_coordinate, vars_inside))
        return entry.eval()
    if isinstance(entry, bool):
        # bool is an int subclass; a True/False coordinate is a bug, not a number.
        raise TypeError(
            "start point {} coordinate {}: got a bool; start-point coordinates must be numbers"
            .format(which_point, which_coordinate))
    if isinstance(entry, int):
        return _complex_mp(entry)
    try:
        z = complex(entry)  # Python float/complex and every numpy scalar kind land here
    except (TypeError, ValueError):
        raise TypeError(
            "start point {} coordinate {}: cannot interpret a {} as a number.  Start-point "
            "coordinates may be bertini multiprecision scalars (complex_mp / real_mp), Python "
            "or numpy numbers, or constant symbolic nodes (e.g. bertini.symbolics.Complex)"
            .format(which_point, which_coordinate, type(entry).__name__)) from None
    return _complex_mp(z.real, z.imag)


def _coerce_start_points(start_points):
    """The user's start points, normalized to vectors of ``complex_mp``.

    This is the tolerant seam between "whatever numbers the user has" and the native solver,
    which needs multiprecision vectors: each point may be a list/tuple/numpy array (any
    numeric dtype, including object arrays of mp values or constant symbolic nodes), and each
    coordinate goes through :func:`_coerce_start_point_coordinate`.  Issue #347.
    """
    import numpy as np
    pts = []
    for k, pt in enumerate(start_points):
        if isinstance(pt, (str, bytes)) or not hasattr(pt, '__iter__'):
            raise TypeError(
                "start point {}: each start point must be a vector of coordinates (a list, "
                "tuple, or numpy array), got a {}".format(k, type(pt).__name__))
        coerced = [_coerce_start_point_coordinate(e, k, j) for j, e in enumerate(pt)]
        # no dtype= here: complex_mp registers its own numpy dtype, and inference finds it;
        # an explicit dtype=object array is NOT accepted by the native converter.
        pts.append(np.array(coerced))
    return pts


def HomotopySolver(homotopy, *start_points_are_given_to_solve, target=None, mptype='adaptive', precision=None,
                   endgame='powerseries', amp_config=None):
    """A solver for one homotopy, which then serves any number of solves: ``solver.solve(start_points, ...)``.

    The homotopy is compiled once, here.  A family's parameter homotopy is the usual one; each
    solve gives it values::

        solver = bertini.HomotopySolver(bertini.parameter_homotopy(family, gamma='none'))
        for value in values:
            here = solver.solve(generic, target_parameters={s: value})

    Parameters
    ----------
    homotopy : ParameterHomotopy, StraightLineHomotopy or System
        What the paths are tracked along.  A :class:`~bertini.ParameterHomotopy`
        (:func:`bertini.parameter_homotopy`) makes each solve's target from the values the solve
        gives.  A record :func:`straight_line_homotopy` returned brings its target, its start and
        its gamma, which results report.  A System with a path variable that you built needs
        ``target``.
    target : System, optional
        For a homotopy you built as a system only: the system the solutions satisfy at t = 0,
        used for dehomogenizing, residuals and classifying.  It must have no path variable.
    mptype : {'adaptive', 'double', 'multiple'}
        The precision model; 'adaptive' (the default) is the robust path.  Adaptive precision
        works its bounds out from the homotopy's degree, so a homotopy that is not polynomial
        needs ``amp_config`` with its two evaluation bounds, or a fixed precision.
    precision : int, optional
        The number of digits the solver works at; omitted, the default precision.
    endgame : {'powerseries', 'cauchy', 'none'}
        Which endgame finishes each path: the solver's setting ``zero_dim.endgame``, which a
        solve's ``settings=`` may change for that solve.  ``'none'`` tracks to t = 0 and sharpens
        there with Newton's method (ADR-0125).  Use it only when you know that every endpoint is
        nonsingular, as you may between generic members of a family: that knowledge is the only
        thing that justifies it, and the solver does not check it.  Python's ``None`` is refused.
    amp_config : AMPConfig, optional
        An adaptive-precision configuration to install on the tracker.  Ignored unless ``mptype``
        is 'adaptive'.

    Returns
    -------
    solver
        Its ``solve`` returns a :class:`~bertini.ZeroDimResult`.

    Raises
    ------
    TypeError
        If start points are given here: they go to ``solve``.  If ``endgame`` is not a string.
    """
    if start_points_are_given_to_solve:
        raise TypeError("a HomotopySolver is made from its homotopy alone, and each solve is given its start points: "
                        "HomotopySolver(homotopy, target=target).solve(start_points)")

    mptype, digits = _precision_model(mptype, precision)
    prec = {'double': 'double', 'multiple': 'multiple', 'fixed_multiple': 'multiple',
            'adaptive': 'adaptive'}.get(mptype, mptype)
    try:
        cls_name = _HOMOTOPY_SOLVER_CLASSES[prec]
    except KeyError:
        raise ValueError(
            "HomotopySolver: unknown mptype {!r}; mptype in {{'adaptive','double','multiple'}}".format(mptype))
    _endgame_setting(endgame)     # checked before anything is built
    solver_cls = getattr(_pybnalag, cls_name)

    from bertini._pybertini.system import ParameterHomotopy as _ParameterHomotopy
    if isinstance(homotopy, _ParameterHomotopy):
        if target is not None:
            raise TypeError("a parameter homotopy's solves make their target from the values each gives; leave target out")
        system_tracked = homotopy.system
        solver = _build_at_precision(digits, lambda: solver_cls(homotopy))
        solver._family = homotopy.family
        kept_alive = (homotopy,)
    else:
        # a straight-line record says what it was built from and with which gamma, and the solver
        # passes that on to every result
        record = homotopy if isinstance(homotopy, StraightLineHomotopy) else None
        if record is not None:
            if target is None:
                target = record.target
            homotopy = record.homotopy
        if target is None:
            raise TypeError("a homotopy you built as a system needs the system its solutions satisfy at t = 0: "
                            "HomotopySolver(homotopy, target=target)")
        # The homotopy settles whether this solve is projective, because that was decided where it
        # was built (b2#382).  Bring the target into the SAME coordinates: homogenize a clone -- never
        # the caller's system, whose content is its identity -- and take the patch FROM the
        # homotopy, since a fresh draw would be another patch and so other coordinates.
        if homotopy.is_homogeneous() and not target.is_homogeneous() and target.is_polynomial():
            from bertini import system as _bsys
            try:
                projective_target = _bsys.clone(target)
                projective_target.homogenize()
                projective_target.copy_patches(homotopy)
                target = projective_target
            except _CANNOT_BE_PROJECTIVE:
                pass        # cannot be written projectively; the solve's checks will speak
        n_vars, n_fun = homotopy.num_variables(), homotopy.num_functions()
        if n_fun != n_vars:
            raise ValueError(
                "HomotopySolver: the homotopy has {} function(s) in {} variable(s), and tracking needs "
                "a SQUARE system.  Square it first -- randomize it down to the variable count "
                "(System.randomize) or cut it with a slice -- instead of tracking the overdetermined "
                "system.".format(n_fun, n_vars))
        system_tracked = homotopy
        if record is None:
            solver = _build_at_precision(digits, lambda: solver_cls(homotopy, target))
        else:
            gamma = _as_gamma(record.gamma, "HomotopySolver")
            solver = _build_at_precision(digits, lambda: solver_cls(homotopy, target, record.start, gamma))
        kept_alive = (homotopy, target)

    # Adaptive precision works its error bounds out from the homotopy's degree, and a homotopy that
    # is not polynomial has none.  Tracking analytic homotopies at fixed precision works; see #439.
    if mptype == 'adaptive' and amp_config is None and not system_tracked.is_polynomial():
        raise ValueError(
            "HomotopySolver: this homotopy is not polynomial, and adaptive precision needs a "
            "degree bound it therefore cannot have.  Tracking still works -- pass "
            "mptype='double' or mptype='multiple' to use a fixed-precision tracker.  If you want "
            "adaptive precision anyway, build a bertini.tracking.AMPConfig, set its "
            "jacobian_eval_error_bound and function_eval_error_bound to values you can defend for "
            "this system, and pass it as amp_config=.")

    solver._digits_of_its_start_points = digits
    _select_endgame(solver, endgame)
    holder = _HomotopySolverHolder(solver, *kept_alive)
    if amp_config is not None and mptype == 'adaptive':
        holder.set_config(amp_config)
    return holder


def _as_gamma(gamma, function_name):
    """What a caller said for ``gamma=``, as the choice a homotopy is built with.

    ``'none'`` is no gamma; ``'random'`` is a gamma to be drawn; a number is that number, and the
    number 1 is no gamma.  An expression in numbers alone, such as ``a + bertini.I*b`` for two
    exact numbers, is the number it evaluates to at the maximum precision.  Anything left unsaid,
    and Python's ``None``, is refused: which gamma is right depends on what the two ends are, so
    there is no default.

    Parameters
    ----------
    gamma : str or number
        What was passed as ``gamma=``.
    function_name : str
        The function it was passed to, for the message.

    Returns
    -------
    Gamma
        The choice.
    """
    from bertini._pybertini.system import Gamma as _Gamma
    if gamma is _GAMMA_NOT_SAID or gamma is None:
        raise TypeError(
            f"{function_name} needs a gamma, and has no default for it.  Say gamma='random' to draw one "
            "(the gamma trick, for a start that is not a member of the target's family), gamma='none' "
            "for the straight segment (for a path between two members of one family), or pass a number")
    if isinstance(gamma, str):
        if gamma == 'none':
            return _Gamma.none()
        if gamma == 'random':
            return _Gamma.random()
        raise ValueError(f"gamma={gamma!r} is not understood: say 'none', 'random', or pass a number")
    # by the rule every expression is built by (ADR-0105): a Fraction or a numpy int is its
    # exact node, a float is refused in a sentence
    from bertini._coefficients import _to_symbolic
    import bertini as _b2
    as_node = _to_symbolic(gamma, "as gamma")
    try:
        return _Gamma.value(as_node)
    except _b2.InvalidArgument as refusal:
        if 'this is an expression' not in str(refusal):
            raise                                   # a number that is refused: zero
    # an expression: it has to be one in numbers alone, and then it is the number it evaluates to
    was = _b2.default_precision()
    try:
        _b2.default_precision(_b2.max_precision_allowed())
        try:
            value = as_node.eval()
        except Exception as cannot:
            raise TypeError("gamma is a number, or an expression in numbers alone; this one could "
                            f"not be evaluated to a number ({cannot})") from cannot
        return _Gamma.value(_b2.to_symbolic(value))
    finally:
        _b2.default_precision(was)


class _GammaNotSaid:
    """The default of a ``gamma=`` argument that has no default: its presence means nothing was said."""

    def __repr__(self):
        return "<gamma was not said>"


_GAMMA_NOT_SAID = _GammaNotSaid()


def _projectivize_operands(systems):
    """Clones of the systems a homotopy is about to be built from, homogenized and patched.

    This is the only moment at which a homotopy can be made projective: once the blend exists its
    operands are fixed and cannot be homogenized, which is why the option lives on the builders
    rather than on the solver.  :func:`ZeroDimSolver` does the same thing at the same point, being
    a builder too.

    Clones, never the caller's systems.  A System's identity is its content, and records key a
    solve on that identity, so homogenizing one in place would silently change what the caller's
    own system *is* and stop an earlier solve of it being recalled.

    The patch is a random draw, so exactly one clone draws it and the rest copy: independent draws
    would put the operands in different coordinates.

    Systems that are already projective are taken as they are.  Systems that cannot be written
    projectively are refused, with the reason: a homotopy asked to be projective is never quietly
    built some other way.

    Parameters
    ----------
    systems : sequence of System
        The operand systems, sharing a variable structure.

    Returns
    -------
    list of System
        Projectivized clones, or the originals when they are projective already.

    Raises
    ------
    ValueError
        If the systems are not polynomial, or a block of one of them cannot be homogenized.
    """
    # ADR-0020 and ADR-0026 fix a blend's operands at construction; b2#463 is the half-converted
    # state that used to result from trying to homogenize around one afterwards
    from bertini import system as _bsys

    live = [s for s in systems if s is not None]
    if not live:
        return list(systems)

    homogeneous = [s.is_homogeneous() for s in live]
    if any(homogeneous):
        # All of them: nothing to do.  SOME of them: leave it alone rather than quietly convert
        # the rest, and let the builder refuse.  A caller who hands over one projective system and
        # one affine one has made a mistake far more often than they have made a request, and
        # repairing it here would hide the mistake in the cases where it is one.
        return list(systems)
    as_given = "  Pass projectivize=False to build the homotopy over the coordinates the systems are given in."
    if not all(s.is_polynomial() for s in live):
        raise ValueError("this homotopy cannot be projectivized: a system in it is not polynomial, "
                         "and homogenizing is about degrees." + as_given)

    # Not every block can homogenize -- a products-of-linears block over more than one affine group
    # refuses -- and a refusal partway through would leave some operands projective and some not.
    # Convert them all, or none.
    clones = [_bsys.clone(s) for s in live]
    try:
        for s in clones:
            s.homogenize()
    except _CANNOT_BE_PROJECTIVE as reason:
        raise ValueError(f"this homotopy cannot be projectivized: {reason}." + as_given) from reason

    clones[0].auto_patch()
    for s in clones[1:]:
        s.copy_patches(clones[0])

    out, it = [], iter(clones)
    for s in systems:
        out.append(next(it) if s is not None else None)
    return out


class StraightLineHomotopy:
    """The pieces of a straight-line continuation problem, as :func:`straight_line_homotopy` built them.

    A plain record: the systems the builder assembled, and the choices it made.  It remembers, and
    does nothing else -- no tracking, no solving, no identity of its own.  The homotopy System it
    holds is the object records archive and digest; this wrapper stays outside that.

    It wraps a :class:`~bertini.System` rather than being one, deliberately.  A System is functions
    and a variable structure; which end is the target, and which rows were held, are facts about a
    *construction*, not about a system, and they live here so that a System never has to carry them.

    Attributes
    ----------
    homotopy : System
        The homotopy itself, carrying the path variable.  This is what you track.
    target : System
        The system reached at t=0 -- the held rows together with the target rows.  Hand this to
        :class:`HomotopySolver` as the target; you do not have to assemble it yourself, and the row
        order matches the homotopy's, which is the part that is easy to get wrong by hand.
    start : System
        The system at t=1, up to gamma -- the held rows together with the start rows.  Its solutions
        are the start points, so this is the system you solve to get them.
    fixed : System or None
        The rows held throughout, which carry no path-variable dependence, or None if there were
        none.  They are evaluated once rather than blended, which is why naming them is worth it.
    gamma : node or str
        The gamma the homotopy was built with: the number itself, also when it was drawn
        (``gamma='random'``), so that the path can be built again; or ``'none'`` when there is none.
    path_variable : str
        The name of the path variable in ``homotopy``: the one given, or the one chosen.
    """

    __slots__ = ('homotopy', 'target', 'start', 'fixed', 'gamma', 'path_variable')

    def __init__(self, homotopy, target, start, fixed, gamma, path_variable):
        """Store the pieces.  Built by :func:`straight_line_homotopy`; not usually constructed directly.

        Parameters
        ----------
        homotopy : System
            The homotopy carrying the path variable.
        target : System
            The system at t=0.
        start : System
            The system at t=1, up to gamma.
        fixed : System or None
            The held rows, if any.
        gamma : node or str
            The gamma used, as a number, or ``'none'``.
        path_variable : str
            The path variable's name.
        """
        self.homotopy = homotopy
        self.target = target
        self.start = start
        self.fixed = fixed
        self.gamma = gamma
        self.path_variable = path_variable

    def __repr__(self):
        """A one-line summary naming the shape of the problem."""
        return ("StraightLineHomotopy({} functions in {} variables, path variable {!r}, {})"
                .format(self.homotopy.num_functions(), self.homotopy.num_variables(),
                        self.path_variable,
                        "no held rows" if self.fixed is None
                        else "{} held".format(self.fixed.num_functions())))


def _as_system(rows, like):
    """A System of `rows`, over `like`'s variable structure, or `rows` itself if already a System.

    Accepts a System, a Slice (taken as the system of its linear forms), or a list of function-tree
    nodes -- in which case `like` supplies the variable groups, which is why rows-as-a-list needs a
    system to be measured against.

    Parameters
    ----------
    rows : System, Slice, or list of nodes
        The functions.
    like : System or None
        The system whose variable structure a bare list of rows is built over.

    Returns
    -------
    System
        The rows as a System.
    """
    from bertini._pybertini import system as _pybsys
    if isinstance(rows, _pybnalag.Slice):
        return rows.as_system()
    if hasattr(rows, 'num_functions'):
        return rows
    if like is None:
        raise ValueError(
            "straight_line_homotopy: rows given as a list of functions need a variable structure "
            "to live in, and there is no fixed= system to take one from.  Either pass complete "
            "Systems for target and start, or pass fixed= as a System and the rows as lists.")
    s = _pybsys.System()
    for g in like.variable_groups():
        s.add_variable_group(g)
    for g in like.hom_variable_groups():
        s.add_hom_variable_group(g)
    s.add_functions(list(rows))
    return s


def straight_line_homotopy(target, start, *, gamma=_GAMMA_NOT_SAID, fixed=None, path_variable=None,
                           projectivize=True):
    """Build a straight-line continuation problem: the homotopy, and the systems at both ends.

    The deformation is linear in the rows that deform::

        H = [ fixed's rows ;  (1-t)*target_rows + gamma*t*start_rows ]

    At t=1 the deforming rows are ``gamma*start_rows``, so the start points are the solutions of the
    returned ``.start``; at t=0 they are ``target_rows``, so the answers solve the returned
    ``.target``.  With no ``fixed`` this is the whole system deforming, the ordinary straight-line
    homotopy.  With ``fixed`` it is the regeneration construction: those rows are held, evaluated
    once rather than blended, and carry no path-variable dependence at all -- they contribute
    exactly zero to dH/dt, which is both cheaper and the mathematically honest statement of what
    is deforming.

    Gamma is always said.  Which one is right depends on what the two ends are::

        b = nag_algorithm.straight_line_homotopy(target_rows, start_rows, fixed=fixed, gamma='random')
        pts = nag_algorithm.ZeroDimSolver(b.start).solve().solutions
        solver = nag_algorithm.HomotopySolver(b)   # b.target comes with it
        result = solver.solve(pts)

    Nothing to concatenate: the builder assembles both end systems in the same row order as the
    homotopy, which is the part that is easy to get backwards by hand.

    This also works when a system carries a *structured evaluation block* -- a products-of-linears
    start built with :meth:`~bertini.System.add_products_of_linears`, say.  Such a block cannot be
    fused by System node arithmetic, which would silently drop it, so systems are combined with a
    blend block that evaluates whole Systems; the same construction the zero-dim solver uses for
    its own generated start systems (ADR-0020).

    Parameters
    ----------
    target : System, Slice, or list of nodes
        The rows reached at t=0 -- a complete system when there is no ``fixed``, or just the moving
        rows when there is.  A list of functions is taken over ``fixed``'s variable structure.
    start : System, Slice, or list of nodes
        The rows at t=1, up to gamma, in the same form as ``target``.
    fixed : System, Slice, or None
        Rows held throughout the deformation, carrying no path-variable dependence.  ``None``
        (default) means the whole system deforms.
    path_variable : str or None
        The name of the path variable added to the homotopy.  Left out (``None``), it is ``'t'``, or
        ``'t_1'``, ``'t_2'``, ... when a variable of the systems has that name; the returned
        ``.path_variable`` says which.  A name given is used as it is, and one that is empty, or
        that a variable of the systems has, is refused.
    gamma : 'none', 'random', or a number
        The gamma coefficient.  It has no default: leaving it out raises.

        ``'random'`` draws one of modulus one, here, when the homotopy is built -- the gamma trick,
        which is what makes the path generic when ``start`` is not a member of ``target``'s family.
        The number drawn is the returned ``.gamma``.

        ``'none'`` is the straight segment, with no gamma anywhere in the arithmetic.  It is what a
        **coefficient-parameter homotopy** takes, where the deformation is a path in parameter
        space: then ``start`` is a generic member of the family, solved once and reused for any
        number of targets that share it.  Its coefficients should be genuinely generic (random
        complex), which is what keeps the straight path off the (measure-zero) singular locus.
        The number ``1`` is the same choice.

        A number pins gamma: an exact one (see :func:`bertini.to_symbolic`), off the real axis,
        for a path that can be built again.  A Python float is refused.

    projectivize : bool, default True
        Homogenize and patch ``target`` and ``start`` before combining them, so the homotopy is
        tracked over projective coordinates and infinity is an ordinary place a path can reach
        instead of somewhere it runs off to.  This is what :func:`ZeroDimSolver` does with the
        systems it builds for itself.  It works on clones, so the systems you pass are untouched,
        and :func:`HomotopySolver` brings your affine target and start points into the homotopy's
        coordinates for you.  Systems that are projective already are taken as they are.

        It raises when it cannot be done: for systems that are not polynomial, or with a block
        that cannot be homogenized.  Pass False to build the homotopy over the coordinates the
        systems are given in -- the right choice when the affine coordinates are the point, as in
        all-real tracking, and the only one for a homotopy that is not polynomial.

        The two must be in the SAME coordinates to begin with: mixing a projective system with an
        affine one is refused rather than quietly repaired.

    Raises
    ------
    TypeError
        If ``gamma`` is left out.
    ValueError
        If ``projectivize`` is asked for and cannot be done.

    Returns
    -------
    StraightLineHomotopy
        The homotopy and the systems at both ends.
    """
    from bertini._pybertini import system as _system
    from bertini import system as _bsys
    chosen = _as_gamma(gamma, "straight_line_homotopy")
    fixed = _as_system(fixed, None) if fixed is not None else None
    target = _as_system(target, fixed)
    start = _as_system(start, fixed)

    # a mismatched variable structure -- one end projective and the other affine, say -- is
    # refused by the native builders, which every path below goes through
    if projectivize:
        fixed, target, start = _projectivize_operands([fixed, target, start])

    if chosen.is_random():
        # Drawn HERE rather than left to the native builder, which keeps no handle on what it drew:
        # .gamma has to be the coefficient actually used, or the path is not reproducible from it.
        # Unit modulus at the AMP ceiling, as the native draw is -- a multiprecision node caps at
        # its creation precision, so a gamma minted at the working precision would pin the path
        # there, and adaptive tracking above it would be working with a truncated constant.
        # After the checks above, so a malformed call reports what is actually wrong with it.
        import bertini as _b2
        was = _b2.default_precision()
        try:
            _b2.default_precision(_b2.max_precision_allowed())
            chosen = _system.Gamma.value(_b2.to_symbolic(_b2.random.complex_unit()))
        finally:
            _b2.default_precision(was)
    gamma = 'none' if chosen.is_none() else chosen.stated_value()

    named = () if path_variable is None else (path_variable,)
    if fixed is None:
        homotopy = _system.make_straight_line_homotopy(target, start, chosen, *named)
        end_target, end_start = target, start
    else:
        homotopy = _system.make_straight_line_homotopy_with_fixed_rows(target, start, fixed, chosen, *named)
        # held rows first, then the deforming ones -- the homotopy's own row order, which is the
        # thing a caller assembling these by hand has to match and nothing would check
        end_target = _bsys.concatenate(fixed, target)
        end_start = _bsys.concatenate(fixed, start)

    return StraightLineHomotopy(homotopy, end_target, end_start, fixed, gamma,
                                str(homotopy.path_variable()))


# --- SolutionPathCollector: collect every solution path of a whole solve, for plotting ---
#
# A two-level meta-observer.  Attach one to a ZeroDim solver; on each PathStarted it spins
# up a fresh tracking PathDataCollector, attaches it to the solver's tracker, and on the
# matching PathComplete harvests it into .series and detaches it.  Because the solver reuses
# one tracker for a path's main homotopy track AND its endgame sub-tracks, the per-path
# collector captures the *whole* journey to t -> 0 -- one clean series per solution path,
# endgame included (no start-time filtering needed).
class SolutionPathCollector(_pybnalag.observers.CustomObserver):
    """Deprecated: collects each solution path of a ZeroDim solve into its own time series.

    Use ``observe_paths`` instead; this is removed in 6.0::

        solver.observe_paths(solver.observer_types.PathDataCollector, name='steps')
        result = solver.solve()
        for path in result.paths:
            t, z = path.observers.steps.times(), path.observers.steps.points()

    This collector does the per-path work by hand, from the solver's events, and so collects
    nothing on rank 0 of an MPI solve, where the paths run in other processes.  ``observe_paths``
    gives the same in a serial, a threaded and an MPI solve, keyed by path (ADR-0095).

    Old usage::

        a = SolutionPathCollector()
        solver.add_observer(a)
        solver.solve()
        for path in a.series:          # one tracking.PathDataCollector per solution path
            t, z = path.times(), path.points()
            ...
    """

    def __init__(self):
        import warnings
        warnings.warn("SolutionPathCollector is deprecated and removed in 6.0: it collects nothing on rank 0 "
                      "of an MPI solve.  Use solver.observe_paths(solver.observer_types.PathDataCollector, "
                      "name='steps') and read result.paths[i].observers.steps", DeprecationWarning, stacklevel=2)
        super().__init__()
        self.series = []        # finished PathDataCollector per solution path, in completion order
        self._active = {}       # path_index -> (tracker, collector)

    def Observe(self, event):
        obs = _pybnalag.observers
        if isinstance(event, obs.PathStarted):
            # event.tracker() is the tracker that ACTUALLY runs this path: the solver's member
            # tracker in a serial solve, or the thread-local clone in a threaded solve.  Attaching
            # here is what makes per-path collection work identically with and without threads.
            tracker = event.tracker()
            # tracker.observers is the precision-appropriate module (set in bertini.tracking)
            collector = tracker.observers.PathDataCollector()
            collector.path_index = event.path_index()
            tracker.add_observer(collector)
            self._active[event.path_index()] = (tracker, collector)
        elif isinstance(event, obs.PathComplete):
            entry = self._active.pop(event.path_index(), None)
            if entry is not None:
                tracker, collector = entry
                tracker.remove_observer(collector)
                self.series.append(collector)
        elif isinstance(event, obs.AlgorithmComplete):
            # A path that an error cut short never completed, and its collector may still be
            # attached to the solver's own tracker (a serial solve); the next solve takes it off
            # when it begins.  The trackers kept from the events may be copies that are gone, so
            # they are only forgotten here.
            self._active.clear()


_pybnalag.observers.SolutionPathCollector = SolutionPathCollector


# NID (numerical irreducible decomposition) is framework scaffolding whose Solve() is not yet
# implemented, and its witness-set datatypes ride with it -- hide them from the public surface
# (import * / tab-completion / docs) until it works.  They stay importable by explicit name.
_HIDDEN = tuple(n for n in dir(_pybnalag)
                if n.startswith(('NID', 'NumericalIrreducibleDecomposition', 'WitnessSet')))
__all__ = [n for n in dir(_pybnalag) if n not in _HIDDEN and not n.startswith('_')]
__all__.append('ZeroDimSolver')
__all__.append('HomotopySolver')
__all__.append('DATAFRAME_COLUMNS')
__all__.append('straight_line_homotopy')
__all__.append('SolutionPathCollector')
__all__ += ['Path', 'Paths', 'PathTracks', 'Track', 'EndgameTrack', 'Attempt', 'ObserverTypes', 'EventTypes']


# DoublePrecisionTotalDegree = bertini._pybertini.nag_algorithms.ZeroDimCauchyDoublePrecisionTotalDegree
