# This file is part of Bertini 2.
#
# python/bertini/records.py is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later version.
#
# Bertini 2 is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY.
# See the GNU General Public License for more details.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license, as well as COPYING.

"""The casual face of the structured records directory: ``solve``, ``save``, ``load``.

Recording is opt-in.  Once it is on, every solve writes durable, plain-text records of what
was computed (the directory explains itself: see its README.txt), and consults them before
computing -- so rerunning a script is instant if done, resuming if crashed, fresh if new.
``recording(True)`` turns it on, into ``./bertini_records``; ``records_dir(path)`` and the
``BERTINI_RECORDS_DIR`` environment variable turn it on and name the directory.

    import bertini as pb
    pb.recording(True)                    # from here on, solves record and resume
    sols = pb.solve(my_system, seed=42)
    pb.save(sols)                         # or pb.save("my favorites", sols)
    pb.load("my favorites")               # back, in any later session

Reading the records never requires bertini: JSON lines throughout -- ``history/``
(what was asked, when), ``runs/`` (two files per run: the run's file, with its header and
the outcome of its checks, and its paths file, with a row for each computed path),
``definitions/`` (the exact inputs, content-addressed).  The record format is ``b2rec/2``;
a directory written in another is refused.  Power users keep the full solver-object API;
these three verbs are sugar over it.
"""

import json as _json
import operator as _operator
import os as _os
import re as _re
import time as _time
from pathlib import Path as _Path

import numpy as _np

from ._pybertini import (InvalidArgument as _InvalidArgument, NotSupported as _NotSupported,
                         UnsuitableSystem as _UnsuitableSystem)

__all__ = ['solve', 'save', 'load', 'recording', 'records_dir', 'refresh_index', 'retrack',
           'Point', 'Solution', 'Solutions', 'ZeroDimResult']


# --- the ambient directory -----------------------------------------------------------

_DEFAULT_DIRECTORY = 'bertini_records'

_ambient = None             # the directory records_dir() was given, or None

_switched_off = False       # recording(False) was called, and holds until recording(True)


def _directory_from_environment():
    """The directory BERTINI_RECORDS_DIR names, or None when it is unset, empty or ``none``."""
    env = _os.environ.get('BERTINI_RECORDS_DIR')
    return env if env and env != 'none' else None


def recording(on=None):
    """The one-line switch for the records: ``bertini.recording(True)``.

    Recording is opt-in, and off until something turns it on.  ``recording(True)`` turns it
    on for every solver in the process -- ``solve``, ``ZeroDimSolver``, ``HomotopySolver`` --
    into the ambient directory (see ``records_dir``).  Naming a directory with
    ``records_dir(path)`` or the ``BERTINI_RECORDS_DIR`` environment variable turns it on too.

    ``recording(False)`` turns it off and keeps it off, whatever names a directory
    afterwards, ``solve(directory=...)`` included, until ``recording(True)``.  With recording
    off, solves run bare: nothing is written or consulted, so nothing resumes either.

    Call with no argument to ask the current state.

    For the command line, the switch is the environment:
    ``BERTINI_RECORDS_DIR=bertini_records bertini2 input`` records.
    """
    global _switched_off
    if on is not None:
        where = records_dir()    # read (and remembered) before the variable is overwritten
        _switched_off = not on
        # the C++ side reads the environment for its ambient attach; keep it in step
        _os.environ['BERTINI_RECORDS_DIR'] = where if on else 'none'
    return not _switched_off and _directory_from_environment() is not None


def records_dir(path=None):
    """Get (or set, by passing a path) the ambient records directory for this process.

    Setting a path turns recording on, for every solver in the process, into that
    directory -- unless ``recording(False)`` was called, which holds until
    ``recording(True)``.

    Without a path, returns where records go, or would go if recording were turned on: the
    path set earlier, else ``BERTINI_RECORDS_DIR``, else ``bertini_records``.  Asking turns
    nothing on; ``recording()`` says whether it is on.
    """
    global _ambient
    if path is not None:
        _ambient = str(path)
        # the solver classes' ambient attach reads the environment; keep it in step
        if not _switched_off:
            _os.environ['BERTINI_RECORDS_DIR'] = _ambient
    if _ambient is None:
        _ambient = _directory_from_environment()
    return _ambient if _ambient is not None else _DEFAULT_DIRECTORY


def refresh_index(directory=None):
    """Write ``INDEX.txt`` in a records directory: one readable line per run recorded there.

    The index is written only when you ask.  It reads every run in the directory, which a
    solve must not do, or each solve is slower than the one before.  :func:`recorded_solves` gives
    the same information as a table.

    Parameters
    ----------
    directory : path-like, optional
        The records directory; defaults to the ambient one (:func:`records_dir`).

    Returns
    -------
    str
        The path of the file written.
    """
    out = _directory(directory)
    out.refresh_index()
    return str(_Path(out.root()) / 'INDEX.txt')


def _where(directory=None):
    """Where a computation records, given its ``directory=`` argument; None for nowhere."""
    if _switched_off:
        return None
    if directory is not None:
        return str(directory)
    return records_dir() if recording() else None


# the results records that hold a computed point: a tracked path, and a refined point
_POINT_KINDS = ('path', 'refine')


def _directory(path=None):
    """The bound RecordsDirectory writer (the single C++ implementation) at `path`."""
    from bertini._pybertini.records import RecordsDirectory
    return RecordsDirectory(str(path if path is not None else records_dir()))


# --- points: coordinates that remember where they came from ---------------------------

class Point(_np.ndarray):
    """A point: coordinates that remember where they came from.

    A point behaves exactly like the numpy array you expect: index it, print it, compute with it,
    give it to a solver as a start point.  It also carries, invisibly:

    * ``provenance``: ``{'run': ..., 'index': ...}``, the recorded path that produced it, when the
      solve that made it was recorded; ``None`` otherwise.
    * ``annotations``: a dict of notes made with :func:`annotate`.

    Arithmetic makes a new point that remembers nothing: a computed combination is a new thing,
    and its provenance is honestly absent.

    The endpoint of a path (``result.paths[i].endpoint``) is a point, and so is every solution
    (``result.solutions[k]``, a :class:`Solution`).  A point that came from a solve knows the variable
    groups of the system it was solved for, so :meth:`group` can pick out one group's coordinates.

    Parameters
    ----------
    coordinates : array-like
        The coordinates.
    provenance : dict, optional
        ``{'run': ..., 'index': ...}``: the recorded path the point came from.
    annotations : dict, optional
        Notes about the point.
    """

    def __new__(cls, coordinates, provenance=None, annotations=None):
        point = _np.asarray(coordinates).view(cls)
        point.provenance = provenance
        point.annotations = dict(annotations or {})
        return point

    @classmethod
    def _from_result(cls, coordinates, result, provenance=None):
        """A point a solve computed, in the user's coordinates; ``result`` is the bound result."""
        point = cls(coordinates, provenance=provenance)
        point._result = result
        return point

    # What a point remembers of the solve it came from, besides its provenance and annotations: the
    # bound result, which knows the system's variable groups.  A view of a point (a slice, a reshape)
    # remembers it too, and a point computed by arithmetic does not.  A Solution remembers more.
    _result = None
    _remembered_of_the_solve = ('_result',)

    def __array_finalize__(self, obj):
        if obj is None:
            return
        self.provenance = getattr(obj, 'provenance', None)
        self.annotations = dict(getattr(obj, 'annotations', {}) or {})
        for name in self._remembered_of_the_solve:
            setattr(self, name, getattr(obj, name, None))

    def __array_wrap__(self, out_arr, context=None, return_scalar=False):
        # a derived point is a NEW point: it remembers nothing of where its operands came from
        wrapped = super().__array_wrap__(out_arr, context, return_scalar)
        if isinstance(wrapped, Point) and context is not None:
            wrapped.provenance = None
            wrapped.annotations = {}
            for name in wrapped._remembered_of_the_solve:
                setattr(wrapped, name, None)
        return wrapped

    def group(self, group):
        """The coordinates of this point that belong to one variable group.

        Parameters
        ----------
        group : VariableGroup or int
            The variable group, or its place among the system's variable groups, counting from 0 in
            the order they were added.

        Returns
        -------
        numpy.ndarray
            The group's coordinates: an affine group's affine coordinates, and a projective group's
            coordinates as they are.

        Raises
        ------
        ValueError
            When the point did not come from a solve, and so does not know the system's variable
            groups.
        """
        if self._result is None:
            raise ValueError(
                "this point did not come from a solve, so it does not know which of its coordinates belong "
                "to which variable group; ask the system it is a point of: system.coordinates_restricted_to_group(point, group)")
        return self._result._corresponding_system().coordinates_restricted_to_group(_np.asarray(self), group)


class Solution(Point):
    """A solution of a system: a :class:`Point` that a solve found, and an entry of ``result.solutions``.

    A solution is one distinct point, however many paths ended there.  Its coordinates are the
    endpoint of its *representative* path, the first of :attr:`paths`.  The other paths that ended
    there have endpoints of their own, which agree with it to the accuracy they were computed to but
    not to the last digit: a double root is two paths, with two endpoints, and one solution.

    A solution that is an entry of ``result.solutions`` knows its place there and its paths.  A
    ``Solution`` made in any other way, or computed from one by arithmetic, is a plain point with
    provenance: its :attr:`index`, :attr:`paths`, :attr:`multiplicity`, :attr:`is_real` and
    :attr:`is_singular` are ``None``.

    Parameters
    ----------
    coordinates : array-like
        The coordinates.
    provenance : dict, optional
        ``{'run': ..., 'index': ...}``: the recorded path the point came from.
    annotations : dict, optional
        Notes about the point.

    Attributes
    ----------
    provenance : dict or None
        ``{'run': ..., 'index': ...}``: the recorded run, and the index of the representative path.
    annotations : dict
        Notes about the point.
    """

    @classmethod
    def _entry(cls, coordinates, result, index, representative_path):
        """Entry ``index`` of ``result.solutions``; ``result`` is the bound result."""
        provenance = {'run': result.run_id(), 'index': representative_path} if result.was_recorded() else None
        solution = cls._from_result(coordinates, result, provenance=provenance)
        solution._index = index
        solution._representative_path = representative_path
        return solution

    _index = None
    _representative_path = None
    _recorded_parameters = None      # the values of its member, for an endpoint read from the records
    _recorded_target = None          # (run, place of the member's values in the run's file), beside them
    _recorded_run = None             # for a solution read from a run's answers, the run
    _recorded_key = None             # for a solution read from a run's answers, its representative path's random stream key; for an endpoint read from the records, its path's
    _remembered_of_the_solve = ('_result', '_index', '_representative_path', '_recorded_parameters', '_recorded_target',
                                '_recorded_run', '_recorded_key')

    @property
    def index(self):
        """The solution's place in ``result.solutions``, or for a solution read from a run's answers
        (:func:`bertini.recorded_solutions`) its place among that run's solutions; ``None`` for any
        other point."""
        return self._index

    @property
    def paths(self):
        """The paths that ended at this solution, the representative first: a
        :class:`~bertini.nag_algorithm.Paths` view. ``None`` if the solution is not an entry of a
        result."""
        if self._index is None or self._result is None:
            return None
        from .nag_algorithm._path_observers import Paths
        return Paths(self._result, self._result.paths_ending_at_solution(self._index),
                     where='ending at solution {}'.format(self._index))

    def _representative_path_metadata(self):
        """The metadata of this solution's representative path, which keeps what postprocessing
        found about its endpoint and about the solution; ``None`` if it is not an entry of a result."""
        if self._representative_path is None or self._result is None:
            return None
        return self._result.path_metadata()[self._representative_path]

    @property
    def multiplicity(self):
        """How many paths ended at this solution; ``None`` if it is not an entry of a result."""
        metadata = self._representative_path_metadata()
        return None if metadata is None else int(metadata.solution.multiplicity)

    @property
    def is_real(self):
        """Whether the solution is real, to the solve's tolerance; ``None`` if it is not an entry of a
        result."""
        metadata = self._representative_path_metadata()
        return None if metadata is None else bool(metadata.endpoint.is_real)

    @property
    def is_singular(self):
        """Whether the solution is singular: a multiple root, or one whose Jacobian is too badly
        conditioned to be trusted as simple."""
        metadata = self._representative_path_metadata()
        return None if metadata is None else bool(metadata.solution.is_singular)

    @property
    def parameters(self):
        """The values of the parameters the solution goes with, as a dict keyed by the parameters:
        a solution is a solution of one member of the family, the target of the paths that ended
        at it.  For a solution or an endpoint of a recorded solve of a family's parameter homotopy
        (:func:`bertini.recorded_solutions`, :func:`bertini.recorded_endpoints`), the values at its
        paths' target.  ``None`` for any other point."""
        if self._recorded_parameters is not None:
            return self._recorded_parameters
        if self._representative_path is None or self._result is None:
            return None
        return self._result._path_parameters(self._representative_path)


def _solution_entries(result):
    """Every entry of ``result.solutions``, in order, from the bound result."""
    endpoints = result.endpoints(True)
    return [Solution._entry(endpoints[path_index].copy(), result, index, path_index)
            for index, path_index in enumerate(result._representative_paths())]


def _solution_entry(result, index):
    """Entry ``index`` of ``result.solutions``, from the bound result."""
    representative_path = result.paths_ending_at_solution(index)[0]
    return Solution._entry(result._path_solution(representative_path, True), result, index, representative_path)


def _indices_text(indices):
    """``index 3`` or ``indices 0, 2, 5``, shortened when there are many."""
    shown = ', '.join(str(i) for i in indices[:8])
    if len(indices) > 8:
        shown += ', ... ({} in all)'.format(len(indices))
    return ('index ' if len(indices) == 1 else 'indices ') + shown


def _position(key, length, noun, describe_entries, look_up_by_index):
    """The position ``key`` names in a collection of ``length`` entries, or an IndexError that says what to do.

    ``noun`` is what one entry is (``'solution'``), and ``describe_entries`` what they all are
    (``'2 real solutions'``); ``look_up_by_index`` is how to find one by its ``.index`` instead
    (``'result.solutions[index]'``), or None for the whole collection, where the two are the same.
    """
    try:
        position = _operator.index(key)
    except TypeError:
        raise TypeError('an entry is chosen by an integer or a slice, not {!r}'.format(key)) from None
    if position < 0:
        position += length
    if 0 <= position < length:
        return position
    entries = {0: '', 1: ', entry 0'}.get(length, ', entries 0 to {}'.format(length - 1))
    if look_up_by_index is None:
        raise IndexError('there is no {} {}: there {} {}{}'.format(
            noun, key, 'is' if length == 1 else 'are', describe_entries, entries))
    raise IndexError(
        'there is no entry {} in this view, which holds {}{}.  An entry of a view keeps the .index it has '
        'in the whole collection; to look one up by that index, use {}'.format(
            key, describe_entries, entries, look_up_by_index))


class StartReference:
    """Which point a path started at: ``result.paths[k].start``.

    Attributes
    ----------
    index : int
        The point's index in the set it was taken from: for a set that was a result's solutions,
        the solution's index there, so ``generic.solutions[path.start]`` is that solution.
    run_id : str or None
        The run id of the result the set came from; ``None`` for points given bare.
    """

    __slots__ = ('index', 'run_id')

    def __init__(self, index, run_id):
        """Name point ``index`` of the set from run ``run_id`` (``None`` for points given bare)."""
        self.index = int(index)
        self.run_id = run_id or None

    def __eq__(self, other):
        return isinstance(other, StartReference) and (self.index, self.run_id) == (other.index, other.run_id)

    def __hash__(self):
        return hash((self.index, self.run_id))

    def __repr__(self):
        if self.run_id is None:
            return f"<point {self.index} of the points given>"
        return f"<solution {self.index} of run {self.run_id}>"


class Solutions:
    """The distinct finite solutions of a solve, ``result.solutions``, or a view of some of them.

    Entry ``k`` of ``result.solutions`` is a :class:`Solution` with ``.index == k``.  It is indexed,
    sliced and iterated like a list, has a length, and ``numpy.array(result.solutions)`` is the
    solutions as an array, one row each.

    A view holds some of the same solutions, and has the same views again:

    * ``real`` -- the real solutions, and ``nonreal`` -- the others;
    * ``singular`` -- the singular ones: multiple roots, and roots too badly conditioned to trust as
      simple;
    * ``nonsingular`` -- the others.

    A view never renumbers.  Its entries are the same solutions, each with the ``.index`` it has in
    ``result.solutions``: ``result.solutions.real[2]`` is the third real solution, and its ``.index``
    is its place among all of them.  A slice is a view too.  Views combine:
    ``result.solutions.real.nonsingular`` is the real solutions that are nonsingular.

    A solution is one point however many paths ended there; see :class:`Solution`, and
    ``solution.paths`` for those paths.
    """

    def __init__(self, result, entries, adjectives=(), is_whole=False):
        """Hold ``entries``, solutions of the bound ``result``, described by ``adjectives`` (``('real',)``).

        ``is_whole`` says that they are all of the result's solutions, ``result.solutions`` itself.
        """
        self._result = result
        self._entries = tuple(entries)
        self._adjectives = tuple(adjectives)
        self._is_whole = is_whole

    def __len__(self):
        return len(self._entries)

    def __iter__(self):
        return iter(self._entries)

    def __getitem__(self, key):
        if isinstance(key, slice):
            return Solutions(self._result, self._entries[key], self._adjectives)
        if isinstance(key, StartReference):
            return self._the_solution_a_path_started_at(key)
        return self._entries[_position(key, len(self), 'solution', self._describe(),
                                       None if self._is_whole else 'result.solutions[index]')]

    def _the_solution_a_path_started_at(self, start):
        """The solution ``start`` names: ``generic.solutions[path.start]``."""
        if start.run_id is None:
            raise KeyError(f"{start!r} is a point that was given bare, not a solution of a result")
        if start.run_id != self._result.run_id():
            raise KeyError(f"{start!r} is a solution of run {start.run_id}, and these are solutions of run "
                           f"{self._result.run_id()}")
        for solution in self._entries:
            if solution.index == start.index:
                return solution
        raise KeyError(f"{start!r} is not among {self._describe()}")

    def __eq__(self, other):
        """Whether ``other`` holds the same points in the same order.

        The answer is one ``True`` or ``False`` for the whole collection, where comparing two points
        with ``==`` gives one for each coordinate.  ``other`` may be another collection of solutions
        or a list or tuple of points.
        """
        if not isinstance(other, (Solutions, list, tuple)):
            return NotImplemented
        return len(self) == len(other) and all(
            _np.array_equal(_np.asarray(mine), _np.asarray(theirs)) for mine, theirs in zip(self, other))

    __hash__ = None     # compared by what it holds, like a list

    def _view(self, adjective, chooses):
        return Solutions(self._result, [s for s in self._entries if chooses(s)], self._adjectives + (adjective,))

    @property
    def real(self):
        """The real solutions among these, each keeping its ``.index``."""
        return self._view('real', lambda s: s.is_real)

    @property
    def nonreal(self):
        """The solutions among these that are not real, each keeping its ``.index``."""
        return self._view('nonreal', lambda s: not s.is_real)

    @property
    def singular(self):
        """The singular solutions among these, each keeping its ``.index``."""
        return self._view('singular', lambda s: s.is_singular)

    @property
    def nonsingular(self):
        """The nonsingular solutions among these, each keeping its ``.index``."""
        return self._view('nonsingular', lambda s: not s.is_singular)

    def __array__(self, dtype=None, copy=None):
        if self._entries:
            rows = _np.stack([_np.asarray(s) for s in self._entries])
        else:
            rows = _np.empty((0, self._num_coordinates()), dtype=self._coordinate_dtype())
        return rows if dtype is None else rows.astype(dtype)

    def _num_coordinates(self):
        """How many coordinates a solution has: as many as the system has variables of its own."""
        system = self._result._corresponding_system()
        return len(system.dehomogenize_point(_np.ones(system.num_variables(), dtype=complex)))

    def _coordinate_dtype(self):
        from ._pybertini.nag_algorithms import _ZeroDimResultDoublePrecision
        if isinstance(self._result, _ZeroDimResultDoublePrecision):
            return _np.dtype(complex)
        from bertini.multiprec import complex_mp
        return _np.dtype(complex_mp)

    def _is_numbered_in_order(self):
        return all(s.index == position for position, s in enumerate(self._entries))

    def _describe(self):
        noun = 'solution' if len(self) == 1 else 'solutions'
        return ' '.join(('{}'.format(len(self)),) + self._adjectives + (noun,))

    def __repr__(self):
        if self._is_numbered_in_order():
            return '<{}>'.format(self._describe())
        return '<{}: {}>'.format(self._describe(), _indices_text([s.index for s in self._entries]))


class ZeroDimResult:
    """What a zero-dimensional solve found: its solutions, and every path that led to them.

    A solve tracks one path from each start point, and each path ends in one of five ways: at a
    solution of the system, at infinity, at a point that is not a solution, nowhere because it
    failed, or not at all because the solve was told not to track it.  A result holds what the
    solve found in two collections, and an index always means one thing in each:

    * ``result.solutions`` (:class:`Solutions`) holds the distinct finite solutions.  Entry ``k`` is a
      :class:`Solution` with ``.index == k``.
    * ``result.paths`` (:class:`~bertini.nag_algorithm.Paths`) holds every path of the solve.  Entry
      ``i`` is a :class:`~bertini.nag_algorithm.Path` with ``.index == i``: the path that began at
      start point ``i``.

    The result itself has no length, no entries and no iteration: ``len(result.solutions)`` and
    ``len(result.paths)`` each say what they count.

    >>> import bertini
    >>> _ = bertini.random.seed(2)
    >>> x, y = bertini.variables(['x', 'y'])
    >>> system = bertini.System()
    >>> _ = system.add_variable_group([x, y])
    >>> _ = system.add_functions([(x - 1)**2 * (x + 2), x*y - 1])
    >>> solver = bertini.nag_algorithm.ZeroDimSolver(system, mptype='double')
    >>> result = solver.solve(show_progress=False)
    >>> result
    ZeroDimResult(2 solutions)
    >>> result.solutions
    <2 solutions>
    >>> [solution.multiplicity for solution in result.solutions]
    [1, 2]
    >>> result.solutions.singular
    <1 singular solution: index 1>
    >>> result.paths
    <6 paths>
    >>> result.paths.infinite
    <3 infinite paths: indices 0, 2, 4>
    >>> double_root = result.solutions.singular[0]
    >>> double_root.paths
    <2 paths ending at solution 1: indices 3, 5>
    >>> double_root.paths[1].solution.index == double_root.index
    True

    **Solutions and endpoints are different things.**  A path's ``endpoint`` is the point that path
    computed.  A solution is a distinct point that one or more paths ended at, and its coordinates
    are the endpoint of its representative path, the first of ``solution.paths``.  The two paths to
    the double root above have two endpoints, which agree to the accuracy they were computed to and
    differ in their last digits; they are one solution, of multiplicity 2.  ``path.solution`` is the
    solution a path ended at, and ``solution.paths`` the paths that ended at a solution.

    **A view never renumbers.**  ``result.solutions.real``, ``.nonreal``, ``.singular`` and
    ``.nonsingular``, and ``result.paths.infinite``, ``.failed``, ``.nonsolutions`` and
    ``.not_selected``, hold the same objects as the whole
    collection, fewer of them, and each keeps its own ``.index``: ``result.solutions.real[2].index``
    is that solution's place in ``result.solutions``, which need not be 2.  The path views count
    what the report counts: ``len(result.paths.infinite) == result.report.num_infinite``.

    **Whole columns**: ``numpy.array(result.solutions)`` is the solutions as an array, one row
    each; ``result.paths.endpoints`` and ``result.paths.metadata`` are every path's endpoint
    (``None`` for a path that reached none) and metadata, in path order, and on a view the view's.

    A result belongs to its solve alone: the solver that made it can be dropped, and solving again
    makes another result without touching this one.  If the solve recorded, dropping the result
    loses nothing: the records hold it, and solving the same problem again recalls it.

    Parameters
    ----------
    bound_result
        What the solver computed, as the native layer gives it.
    directory : str, optional
        The records directory the solve recorded in; kept only if the solve recorded.
    """

    def __init__(self, bound_result, directory=None):
        self._result = bound_result
        self._directory = str(directory) if directory is not None and bound_result.was_recorded() else None
        self._solutions = None
        self._paths = None

    @property
    def solutions(self):
        """The distinct finite solutions: :class:`Solutions`, entry ``k`` having ``.index == k``."""
        if self._solutions is None:
            self._solutions = Solutions(self._result, _solution_entries(self._result), is_whole=True)
        return self._solutions

    @property
    def paths(self):
        """Every path of the solve: :class:`~bertini.nag_algorithm.Paths`, entry ``i`` having ``.index ==
        i``."""
        if self._paths is None:
            from .nag_algorithm._path_observers import Paths
            self._paths = Paths(self._result)
        return self._paths

    # A result is not a list of its solutions: it has no length and is not iterated, so that what
    # is counted or walked is always said, ``result.solutions`` or ``result.paths``.
    __iter__ = None

    def __getitem__(self, key):
        raise TypeError("a result is read through its solutions and its paths: result.solutions[{0!r}] "
                        "is a solution, and result.paths[{0!r}] is a path".format(key))

    @property
    def num_paths(self):
        """How many paths the solve had: one for each start point."""
        return int(self._result.num_paths())

    @property
    def num_paths_recalled(self):
        """How many paths were recalled from the records instead of tracked."""
        return int(self._result.num_paths_recalled())

    @property
    def num_paths_never_started(self):
        """How many paths were never begun, because the solve was stopped first."""
        return int(self._result.num_paths_never_started())

    @property
    def was_stopped_early(self):
        """Whether the solve was stopped before every path had finished, by :func:`bertini.request_stop`,
        Ctrl-C or a wall-clock limit.  If so, the paths it had not finished are among
        ``result.paths.failed``."""
        return bool(self._result.was_stopped_early())

    @property
    def run_id(self):
        """The id of what the solve was asked: the first 16 hex digits of the SHA-256 of its ask (the
        systems, the settings, the seed and where the paths start), recorded or not.  When the
        solve was recorded (:attr:`directory` is not ``None``), its run has this id, and a point
        is referred to in the records as ``{'run': run_id, 'index': path_index}``."""
        return self._result.run_id()

    @property
    def directory(self):
        """The records directory the run is in; ``None`` when the solve did not record."""
        return self._directory

    @property
    def parameters(self):
        """The values of the parameters these solutions go with, as a dict keyed by the parameters
        (the parameter symbols, then the slices): those of the system the paths ended on.  Empty
        for a system with no parameters.

        Raises :class:`~bertini.InvalidOperation` when the paths ended on different targets (see
        :attr:`has_one_target`): then each path and each solution says its own,
        ``result.paths[k].parameters`` and ``result.solutions[k].parameters``."""
        return self._result._parameters()

    @property
    def has_one_target(self):
        """Whether every path had the same target values, so that the result has one target: one
        system the paths ended on, and one set of :attr:`parameters`.

        True for every solve but one that gave each path its own values
        (``solve(points, start_parameters=[...], target_parameters=[...])``) with targets that
        differ.  Two targets are the same when their values are equal as given, exactly."""
        return self._result._has_one_target()

    @property
    def is_complete(self):
        """Whether every path of the solve was run and none failed, and no crossing of two paths
        was left unresolved.

        A path that ended at infinity and one that ended at a nonsolution do not count against it.
        A path in ``result.paths.failed`` does, and so does a path never started because the solve
        was stopped, a path in ``result.paths.not_selected``, and a crossing the midpath check could
        not resolve, since the endpoints of the crossed paths are ones nobody can vouch for.  The
        report says the same in ``result.report.is_complete``."""
        return bool(self._result._is_complete())

    @property
    def has_one_start(self):
        """Whether every path had the same start values.  When not, :attr:`start_parameters`
        raises, and each path says its own: ``result.paths[k].start_parameters``."""
        return self._result._has_one_start()

    @property
    def start_parameters(self):
        """The values of the parameters at the start of the homotopy, as a dict keyed as
        :attr:`parameters` is: a parameter homotopy's start values; for any other homotopy the
        start system's (none, for the start system :func:`bertini.solve` builds).

        Raises :class:`~bertini.InvalidOperation` when the homotopy was a system you built: what it
        started from is in its coefficients, and the solve cannot say it.  It also raises when the
        paths had different start values (see :attr:`has_one_start`)."""
        self._require_its_start()
        return self._result._start_parameters()

    @property
    def moved_parameters(self):
        """What moved between the start and the target: the parameter symbols, and the rows of each
        slice, as a :class:`~bertini.MovingParameters` that prints as a sentence.  It names nothing
        for a homotopy between two systems, in which no parameter moves.

        Raises :class:`~bertini.InvalidOperation` when the homotopy was a system you built."""
        self._require_its_start()
        from bertini._parameter_homotopy import MovingParameters
        symbols, rows_of_slices, in_words = self._result._moved_parameters()
        return MovingParameters(list(symbols), {handle: list(rows) for handle, rows in rows_of_slices}, in_words)

    @property
    def start_system_digest(self):
        """The content digest of the homotopy's start system, as hex: for a parameter homotopy, the
        family at its start values.

        Raises :class:`~bertini.InvalidOperation` when the homotopy was a system you built."""
        self._require_its_start()
        return self._result._start_system_digest()

    def _require_its_start(self):
        if not self._result._knows_its_start():
            from bertini import InvalidOperation
            raise InvalidOperation("the homotopy of this solve was a system you built, so the solve cannot say what it "
                                   "started from: its start system, the values there, and what moved")

    @property
    def gamma(self):
        """The gamma of the homotopy the paths were tracked along: ``'none'``, or the number, which
        for a random gamma is the one drawn.

        Raises :class:`~bertini.InvalidOperation` when the homotopy was a system you built: its
        gamma, if it has one, is in the system's coefficients, and the solve cannot say it.  A
        homotopy made by :func:`~bertini.nag_algorithm.straight_line_homotopy` and passed to the
        solver as it was returned is not such a system."""
        if not self._result._knows_its_gamma():
            from bertini import InvalidOperation
            raise InvalidOperation("the homotopy of this solve was a system you built, so the solve cannot say its "
                                   "gamma: if it has one, it is in the system's coefficients")
        used = self._result._gamma_used()
        return 'none' if used.is_none() else used.stated_value()

    @property
    def adaptive_precision_bounds(self):
        """The five bounds of the adaptive-precision criteria that this solve's paths were tracked
        with, as a dict keyed by the names :class:`~bertini.tracking.AMPConfig` gives them.

        A bound the config leaves ``'auto'`` is worked out from the homotopy when the solve starts,
        and these are the numbers that were worked out, beside the ones you chose.  For a homotopy
        that is not polynomial, which is given its two evaluation bounds, a bound that cannot be
        worked out and that the criteria do not read then stays ``'auto'``.  ``None`` for a
        solve at fixed precision, which has no such bounds.

        In a solve that gave each path its own start and target, the bounds are worked out once
        for each homotopy, which a start and a target make, and this raises
        :class:`~bertini.InvalidOperation` unless every path had the same
        (:attr:`has_one_start` and :attr:`has_one_target`)."""
        return self._result.adaptive_precision_bounds()

    @property
    def report(self):
        """How every path ended, counted, and whether any path was lost: ``print(result.report)``."""
        return self._result.report()

    @property
    def midpath_check(self):
        """The report of the check for paths that crossed, made at the endgame boundary."""
        return self._result.midpath_check()

    @property
    def target_system(self):
        """The system the paths ended on: the homogenized, patched copy of the system solved, which the
        internal coordinates of an endpoint are coordinates of.

        Raises :class:`~bertini.InvalidOperation` when the paths ended on different targets (see
        :attr:`has_one_target`)."""
        return self._result.target_system()

    @property
    def corresponding_system(self):
        """The system every endpoint is in the coordinates of: the target, for a result whose paths
        had one, and otherwise the family with no values.  It takes a point between your coordinates
        and the internal ones, and its ``user_variable_ordering()`` names the coordinates of every point
        this result hands out in your coordinates.  Unlike :attr:`target_system`, it is there for
        every result."""
        return self._result._corresponding_system()

    @property
    def default_point_match_tolerance(self):
        """The tolerance :meth:`solution_at_point` uses when it is given none: the solve's final tolerance."""
        return self._result.default_point_match_tolerance()

    @property
    def same_point_tolerance(self):
        """The tolerance within which two endpoints were taken to be the same solution: the solve's final
        tolerance times the ``same_point_tolerance_multiplier`` of :attr:`post_processing`."""
        return self._result.same_point_tolerance()

    @property
    def post_processing(self):
        """The thresholds this result's solutions were found with, a
        :class:`~bertini.nag_algorithm.PostProcessingConfig`: the solver's ``post_processing`` config
        when the solve began, or, for a result :func:`bertini.postprocess_endgame` made, the
        thresholds it was given.  Whether each endpoint is finite and real, which endpoints are one
        solution, and which solutions are singular were decided against them.

        Each read gives a new copy, so changing it changes nothing here: to find the solutions again
        under other thresholds, give them to :func:`bertini.postprocess_endgame`."""
        return self._result.post_processing_thresholds()

    def __repr__(self):
        # every result has a run id, and only a recorded one has a run to look up, so the
        # run is shown beside the directory it is in
        num_solutions = len(self.solutions)
        parts = ['{} {}'.format(num_solutions, 'solution' if num_solutions == 1 else 'solutions')]
        if self.num_paths_recalled:
            parts.append('{} recalled'.format(self.num_paths_recalled))
        if self.directory:
            parts.append('run {}'.format(self.run_id))
            parts.append('records at {}'.format(self.directory))
        return 'ZeroDimResult({})'.format(', '.join(parts))

    def solution_at_point(self, point, tolerance=None):
        """The solution at a point: the entry of :attr:`solutions` that ``point`` is, within a tolerance.

        What comes back is the solution, which says everything about it::

            solution = result.solution_at_point(point)
            solution.multiplicity
            solution.paths                              # every path that ended there
            [path.metadata for path in solution.paths]

        A point taken from this result's own solutions matches itself with the default tolerance,
        and never more than one solution.

        Parameters
        ----------
        point : array-like
            The point, in the user's coordinates: a list, a tuple or a numpy array of numbers of
            any kind (Python's, numpy's, ``complex_mp``, ``real_mp``).  Each is taken to the
            number type this result holds its points in.
        tolerance : float, optional
            The distance within which the point is a solution's point, relative to the points'
            size.  Omitted: :attr:`default_point_match_tolerance`, the solve's final tolerance.

        Returns
        -------
        Solution
            The entry of ``result.solutions``.

        Raises
        ------
        ValueError
            When ``tolerance`` is given and is not positive.
        TypeError
            When ``point`` is not a vector, or a coordinate of it is not a number.
        bertini.InvalidArgument
            When no solution matches within the tolerance; when more than one does, which a
            tolerance too coarse to tell them apart causes, and so does a point that is a solution
            of two targets of a solve that gave each path its own; or when the point has another
            number of coordinates than a solution.
        """
        if tolerance is None:
            tolerance = self._result.default_point_match_tolerance()
        elif not tolerance > 0:
            raise ValueError("solution_at_point: the tolerance is a positive number, and {!r} was given; leave it "
                             "out for the solve's final tolerance".format(tolerance))
        return self.solutions[self._result._solution_at_point(self._point_in_the_number_type_of_the_result(point),
                                                              float(tolerance))]

    def _point_in_the_number_type_of_the_result(self, point):
        """``point`` as an array of the number type the bound result holds its points in.

        The binding takes a vector of complex doubles for a double-precision result and of
        ``complex_mp`` for a multiprecision one, and converts nothing itself.
        """
        try:
            entries = None if isinstance(point, (str, bytes)) else list(point)
        except TypeError:
            entries = None
        if entries is None:
            raise TypeError("solution_at_point: the point is a vector of coordinates (a list, a tuple or a numpy "
                            "array), and a {} was given".format(type(point).__name__))
        from ._pybertini.nag_algorithms import _ZeroDimResultDoublePrecision
        from bertini.multiprec import complex_mp, real_mp
        is_double = isinstance(self._result, _ZeroDimResultDoublePrecision)
        coordinates = []
        for place, entry in enumerate(entries):
            if not is_double and isinstance(entry, complex_mp):
                coordinates.append(entry)
            elif not is_double and isinstance(entry, real_mp):
                coordinates.append(complex_mp(entry))
            elif not is_double and isinstance(entry, int) and not isinstance(entry, bool):
                coordinates.append(complex_mp(entry))
            else:
                try:
                    if isinstance(entry, bool):
                        raise TypeError
                    as_double = complex(entry)
                except (TypeError, ValueError):
                    raise TypeError("solution_at_point: coordinate {} of the point is a {}, and a coordinate is a "
                                    "number".format(place, type(entry).__name__)) from None
                coordinates.append(as_double if is_double else complex_mp(as_double.real, as_double.imag))
        if is_double:
            return _np.array(coordinates, dtype=complex)
        # no dtype for a filled array: numpy finds complex_mp's own dtype, which the binding takes
        return _np.array(coordinates) if coordinates else _np.empty(0, dtype=_np.dtype(complex_mp))

    def to_dataframe(self, *, user_coords=True, omit_infinite=True, merge_multiplicities=True,
                     group=None):
        """The solve as a pandas DataFrame -- one row per solution, the "database of solutions".

        Columns are ``solution`` -- the whole solution point, kept in a single cell -- then one column
        for each fact about the path, read from its metadata (``is_finite``, ``is_real``,
        ``is_singular``, ``multiplicity``, ``condition_number_internal_coords``,
        ``endgame_success_code``, ``max_precision_used``, ...), and finally ``system``, a reference to
        the (target) system these solutions satisfy (so rows accumulated from several solves stay
        identifiable); ``bertini.nag_algorithm.DATAFRAME_COLUMNS`` lists them all, in order.  A fact
        the metadata keeps for each stage of the path, such as the step counts, is the whole path's
        here.  Each category is then a one-line filter, e.g. ``df[df.is_real & ~df.is_singular]``
        (nonsingular real) or ``df[~df.is_finite]`` (at infinity).

        The ``solution`` cell is an independent copy of the solution vector (a numpy array of Python
        ``complex`` for a double solve, of :class:`bertini.complex_mp` for a multiprecision one,
        so no precision is lost).  Coordinates are deliberately **not** exploded into ``x0, x1, ...``
        columns; split them yourself if you want them, e.g.
        ``df['x'] = [v[0] for v in df.solution]``.

        Parameters
        ----------
        user_coords : bool
            Coordinates in YOUR variables (dehomogenized; default), or the solver's internal
            homogenized on-patch coordinates when ``False`` -- as ``path.endpoint_internal_coordinates``.
        omit_infinite : bool
            Drop the endpoints not classified finite (``is_finite`` False) -- the at-infinity and
            failed paths.  ``True`` by default, so the frame holds just the genuine finite solutions;
            pass ``False`` to get every tracked path (their coordinate cells may be empty/NaN).
        merge_multiplicities : bool
            Collapse a multiplicity-``m`` solution -- which the solver returns as ``m`` coincident
            endpoints -- to its single representative row (``multiplicity`` still records ``m``).
            ``True`` by default.  Pass ``False`` to keep every endpoint, including the ``m-1``
            duplicate copies.  The grouping is the solver's own (the C++ clustering that computes
            multiplicity), read off ``is_solution_representative``; this does not re-cluster.
        group : VariableGroup or int, optional
            Keep only one variable group's coordinates in the ``solution`` cell, as :meth:`Point.group`
            gives them.  Pass the ``VariableGroup`` object or its 0-based place in the order the groups
            were added.  ``None`` (default) keeps the whole point.

        Returns
        -------
        pandas.DataFrame
            One row per solution; the ``solution`` cell is a copied vector whose elements are Python
            ``complex`` for a double-precision solve and :class:`bertini.complex_mp` for a
            multiprecision one (kept native, so no precision is lost).

        Notes
        -----
        ``pandas`` is an optional dependency; this raises :class:`ImportError` if it is absent.  Without
        it, read ``result.solutions``, ``result.paths.endpoints`` and ``result.paths.metadata``.
        """
        try:
            import pandas as pd
        except ImportError as e:
            raise ImportError(
                "ZeroDimResult.to_dataframe() needs the optional 'pandas' dependency (install it, e.g. "
                "`pip install pandas`).  Without pandas, read result.solutions, result.paths.endpoints and "
                "result.paths.metadata instead."
            ) from e
        from .nag_algorithm import _DATAFRAME_COLUMNS_FROM_METADATA, _read_dataframe_column

        points = self._result.endpoints(user_coords)
        metadata = self._result.path_metadata()
        # the system these solutions satisfy (one shared reference); when the paths ended on
        # different targets, the family, with no values
        system = self._result._corresponding_system()
        rows = []
        for i in range(min(len(points), len(metadata))):
            m = metadata[i]
            if omit_infinite and not m.endpoint.is_finite:
                continue
            if merge_multiplicities and not m.solution.is_solution_representative:
                continue                    # another path to a solution whose representative is kept
            # The whole solution lives in one cell.  .copy() snapshots the eigenpy vector's buffer --
            # essential, because indexing that vector lazily returns scalars that alias a reused
            # internal buffer, so storing the live vector (or its elements) and letting pandas read it
            # later would collapse every cell to one value.  The copy keeps the native element type, so
            # a multiprecision solve loses no precision.
            sol = points[i].copy()
            if group is not None:
                sol = system.coordinates_restricted_to_group(sol, group)   # keep one variable group's coordinates
            row = {'solution': sol}
            for column, where in _DATAFRAME_COLUMNS_FROM_METADATA:
                value = _read_dataframe_column(m, where)
                if isinstance(value, (_np.ndarray, list)):
                    value = value.copy()    # a vector field, snapshotted for the same reason as sol
                row[column] = value
            row['system'] = system          # a reference, so rows from different solves stay identifiable
            rows.append(row)

        frame = pd.DataFrame(rows)
        # Whole numbers, some of them absent (a path with no cycle number): pandas' own nullable integer
        # type keeps them integers, where a plain column would turn them into floats with NaN.
        if 'cycle_number' in frame.columns:
            frame['cycle_number'] = frame['cycle_number'].astype('Int64')
        return frame


# --- chained solves -------------------------------------------------------------------

def _point_reference(point, position, pending_givens):
    """The provenance reference for one start point: a point_ref when the point carries
    ``.provenance`` {run, index} (a Solution from a prior solve -- a CHAIN), else a
    slot in the run's given (external data -- provenance bottoms out honestly)."""
    prov = getattr(point, 'provenance', None)
    if isinstance(prov, dict) and 'run' in prov and 'index' in prov:
        return {'kind': 'point_ref', 'run': str(prov['run']), 'index': int(prov['index'])}
    pending_givens.append((position, point))
    return None    # patched once the given is archived


def _exact_text(value):
    """One coordinate as ``[real, imaginary, digits]``, exact: the text reads back as the same
    number at that many digits.  ``repr`` and never ``str``, which shortens a multiprecision
    number to the default precision."""
    from bertini.multiprec import complex_mp
    if isinstance(value, complex_mp):
        return [repr(value.real), repr(value.imag), int(value.precision)]
    c = complex(value)
    return [repr(c.real), repr(c.imag), 16]


def _archive_given_points(pending, directory_writer):
    """Archive externally supplied start points as ONE given definition (exact coordinate
    text, readable without bertini) plus its given record; returns the definition id.  The
    paths' records cite the id, so the text must tell apart any two points that
    differ."""
    rows = [[_exact_text(v) for v in _np.atleast_1d(_np.asarray(point)).ravel()]
            for _, point in pending]
    content = _json.dumps({'kind': 'start_points', 'points': rows}, indent=1)
    given_id = directory_writer.put_definition(content, 'givens', label='start_points')
    directory_writer.append(_json.dumps({
        'kind': 'given', 'source': given_id, 'role': 'start_points',
        'when': _time.strftime('%Y-%m-%d %H:%M')}))
    return given_id


def _record_where_the_paths_start(solver, entries, points):
    """Tell a solver that records where its paths start, for the records: a solution of a recorded
    result is referred to by its run and path, and points given bare are filed as one given.  The
    references are written in the paths' records and are not part of the ask, which names the start
    points from the start set, the same whether the solve is recorded or not.  A solver that does
    not record is told nothing, and forgets what an earlier solve was told.

    Parameters
    ----------
    solver : native HomotopySolver
        The solver about to solve.
    entries : list
        The start points as given: solutions of a result carry their ``provenance``.
    points : list
        The same points, as the solver is given them.
    """
    where = solver.records_path() or _where(None)
    pending_givens = []
    refs = [_point_reference(point, k, pending_givens) for k, point in enumerate(entries)]
    if where is None or len(pending_givens) == len(entries):
        # Nothing recorded, or nothing to chain to: points that are all given bare are filed by
        # the solver itself, as a given of its run, which the run's header cites.
        solver.set_recorded_start_provenance('[]')
        if where is not None and solver.records_path() is None:
            solver.record_to(where)
        return
    pending_givens = [(position, points[position]) for position, _ in pending_givens]
    if pending_givens:
        given_id = _archive_given_points(pending_givens, _directory(where))
        for slot, (position, _) in enumerate(pending_givens):
            refs[position] = {'kind': 'given_ref', 'given': given_id, 'index': slot}
    if solver.records_path() is None:
        solver.record_to(where)
    solver.set_recorded_start_provenance(_json.dumps(refs))


# --- the three verbs ------------------------------------------------------------------

def solve(system, seed=None, directory=None, mptype='adaptive', precision=None, endgame='powerseries',
          show_progress=True):
    """Solve a polynomial system.

    With recording on (it is opt-in: pass ``directory=``, or see :func:`recording`), the solve
    is ensure-answered: it consults the records first, takes the paths already recorded for
    this exact ask (system + settings + seed), and computes only the rest.  Rerun a crashed
    script and it finishes; rerun a finished one and it is instant.

    Parameters
    ----------
    system : System
        The target system (no path variable).
    seed : int, optional
        The seed the solve runs under.  ``solve(sys, seed=42)`` means the same homotopy --
        the same gamma, start points, and patch -- forever, on every machine, and the master
        seed (:func:`bertini.random.seed`) and the random state are as they were
        afterwards.  ``bertini.solve(system, seed=k)`` and a solver's ``solve(seed=k)`` are one
        spelling with one meaning.  Omitted: the solve derives its seed from the master seed and
        what it is asked (the system, the kind of start system and the settings), and from nothing else,
        and draws its start system, gamma and patch from streams of that seed when it solves.
        So the seed recorded in the run's ask reproduces the run alone, two systems solved in
        either order each get the seed they would get in the other, and the same system solved
        twice under one master seed is the same run: recalled when it was recorded, resumed when
        it did not finish, and computed again to the same bits when it was not recorded.  For an
        independent run, set another master seed.  A recorded run files the system once, and
        nothing the seed makes again: no homotopy and no start points.
    directory : str, optional
        Record this solve here, whether or not recording is on for the process
        (``recording(False)`` still wins).  Default: the ambient directory if recording is
        on, else nothing is recorded.
    mptype : str
        The precision MODEL (``'double'`` / ``'multiple'`` / ``'adaptive'``), passed to
        :func:`bertini.nag_algorithm.ZeroDimSolver`.
    precision : int, optional
        The number of DIGITS, applied via ``bertini.default_precision``.  A *string* here is the
        deprecated old spelling of ``mptype`` and warns.
    endgame : str
        Passed through to :func:`bertini.nag_algorithm.ZeroDimSolver`.
    show_progress : bool
        Report how far the solve has got.  On by default, and silent unless the solve runs
        past a few seconds *and* stderr is a terminal -- so a script, a pipeline or a test
        run sees nothing either way.  Pass False to be certain of silence.

    Returns
    -------
    ZeroDimResult
        The solutions (as :class:`Solution` points that remember their run), every path, and
        the run id when recorded -- a claim ticket, safe to drop.
    """
    from bertini import nag_algorithm as _nag

    # precision= is an integer number of digits, the solver's (the default precision is left as
    # it is); mptype= is the precision model.  A string precision is the deprecated old model
    # alias (warns).
    mptype, digits = _nag._precision_model(mptype, precision)

    # the solver draws nothing when it is made: its solve derives its seed, unless one is given,
    # and draws what comes from the seed then
    return _build_and_solve(system, directory, mptype, digits, endgame, show_progress, seed)


def _build_and_solve(system, directory, mptype, digits, endgame, show_progress, seed):
    """What :func:`solve` does: build the solver, record when asked, solve, and declare the
    solutions of a recorded solve."""
    from bertini import nag_algorithm as _nag
    where = _where(directory)
    try:
        zd = _nag.ZeroDimSolver(system, mptype=mptype, endgame=endgame, precision=digits)
    except _UnsuitableSystem as e:
        # An under-determined system (more variables than equations) has a
        # positive-dimensional solution set, not a finite set of points -- a zero-dim solve
        # does not apply.  That needs numerical irreducible decomposition, which returns an
        # NIDResult of witness sets (the other member of the result taxonomy).  NID is not
        # implemented yet, so say so clearly rather than surface the raw solver error.
        if system.num_variables() - system.num_hom_variable_groups() > system.num_functions():
            raise _NotSupported(
                "bertini.solve: this system looks positive-dimensional (under-determined -- "
                "more variables than equations), so its solutions form a positive-dimensional "
                "variety, not isolated points.  That needs numerical irreducible decomposition "
                "(NID), which is not implemented yet; a zero-dimensional solve does not apply "
                "here.  Square the system (add slices / randomize) to solve a zero-dimensional "
                "slice in the meantime."
            ) from e
        raise
    if where is not None:
        zd.record_to(where)
    # A bare solve() already returns a ZeroDimResult built from the solver's own records state
    # (the solver records itself); the free function differs only in the setup + recall
    # orchestration above and the auto-declare below.  Same result type either way.
    result = zd.solve(show_progress=show_progress, seed=seed)
    if result.directory is not None:
        # top-level solves declare their deliverable, "what were my solutions?", by naming the run:
        # its answers hold the solutions
        save("solutions [run %s]" % result.run_id, result,
             description="the solutions of the run, as its answers say them; declared by bertini.solve",
             directory=where)
    return result


def save(*args, description='', directory=None):
    """Save almost anything under a name: ``save(thing)`` or ``save(name, thing)``.

    A recorded :class:`ZeroDimResult` is declared by its run, ``{"solutions_of_run": run}``: the
    solutions are those the run's answers say, and no coordinate is copied.  Some solutions of a
    recorded result (``result.solutions.real``, or a list of its solutions) are declared by their
    run and index, ``{"run": run, "solution": index}``.  Any JSON-able value (dict, list, number,
    string) is recorded inline.  The declaration lands in ``history/``.  A nameless ``save(thing)``
    is auto-named by timestamp; re-saving a name replaces it (newest wins).

    Saving is itself a request to write, so it works with recording off.  A solve that was
    not recorded has no run to refer to, so its solutions' coordinates are saved in the
    declaration itself.
    """
    if len(args) == 1:
        name, thing = 'saved %s' % _time.strftime('%Y-%m-%d %H:%M:%S'), args[0]
    elif len(args) == 2:
        name, thing = args
    else:
        raise TypeError('save(thing) or save(name, thing)')

    record = {'kind': 'result', 'name': str(name), 'description': description,
              'when': _time.strftime('%Y-%m-%d %H:%M')}
    def coordinates_of(solutions):
        return [{'status': 'success', 'endpoint_user': [_exact_text(v) for v in _np.asarray(s).ravel()]}
                for s in solutions]

    def is_of_a_recorded_result(s):
        return isinstance(s, Solution) and s.index is not None and s._result is not None and s._result.was_recorded()

    some = list(thing) if isinstance(thing, (Solutions, list, tuple)) else None
    if hasattr(thing, 'solutions') and hasattr(thing, 'run_id'):
        if getattr(thing, 'directory', None) is None:
            record['points'] = coordinates_of(thing.solutions)
        else:
            record['solutions_of_run'] = thing.run_id
    elif some and all(isinstance(s, Solution) for s in some):
        if all(is_of_a_recorded_result(s) for s in some):
            record['points'] = [{'run': s._result.run_id(), 'solution': int(s.index)} for s in some]
        else:
            record['points'] = coordinates_of(some)
    else:
        record['points'] = []
        record['value'] = thing   # any JSON-able thing

    out = _directory(directory)
    out.append(_json.dumps(record))
    return name


_RECORD_FORMAT = 'b2rec/2'


def _check_record_format(root):
    """Refuse a records directory written in another record format, as the C++ directory does.

    Its README.txt names its format near the top; a ``b2rec/1`` directory whose README was deleted
    still has its ``results/`` folder.  A directory that says nothing of its format is new.
    """
    root = _Path(root)
    found = None
    try:
        with open(root / 'README.txt', 'rb') as readme:
            head = readme.read(512).decode('utf-8', 'replace')
        match = _re.search(r'record schema (b2rec/[0-9]+)', head)
        found = match.group(1) if match else None
    except OSError:
        pass
    if found is None and (root / 'results').is_dir():
        found = 'b2rec/1'
    if found is None or found == _RECORD_FORMAT:
        return
    if found == 'b2rec/1':
        raise _InvalidArgument('the records directory %s is in the record format b2rec/1, which bertini2 3.x '
                               'and 4.x read and this version does not; read it with one of those, or record '
                               'into another directory' % root)
    raise _InvalidArgument('the records directory %s is in the record format %s, which this version of '
                           'bertini2 does not read; this version reads %s' % (root, found, _RECORD_FORMAT))


def _run_file(root, run):
    """Where a run's file is: ``runs/<2 hex>/<run>.jsonl`` (the one place Python makes the name)."""
    return _Path(root) / 'runs' / run[:2] / (run + '.jsonl')


def _paths_file(root, run):
    """Where a run's paths file is: ``runs/<2 hex>/<run>.paths.jsonl`` (the one place Python makes the name)."""
    return _Path(root) / 'runs' / run[:2] / (run + '.paths.jsonl')


def _jsonl(path):
    """Every line of a JSON-lines file, parsed; a torn final line from a killed writer is skipped."""
    values = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            values.append(_json.loads(line))
        except ValueError:
            continue    # a torn final line from a killed writer
    return values


def _scan_history(directory=None):
    """Every record in the directory's history, in journal order (plain-json read)."""
    root = _Path(directory if directory is not None else records_dir())
    _check_record_format(root)
    records = []
    if (root / 'history').is_dir():
        for journal in sorted((root / 'history').glob('*.jsonl')):
            records.extend(_jsonl(journal))
    return records


def _answers_in(lines):
    """The answers that count among the lines of a run's file: the last ``answers`` line and the
    ``num_targets`` target lines after it, as the pair (header, targets); None when there are none,
    or when the last ones are not whole (a kill while they were written)."""
    last = max((k for k, line in enumerate(lines) if line.get('kind') == 'answers'), default=None)
    if last is None:
        return None
    header = lines[last]
    num_targets = int(header.get('num_targets', -1))
    targets = [line for line in lines[last + 1:] if line.get('kind') == 'target'][:max(num_targets, 0)]
    return (header, targets) if len(targets) == num_targets else None


def _answers(root, run):
    """The answers that count in a run's file (:func:`_answers_in`); None when the file is not there."""
    path = _run_file(root, str(run))
    return _answers_in(_jsonl(path)) if path.exists() else None


def _solutions_in(answers):
    """Every solution the answers hold, in order of index."""
    return sorted((s for target in answers[1] for s in target.get('solutions', ())), key=lambda s: int(s['index']))


def _path_table_column(lines, name):
    """Each path's entry in one column of a run's path table, read from the lines of its file: a list
    with an entry for each path; None when the table has no such column."""
    first = next((line for line in lines if line.get('kind') == 'path_table'), None)
    if first is None or name not in first.get('columns', ()):
        return None
    num_paths = int(first['num_paths'])
    if 'every_path' in first:
        said = first['every_path'][name]
        return list(range(num_paths)) if said == 'index' else [int(said)] * num_paths
    place = first['columns'].index(name)
    column = [None] * num_paths
    for piece in (line for line in lines if line.get('kind') == 'path_table_piece'):
        for row_number, row in enumerate(piece['rows']):
            column[int(piece['first_path']) + row_number] = int(row[place])
    return column


def _where_each_path_starts(root, lines):
    """Where each path of a run starts, as a function of the path's index, from the lines of the run's
    file: the start system's point of the same index (a ``start_system``, whose points the run's ask
    builds again, or a ``start_label``; either is named a ``start_label`` here), a point the user gave (a
    ``given_ref`` with the point's place among the points filed), or an earlier run's endpoint (a
    ``point_ref``, with the path's ``index`` there, and for a solution of that run its ``solution``,
    read from that run's answers)."""
    table = next((line for line in lines if line.get('kind') == 'path_table'), {})
    starts = table.get('start_points_came_from', {'kind': 'start_label'})
    kind = starts.get('kind')
    column = _path_table_column(lines, 'start_point')

    def point_of(index):
        return column[index] if column is not None and index < len(column) else index

    if kind == 'point_refs':
        refs = starts.get('refs', ())
        return lambda index: refs[index] if index < len(refs) else {'kind': 'start_label', 'index': index}
    if kind == 'given_ref':
        return lambda index: {'kind': 'given_ref', 'given': starts['given'], 'index': point_of(index)}
    if kind == 'solutions_of_a_run':
        earlier = str(starts['run'])
        answers = _answers(root, earlier)
        representative = ({int(s['index']): int(s['representative']) for s in _solutions_in(answers)}
                          if answers is not None else {})

        def start(index):
            ref = {'kind': 'point_ref', 'run': earlier, 'solution': point_of(index)}
            if ref['solution'] in representative:
                ref['index'] = representative[ref['solution']]
            return ref
        return start
    return lambda index: {'kind': 'start_label', 'index': index}


def _scan_results(directory=None, run=None):
    """Every record of the directory's runs (plain-json read).

    ``run=`` reads just that run's two files (``runs/<2 hex>/<run>.jsonl`` and
    ``<run>.paths.jsonl``).  The lines of a run's file come as they are (kinds ``header`` and
    ``midpath``, ``answers``, ``target`` and the others), and each row of its paths file as a dict of its
    fields, by the names the paths file's first line gives them, with ``kind`` (``path``, or ``refine``
    for a refinement), ``run`` and ``start`` (where the path's start point came from, from the run's
    path table) beside them.  Callers filter by kind.
    """
    root = _Path(directory if directory is not None else records_dir())
    _check_record_format(root)
    if run is not None:
        run = str(run)
        run_files = [_run_file(root, run)] if _run_file(root, run).exists() else []
    else:
        run_files = (sorted(p for p in (root / 'runs').glob('*/*.jsonl') if not p.name.endswith('.paths.jsonl'))
                     if (root / 'runs').is_dir() else [])
    records = []
    for path in run_files:
        run_id = path.name[:-len('.jsonl')]
        lines = _jsonl(path)
        records.extend(lines)
        paths_file = _paths_file(root, run_id)
        rows = _jsonl(paths_file) if paths_file.exists() else []
        if not rows:
            continue
        where_it_starts = _where_each_path_starts(root, lines)
        fields, kind = rows[0].get('fields', []), rows[0].get('rows', 'path')
        for values in rows[1:]:
            row = {'kind': kind, 'run': run_id}
            row.update(zip(fields, values))
            row['start'] = where_it_starts(int(row['path_index']))
            records.append(row)
    return records


def _run_headers(records):
    """The header of each run among records from :func:`_scan_results`, by run id."""
    return {str(rec['run']): rec for rec in records if rec.get('kind') == 'header'}


class _UserCoordinates:
    """Takes a path row's endpoint to the user's coordinates, as a solve does: for a zero-dimensional
    solve of a system, with the variable structure of the run's target homogenized (the patch is not
    needed to dehomogenize); for a solve of a homotopy given as a system, with the system its run's
    header names; for a solve of a family's parameter homotopy, with the family as its homotopy
    prepared it, whose variables every member shares.  A refinement's row holds its endpoint in the
    user's coordinates already."""

    def __init__(self, directory, headers):
        self._directory = directory
        self._headers = headers
        self._systems = {}

    def _system(self, run):
        """The system whose variables take the run's endpoints to the user's coordinates."""
        if run not in self._systems:
            header = self._headers[run]
            if 'start_system' in header:
                homogenized = load_system(header['ask']['target'], self._directory).clone()
                homogenized.homogenize()
                self._systems[run] = homogenized
            elif 'tracked_target' in header:
                self._systems[run] = load_system(header['tracked_target'], self._directory)
            else:
                from bertini._pybertini.records import _recorded_parameter_homotopy_run
                self._systems[run] = _recorded_parameter_homotopy_run(_directory(self._directory), run)[1]
        return self._systems[run]

    def __call__(self, row):
        """The row's endpoint in the user's coordinates, as the records write a point; empty when
        the path has no endpoint."""
        if 'endpoint_user' in row:
            return row['endpoint_user']
        if not row.get('endpoint'):
            return []
        from bertini._pybertini.records import dehomogenize_recorded_point
        run = str(row['run'])
        return _json.loads(dehomogenize_recorded_point(self._system(run), _json.dumps(row['endpoint']),
                                                       self._headers[run]['ask']['tracker'] == 'double'))


def _values_of_each_path_of_a_recorded_run(directory, run, headers):
    """For a run of a family's parameter homotopy, the values each path ended at and the place of
    each path's target among the run's targets, as two lists with an entry for each path; for any
    other run, ``(None, None)``."""
    if 'parameter_homotopy' not in headers.get(str(run), {}).get('ask', {}):
        return None, None
    from bertini._pybertini.records import _recorded_parameter_homotopy_run
    _, _, values_of_each_path, places_of_each_target = _recorded_parameter_homotopy_run(_directory(directory), str(run))
    return values_of_each_path, places_of_each_target


def recorded_solutions(run, directory=None):
    """The solutions of a recorded run, as its answers say them.

    Works on ANY run in the directory -- including runs written by the command-line ``bertini2``
    or on another machine: this reads the plain records, no solver object needed.  The solutions
    come in order of index, each a :class:`Solution` in the user's coordinates with what a solution
    of the result has: its run, its ``index`` among the run's solutions, ``{'run', 'index'}``
    provenance naming its representative path, and that path's random stream key.  A solve
    started from them, ``solver.solve(recorded_solutions(run), ...)``, is the same ask as a solve
    started from the result's own solutions, and recalls it.

    For a solve of a family's parameter homotopy each solution is a solution of the member its
    paths ended on, and carries that member's values as a solution of a result does
    (:attr:`Solution.parameters`), so a solve from these points needs no ``start_parameters=``:
    ``solver.solve(recorded_solutions(run), target_parameters=...)``.

    Raises ``ValueError`` for a run with no answers, one that did not finish: its paths' endpoints
    are in :func:`recorded_endpoints`.
    """
    from bertini._pybertini.records import _recorded_point
    root = _Path(directory if directory is not None else records_dir())
    records = _scan_results(directory, run=run)
    headers = _run_headers(records)
    answers = _answers(root, run)
    if answers is None:
        raise ValueError(f"run {run} has no answers, so it has no solutions to read: it did not finish.  "
                         f"recorded_endpoints({str(run)!r}) gives the endpoints of its paths")
    values_of_each_path, places_of_each_target = _values_of_each_path_of_a_recorded_run(directory, run, headers)
    lines = _jsonl(_run_file(root, str(run)))
    keys = _path_table_column(lines, 'random_stream_key')
    is_double = headers[str(run)]['ask']['tracker'] == 'double'
    solutions = []
    for said in _solutions_in(answers):
        representative = int(said['representative'])
        solution = Solution(_recorded_point(_json.dumps(said['point']), is_double),
                            provenance={'run': str(run), 'index': representative})
        solution._index = int(said['index'])
        solution._recorded_run = str(run)
        solution._recorded_key = keys[representative] if keys is not None else representative
        if values_of_each_path is not None:
            solution._recorded_parameters = values_of_each_path[representative]
            solution._recorded_target = (str(run), places_of_each_target[representative])
        solutions.append(solution)
    return solutions


def recorded_endpoints(run, directory=None, status='success'):
    """The recorded endpoints of a run's paths, as points with provenance.

    Works on ANY run in the directory -- including runs written by the command-line
    ``bertini2`` or on another machine: this reads the plain records, no solver object
    needed.  An endpoint is what one path computed, so these are one for each path that ended as
    ``status`` says, in order of path, never grouped into solutions (those are
    :func:`recorded_solutions`).  ``status`` filters the recorded paths by their verdict:
    ``'success'`` (the default), ``'diverged'``, ``'failed'``, or ``None`` for every tracked path
    -- audits want all three populations.  Each endpoint is taken to the user's coordinates with
    the run's system as a solve takes it, and carries ``{'run', 'index'}`` provenance, the run and
    the path that ended there, so the points chain: a recording solver given them,
    ``solver.solve(recorded_endpoints(run_id), ...)``, refers each new path back to its path.

    Each endpoint keeps the random stream key of its path (``path.random_stream_key``), as a
    solution keeps its representative path's, and a solve started from endpoints gives each new
    path the key of the endpoint it starts at.  So a solve from some of a run's endpoints gives
    those paths the bits a solve from all of them gives.

    For a solve of a family's parameter homotopy each endpoint carries the values of the member
    its path ended on (:attr:`Solution.parameters`), so a solve from these points needs no
    ``start_parameters=``.
    """
    from bertini.multiprec import complex_mp
    records = _scan_results(directory, run=run)
    headers = _run_headers(records)
    in_user_coordinates = _UserCoordinates(directory, headers)
    values_of_each_path, places_of_each_target = _values_of_each_path_of_a_recorded_run(directory, run, headers)
    tracks = {}
    for rec in records:
        if rec.get('kind') in _POINT_KINDS:
            tracks[int(rec['path_index'])] = rec      # the last row for an index counts
    # each path's random stream key: its index, unless the run's path table gives it another
    root = _Path(directory if directory is not None else records_dir())
    keys = _path_table_column(_jsonl(_run_file(root, str(run))), 'random_stream_key') if tracks else None
    points = []
    for index in sorted(tracks):
        rec = tracks[index]
        if status is not None and rec.get('status') != status:
            continue
        endpoint = in_user_coordinates(rec)
        if not endpoint:
            continue
        coords = _np.array([complex_mp(str(c[0]), str(c[1])) for c in endpoint],
                           dtype=_np.dtype(complex_mp))
        point = Solution(coords, provenance={'run': str(run), 'index': index})
        point._recorded_key = keys[index] if keys is not None else index
        if values_of_each_path is not None:
            point._recorded_parameters = values_of_each_path[index]
            point._recorded_target = (str(run), places_of_each_target[index])
        points.append(point)
    return points


def provenance(point, directory=None):
    """Walk a point's provenance back to the beginning: the chain of ``{'run','index'}``
    hops, ending at a canonical start label or a given (user-supplied data).

    ``point`` is a :class:`Solution` (or anything with ``.provenance``), or an explicit
    ``{'run': ..., 'index': ...}`` dict.  Reads the plain records -- runs written by
    the CLI and by Python walk the same.
    """
    ref = getattr(point, 'provenance', None) or point
    if not isinstance(ref, dict) or 'run' not in ref or 'index' not in ref:
        raise ValueError("provenance needs a point with {'run', 'index'}")
    tracks = {}
    for rec in _scan_results(directory):
        if rec.get('kind') in _POINT_KINDS:
            tracks[(str(rec['run']), int(rec['path_index']))] = rec
    hops = []
    current = {'run': str(ref['run']), 'index': int(ref['index'])}
    while True:
        hops.append(current)
        rec = tracks.get((current['run'], current['index']))
        if rec is None:
            hops.append({'kind': 'unrecorded'})
            return hops
        start = rec.get('start', {})
        if start.get('kind') == 'point_ref' and 'index' in start:
            current = {'run': str(start['run']), 'index': int(start['index'])}
            continue
        hops.append(start)          # start_label or given_ref: the beginning; or a run no longer here
        return hops


# --- navigating the records: tables and the provenance graph ---------------------------
#
# Scale is a design constraint here: a directory may hold MILLIONS of tracked paths.
# The tables stream plain records into pandas (fine at that scale); coordinates stay
# OUT of the tables unless asked (they are the bulk of the bytes); and the chain plot
# aggregates to run level rather than drawing a node per path once a run is large.

def _is_complete(root, run):
    """What the answers of a run say of whether it is complete; False for a run with no answers.

    Reads the run's file without parsing its other lines: only the ``answers`` lines, and a count of
    the target lines after the last of them, so that answers a kill left unfinished count as none."""
    path = _run_file(root, str(run))
    if not path.exists():
        return False
    header, num_targets = None, 0
    with open(path) as lines:
        for line in lines:
            if line.startswith('{"kind":"answers"'):
                try:
                    header, num_targets = _json.loads(line), 0
                except ValueError:
                    header = None              # a torn final line
            elif line.startswith('{"kind":"target"') and line.endswith('\n'):
                num_targets += 1
    return bool(header is not None and num_targets >= int(header.get('num_targets', -1)) and header.get('is_complete'))


def recorded_solves(directory=None, family=None):
    """One row for each recorded solve, as a :class:`pandas.DataFrame`.

    A run is the computation of one ask, and a solve is a run whose operation is a
    zero-dimensional solve.  Each recorded solve is one row, however many sessions recalled it.

    Columns: ``run``, ``when``, ``num_paths``, ``seed``, ``tracker``, ``endgame``,
    ``target_digest`` (the system asked about; ``None`` for a solve of a family's parameter
    homotopy), ``family_digest`` (for a solve of a family's parameter homotopy, the family's digest
    with no values; ``None`` otherwise), ``is_complete`` (what the run's answers say: no path failed
    and no crossing was left unresolved; false for a run with no answers, which did not finish),
    ``recalls`` (how many later sessions answered this ask from the store -- 0 means computed once,
    never asked again), ``producer_version``, ``producer_commit``.
    Reads the plain records -- any directory, any producer (CLI or Python).

    Parameters
    ----------
    directory : path-like, optional
        The records directory; defaults to the ambient one (:func:`records_dir`).
    family : System, optional
        Only the solves of this family's parameter homotopy: those whose ``family_digest`` is the
        family's digest with no values (``family.parameterized_system_digest()``), whichever
        members they went to.

    Returns
    -------
    pandas.DataFrame
        One row for each recorded solve, in the order they were first asked.
    """
    import pandas as pd
    root = _Path(directory if directory is not None else records_dir())
    history = _scan_history(directory)
    wanted_family = family.parameterized_system_digest() if family is not None else None
    recall_counts = {}
    for rec in history:
        if rec.get('kind') == 'recall':
            run_id = rec.get('run')
            recall_counts[run_id] = recall_counts.get(run_id, 0) + 1
    rows = []
    for rec in history:
        if rec.get('kind') != 'run' or rec.get('op') != 'zerodim':
            continue
        if wanted_family is not None and rec.get('family_digest') != wanted_family:
            continue
        ask = rec.get('ask', {})
        producer = rec.get('producer', {})
        rows.append({
            'run': rec.get('run'),
            'when': rec.get('when'),
            'num_paths': rec.get('num_paths'),
            'seed': ask.get('seed'),
            'tracker': ask.get('tracker'),
            'endgame': ask.get('endgame'),
            'target_digest': rec.get('target_digest'),
            'family_digest': rec.get('family_digest'),
            'is_complete': _is_complete(root, rec.get('run')),
            'recalls': recall_counts.get(rec.get('run'), 0),
            'producer_version': producer.get('version'),
            'producer_commit': producer.get('commit'),
        })
    return pd.DataFrame(rows, columns=['run', 'when', 'num_paths', 'seed', 'tracker', 'endgame', 'target_digest',
                                       'family_digest', 'is_complete', 'recalls', 'producer_version', 'producer_commit'])


def tracks(run=None, directory=None, coordinates=False):
    """One row per tracked path (the last row of each (run, index)), as a DataFrame.

    Columns: ``run``, ``index``, ``status``, ``outcome`` (the endgame verdict's name),
    ``crossing_unresolved``, ``start_kind``, ``start_run``, ``start_index``,
    ``cycle_number``, ``path_time_seconds``.  Pass ``run=`` to restrict to one run.

    ``cycle_number`` is None for a path whose endgame estimated none: one that did not succeed.

    ``crossing_unresolved`` is True for a path whose crossing at the endgame boundary the
    solver detected and could not resolve, as the run's last midpath line says; its ``status``
    and ``outcome`` still read as success, because the path tracked fine -- what the solver
    cannot vouch for is that it ended where it started out heading.  Those are the rows to
    distrust.

    ``coordinates=False`` (the default) keeps endpoints OUT of the table -- they are
    most of the bytes, and a million-path audit usually wants the statuses, not the
    numbers.  ``coordinates=True`` adds an ``endpoint_user`` column of complex tuples: each
    recorded endpoint taken to the user's coordinates with the run's system, as a solve takes it.
    """
    import pandas as pd
    records = _scan_results(directory, run=run)
    newest = {}
    unresolved = {}
    for rec in records:
        if rec.get('kind') == 'midpath':
            unresolved[str(rec['run'])] = set(int(i) for i in rec.get('crossing_unresolved', ()))
        if rec.get('kind') != 'path':
            continue
        newest[(rec['run'], int(rec['path_index']))] = rec
    in_user_coordinates = _UserCoordinates(directory, _run_headers(records)) if coordinates else None
    rows = []
    for (run_id, index), rec in sorted(newest.items()):
        start = rec.get('start', {})
        row = {
            'run': run_id,
            'index': index,
            'status': rec.get('status'),
            'outcome': rec.get('endgame.success_code'),
            # a run cut short before its check has no midpath line, and nothing against any path
            'crossing_unresolved': index in unresolved.get(str(run_id), ()),
            'start_kind': start.get('kind'),
            'start_run': start.get('run'),
            'start_index': start.get('index'),
            'cycle_number': rec.get('endgame.cycle_number'),
            'path_time_seconds': float(rec['time_seconds']),
        }
        if coordinates:
            row['endpoint_user'] = tuple(complex(float(c[0]), float(c[1]))
                                         for c in in_user_coordinates(rec))
        rows.append(row)
    frame = pd.DataFrame(rows)
    if 'cycle_number' in frame.columns:
        frame['cycle_number'] = frame['cycle_number'].astype('Int64')   # whole numbers, none as <NA>
    return frame


def crossing_checks(run=None, directory=None):
    """One row per run's endgame-boundary crossing check (newest per run), as a DataFrame.

    Columns: ``run``, ``passed``, ``num_crossings_detected``, ``num_resolve_attempts``,
    ``crossed_path_indices``.  Pass ``run=`` to restrict to one run.

    The check compares every path against every other at the endgame boundary and
    re-tracks the ones that appear to have jumped onto a neighbour.  A run with no row
    here never got as far as checking -- a solve cut short skips it -- which is not the
    same as a run that checked and found nothing.  Asking the same question again runs
    the check again and appends its verdict, so, as with :func:`tracks`, the newest
    record for a run is the one reported.

    ``crossed_path_indices`` is what the *first* check flagged, before any re-tracking;
    which paths it finally gave up on is the ``crossing_unresolved`` column of
    :func:`tracks`.
    """
    import pandas as pd
    newest = {}
    for rec in _scan_results(directory, run=run):
        if rec.get('kind') != 'midpath':
            continue
        newest[rec.get('run')] = rec
    rows = []
    for run_id, rec in sorted(newest.items(), key=lambda kv: str(kv[0])):
        rows.append({
            'run': run_id,
            'passed': bool(rec.get('passed', True)),
            'num_crossings_detected': int(rec.get('num_crossings_detected', 0)),
            'num_resolve_attempts': int(rec.get('num_resolve_attempts', 0)),
            'crossed_path_indices': tuple(int(i) for i in rec.get('crossed_path_indices', ())),
        })
    return pd.DataFrame(rows)


def provenance_graph(directory=None, runs=None):
    """The provenance of every recorded point, as a :class:`networkx.DiGraph`.

    Nodes are points ``('run_id', index)`` plus origins ``('start_label', i)`` /
    ``('given', definition_id, i)``; each edge points FROM where a path started TO its
    endpoint (time flows along edges).  Node attributes: ``run``, ``index``,
    ``status``; edge attribute ``run`` (the run that tracked it).

    Pass ``runs=`` (an iterable of run ids) to restrict a large directory to the
    chains you care about -- a million-path directory makes a million-node graph,
    which networkx holds but no drawing survives (see :func:`plot_chain`, which
    aggregates instead).
    """
    import networkx as nx
    wanted = set(runs) if runs is not None else None
    graph = nx.DiGraph()
    for rec in _scan_results(directory):
        if rec.get('kind') not in _POINT_KINDS:
            continue
        run_id = str(rec['run'])
        if wanted is not None and run_id not in wanted:
            continue
        index = int(rec['path_index'])
        endpoint = (run_id, index)
        graph.add_node(endpoint, run=run_id, index=index, status=rec.get('status'))
        start = rec.get('start', {})
        kind = start.get('kind')
        if kind == 'point_ref' and 'index' in start:
            origin = (str(start['run']), int(start['index']))
        elif kind == 'point_ref':
            origin = (str(start['run']), 'solution', int(start.get('solution', -1)))
        elif kind == 'given_ref':
            origin = ('given', str(start.get('given', '')), int(start.get('index', -1)))
        else:
            origin = ('start_label', run_id, int(start.get('index', index)))
        graph.add_edge(origin, endpoint, run=run_id)
    return graph


def plot_chain(directory=None, runs=None, ax=None, max_paths_drawn=200):
    """Draw the chain left to right: each run is a column, paths flow rightward from
    their starts to their endpoints.

    Small chains draw every path (green = success, orange = diverged, red = failed;
    origins are squares).  A run with more than ``max_paths_drawn`` paths is NOT drawn
    path-by-path -- the whole figure falls back to one node per run with edge widths
    showing how many paths flow between runs, so a million-path chain renders in
    milliseconds instead of crashing your session.

    Returns the matplotlib Axes.
    """
    import networkx as nx
    import matplotlib.pyplot as plt

    graph = provenance_graph(directory, runs=runs)
    if ax is None:
        _, ax = plt.subplots(figsize=(9, 5))

    # column per run, ordered by chain depth: origins at 0, then each run one right of
    # the deepest run it draws starts from
    run_edges = {}
    run_sizes = {}
    for origin, endpoint, data in graph.edges(data=True):
        run_id = data['run']
        run_sizes[run_id] = run_sizes.get(run_id, 0) + 1
        if origin in graph.nodes and len(origin) == 2:
            source = graph.nodes[origin].get('run')
            if source is not None and source != run_id:
                run_edges.setdefault(run_id, set()).add(source)
    depth = {}
    def run_depth(run_id, _seen=()):
        if run_id in depth:
            return depth[run_id]
        parents = run_edges.get(run_id, ())
        d = 1 + max((run_depth(p) for p in parents if p not in _seen), default=0)
        depth[run_id] = d
        return d
    for run_id in run_sizes:
        run_depth(run_id)

    if run_sizes and max(run_sizes.values()) > max_paths_drawn:
        # AGGREGATE: one node per run; edges weighted by path counts between runs
        agg = nx.DiGraph()
        for run_id, size in run_sizes.items():
            agg.add_node(run_id, subset=depth[run_id], size=size)
        counts = {}
        for origin, endpoint, data in graph.edges(data=True):
            source = graph.nodes.get(origin, {}).get('run')
            if source is not None and source != data['run']:
                counts[(source, data['run'])] = counts.get((source, data['run']), 0) + 1
        for (a, b), n in counts.items():
            agg.add_edge(a, b, weight=n)
        pos = nx.multipartite_layout(agg, subset_key='subset')
        widths = [1 + 4 * agg[a][b]['weight'] / max(counts.values()) for a, b in agg.edges]
        nx.draw_networkx(agg, pos, ax=ax, node_color='#88aadd', node_size=900,
                         width=widths, font_size=7,
                         labels={r: '%s\n(%d paths)' % (r[:8], run_sizes[r]) for r in agg})
        ax.set_title('chain of runs (aggregated: runs exceed max_paths_drawn)')
        import matplotlib.lines as mlines
        ax.legend(handles=[mlines.Line2D([], [], color='#777777', linewidth=3,
                                         label='paths flowing between runs (width = count)')],
                  loc='upper left', bbox_to_anchor=(1.01, 1.0), fontsize=8, frameon=False)
    else:
        for node in graph.nodes:
            data = graph.nodes[node]
            graph.nodes[node]['subset'] = (depth[data['run']] if data.get('run') in depth
                                           else 0)
        pos = nx.multipartite_layout(graph, subset_key='subset')
        status_color = {'success': '#2a9d3a', 'diverged': '#e8930c', 'failed': '#d43a2f'}
        colors = [status_color.get(graph.nodes[n].get('status'), '#888888')
                  for n in graph.nodes]
        shapes = ['s' if graph.nodes[n].get('run') not in depth else 'o'
                  for n in graph.nodes]
        nx.draw_networkx_edges(graph, pos, ax=ax, arrows=True, edge_color='#777777')
        for shape in set(shapes):
            nodes = [n for n, sh in zip(graph.nodes, shapes) if sh == shape]
            nx.draw_networkx_nodes(graph, pos, nodelist=nodes, ax=ax, node_shape=shape,
                                   node_color=[colors[i] for i, n in enumerate(graph.nodes)
                                               if shapes[i] == shape], node_size=160)
        ax.set_title('paths through the chain')
        import matplotlib.lines as mlines
        legend_entries = [
            mlines.Line2D([], [], color='#aaaaaa', marker='s', linestyle='none',
                          markersize=8, label='start point (the beginning)'),
            mlines.Line2D([], [], color='#2a9d3a', marker='o', linestyle='none',
                          markersize=8, label='endpoint: success'),
            mlines.Line2D([], [], color='#e8930c', marker='o', linestyle='none',
                          markersize=8, label='endpoint: diverged (truncated)'),
            mlines.Line2D([], [], color='#d43a2f', marker='o', linestyle='none',
                          markersize=8, label='endpoint: failed'),
        ]
        ax.legend(handles=legend_entries, loc='upper left', bbox_to_anchor=(1.01, 1.0),
                  fontsize=8, frameon=False)
    # the horizontal axis is the chain itself: solves left to right
    ax.set_axis_off()
    ax.annotate('chain depth: each column is one run, tracked left to right \u2192',
                xy=(0.5, 0.02), xycoords='axes fraction', ha='center', fontsize=9,
                color='#444444')
    return ax


def annotate(point, key, value, directory=None):
    """Attach metadata to a solution: ``annotate(sol, 'projection', 1.5)``.

    ``point`` is a :class:`Solution` (or anything with ``.provenance`` holding
    ``{'run', 'index'}``), or an explicit ``{'run': ..., 'index': ...}`` dict.  The
    annotation lands in the records beside the point it describes (readers such as
    :func:`load` merge it in); re-annotating the same key replaces it (newest wins).
    ``value`` is any JSON-able thing.
    """
    provenance = getattr(point, 'provenance', None) or point
    if not isinstance(provenance, dict) or 'run' not in provenance or 'index' not in provenance:
        raise ValueError("annotate needs a point with provenance {'run', 'index'} "
                         "(a Solution from solve(), or an explicit dict)")
    out = _directory(directory)
    out.annotate(str(provenance['run']), int(provenance['index']), str(key),
                 _json.dumps(value))
    if hasattr(point, 'annotations'):
        point.annotations[str(key)] = value


def load_system(digest, directory=None):
    """Load a system or homotopy the archive stored, by its content digest.

    A recording zero-dimensional solve of a system files the system it was asked about under
    ``definitions/systems/``, once however often it is solved, as its exact canonical encoding,
    and nothing it builds from it and the seed; a solve of a homotopy given as a system files the
    homotopy and the target it tracked there too; a solve of a parameter homotopy files the
    homotopy once, with no values, under ``definitions/parameter_homotopies/``, and its values in
    the run's file.  This rebuilds one of them: ``load_system(result.target_digest)`` or, for any :class:`~bertini.System`,
    ``load_system(sys.content_digest())``.  The rebuilt system's ``content_digest()`` equals
    the digest asked for -- that equality is checked, and is the proof it is the archived
    object.

    Parameters
    ----------
    digest : str
        The content digest (64 hex characters), as ``System.content_digest()`` gives it and
        the run records carry it.
    directory : path-like, optional
        The records directory; defaults to the ambient one (:func:`records_dir`).

    Returns
    -------
    bertini.System
        The archived system, interned: an equal system already alive in this process is what
        comes back (the underlying object is shared, though the Python handle may be a new
        one).  Sealed, like any interned system; ``clone()`` for a mutable copy.

    Raises
    ------
    RuntimeError
        When no definition has that digest, when the encoding is of a version this build
        does not read or was written under other canonicalization settings, or when the
        rebuilt digest differs from the one asked for.
    """
    from bertini._pybertini.records import load_system as _load_system
    return _load_system(_directory(directory), str(digest))


# config names in the records -> config class names here, where adding "Config" is not enough
_CONFIG_CLASSES = {'AdaptiveMultiplePrecision': 'AMPConfig',
                   'MidPath': 'MidpathConfig'}

# fields the records keep under an older spelling, because the spelling is part of a digest
_CONFIG_FIELDS = {'epsilon': 'linear_solve_error_bound',
                  'Phi': 'jacobian_eval_error_bound',
                  'Psi': 'function_eval_error_bound'}


# the lines of a settings text that together say what replaces the tracker's settings at the
# endgame boundary: the first says which members are given, and a given config follows under its name
_DURING_ENDGAME_NAMES = ('SettingsDuringEndgame', 'SteppingDuringEndgame', 'NewtonDuringEndgame')


def _with_recorded_fields(config, fields):
    """``config`` with the fields of one recorded config: every field it has, so none of the
    config's own values is left."""
    values = {_CONFIG_FIELDS.get(field, field): value for field, value in fields.items()}
    for field, value in values.items():
        if isinstance(getattr(config, field), bool):
            values[field] = bool(value)          # recorded as 0 or 1
    return config.update(**values)               # exact values are strings, and stay exact


def _recorded_during_endgame(solver, configs):
    """The SettingsDuringEndgame a set of recorded configs says."""
    from bertini.tracking import Predictor

    said = configs['SettingsDuringEndgame']
    during_endgame = type(solver.get_config('during_endgame'))()
    if said['stepping'] == 'given':
        during_endgame.stepping = _with_recorded_fields(solver.get_config('stepping'), configs['SteppingDuringEndgame'])
    if said['newton'] == 'given':
        during_endgame.newton = _with_recorded_fields(solver.get_config('newton'), configs['NewtonDuringEndgame'])
    if said['predictor'] != 'as_before':
        during_endgame.predictor = getattr(Predictor, said['predictor'])
    return during_endgame


def _apply_recorded_settings(solver, configs):
    """Give ``solver`` the settings of a ``configs/`` definition (its ``configs`` object)."""
    from bertini.tracking import Predictor

    # the solver holds every setting, its tracker's and its endgames' included
    classes = {cls.__name__: cls for cls in solver.config_types() if cls is not None}
    for name, fields in configs.items():
        if name == 'Predictor':
            solver.set_config(solver.get_config('tracker').update(predictor=getattr(Predictor, fields['choice'])))
            continue
        if name == 'PathTruncation':
            solver.set_config(solver.get_config('tracker').update(**fields))
            continue
        if name in _DURING_ENDGAME_NAMES:
            continue                                 # read together, below
        cls = classes[_CONFIG_CLASSES.get(name, name + 'Config')]
        solver.set_config(_with_recorded_fields(solver.get_config(cls), fields))
    if 'SettingsDuringEndgame' in configs:
        solver.set_config(_recorded_during_endgame(solver, configs))


def _recorded_settings_for_some_paths(solver, entries):
    """The entries a solve takes for the settings some of its paths were recorded with: the
    ``settings_per_path`` list of that definition.  Read after the solver has its recorded settings,
    since a tracker config is recorded without its wall-clock budget, which is then the solver's."""
    from bertini._pybertini import nag_algorithms as _native
    from bertini.tracking import Predictor

    classes = {cls.__name__: cls for cls in solver.config_types() if cls is not None}
    attribute = {'Stepping': 'stepping', 'Newton': 'newton', 'Tolerances': 'tolerances',
                 'Endgame': 'endgame_config', 'Security': 'security', 'PowerSeries': 'power_series',
                 'Cauchy': 'cauchy'}
    made = []
    for recorded in entries:
        configs = recorded['configs']
        entry = _native._SettingsForSomePaths()
        entry.paths = [int(index) for index in recorded['paths']]
        for name, fields in configs.items():
            if name in attribute:
                cls = classes[_CONFIG_CLASSES.get(name, name + 'Config')]
                setattr(entry, attribute[name], _with_recorded_fields(solver.get_config(cls), fields))
            elif name == 'EndgameChoice':
                entry.endgame = fields['choice']
        if 'Predictor' in configs:                   # with PathTruncation, a tracker config
            entry.tracker = solver.get_config('tracker').update(
                predictor=getattr(Predictor, configs['Predictor']['choice']), **configs['PathTruncation'])
        if 'SettingsDuringEndgame' in configs:
            entry.during_endgame = _recorded_during_endgame(solver, configs)
        made.append(entry)
    return made


def _solver_for_run(run, directory):
    """The solver that tracks a recorded run again, the records directory, the run's ask, and the
    settings some of its paths ran with, as the entries a solve takes.  For a zero-dimensional solve
    of a system the solver is a ZeroDimSolver made again from the target the run filed and the kind
    of start system and settings its ask says; for a solve of a family's parameter homotopy, one of
    that homotopy, made again from its definition; for any other, one of the homotopy and the target
    the run filed."""
    from bertini._pybertini import nag_algorithms as _native
    from bertini._pybertini.records import load_system as _load_system, _recorded_parameter_homotopy_run
    from bertini import nag_algorithm as _nag

    root = _Path(directory if directory is not None else records_dir())
    if not root.is_dir():
        raise FileNotFoundError('there is no records directory at %s' % root)
    header = next((rec for rec in _scan_history(root)
                   if rec.get('kind') == 'run' and rec.get('run') == run), None)
    if header is None:
        raise KeyError('no run %r is recorded in %s' % (run, root))
    if header.get('op') == 'refine':
        raise ValueError('run %s is a refinement, not a solve: load_system(ask["system"]) and '
                         'newton_refine repeat it' % run)
    if not (header.get('start_system') or header.get('start_points') or header.get('start_points_are_solutions_of')):
        raise ValueError('run %s was recorded before start points were kept, so it cannot be '
                         'tracked again from its records' % run)

    ask, writer = header['ask'], _directory(root)
    # the endgame is a setting, which the recorded settings below give the solver
    solver_class = getattr(_native, _nag._HOMOTOPY_SOLVER_CLASSES[ask['tracker']])
    if 'start_system' in ask:
        target = _load_system(writer, ask['target'])
        precision = {'double': 'DoublePrecision', 'multiple': 'FixedMultiplePrecision',
                     'adaptive': 'AdaptivePrecision'}[ask['tracker']]
        factory = _native.start_system_factory(getattr(_native.StartSystemType, ask['start_system']))
        solver = getattr(_native, 'ZeroDimSolver' + precision)(target, factory)
    elif 'parameter_homotopy' in ask:
        homotopy = _recorded_parameter_homotopy_run(writer, run)[0]
        solver = _nag._HomotopySolverHolder(solver_class(homotopy), homotopy)
    else:
        homotopy = _load_system(writer, ask['homotopy'])
        target = _load_system(writer, header['tracked_target'])
        solver = _nag._HomotopySolverHolder(solver_class(homotopy, target), homotopy, target)

    _apply_recorded_settings(solver, _json.loads(writer.get_definition(ask['config']))['configs'])
    if solver.settings_digest() != ask['config']:
        raise RuntimeError("run %s cannot be tracked again by this version of bertini: its recorded "
                           "settings do not mean here what they meant when it was recorded" % run)
    for_some_paths = []
    if 'settings_per_path' in ask:
        for_some_paths = _recorded_settings_for_some_paths(
            solver, _json.loads(writer.get_definition(ask['settings_per_path']))['settings_per_path'])
    return solver, writer, ask, for_some_paths


def retrack(run, paths=None, directory=None, observers=(), observe_paths=None, show_progress=False):
    """Track a recorded run again, from its records alone.

    The settings and the seed come from the directory, and so do the systems: for a
    zero-dimensional solve of a system, the target, from which the solve builds its start system,
    gamma and patch again under the recorded seed, and the start points are that start system's;
    for a solve of a homotopy, the homotopy, with the start points the run filed or names.  So this
    works in another session or on another machine, without the script that made the run.  Every
    path is really tracked, never recalled, which makes this the way to watch one with an observer,
    or to check an old answer.  Nothing is recorded.

    A path does not depend on the others, so the version of bertini that recorded a run gets the
    same numbers again, on the same kind of machine.  What a path's observers hear is what they
    would have heard in the recorded solve: the samples of its endgame, for instance, given a
    ``SampleSequenceCollector``::

        again = bertini.records.retrack(run, paths=[3, 7], observe_paths={'samples': 'SampleSequenceCollector'})
        again.paths[3].observers.samples

    Parameters
    ----------
    run : str or ZeroDimResult
        The run id, or the result of the recorded solve.
    paths : iterable of int, optional
        Track only these path indices; the others read ``NotSelected``.  Default: all of them.
        With only some of the paths there is no crossing check, so a path the original solve
        tracked a second time, because it had crossed another, is tracked here as it was the first.
    directory : path-like, optional
        The records directory; defaults to the ambient one (:func:`records_dir`).
    observers : iterable, optional
        Observers to attach to the solver before it runs: observers of the solve, such as a
        progress watcher.
    observe_paths : dict, optional
        An observer on each path tracked, as the solver's ``observe_paths`` asks for one: each
        entry is ``name: what``, the ``name`` the observer appears under in
        ``result.paths[i].observers`` and ``what`` the class or the function of no arguments that
        makes it.  Since the solver is made here, ``what`` may also be the name of one of its
        ``observer_types``, such as ``'SampleSequenceCollector'``.
    show_progress : bool
        Report how far the solve has got.

    Returns
    -------
    ZeroDimResult
        What the solve found.  ``result.paths[i]`` is each path, and ``result.paths.metadata`` the
        metadata of every one.

    Raises
    ------
    KeyError
        When the directory holds no such run.
    ValueError
        When the run was recorded before start points were kept.
    InvalidArgument
        When the run's paths start at the solutions of an earlier run, whose file, with its
        answers, is not in the directory: the message names that run.
    RuntimeError
        When this version of bertini cannot reproduce the run's settings or systems: among them,
        when the homotopy a zero-dimensional solve builds again is not the one its ask names.
    """
    from bertini import random as _random

    if directory is None:
        directory = getattr(run, 'directory', None) or records_dir()
    if paths is not None:
        paths = [int(i) for i in paths]
        if not paths:
            raise ValueError('retrack: paths= names no path')

    state = _random.get_state()               # setting a solver up draws, too
    ambient = _os.environ.get('BERTINI_RECORDS_DIR')
    _os.environ['BERTINI_RECORDS_DIR'] = 'none'      # the solver would attach the ambient directory
    try:
        run_id = str(getattr(run, 'run_id', run))
        solver, writer, ask, for_some_paths = _solver_for_run(run_id, directory)
        # under exactly the recorded seed, which the solve does not derive again, so what comes from
        # the seed is drawn again as it was; each path with its start point, values and key from the
        # run's file, and with the settings some of its paths ran with
        with _random._ScopedSolveSeed(int(ask['seed'])):
            if paths is not None:
                solver.set_paths_to_track(paths)
            for observer in observers:
                solver.add_observer(observer)
            for name, what in (observe_paths or {}).items():
                if isinstance(what, str):
                    what = getattr(solver.observer_types, what)
                solver.observe_paths(what, name=name, paths=paths)
            if 'start_system' not in ask:
                return solver._solve_as_recorded(writer, run_id, show_progress=show_progress,
                                                 for_some_paths=for_some_paths)
            built = solver._digest_of_the_homotopy()
            if built != ask['homotopy']:
                raise RuntimeError("run %s cannot be tracked again by this version of bertini: the homotopy it "
                                   "builds again from the run's target, start system and seed has the digest %s, "
                                   "and the run's ask names %s" % (run_id, built, ask['homotopy']))
            return solver.solve(settings_per_path=for_some_paths or None, show_progress=show_progress)
    finally:
        _random.set_state(state)
        if ambient is None:
            del _os.environ['BERTINI_RECORDS_DIR']
        else:
            _os.environ['BERTINI_RECORDS_DIR'] = ambient


def load(name=None, directory=None):
    """Load saved results by name -- the other half of :func:`save`.

    ``load("my favorites")`` returns that result (its points, annotations, provenance,
    or its inline value); ``load()`` returns the whole dict of everything saved, by
    name.  Reads the plain records -- declarations and annotations from ``history/``,
    the referenced points from ``runs/`` -- so this works in any later session, on
    any producer's directory, and the same files are readable without bertini at all.

    A declaration that names a run's solutions (a saved result, or some of its solutions by
    index) gives each solution as the run's answers say it: its point in the user's variables, its
    ``solution`` index, and ``provenance`` naming its representative path.  A declaration that names
    a path, ``{"run", "index"}``, gives that path's endpoint, taken to the user's variables from the
    recorded endpoint with the run's system as a solve takes it.
    """
    runs_by_id = {}
    declared = {}
    annotations = {}
    for rec in _scan_history(directory):
        kind = rec.get('kind')
        if kind == 'run':
            runs_by_id[str(rec.get('run'))] = rec
        elif kind == 'result':
            declared[rec.get('name')] = rec          # newest declaration wins
        elif kind == 'annotation':
            pt = rec.get('point', {})
            where = (str(pt.get('run')), int(pt.get('index', -1)))
            annotations.setdefault(where, {})[rec.get('key')] = rec.get('value')

    paths = {}          # (run, index) -> the last row, loaded per run on demand
    loaded_runs = set()
    headers = {}
    in_user_coordinates = _UserCoordinates(directory, headers)

    def _payload(run_id, index):
        if run_id not in loaded_runs:
            loaded_runs.add(run_id)
            records = _scan_results(directory, run=run_id)
            headers.update(_run_headers(records))
            for rec in records:
                if rec.get('kind') in _POINT_KINDS:
                    paths[(run_id, int(rec['path_index']))] = rec
        return paths.get((run_id, index))

    root = _Path(directory if directory is not None else records_dir())
    solutions_of = {}   # run -> {index: solution as its answers say it}, read per run on demand

    def _solutions(run_id):
        if run_id not in solutions_of:
            answers = _answers(root, run_id)
            solutions_of[run_id] = ({int(s['index']): s for s in _solutions_in(answers)}
                                    if answers is not None else None)
        return solutions_of[run_id]

    def _solution(run_id, index):
        """One solution of a run, as a loaded point."""
        said = (_solutions(run_id) or {}).get(index)
        point = {'provenance': None if said is None else {'run': run_id, 'index': int(said['representative'])},
                 'solution': index}
        if said is None:
            point['status'] = 'missing'
            return point
        point['status'] = 'success'
        var_names = (runs_by_id.get(run_id) or {}).get('variables_user', [])
        if len(var_names) != len(said['point']):
            var_names = []
        point['coordinates'] = {(var_names[k] if k < len(var_names) else 'coordinate_%d' % k): c
                                for k, c in enumerate(said['point'])}
        point['annotations'] = annotations.get((run_id, int(said['representative'])), {})
        return point

    def _entry(rec):
        entry = {'declared': rec.get('when'), 'description': rec.get('description', '')}
        if 'value' in rec:
            entry['value'] = rec['value']
        points = []
        if 'solutions_of_run' in rec:
            run_id = str(rec['solutions_of_run'])
            points.extend(_solution(run_id, index) for index in sorted(_solutions(run_id) or {}))
        for ref in rec.get('points', []):
            if 'solution' in ref:
                points.append(_solution(str(ref.get('run')), int(ref['solution'])))
                continue
            run_id, index = str(ref.get('run')), int(ref.get('index', -1))
            # a point saved from an unrecorded solve carries its own coordinates
            own = 'endpoint_user' in ref
            point = {'provenance': None if own else ref}
            payload = ref if own else _payload(run_id, index)
            if payload is None:
                point['status'] = 'missing'
                points.append(point)
                continue
            # the recorded verdict, verbatim: success / diverged / failed -- a
            # diverged (truncated-near-infinity) path is an answer, not a failure
            point['status'] = payload.get('status', 'success')
            outcome = payload.get('endgame.success_code') or payload.get('success_code')
            if outcome:
                point['outcome'] = outcome
            # the endpoint in USER coordinates, with the user's variable names from the run
            # header; a path with no endpoint has no coordinates
            endpoint = payload['endpoint_user'] if own else in_user_coordinates(payload)
            names_key = 'variables_user'
            var_names = (runs_by_id.get(run_id) or {}).get(names_key, [])
            if len(var_names) != len(endpoint):
                var_names = []
            point['coordinates'] = {
                (var_names[k] if k < len(var_names) else 'coordinate_%d' % k): c
                for k, c in enumerate(endpoint)}
            point['annotations'] = annotations.get((run_id, index), {})
            points.append(point)
        if points:
            entry['points'] = points
        return entry

    if name is not None:
        rec = declared.get(name)
        return None if rec is None else _entry(rec)
    return {n: _entry(r) for n, r in declared.items()}
