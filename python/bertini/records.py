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

"""The casual face of the structured output directory: ``solve``, ``save``, ``load``.

Recording is opt-in.  Once it is on, every solve writes durable, plain-text records of what
was computed (the directory explains itself: see its README.txt), and consults them before
computing -- so rerunning a script is instant if done, resuming if crashed, fresh if new.
``recording(True)`` turns it on, into ``./bertini_output``; ``records_dir(path)`` and the
``BERTINI_RECORDS_DIR`` environment variable turn it on and name the directory.

    import bertini as pb
    pb.recording(True)                    # from here on, solves record and resume
    sols = pb.solve(my_system, seed=42)
    pb.save(sols)                         # or pb.save("my favorites", sols)
    pb.load("my favorites")               # back, in any later session

Reading the records never requires bertini: JSON lines throughout -- ``history/``
(what was asked, when), ``results/`` (one file per run: the computed paths and their
metadata), ``definitions/`` (the exact inputs, content-addressed).  Power users keep
the full solver-object API; these three verbs are sugar over it.
"""

import json as _json
import os as _os
import time as _time
from pathlib import Path as _Path

import numpy as _np

from ._pybertini import NotSupported as _NotSupported, UnsuitableSystem as _UnsuitableSystem

__all__ = ['solve', 'save', 'load', 'recording', 'records_dir', 'refresh_index', 'retrack',
           'Solution', 'SolveResult']


# --- the ambient directory -----------------------------------------------------------

_DEFAULT_DIRECTORY = 'bertini_output'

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
    ``BERTINI_RECORDS_DIR=bertini_output bertini2 input`` records.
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
    path set earlier, else ``BERTINI_RECORDS_DIR``, else ``bertini_output``.  Asking turns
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
    solve must not do, or each solve is slower than the one before.  :func:`runs` gives the
    same information as a table.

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
    """The bound OutputDirectory writer (the single C++ implementation) at `path`."""
    from bertini._pybertini.records import OutputDirectory
    return OutputDirectory(str(path if path is not None else records_dir()))


# --- solutions are points that remember ----------------------------------------------

class Solution(_np.ndarray):
    """A solution point: coordinates that remember where they came from.

    Behaves exactly like the numpy array you expect (index it, print it, feed it to a
    solver), while carrying ``.provenance`` (``{'run': ..., 'index': ...}`` -- the
    recorded path that produced it) and ``.annotations`` invisibly.  Arithmetic
    produces plain derived points: a computed combination is a new thing, and its
    provenance is honestly absent.
    """

    def __new__(cls, coordinates, provenance=None, annotations=None):
        obj = _np.asarray(coordinates).view(cls)
        obj.provenance = provenance
        obj.annotations = dict(annotations or {})
        return obj

    def __array_finalize__(self, obj):
        if obj is None:
            return
        # views keep memory; arithmetic results get fresh (empty) provenance
        self.provenance = getattr(obj, 'provenance', None)
        self.annotations = dict(getattr(obj, 'annotations', {}) or {})

    def __array_wrap__(self, out_arr, context=None, return_scalar=False):
        # a derived point is a NEW point: provenance does not survive arithmetic
        result = super().__array_wrap__(out_arr, context, return_scalar)
        if isinstance(result, Solution) and context is not None:
            result.provenance = None
            result.annotations = {}
        return result

    # numpy's ndarray .real/.imag are hardwired to its built-in complex types: on a
    # multiprecision-complex array the base attributes return silently WRONG values
    # (.real gives the complex values, .imag gives zeros), with no hook for user
    # dtypes.  A python subclass property CAN shadow the C-level attribute, so
    # solution points -- the mp-complex arrays users actually hold -- are correct.
    # Plain ndarrays are covered by the guarded np.real/np.imag/np.angle (see
    # bertini._numpy_guard) and by bertini.real/imag.

    @property
    def real(self):
        """The real parts -- correct also for the multiprecision complex dtype."""
        from bertini.multiprec import complex_mp
        if self.dtype == _np.dtype(complex_mp):
            from bertini import _numpy_helpers as _nh
            return _nh.real(_np.asarray(self))
        return _np.ndarray.real.__get__(self)

    @property
    def imag(self):
        """The imaginary parts -- correct also for the multiprecision complex dtype."""
        from bertini.multiprec import complex_mp
        if self.dtype == _np.dtype(complex_mp):
            from bertini import _numpy_helpers as _nh
            return _nh.imag(_np.asarray(self))
        return _np.ndarray.imag.__get__(self)


class ZeroDimResult:
    """The *answer* of a zero-dimensional solve: the finite solutions and their category views.

    A portable snapshot, independent of the solver.  Iterate it (or index it, or take ``len``) for
    the finite solutions -- the deliverable -- and read a category view for the rest:

    * :attr:`finite` -- the finite solutions (each carrying its records provenance when recorded)
    * :attr:`real`, :attr:`singular`, :attr:`nonsingular` -- the finite solutions by class
    * :attr:`at_infinity` -- endpoints that diverged (no finite value)
    * :attr:`nonsolutions` -- finite endpoints that are not solutions of the target

    This is the zero-dimensional member of the result taxonomy.  A positive-dimensional solve
    (numerical irreducible decomposition) will return an ``NIDResult`` of witness sets instead; a
    :class:`SolveResult` is the records decorator that wraps whichever answer type.
    """

    def __init__(self, finite, real, singular, nonsingular, at_infinity, nonsolutions):
        self.finite = finite                #: list: the finite solutions (the deliverable)
        self.real = real                    #: list: the real finite solutions
        self.singular = singular            #: list: the singular (multiple / ill-conditioned) finite solutions
        self.nonsingular = nonsingular      #: list: the nonsingular (simple) finite solutions
        self.at_infinity = at_infinity      #: list: the endpoints at infinity (diverged)
        self.nonsolutions = nonsolutions    #: list: finite endpoints that are not solutions of the target

    def __len__(self):
        return len(self.finite)

    def __iter__(self):
        return iter(self.finite)

    def __getitem__(self, k):
        return self.finite[k]

    def __repr__(self):
        return ("ZeroDimResult(%d finite: %d real, %d singular, %d nonsingular; "
                "%d at infinity, %d nonsolutions)"
                % (len(self.finite), len(self.real), len(self.singular),
                   len(self.nonsingular), len(self.at_infinity), len(self.nonsolutions)))

    @classmethod
    def from_solver(cls, solver, run_id=None):
        """Snapshot a solved solver's answer.  ``run_id`` (when recording) tags the finite
        solutions with their records provenance ``{run, index}``."""
        all_sols = solver.all_solutions()
        # the DISTINCT finite solutions (one per multiplicity cluster), consistent with the merged
        # category views below and with solver.finite_solutions(); each keeps its representative
        # path's records provenance.
        finite = [Solution(all_sols[int(m.path_index)],
                           provenance=({'run': run_id, 'index': int(m.path_index)}
                                       if run_id else None))
                  for m in solver.path_metadata()
                  if m.is_finite and m.multiplicity_representative]
        return cls(finite=finite,
                   real=list(solver.real_solutions()),
                   singular=list(solver.singular_solutions()),
                   nonsingular=list(solver.nonsingular_solutions()),
                   at_infinity=list(solver.infinite_solutions()),
                   nonsolutions=list(solver.nonsolutions()))


class SolveResult:
    """What ``solve`` returns: the typed :attr:`answer` plus a claim ticket on the recorded run.

    A thin **records decorator** around the answer (a :class:`ZeroDimResult` today; an ``NIDResult``
    once numerical irreducible decomposition lands) -- it adds the run id, records directory, and
    recall count.  Iterating / indexing / ``len`` and :attr:`solutions` delegate to the answer's
    finite solutions, so a ``SolveResult`` still behaves like the list of solutions it used to be.

    Forgetting to capture it loses nothing -- the records hold the truth; another ``solve`` of the
    same ask re-mints an equivalent result (recalled, not recomputed).
    """

    def __init__(self, answer, run_id, directory, num_recalled, solver):
        self.answer = answer                #: ZeroDimResult (or later NIDResult): the typed answer
        self.run_id = run_id                #: str: the recorded run's id ({run, index} is a point reference)
        self.directory = directory          #: str: the records directory this run lives in
        self.num_recalled = num_recalled    #: int: paths taken from the records instead of computed
        self._solver = solver               # kept alive: the power-user escape hatch

    @property
    def solutions(self):
        """The finite solutions (delegates to ``answer.finite``)."""
        return self.answer.finite

    def __len__(self):
        return len(self.answer)

    def __iter__(self):
        return iter(self.answer)

    def __getitem__(self, k):
        return self.answer[k]

    def __repr__(self):
        # a solve with recording off has no run and no directory; saying "run , records
        # at None" reads like something went wrong, when nothing did
        parts = ['%d solutions' % len(self.answer)]
        if self.num_recalled:
            parts.append('%d recalled' % self.num_recalled)
        if self.run_id:
            parts.append('run %s' % self.run_id)
        if self.directory:
            parts.append('records at %s' % self.directory)
        return 'SolveResult(%s)' % ', '.join(parts)

    @property
    def solver(self):
        """The underlying solver object (all_solutions, path_metadata, ...)."""
        return self._solver

    @classmethod
    def from_solver(cls, solver, directory=None):
        """Build a :class:`SolveResult` from a solver on which ``solve()`` has already run.

        Snapshots the typed answer (a :class:`ZeroDimResult`, its finite solutions carrying records
        provenance) and reads the records ticket (run id, directory, recall count) straight off the
        solver.  The bare solver records *itself* -- it attaches an output directory and writes every
        path as it completes -- so this needs nothing from :func:`solve`; it is exactly how both a
        bare ``solver.solve()`` and the :func:`solve` convenience produce the same result type.

        Parameters
        ----------
        solver : object
            A zero-dim / homotopy solver on which ``solve()`` has run.
        directory : str, optional
            The records directory to record on the result; defaults to the solver's own
            attached records path (``records_path()``) when it recorded, else ``None``.
        """
        run_id = solver.records_run_id()
        answer = ZeroDimResult.from_solver(solver, run_id or None)
        if directory is None and run_id:
            directory = solver.records_path()
        return cls(answer, run_id, directory if run_id else None,
                   int(solver.num_paths_recalled()), solver)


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
    id is the points' identity in the ask, so the text must tell apart any two points that
    differ."""
    rows = [[_exact_text(v) for v in _np.atleast_1d(_np.asarray(point)).ravel()]
            for _, point in pending]
    content = _json.dumps({'kind': 'start_points', 'points': rows}, indent=1)
    given_id = directory_writer.put_definition(content, 'givens', label='start_points')
    directory_writer.append(_json.dumps({
        'kind': 'given', 'source': given_id, 'role': 'start_points',
        'when': _time.strftime('%Y-%m-%d %H:%M')}))
    return given_id


def _coerce_start_point(point, precision):
    """Coerce one start point to the coordinate type the solver's converter expects:
    multiprecision complex for 'adaptive'/'multiple' (a raw float/complex array would
    fail eigenpy conversion), plain complex for 'double'.  Points already holding mp
    coordinates (a prior solve's solutions) pass through untouched."""
    arr = _np.atleast_1d(_np.asarray(point))
    if precision == 'double':
        return arr.astype(complex)
    from bertini.multiprec import complex_mp
    mp_dtype = _np.dtype(complex_mp)   # the eigenpy-registered numpy dtype
    if arr.dtype == mp_dtype:
        return arr
    return _np.array([v if isinstance(v, complex_mp)
                      else complex_mp(repr(complex(v).real), repr(complex(v).imag))
                      for v in arr.ravel()], dtype=mp_dtype)


def _chained_solver(system, homotopy, start, where, *, mptype, endgame, precision=None):
    """Build the HomotopySolver for a chained solve.  When recording (``where`` is not None),
    also file raw start points in the records and tell the solver where its starts came from:
    the per-path provenance refs, and the start-data identity that joins the ask."""
    import hashlib
    from bertini import nag_algorithm as _nag

    points = list(getattr(start, 'solutions', start))
    if not points:
        raise ValueError('solve: start= supplied no points')
    # what the solver is given is what gets recorded
    coerced = [_coerce_start_point(pt, mptype) for pt in points]
    solver = _nag.HomotopySolver(homotopy, coerced, system, mptype=mptype, endgame=endgame, precision=precision)
    if where is None:
        return solver

    pending_givens = []
    refs = [_point_reference(pt, k, pending_givens) for k, pt in enumerate(points)]
    pending_givens = [(position, coerced[position]) for position, _ in pending_givens]
    if pending_givens:
        given_id = _archive_given_points(pending_givens, _directory(where))
        for slot, (position, _) in enumerate(pending_givens):
            refs[position] = {'kind': 'given_ref', 'given': given_id, 'index': slot}

    # the identity of the start data joins the ask: the same homotopy from different
    # start points is a different computation
    identity = hashlib.sha256(
        _json.dumps(refs, sort_keys=True).encode()).hexdigest()

    solver.record_to(where)
    solver.set_recorded_start_provenance(_json.dumps(refs), identity)
    return solver


# --- the three verbs ------------------------------------------------------------------

def solve(system, seed=None, directory=None, mptype='adaptive', precision=None, endgame='powerseries',
          homotopy=None, start=None, show_progress=True):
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
        The reproducibility seed.  ``solve(sys, seed=42)`` means the same homotopy --
        the same gamma, start points, and patch -- forever, on every machine.  Omitted:
        an EFFECTIVE seed is derived for this solve and the solve runs under it, so
        the seed recorded in the run's ask reproduces that run standalone -- a
        mid-session solve does not silently depend on the session's earlier draw
        history.  (Consecutive seedless solves get distinct seeds, chained
        deterministically from ``set_random_seed``'s master when one was set.)
    directory : str, optional
        Record this solve here, whether or not recording is on for the process
        (``recording(False)`` still wins).  Default: the ambient directory if recording is
        on, else nothing is recorded.
    homotopy : System or StraightLineHomotopy, optional
        A homotopy you built (e.g. :func:`bertini.nag_algorithm.straight_line_homotopy`), for a
        CHAINED solve: its paths run from your ``start`` points at t=1 to ``system``'s
        solutions at t=0.  Requires ``start``.
    start : SolveResult or iterable of points, optional
        Where the paths start.  A prior :class:`SolveResult` (or its solutions) chains
        with full provenance -- the records link every new endpoint back through the
        prior run, all the way to the beginning.  Raw points (arrays) are archived as a
        *given*: provenance bottoms out honestly at data you supplied.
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
    SolveResult
        The finite solutions (as :class:`Solution` points that remember their run) plus
        the run id when recorded -- a claim ticket, safe to drop.
    """
    from bertini import nag_algorithm as _nag
    from bertini.random import set_random_seed as _set_seed, advance_solve_seed as _advance_seed

    if (homotopy is None) != (start is None):
        raise ValueError("solve: homotopy= and start= go together (a chained solve "
                         "needs both the homotopy and where its paths start)")
    # the builders hand back a record of the whole construction; the homotopy is the part of it
    # this tracks, and `system` stays the target, since that is what the caller asked about
    if isinstance(homotopy, _nag.StraightLineHomotopy):
        homotopy = homotopy.homotopy
    if seed is None:
        # derive this solve's own effective seed: the run's recorded seed must
        # reproduce the run STANDALONE, never depend on the session's earlier draw
        # history.  (A chained solve's homotopy was built before this line -- its
        # exact coefficients are archived in definitions/ by the run header, so
        # nothing is lost there either.)
        seed = _advance_seed()
    _set_seed(seed)

    # precision= is an integer number of digits, the solver's (the default precision is left as
    # it is); mptype= is the precision model.  A string precision is the deprecated old model
    # alias (warns).
    mptype, digits = _nag._precision_model(mptype, precision)

    where = _where(directory)
    if homotopy is not None:
        zd = _chained_solver(system, homotopy, start, where, mptype=mptype, endgame=endgame, precision=digits)
    else:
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
    # A bare solve() already returns a SolveResult built from the solver's own records state
    # (the solver records itself); the free function differs only in the setup + recall
    # orchestration above and the auto-declare below.  Same result type either way.
    result = zd.solve(show_progress=show_progress)
    if result.run_id:
        # top-level solves auto-declare their deliverable: "what were my solutions?"
        save("solutions [run %s]" % result.run_id, result,
             description="finite solutions, auto-declared by bertini.solve",
             directory=where)
    return result


def save(*args, description='', directory=None):
    """Save almost anything under a name: ``save(thing)`` or ``save(name, thing)``.

    A :class:`SolveResult` (or anything with ``.run_id`` and ``.solutions``) is declared
    as results with full provenance; any JSON-able value (dict, list, number, string) is
    recorded inline.  The declaration lands in ``history/`` (the points themselves
    live in ``results/``, referred to by {run, index}).  A nameless ``save(thing)``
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
    if hasattr(thing, 'solutions') and not getattr(thing, 'run_id', None):
        record['points'] = [{'status': 'success',
                             'endpoint_user': [_exact_text(v) for v in _np.asarray(s).ravel()]}
                            for s in thing.solutions]
    elif hasattr(thing, 'run_id') and hasattr(thing, 'solutions'):
        record['points'] = [{'run': thing.run_id, 'index': (s.provenance or {}).get('index', i)}
                            for i, s in enumerate(thing.solutions)]
    else:
        record['points'] = []
        record['value'] = thing   # any JSON-able thing

    out = _directory(directory)
    out.append(_json.dumps(record))
    return name


def _scan_history(directory=None):
    """Every record in the directory's history, in journal order (plain-json read)."""
    root = _Path(directory if directory is not None else records_dir()) / 'history'
    records = []
    if root.is_dir():
        for journal in sorted(root.glob('*.jsonl')):
            for line in journal.read_text().splitlines():
                line = line.strip()
                if not line:
                    continue
                try:
                    records.append(_json.loads(line))
                except ValueError:
                    continue    # a torn final line from a killed writer
    return records


def _scan_results(directory=None, run=None):
    """Every record in the directory's results files (plain-json read).

    ``run=`` reads just that run's file (``results/<2 hex>/<run>.jsonl``).  Header
    lines (kind ``results_header``) are included; callers filter by kind.
    """
    root = _Path(directory if directory is not None else records_dir()) / 'results'
    if run is not None:
        run = str(run)
        path = root / run[:2] / (run + '.jsonl')
        files = [path] if path.exists() else []
    else:
        files = sorted(root.glob('*/*.jsonl')) if root.is_dir() else []
    records = []
    for path in files:
        for line in path.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            try:
                records.append(_json.loads(line))
            except ValueError:
                continue    # a torn final line from a killed writer
    return records


def solutions_of(run, directory=None, status='success'):
    """The recorded endpoints of a run, as :class:`Solution` points with provenance.

    Works on ANY run in the directory -- including runs written by the command-line
    ``bertini2`` or on another machine: this reads the plain records, no solver object
    needed.  The points are in USER coordinates, exact to the recorded precision, and
    carry ``{'run', 'index'}`` provenance, so they chain directly:
    ``solve(B, homotopy=H, start=solutions_of(run_id))``.

    ``status`` filters by recorded verdict (``'success'`` default; pass ``None`` for
    every tracked path -- audits want all three populations).
    """
    from bertini.multiprec import complex_mp
    tracks = {}
    for rec in _scan_results(directory, run=run):
        if rec.get('kind') in _POINT_KINDS and 'index' in rec:
            tracks[int(rec['index'])] = rec      # newest wins per index
    points = []
    for index in sorted(tracks):
        rec = tracks[index]
        if status is not None and rec.get('status') != status:
            continue
        endpoint = rec.get('endpoint_user') or rec.get('endpoint')
        if not endpoint:
            continue
        coords = _np.array([complex_mp(str(c[0]), str(c[1])) for c in endpoint],
                           dtype=_np.dtype(complex_mp))
        points.append(Solution(coords, provenance={'run': str(run), 'index': index}))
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
        if rec.get('kind') in _POINT_KINDS and 'run' in rec and 'index' in rec:
            tracks[(str(rec['run']), int(rec['index']))] = rec
    hops = []
    current = {'run': str(ref['run']), 'index': int(ref['index'])}
    while True:
        hops.append(current)
        rec = tracks.get((current['run'], current['index']))
        if rec is None:
            hops.append({'kind': 'unrecorded'})
            return hops
        start = rec.get('start', {})
        if start.get('kind') == 'point_ref':
            current = {'run': str(start['run']), 'index': int(start['index'])}
            continue
        hops.append(start)          # start_label or given_ref: the beginning
        return hops


# --- navigating the records: tables and the provenance graph ---------------------------
#
# Scale is a design constraint here: a directory may hold MILLIONS of tracked paths.
# The tables stream plain records into pandas (fine at that scale); coordinates stay
# OUT of the tables unless asked (they are the bulk of the bytes); and the chain plot
# aggregates to run level rather than drawing a node per path once a run is large.

def runs(directory=None):
    """One row per recorded run, as a :class:`pandas.DataFrame`.

    Columns: ``run``, ``when``, ``op``, ``num_paths``, ``seed``, ``tracker``,
    ``endgame``, ``target_digest``, ``recalls`` (how many later sessions answered
    this ask from the store -- 0 means computed once, never re-asked),
    ``producer_version``, ``producer_commit``.
    Reads the plain records -- any directory, any producer (CLI or Python).
    """
    import pandas as pd
    history = _scan_history(directory)
    recall_counts = {}
    for rec in history:
        if rec.get('kind') == 'recall':
            run_id = rec.get('run')
            recall_counts[run_id] = recall_counts.get(run_id, 0) + 1
    rows = []
    for rec in history:
        if rec.get('kind') != 'run':
            continue
        ask = rec.get('ask', {})
        producer = rec.get('producer', {})
        rows.append({
            'run': rec.get('run'),
            'when': rec.get('when'),
            'op': rec.get('op'),
            'num_paths': rec.get('num_paths'),
            'seed': ask.get('seed'),
            'tracker': ask.get('tracker'),
            'endgame': ask.get('endgame'),
            'target_digest': rec.get('target_digest'),
            'recalls': recall_counts.get(rec.get('run'), 0),
            'producer_version': producer.get('version'),
            'producer_commit': producer.get('commit'),
        })
    return pd.DataFrame(rows)


def _recorded_cycle_number(rec):
    """A path record's cycle number, or None when its endgame estimated none.

    Records before 5.0 kept it under ``cycle_num`` and wrote 0 for none; a cycle number is at
    least 1, so that 0 reads as None (b2#536).
    """
    if 'cycle_number' in rec:
        return rec['cycle_number']
    old = rec.get('cycle_num')
    return old if old else None


def tracks(run=None, directory=None, coordinates=False):
    """One row per tracked path (newest record per (run, index)), as a DataFrame.

    Columns: ``run``, ``index``, ``status``, ``outcome`` (the endgame verdict's name),
    ``crossing_unresolved``, ``start_kind``, ``start_run``, ``start_index``,
    ``cycle_number``, ``path_time_seconds``.  Pass ``run=`` to restrict to one run.

    ``cycle_number`` is None for a path whose endgame estimated none: one that did not succeed.

    ``crossing_unresolved`` is True for a path whose crossing at the endgame boundary the
    solver detected and could not resolve; its ``status`` and ``outcome`` still read as
    success, because the path tracked fine -- what the solver cannot vouch for is that it
    ended where it started out heading.  Those are the rows to distrust.

    ``coordinates=False`` (the default) keeps endpoints OUT of the table -- they are
    most of the bytes, and a million-path audit usually wants the statuses, not the
    numbers.  ``coordinates=True`` adds an ``endpoint_user`` column of complex tuples.
    """
    import pandas as pd
    newest = {}
    for rec in _scan_results(directory, run=run):
        if rec.get('kind') != 'path' or 'run' not in rec or 'index' not in rec:
            continue
        newest[(rec['run'], int(rec['index']))] = rec
    rows = []
    for (run_id, index), rec in sorted(newest.items()):
        start = rec.get('start', {})
        row = {
            'run': run_id,
            'index': index,
            'status': rec.get('status'),
            'outcome': rec.get('endgame_success_code_name'),
            # absent means the check vouched for this path, which is also what a record
            # written before the verdict was archived can honestly claim
            'crossing_unresolved': bool(rec.get('crossing_unresolved', False)),
            'start_kind': start.get('kind'),
            'start_run': start.get('run'),
            'start_index': start.get('index'),
            'cycle_number': _recorded_cycle_number(rec),
            'path_time_seconds': (float(rec['path_time_seconds'])
                                  if 'path_time_seconds' in rec else None),
        }
        if coordinates:
            endpoint = rec.get('endpoint_user') or rec.get('endpoint') or []
            row['endpoint_user'] = tuple(complex(float(c[0]), float(c[1]))
                                         for c in endpoint)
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
        if rec.get('kind') not in _POINT_KINDS or 'run' not in rec or 'index' not in rec:
            continue
        run_id = str(rec['run'])
        if wanted is not None and run_id not in wanted:
            continue
        index = int(rec['index'])
        endpoint = (run_id, index)
        graph.add_node(endpoint, run=run_id, index=index, status=rec.get('status'))
        start = rec.get('start', {})
        kind = start.get('kind')
        if kind == 'point_ref':
            origin = (str(start['run']), int(start['index']))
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

    Every recording solve files the system it was asked about and the homotopy it tracked
    under ``definitions/systems/``, each as its exact canonical encoding.  This rebuilds one
    of them: ``load_system(result.target_digest)`` or, for any :class:`~bertini.System`,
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
_CONFIG_CLASSES = {'AdaptiveMultiplePrecision': 'AMPConfig'}

# fields the records keep under an older spelling, because the spelling is part of a digest
_CONFIG_FIELDS = {'epsilon': 'linear_solve_error_bound',
                  'Phi': 'jacobian_eval_error_bound',
                  'Psi': 'function_eval_error_bound'}


def _apply_recorded_settings(solver, configs):
    """Give ``solver`` the settings of a ``configs/`` definition (its ``configs`` object)."""
    from bertini.tracking import Predictor

    tracker = solver.get_tracker()
    holders = {cls.__name__: (holder, cls)
               for holder in (solver.get_endgame(), tracker, solver)
               for cls in holder.config_types() if cls is not None}
    for name, fields in configs.items():
        if name == 'Predictor':
            tracker.predictor(getattr(Predictor, fields['choice']))
            continue
        if name == 'PathTruncation':
            tracker.set_config(tracker.get_config('tracker').update(**fields))
            continue
        holder, cls = holders[_CONFIG_CLASSES.get(name, name + 'Config')]
        config = holder.get_config(cls)
        values = {_CONFIG_FIELDS.get(field, field): value for field, value in fields.items()}
        for field, value in values.items():
            if isinstance(getattr(config, field), bool):
                values[field] = bool(value)          # recorded as 0 or 1
        holder.set_config(config.update(**values))   # exact values are strings, and stay exact


def _solver_for_run(run, directory):
    """The solver that tracks a recorded run again, and the seed to do it under."""
    from bertini._pybertini import nag_algorithms as _native
    from bertini._pybertini.records import load_system as _load_system, load_start_points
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
    if not header.get('start_points'):
        raise ValueError('run %s was recorded before start points were kept, so it cannot be '
                         'tracked again from its records' % run)

    ask, writer = header['ask'], _directory(root)
    homotopy = _load_system(writer, ask['homotopy'])
    target = _load_system(writer, header['tracked_target'])
    start = load_start_points(writer, header['start_points'], target)
    solver_class = getattr(_native, _nag._HOMOTOPY_SOLVER_CLASSES[(ask['tracker'], ask['endgame'])])
    solver = _nag._HomotopySolverHolder(solver_class(target, start, homotopy), homotopy, target, start)

    _apply_recorded_settings(solver, _json.loads(writer.get_definition(ask['config']))['configs'])
    if solver.settings_digest() != ask['config']:
        raise RuntimeError("run %s cannot be tracked again by this version of bertini: its recorded "
                           "settings do not mean here what they meant when it was recorded" % run)
    return solver, int(ask['seed'])


def retrack(run, paths=None, directory=None, observers=(), show_progress=False):
    """Track a recorded run again, from its records alone.

    The homotopy, start points, settings and seed all come from the directory, so this works in
    another session or on another machine, without the script that made the run.  Every path is
    really tracked, never recalled, which makes this the way to watch one with an observer, or to
    check an old answer.  Nothing is recorded.

    A path does not depend on the others, so the version of bertini that recorded a run gets the
    same numbers again, on the same kind of machine.

    Parameters
    ----------
    run : str or SolveResult
        The run id, or the result of the recorded solve.
    paths : iterable of int, optional
        Track only these path indices; the others read ``NeverStarted``.  Default: all of them.
        With only some of the paths there is no crossing check, so a path the original solve
        tracked a second time, because it had crossed another, is tracked here as it was the first.
    directory : path-like, optional
        The records directory; defaults to the ambient one (:func:`records_dir`).
    observers : iterable, optional
        Observers to attach to the solver before it runs.
    show_progress : bool
        Report how far the solve has got.

    Returns
    -------
    SolveResult
        The answer.  ``.solver`` gives the metadata of each path.

    Raises
    ------
    KeyError
        When the directory holds no such run.
    ValueError
        When the run was recorded before start points were kept.
    RuntimeError
        When this version of bertini cannot reproduce the run's settings or systems.
    """
    from bertini import random as _random

    if directory is None:
        directory = getattr(run, 'directory', None) or records_dir()
    if paths is not None:
        paths = [int(i) for i in paths]
        if not paths:
            raise ValueError('retrack: paths= names no path')

    state = _random.get_random_state()               # building a solver draws, too
    ambient = _os.environ.get('BERTINI_RECORDS_DIR')
    _os.environ['BERTINI_RECORDS_DIR'] = 'none'      # the solver would attach the ambient directory
    try:
        solver, seed = _solver_for_run(str(getattr(run, 'run_id', run)), directory)
        if paths is not None:
            solver.set_paths_to_track(paths)
        for observer in observers:
            solver.add_observer(observer)
        _random.set_random_seed(seed)
        return solver.solve(show_progress=show_progress)
    finally:
        _random.set_random_state(state)
        if ambient is None:
            del _os.environ['BERTINI_RECORDS_DIR']
        else:
            _os.environ['BERTINI_RECORDS_DIR'] = ambient


def load(name=None, directory=None):
    """Load saved results by name -- the other half of :func:`save`.

    ``load("my favorites")`` returns that result (its points, annotations, provenance,
    or its inline value); ``load()`` returns the whole dict of everything saved, by
    name.  Reads the plain records -- declarations and annotations from ``history/``,
    the referenced points from ``results/`` -- so this works in any later session, on
    any producer's directory, and the same files are readable without bertini at all.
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

    paths = {}          # (run, index) -> newest payload record, loaded per run on demand
    loaded_runs = set()

    def _payload(run_id, index):
        if run_id not in loaded_runs:
            loaded_runs.add(run_id)
            for rec in _scan_results(directory, run=run_id):
                if rec.get('kind') in _POINT_KINDS and 'index' in rec:
                    paths[(run_id, int(rec['index']))] = rec
        return paths.get((run_id, index))

    def _entry(rec):
        entry = {'declared': rec.get('when'), 'description': rec.get('description', '')}
        if 'value' in rec:
            entry['value'] = rec['value']
        points = []
        for ref in rec.get('points', []):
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
            outcome = payload.get('endgame_success_code_name') or payload.get('success_code_name')
            if outcome:
                point['outcome'] = outcome
            # prefer the endpoint in USER coordinates (with the user's variable
            # names, from the run header); fall back to the internal endpoint
            endpoint = payload.get('endpoint_user') or payload.get('endpoint') or []
            names_key = 'variables_user' if 'endpoint_user' in payload else 'variables'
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
