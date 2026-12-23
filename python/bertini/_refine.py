"""Refining a point by Newton's method: one operation, reached two ways.

``newton_refine(system, start)`` refines against any square system.  The intended customers are
DEFLATED systems at singular points, where deflation restores the quadratic convergence the plain
system loses.  ``tracker.refine(point, time)`` is the same operation on the system a tracker
tracks, with the tracker's tolerance and iteration limit unless you say otherwise.
"""

import json as _json

import numpy as np

from bertini import _pybertini

from .multiprec import complex_mp


class NewtonRefineResult:
    """What refining a point returns.

    Also unpacks as the four values it began as:
    ``point, code, achieved, iterations = newton_refine(...)``.
    """

    def __init__(self, point, code, achieved, iterations, step_norms, precision, function_residual,
                 run_id=''):
        self.point = point              #: Solution: the refined point (the last iterate, even on failure)
        self.code = code                #: SuccessCode: ``Success`` when a step came within the tolerance
        self.achieved = achieved        #: float: the size of the last step, never less than the precision can show
        self.iterations = iterations    #: int: how many steps were taken
        self.step_norms = step_norms    #: list of float: the size of every step, in order
        self.precision = precision      #: int: the digits every step was computed at
        self.function_residual = function_residual  #: float: the infinity norm of the functions at ``point``
        self.run_id = run_id            #: str: the recorded run, empty when not recording

    def __iter__(self):
        return iter((self.point, self.code, self.achieved, self.iterations))

    def __len__(self):
        return 4

    def __getitem__(self, k):
        return tuple(self)[k]

    def __repr__(self):
        return ('NewtonRefineResult(%s after %d iterations at %d digits: last step %.2g, residual %.2g)'
                % (self.code, self.iterations, self.precision, self.achieved, self.function_residual))


def _lifted(point):
    """The point as a vector of ``complex_mp``; doubles are lifted to the default precision."""
    return np.asarray([c if isinstance(c, complex_mp) else complex_mp(c)
                       for c in np.asarray(point).ravel()])


def _refine(system, point, tolerance, max_iterations, time, directory):
    """Refine ``point`` (complex128, or ``complex_mp`` from :func:`_lifted`), and record it if asked."""
    from . import records

    where = records._where(directory)
    provenance = getattr(point, 'provenance', None)
    vector = np.asarray(point)
    if vector.dtype == np.dtype(complex_mp):
        time = time if isinstance(time, complex_mp) else complex_mp(time)
    else:
        time = complex(time)
    start_ref = ''
    if where is not None and provenance:
        start_ref = _json.dumps({'kind': 'point_ref', 'run': str(provenance['run']),
                                 'index': int(provenance['index'])})
    refined, *facts, run_id = _pybertini.newton_refine(
        system, vector, float(tolerance), int(max_iterations), time, where or '', start_ref)
    refined = records.Solution(refined, provenance={'run': run_id, 'index': 0} if run_id else None)
    return NewtonRefineResult(refined, *facts, run_id=run_id)


def _remembering(vector, original):
    """``vector``, carrying the provenance of the point it was made from."""
    from .records import Solution
    return Solution(vector, provenance=getattr(original, 'provenance', None))


def newton_refine(system, start, tolerance=1e-30, max_iterations=30, time=None, directory=None):
    """Newton-refine a point against a square system, without a tracker.

    Takes full Newton steps until one is no larger than ``tolerance``, or ``max_iterations``
    have been taken.  The size of a step is a difference in your coordinates relative to the
    size of the point (and absolute for a point smaller than 1), so ``tolerance=1e-20`` asks for
    20 correct digits.  Every step runs at the precision of the point: lift the point (and raise
    ``bertini.default_precision``) to sharpen beyond its current precision.

    Refining a SINGULAR point requires the system to be its deflation (else Newton
    converges only linearly and the requested tolerance is out of reach); square an
    overdetermined deflated system by randomization first, exactly as the tracking
    layer does.

    Parameters
    ----------
    system : bertini.System
        The square system to refine against (total functions, including patches,
        equal to variables).
    start : array_like
        The approximate solution, length equal to the system's variable count.
    tolerance : float, optional
        Stop when the size of a Newton step is at or below this.
    max_iterations : int, optional
        Refuse to iterate more than this many times.
    time : complex, optional
        The path variable's value, for a system that has one (default 0).
    directory : str, optional
        Record the refinement here.  Default: the ambient records directory if recording is on
        (see :func:`bertini.recording`), else nothing is recorded.

    Returns
    -------
    NewtonRefineResult
        The refined point, the outcome, and the size of every step.  It unpacks as
        ``(point, code, achieved, iterations)``.
    """
    return _refine(system, _remembering(_lifted(start), start), tolerance, max_iterations,
                   0 if time is None else time, directory)


def _tracker_refine(self, point, time, tolerance=None, max_iterations=None, directory=None):
    """Refine a point by Newton's method on the system this tracker tracks, at a fixed time.

    The same operation as :func:`bertini.newton_refine`, with the tracker's own settings as the
    defaults.  A double-precision tracker works in double, a multiple-precision one at the
    precision of the point, and an adaptive one in whichever the point is.

    Parameters
    ----------
    point : array_like
        The approximate solution, one coordinate per variable of the tracked system.
    time : complex
        The value of the path variable.
    tolerance : float, optional
        Stop when the size of a step is at or below this.  Default: the tracking tolerance.
    max_iterations : int, optional
        Default: the tracker's ``max_num_newton_iterations``, which is small, because tracking
        abandons a step that needs many.
    directory : str, optional
        Record the refinement here; the default is as for :func:`bertini.newton_refine`.

    Returns
    -------
    NewtonRefineResult
        The refined point, the outcome, and the size of every step.
    """
    array = np.asarray(point)
    if array.dtype == object and not any(isinstance(c, complex_mp) for c in array.ravel()):
        array = array.astype(complex)
    in_double = (type(self).__name__ == 'DoublePrecisionTracker'
                 or (type(self).__name__ == 'AMPTracker'
                     and array.dtype.kind in 'iufc'))
    if in_double:
        vector = np.asarray([complex(c) for c in array.ravel()], dtype=complex)
    else:
        vector = _lifted(point)
    if tolerance is None:
        tolerance = self.tracking_tolerance()
    if max_iterations is None:
        max_iterations = self.get_newton().max_num_newton_iterations
    return _refine(self.get_system(), _remembering(vector, point), tolerance, max_iterations, time,
                   directory)
