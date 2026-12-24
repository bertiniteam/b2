# This file is part of Bertini 2.
#
# python/bertini/_certify.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/_certify.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/_certify.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Certifying solutions: ``certify``, ``certify_same_root`` and ``distinct_certified_roots``.

A numerical solution is a point where a system is nearly zero.  A certificate is a proof: a box
around the point that contains exactly one root of the system.  ``certify`` goes from the one to
the other.  It refines the point with Newton's method, puts a box around it, and applies the
Krawczyk test (:func:`bertini.interval.krawczyk`), raising the precision if the test does not
succeed.

The procedure is that of Section 4.3 of P. Breiding, K. Rose and S. Timme, "Certifying zeros of
polynomial systems using interval arithmetic", arXiv:2011.05000.  What is proved is that paper's
Theorem 3.6; this module only chooses the box.
"""

import math as _math

import numpy as _np

from bertini import _pybertini
from bertini._pybertini.multiprec import complex_mp as _complex_mp, DOUBLE_PRECISION_DIGITS
from bertini._pybertini.system import System as _System

__all__ = ['certify', 'certify_same_root', 'distinct_certified_roots', 'Certificate', 'SameRootCertificate']


def _share_no_point(box_a, box_b):
    """Whether two boxes (arrays of intervals) have no point in common: some coordinate does not overlap."""
    from bertini import interval
    return not bool(_np.all(interval.overlaps(box_a, box_b)))


def _lies_in(inner_box, outer_box):
    """Whether every coordinate of ``inner_box`` lies in that of ``outer_box``, edges allowed."""
    from bertini import interval
    return bool(_np.all(interval.contains(outer_box, inner_box)))


def _require_certificate(other, asked_by):
    """Raise a TypeError in a sentence unless ``other`` is a Certificate."""
    if not isinstance(other, Certificate):
        raise TypeError(f"{asked_by} compares two certificates, and was given a {type(other).__name__}.  "
                        "For two points, use bertini.certify_same_root(system, point_a, point_b).")


class Certificate:
    """What :func:`certify` established about one point.

    Attributes
    ----------
    is_certified : bool
        ``True`` when it is proved that ``box`` contains exactly one root of the system, and that
        the root is a regular one.  ``False`` when that was not proved, which is not a statement
        about the roots: see ``verdict``.
    is_certified_real : bool
        ``True`` when it is also proved that the root is real: every coordinate has zero
        imaginary part.  ``False`` means not proved, not that the root is not real.
    is_certified_not_real : bool
        ``True`` when it is proved that the root is not real: some coordinate has a nonzero
        imaginary part.  ``is_certified_real`` and ``is_certified_not_real`` are never both ``True``, and both are
        ``False`` when neither could be proved.
    box : numpy.ndarray
        The box that was tested, an array of ``complex_iv_mp``, one interval per variable.  When
        ``is_certified``, the root is in it and no other root is.
    enclosure : numpy.ndarray
        A smaller box, the one the Krawczyk test returned.  When ``is_certified``, the root is in
        it, so its midpoint and radius are the root to a proved accuracy.  Empty when the test
        could not be evaluated.
    point : numpy.ndarray
        The point after Newton refinement, an array of ``complex_mp``: the center of ``box``.
    precision : int
        The precision, in decimal digits, of the attempt that is reported: the one that certified,
        or the last one tried.
    verdict : bertini.interval.KrawczykVerdict
        The Krawczyk test's own verdict on ``box``: ``UniqueRoot``, ``NoRoot`` (it is proved that
        ``box`` has no root: the point did not lead to one), or ``Undecided``.
    contraction_bound : real_mp
        The test's contraction bound for ``box`` (see :func:`bertini.interval.krawczyk`).
    is_undecided_due_to_branch_cut : bool
        ``True`` when ``box`` was not tested because it meets a branch cut of the system: a
        ``log``, a ``sqrt``, a power or an inverse trigonometric function in the system is applied,
        somewhere over the box, to something that reaches its cut.  ``is_certified`` is then
        ``False``.  It happens for a root on or very near a cut.
    """

    def __init__(self, is_certified, is_certified_real, is_certified_not_real, box, enclosure, point, precision, verdict, contraction_bound,
                 is_undecided_due_to_branch_cut=False):
        self.is_certified = is_certified
        self.is_certified_real = is_certified_real
        self.is_certified_not_real = is_certified_not_real
        self.box = box
        self.enclosure = enclosure
        self.point = point
        self.precision = precision
        self.verdict = verdict
        self.contraction_bound = contraction_bound
        self.is_undecided_due_to_branch_cut = is_undecided_due_to_branch_cut

    def is_certified_same_root_as(self, other):
        """Whether it is proved that this certificate and ``other`` are of the same root:
        ``certificate_a.is_certified_same_root_as(certificate_b)``.

        Both must be certified, for the same system.  The root of a certified box lies in its
        enclosure; if that enclosure lies in the other certificate's box, the root is in that box,
        whose only root it then is.

        ``False`` means not proved.  See :meth:`is_certified_distinct_from` for the proof of the opposite;
        both are ``False`` when the boxes overlap without one's enclosure lying in the other.

        Parameters
        ----------
        other : Certificate
            A certificate from the same system: what :func:`certify` returns, not a point.

        Returns
        -------
        bool
            ``True`` when the two roots are proved to be one.
        """
        _require_certificate(other, "is_certified_same_root_as")
        if not (self.is_certified and other.is_certified):
            return False
        return _lies_in(self.enclosure, other.box) or _lies_in(other.enclosure, self.box)

    def is_certified_distinct_from(self, other):
        """Whether it is proved that this certificate and ``other`` are of different roots:
        ``certificate_a.is_certified_distinct_from(certificate_b)``.

        Both must be certified, for the same system.  Proved when the two boxes share no point, or
        when the enclosure of one (which holds its root) shares no point with the box of the other
        (which holds the other's).

        Parameters
        ----------
        other : Certificate
            A certificate from the same system.

        Returns
        -------
        bool
            ``True`` when the two roots are proved to differ.  ``False`` means not proved.
        """
        _require_certificate(other, "is_certified_distinct_from")
        if not (self.is_certified and other.is_certified):
            return False
        return (_share_no_point(self.box, other.box)
                or _share_no_point(self.enclosure, other.box)
                or _share_no_point(other.enclosure, self.box))

    def __repr__(self):
        return (f"Certificate(is_certified={self.is_certified}, is_certified_real={self.is_certified_real}, "
                f"is_certified_not_real={self.is_certified_not_real}, precision={self.precision})")


class SameRootCertificate:
    """What :func:`certify_same_root` established about two points.

    Attributes
    ----------
    is_certified_same : bool
        ``True`` when it is proved that the two points lead to one and the same root.
    is_certified_distinct : bool
        ``True`` when it is proved that they lead to two different roots.
    is_undecided : bool
        ``True`` when neither was proved: one of the points could not be certified, or the two
        boxes overlap without settling it.
    certificate_a : Certificate
        The certificate of ``point_a``.
    certificate_b : Certificate
        The certificate of ``point_b``.
    """

    def __init__(self, certificate_a, certificate_b):
        self.certificate_a = certificate_a
        self.certificate_b = certificate_b
        self.is_certified_same = certificate_a.is_certified_same_root_as(certificate_b)
        self.is_certified_distinct = certificate_a.is_certified_distinct_from(certificate_b)
        self.is_undecided = not (self.is_certified_same or self.is_certified_distinct)

    def __repr__(self):
        return (f"SameRootCertificate(is_certified_same={self.is_certified_same}, is_certified_distinct={self.is_certified_distinct}, "
                f"is_undecided={self.is_undecided})")


def _is_several_points(point):
    """Whether ``point`` is a sequence of points rather than one point."""
    if isinstance(point, _np.ndarray):
        return point.ndim == 2
    try:
        first = next(iter(point))
    except (TypeError, StopIteration):
        return False
    return isinstance(first, (_np.ndarray, list, tuple))


def _at_precision(point, digits):
    """The point as an array of ``complex_mp`` copies, each with ``digits`` digits."""
    from bertini.interval import _point_as_complex_mp

    entries = point.ravel() if isinstance(point, _np.ndarray) else list(point)
    lifted = _np.empty(len(entries), dtype=_complex_mp)
    for index, entry in enumerate(entries):
        copy = _complex_mp(_point_as_complex_mp(entry, "the point"))
        copy.precision = digits
        lifted[index] = copy
    return lifted


def _log10_size(entry):
    """The base-10 logarithm of ``|entry|``: ``-inf`` for zero, and finite for any finite nonzero
    entry, however large or small, since a ``complex_mp`` is measured in multiple precision and
    never converted to a double first."""
    if isinstance(entry, _complex_mp):
        size = abs(entry)
        if size == 0:
            return -_math.inf
        return float(_pybertini.multiprec.log(size).real) / _math.log(10)   # log of a real_mp comes back complex
    size = abs(complex(entry))
    return _math.log10(size) if size > 0 else -_math.inf


def _box_radius_exponent(point, last_newton_step, digits):
    """The power of ten to use as the half-width of the box around a refined point.

    The paper's rule is the size of the last Newton step, enlarged by ``u ** (-1/4)`` for a unit
    roundoff ``u`` (here ``10 ** -digits``).  Two guards are added.  A step of zero, or one below
    what the precision resolves, is replaced by the roundoff at the size of the point.  And the
    enlargement is not allowed to take the radius past the square root of the step, so that a
    point Newton has not finished with gets a box of a size related to how far it still moved.

    ``last_newton_step`` is relative, as ``newton_refine`` measures a step: its size divided by
    ``max(1, |point|)``.  The rule is applied to it, and the result is scaled by that same size,
    which is measured as a logarithm, so a point beyond the range of a double gets a box of its
    own size.
    """
    sizes = [_log10_size(entry) for entry in point]
    log_scale = max([0.0] + [size for size in sizes if _math.isfinite(size)])
    roundoff = -digits
    if last_newton_step > 0 and _math.isfinite(last_newton_step):
        step = _math.log10(last_newton_step)
        enlarged = min(step + digits / 4, max(step / 2, step))
    else:
        enlarged = -_math.inf
    return _math.ceil(log_scale + max(enlarged, roundoff + digits / 4))


def _reality(system, box, enclosure, in_double=False):
    """``(is_certified_real, is_certified_not_real)`` for a certified box and the enclosure of its root.

    With ``in_double`` the test of the real part of the box is tried in double precision first.
    """
    from bertini.interval import complex_iv_mp, krawczyk, _krawczyk_in_double

    # The root is in the enclosure.  A coordinate of it that stays off the real axis proves the
    # root is not real.
    if any(not coordinate.imag.contains(0) for coordinate in enclosure):
        return False, True

    # The part of the box on the real axes is itself a box, with no imaginary extent, and it lies
    # in the box: the enclosure reaches the real axis in every coordinate, and the box contains the
    # enclosure.  If the Krawczyk test certifies a unique root in THAT, the root is real, and it is
    # the root of the larger box, which has only one.  This asks nothing of the system's coefficients.
    real_part_of_box = _np.array([complex_iv_mp(coordinate.real) for coordinate in box])
    if in_double and _krawczyk_in_double(system, real_part_of_box).is_certified_unique_root:
        return True, False
    return krawczyk(system, real_part_of_box).is_certified_unique_root, False


def _refine(system, start, tolerance, max_newton_iterations, time):
    """Newton-refine ``start`` (complex128 or ``complex_mp``, as ``time`` is); the point and the last step.

    The native refinement, never recorded: these are steps inside a certification, not runs of
    their own.
    """
    refined, _code, last_step, *_ = _pybertini.newton_refine(system, start, float(tolerance),
                                                              int(max_newton_iterations), time)
    return refined, last_step


def _certify_in_double(system, point, digits, max_newton_iterations):
    """A certificate reached in double precision arithmetic, or ``None`` when double precision does not decide.

    The same three steps as in multiple precision, in doubles: Newton's method refines the point,
    a box is put around the result, and the Krawczyk test of that box is run in double interval
    arithmetic.  The box and the enclosure of the certificate are arrays of ``complex_iv_mp`` all
    the same, at ``digits`` digits, and what is proved is about that box.

    ``None`` is the ordinary outcome for a root that needs more than a double (one near another, or
    nearly singular) and for a system that uses a function the double intervals lack; multiple
    precision is tried next.
    """
    from bertini import interval

    start = _np.array([complex(entry) for entry in point], dtype=_np.complex128)
    if not _np.all(_np.isfinite(start)):
        return None                     # a coordinate no double holds

    refined, last_step = _refine(system, start, 10.0 ** -(DOUBLE_PRECISION_DIGITS - 4), max_newton_iterations, complex(0))
    refined = _np.asarray(refined).reshape(-1)
    if not _np.all(_np.isfinite(refined)):
        return None

    # A double is held exactly by a complex_mp of 17 digits or more.
    center = _at_precision(refined, max(digits, 20))
    exponent = _box_radius_exponent(center, float(last_step), DOUBLE_PRECISION_DIGITS)
    box = interval.box(center, f"1e{exponent}")
    result = interval._krawczyk_in_double(system, box)
    if not result.is_certified_unique_root:
        return None

    is_certified_real, is_certified_not_real = _reality(system, box, result.image, in_double=True)
    return Certificate(True, is_certified_real, is_certified_not_real, box, result.image, center, DOUBLE_PRECISION_DIGITS,
                       result.verdict, result.contraction_bound, False)


def _require_precision(value, name):
    """``value`` as a precision in digits: a positive integer, or ``None``."""
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, _np.integer)):
        raise TypeError(f"{name} is a number of digits, an int, not a {type(value).__name__}")
    if value < 1:
        raise ValueError(f"{name} is a number of digits, at least 1, not {value}")
    return int(value)


def _certify_one(system, point, initial_precision, max_precision, max_newton_iterations):
    import bertini
    from bertini import interval

    initial_precision = _require_precision(initial_precision, "initial_precision")
    max_precision = _require_precision(max_precision, "max_precision")
    in_double_first = initial_precision is None or initial_precision <= DOUBLE_PRECISION_DIGITS

    saved_precision = bertini.default_precision()
    if in_double_first:
        given_precisions = [entry.precision for entry in (point.ravel() if isinstance(point, _np.ndarray) else point)
                            if isinstance(entry, _complex_mp)]
        digits = max([saved_precision] + given_precisions)
    else:
        digits = initial_precision          # regardless of the point's own precision, as the tracker's start precision
    if max_precision is None:
        max_precision = 4 * digits
    elif initial_precision is not None and not in_double_first and max_precision < initial_precision:
        raise ValueError(f"max_precision ({max_precision}) is below initial_precision ({initial_precision})")
    elif max_precision < digits:
        raise ValueError(f"max_precision ({max_precision}) is below the precision the point already has ({digits})")

    try:
        bertini.default_precision(digits)
        current = _at_precision(point, digits)

        # Ask the test once before any refining, so that a system it does not apply to is refused
        # in the test's own words (not square, a path variable).
        interval.krawczyk(system, interval.box(current, "1e-3"))

        # Double precision first, unless asked to start higher: most roots are certified there, at a
        # fraction of the cost.
        if in_double_first:
            certificate = _certify_in_double(system, current, digits, max_newton_iterations)
            if certificate is not None:
                return certificate

        while True:
            bertini.default_precision(digits)
            current = _at_precision(current, digits)
            refined, last_step = _refine(system, current, 10.0 ** -(digits - 4), max_newton_iterations,
                                         _complex_mp(0))
            refined = _at_precision(refined, digits)
            exponent = _box_radius_exponent(refined, float(last_step), digits)
            box = interval.box(refined, f"1e{exponent}")
            result = interval.krawczyk(system, box)

            if result.is_certified_unique_root or digits >= max_precision:
                break
            digits = min(2 * digits, max_precision)
            current = refined

        is_certified_real, is_certified_not_real = _reality(system, box, result.image) if result.is_certified_unique_root else (False, False)
        return Certificate(result.is_certified_unique_root, is_certified_real, is_certified_not_real, box, result.image, refined, digits,
                           result.verdict, result.contraction_bound, result.is_undecided_due_to_branch_cut)
    finally:
        bertini.default_precision(saved_precision)


def certify(system, point, *, initial_precision=None, max_precision=None, max_newton_iterations=30):
    """Prove that there is exactly one root of a system next to a point, or report that this was not proved.

    The point is refined with Newton's method, a small box is put around the refined point, and
    the Krawczyk test is applied to the box.  This is tried first in double precision arithmetic,
    which is enough for most roots of polynomial and rational systems.  When it does not certify,
    it is tried in multiple precision, and the precision is doubled until it certifies or
    ``max_precision`` is reached.  ``initial_precision`` starts it higher.

    A certificate is a theorem about ``certificate.box``: it contains exactly one root, and the
    root is regular.  Every rounding error on the way is accounted for.  The point itself only has
    to be good enough for Newton's method to find the root; it does not have to be accurate.

    Parameters
    ----------
    system : bertini.System
        A square system (as many functions as variables) without a path variable.  It may be
        polynomial or rational and may use ``exp``, ``sin``, ``cos`` and ``tan``.  It may also use
        ``log``, ``sqrt``, the inverse trigonometric functions and powers whose exponent is not
        written as an integer; a root on a branch cut of one of those is not certified, and the
        certificate's ``is_undecided_due_to_branch_cut`` says so (see :func:`bertini.interval.krawczyk`).
        A homogenized system with its patch is square in its homogeneous coordinates and is
        certified in them.
    point : array_like, or a sequence of them
        An approximate solution: one number per variable (``complex_mp``, ``real_mp``, ``int``,
        ``float`` or ``complex``).  Or several: a list of such points, or a two-dimensional array
        with one point per row, as a solver's ``all_solutions()`` returns.
    initial_precision : int, optional
        The number of digits to start at.  Left out, or at most ``bertini.DOUBLE_PRECISION_DIGITS`` (16), it starts in double precision
        and goes on in multiple precision from the larger of the default precision and the
        precision of the point.  More skips double precision and starts at that many digits,
        whatever the precision of the point, as a solve's ``initial_ambient_precision`` does.  A
        tighter enclosure of the root, or a root that double precision will not certify, are
        reasons to start higher; starting higher is slower.
    max_precision : int, optional
        The most digits to work at.  Defaults to four times the precision multiple precision
        starts at.
    max_newton_iterations : int, optional
        The most Newton steps to take at each precision.

    Returns
    -------
    Certificate or list of Certificate
        One certificate for one point; for several points, a list with one certificate per point,
        in order.  ``certificate.precision`` is ``bertini.DOUBLE_PRECISION_DIGITS`` when double precision certified it.

    Raises
    ------
    RuntimeError
        The system is one the Krawczyk test does not apply to, or the point has the wrong number
        of coordinates.
    TypeError
        The first argument is not a system, an entry of the point is not a number, or a precision
        is not an int.
    ValueError
        ``max_precision`` is below the precision the point already has, or below
        ``initial_precision``; or a precision is not positive.

    See Also
    --------
    certify_same_root : whether two points lead to the same root.
    distinct_certified_roots : how many different roots a list of certificates proves.
    bertini.interval.krawczyk : the test itself, for a box of your choosing.

    Notes
    -----
    What is certified is the root Newton's method reaches from the point.  From a poor starting
    point that can be a root far from it; ``certificate.point`` and ``certificate.box`` say where.

    A root where the Jacobian is singular is never certified.  Certify it as a regular root of a
    deflated system.

    Examples
    --------
    >>> import bertini
    >>> x = bertini.Variable('x')
    >>> system = bertini.System()
    >>> _ = system.add_variable_group(bertini.VariableGroup([x]))
    >>> _ = system.add_function(x**2 - 3)
    >>> certificate = bertini.certify(system, [1.7])
    >>> certificate.is_certified
    True
    >>> certificate.is_certified_real
    True
    """
    if not isinstance(system, _System):
        raise TypeError(f"certify takes a bertini.System first and the point second, not a {type(system).__name__}")

    if _is_several_points(point):
        return [_certify_one(system, one, initial_precision, max_precision, max_newton_iterations) for one in point]
    return _certify_one(system, point, initial_precision, max_precision, max_newton_iterations)


def certify_same_root(system, point_a, point_b, *, initial_precision=None, max_precision=None, max_newton_iterations=30):
    """Prove that two points lead to the same root of a system, or to two different roots.

    Each point is certified with :func:`certify`, and the two certificates are compared.  They are
    of the same root when the enclosure of one's root lies in the other's box, and of different
    roots when the boxes, or an enclosure and the other box, share no point.

    Parameters
    ----------
    system : bertini.System
        The system both points are approximate solutions of.
    point_a : array_like
        One approximate solution.
    point_b : array_like
        The other.
    initial_precision : int, optional
        As for :func:`certify`.
    max_precision : int, optional
        As for :func:`certify`.
    max_newton_iterations : int, optional
        As for :func:`certify`.

    Returns
    -------
    SameRootCertificate
        ``is_certified_same``, ``is_certified_distinct`` and ``is_undecided``, of which exactly one
        is ``True``, and the two certificates, ``certificate_a`` and ``certificate_b``.

    Notes
    -----
    Both points are roots of ONE system here.  Two points that solve two different systems (a
    critical point of one, a point on a slice of another) are not compared by this function.

    Examples
    --------
    >>> import bertini
    >>> x = bertini.Variable('x')
    >>> system = bertini.System()
    >>> _ = system.add_variable_group(bertini.VariableGroup([x]))
    >>> _ = system.add_function(x**2 - 3)
    >>> bertini.certify_same_root(system, [1.7320508], [1.73205081]).is_certified_same
    True
    >>> bertini.certify_same_root(system, [1.7320508], [-1.7320508]).is_certified_distinct
    True
    """
    certificate_a = certify(system, point_a, initial_precision=initial_precision, max_precision=max_precision,
                            max_newton_iterations=max_newton_iterations)
    certificate_b = certify(system, point_b, initial_precision=initial_precision, max_precision=max_precision,
                            max_newton_iterations=max_newton_iterations)
    if not (isinstance(certificate_a, Certificate) and isinstance(certificate_b, Certificate)):
        raise TypeError("certify_same_root compares two points, each one number per variable")
    return SameRootCertificate(certificate_a, certificate_b)


def distinct_certified_roots(certificates):
    """The certificates of a list that are proved to be of different roots, one per root.

    Goes through the list in order and keeps a certificate when it is certified and proved
    distinct from every one kept so far (:meth:`Certificate.is_certified_distinct_from`).  The certificates
    returned are pairwise proved distinct, so their number is a proved lower bound on the number
    of roots of the system.

    A certificate that is not certified is left out.  So is one that could not be proved distinct
    from one already kept, whether because it is the same root or because the question was not
    settled: the count never claims more than was proved.

    Parameters
    ----------
    certificates : iterable of Certificate
        Certificates from one system, as :func:`certify` returns for a list of points.

    Returns
    -------
    list of Certificate
        Pairwise proved distinct.

    Examples
    --------
    >>> import bertini
    >>> x = bertini.Variable('x')
    >>> system = bertini.System()
    >>> _ = system.add_variable_group(bertini.VariableGroup([x]))
    >>> _ = system.add_function(x**2 - 3)
    >>> certificates = bertini.certify(system, [[1.7], [-1.7], [1.8]])
    >>> len(bertini.distinct_certified_roots(certificates))
    2
    """
    kept = []
    for certificate in certificates:
        if certificate.is_certified and all(certificate.is_certified_distinct_from(other) for other in kept):
            kept.append(certificate)
    return kept
