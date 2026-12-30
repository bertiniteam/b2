# This file is part of Bertini 2.
#
# python/bertini/_parameter_homotopy.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/_parameter_homotopy.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/_parameter_homotopy.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""The homotopy between two members of a family: :func:`parameter_homotopy`, and the Python side
of :class:`~bertini.ParameterHomotopy`.

A family is a system with parameters: symbols, slices, or both.  Its parameter homotopy is built
once, and each use gives it a start and a target::

    sliced = F.clone().add(witness_slice, name='L')
    L = sliced.slices.L

    slice_homotopy = bertini.parameter_homotopy(sliced, gamma='random')
    one_path = slice_homotopy.specialize(start={L: witness_slice},
                                         target={L[-1]: another_linear}, gamma=g)
    one_path.system          # a System with a path variable: what a tracker is given
    one_path.moving_parameters()    # moving: row 1 of the slice 'L'
"""

from bertini._pybertini import system as _system
from bertini._pybertini.system import ParameterHomotopy as _ParameterHomotopy

_native = {}


class MovingParameters:
    """What moves along a parameter homotopy, between the start and the target it was given.

    Everything else is held.  It is decided by comparing the values as they were given, exactly.

    Attributes
    ----------
    symbols : list of Variable
        The parameter symbols whose start and target values differ.
    rows_of_slices : dict
        For each slice with a linear form that differs, keyed by the slice (an entry of
        ``family.slices``), the rows that do.
    """

    __slots__ = ('symbols', 'rows_of_slices', '_in_words')

    def __init__(self, symbols, rows_of_slices, in_words):
        """Store what moves.  Made by :meth:`ParameterHomotopy.moving_parameters`.

        Parameters
        ----------
        symbols : list of Variable
            The parameter symbols that move.
        rows_of_slices : dict
            The rows that move, by slice.
        in_words : str
            Both, as a sentence.
        """
        self.symbols = symbols
        self.rows_of_slices = rows_of_slices
        self._in_words = in_words

    def __repr__(self):
        """What moves, in words: ``moving: s; row 1 of the slice 'L'``."""
        return self._in_words


def parameter_homotopy(family, *, gamma=None, projectivize=True):
    """The homotopy between two members of a family.

    It is the family's system with a path variable, in which every parameter runs from a start
    value at t = 1 to a target value at t = 0.  Build it once for a family; give each use its
    start and target with :meth:`~bertini.ParameterHomotopy.specialize`::

        slice_homotopy = bertini.parameter_homotopy(sliced, gamma='none')
        one_path = slice_homotopy.specialize(start={L: witness_slice}, target={L: another_slice})

    The values the family holds play no part, and the family is left as it is.

    Parameters
    ----------
    family : System
        A system with parameters: symbols (``add_parameter``), slices (``add``, ``add_slice``),
        or both.
    gamma : 'none', 'random', or a number
        Which gamma.  It has no default: leaving it out raises.

        ``'none'`` is the straight segment in parameter space, the usual choice between two
        members of one family.  ``'random'`` is a gamma of modulus one that is a value of the
        homotopy, like its start and target: whoever draws it, a solver from its seed, gives it with the
        start and target.  A number pins it; the number 1 is ``'none'``.  Gamma is on what moves: a parameter
        that is held never sees it.

        With a gamma, a parameter symbol with value ``s0`` at the start and ``s1`` at the target
        is ``tau*s0 + (1 - tau)*s1`` along the path, where
        ``tau(t) = gamma*t / (gamma*t + (1 - t))``.  This is equation (6.4), page 104, of Bates,
        Hauenstein, Sommese and Wampler, *Numerically Solving Polynomial Systems with Bertini*
        :cite:`bertinibook`.  A linear form of a slice that moves is
        ``gamma*t*(the form at the start) + (1 - t)*(the form at the target)``.
    projectivize : bool, default True
        Homogenize and patch the family first, on a copy, so that the homotopy is over projective
        coordinates and infinity is an ordinary place a path can reach.  A family that is
        projective already is taken as it is.  It raises when it cannot be done: for a family
        that is not polynomial, or with a block that cannot be homogenized.  Pass False for a
        homotopy over the coordinates the family is given in.

    Returns
    -------
    ParameterHomotopy
        The homotopy, with no start and target yet.

    Raises
    ------
    TypeError
        If ``gamma`` is left out.
    InvalidArgument
        If the family has no parameters, has a parameter that no function mentions, or is a
        homotopy already.
    UnsuitableSystem
        If ``projectivize`` is asked for and cannot be done.
    """
    from bertini.nag_algorithm import _as_gamma, _GAMMA_NOT_SAID
    chosen = _as_gamma(_GAMMA_NOT_SAID if gamma is None else gamma, "parameter_homotopy")
    if not isinstance(projectivize, bool):
        raise TypeError("projectivize is True or False")
    if projectivize:
        return _system.make_parameter_homotopy_projectivized(family, chosen)
    return _system.make_parameter_homotopy_as_given(family, chosen)


def _gamma(self):
    """The gamma the homotopy was built with: ``'none'``, ``'random'``, or the number."""
    chosen = self._gamma
    if chosen.is_none():
        return 'none'
    if chosen.is_random():
        return 'random'
    return chosen.stated_value()


def specialize(self, *, start, target, gamma=None):
    """A copy of this homotopy with a start and a target: one path's worth of homotopy.

    The start gives every parameter of the family a value: each symbol, and each slice whole.
    The target names what moves.  What it does not name is held at its start value, and so is
    what it names with the value it has at the start.  A linear form of a slice is named by
    indexing the slice: ``L[-1]``, ``L[1:]``.  If nothing moves, this raises::

        one_path = slice_homotopy.specialize(start={L: witness_slice}, target={L[-1]: another_linear})
        one_path = slice_homotopy.specialize(start={L: witness_slice}, target={L: another_slice})

    "The same value" is the same number, exactly.  ``Fraction(3, 8)`` and the multiprecision
    number ``0.375`` are one value, and that parameter is held.  ``Fraction(1, 3)`` and one third
    rounded to sixty digits are two numbers, and that parameter moves, by very little:
    :meth:`moving_parameters` will list it.  To hold something, leave it out of the target, or give it
    the very value it has at the start.

    The copy shares the compiled program and has its own values.

    Parameters
    ----------
    start : dict
        A value for every parameter, keyed by the parameters: the family's parameter symbols and
        the entries of its ``slices``.
    target : dict
        The values that differ at the end of the path, keyed the same way, or by rows of a slice.
    gamma : number, optional
        The gamma drawn for a homotopy built with ``gamma='random'``.  Without it such a homotopy
        has its start and target and cannot be evaluated yet.  Refused for a homotopy built any other way.

    Returns
    -------
    ParameterHomotopy
        The copy, with its start and target.
    """
    from bertini._parameters import _values_as_lists
    from bertini._coefficients import _to_symbolic
    if gamma is not None:
        gamma = _to_symbolic(gamma, "as gamma")
    family = self.family
    return _native['specialize'](self, *_values_as_lists(family, start, "start"),
                                 *_values_as_lists(family, target, "target"), gamma)


def moving_parameters(self):
    """What moves between the start and target this homotopy was given: the parameter symbols whose value
    changes, and for each slice the rows that change.  Everything else is held.

    Returns
    -------
    MovingParameters
        The symbols and the rows; it prints as a sentence.
    """
    symbols, rows_of_slices, in_words = _native['moving_parameters'](self)
    return MovingParameters(list(symbols), {handle: list(rows) for handle, rows in rows_of_slices}, in_words)


def _start_parameters(self):
    """Every parameter's value at the start, t = 1, as a dict keyed by the family's parameter
    symbols and slices, as :meth:`System.parameter_values` gives them.  Raises until the homotopy
    has its start and target."""
    return self.start_system.parameter_values()


def _target_parameters(self):
    """Every parameter's value at the target, t = 0: what the target named, and the start's value
    for what it did not; each slice whole.  A dict keyed as :attr:`start_parameters` is.  Raises
    until the homotopy has its start and target."""
    return self.target_system.parameter_values()


def _repr(self):
    """One line: what family, which gamma, which coordinates, and whether it has its start and target."""
    family = self.family
    parts = []
    if len(family.parameters):
        parts.append(f"{len(family.parameters)} parameter symbol" + ("" if len(family.parameters) == 1 else "s"))
    if len(family.slices):
        parts.append(f"{len(family.slices)} slice" + ("" if len(family.slices) == 1 else "s"))
    chosen = self._gamma
    gamma = 'none' if chosen.is_none() else ('random' if chosen.is_random() else 'stated')
    coordinates = 'projectivized' if self.is_projectivized else 'as given'
    moving = str(self.moving_parameters()) if self.has_start_and_target() else 'no start and target yet'
    return f"<parameter homotopy of a family with {' and '.join(parts)}, gamma {gamma}, {coordinates}: {moving}>"


def install():
    """Attach the Python side to the bound ``ParameterHomotopy`` class (idempotent)."""
    if getattr(_ParameterHomotopy, "_b2_parameter_homotopy_installed", False):
        return
    _native['specialize'] = _ParameterHomotopy._specialize
    _native['moving_parameters'] = _ParameterHomotopy._moving_parameters
    _ParameterHomotopy.gamma = property(_gamma, doc=_gamma.__doc__)
    _ParameterHomotopy.specialize = specialize
    _ParameterHomotopy.moving_parameters = moving_parameters
    _ParameterHomotopy.start_parameters = property(_start_parameters, doc=_start_parameters.__doc__)
    _ParameterHomotopy.target_parameters = property(_target_parameters, doc=_target_parameters.__doc__)
    _ParameterHomotopy.__repr__ = _repr
    _ParameterHomotopy._b2_parameter_homotopy_installed = True
