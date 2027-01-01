# This file is part of Bertini 2.
#
# bertini/_calculus.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# bertini/_calculus.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with bertini/_calculus.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Symbolic calculus over function trees (top-level ``bertini`` helpers)."""

import numpy as _np

from bertini._pybertini import system as _pybsys
from bertini._pybertini import function_tree as _pybft
from bertini._pybertini.function_tree import AbstractNode as _AbstractNode
from bertini import _coefficients

__all__ = ['jacobian', 'determinant', 'minors']


def jacobian(functions, variables):
    """The symbolic Jacobian of ``functions`` with respect to ``variables``.

    ``J[i, j]`` is the partial derivative of ``functions[i]`` with respect to ``variables[j]``,
    returned as a 2-D numpy object array of function-tree nodes -- always 2-D, even for a single
    function, so it is ready to ``numpy.vstack`` onto a coefficient row and ``@`` a vector of
    variables.  This is purely symbolic (it builds expression trees via differentiation); it does
    not evaluate.  For a whole :class:`~bertini.System` use :meth:`bertini.System.jacobian`, which
    is homogenization-aware.

    Parameters
    ----------
    functions : node or iterable of nodes
        A single expression node or a sequence of them (a list or numpy object array).
    variables : iterable of Variable
        The variables to differentiate with respect to (a list, a numpy object array such as
        :func:`bertini.variables`, or a :class:`~bertini.VariableGroup`).

    Examples
    --------
    >>> import bertini as pb                                   # doctest: +SKIP
    >>> x, y, z = pb.Variable('x'), pb.Variable('y'), pb.Variable('z')   # doctest: +SKIP
    >>> J = pb.jacobian([x*y, x - z], [x, y, z])              # doctest: +SKIP
    >>> J.shape                                                # doctest: +SKIP
    (2, 3)
    """
    if isinstance(functions, _AbstractNode):
        functions = [functions]
    else:
        functions = list(functions)
    variables = list(variables)

    rows = _pybsys.symbolic_jacobian(functions, variables)
    arr = _np.array(rows, dtype=object)
    if arr.ndim != 2:   # empty function list collapses to 1-D; restore the (m, n) shape
        arr = arr.reshape(len(functions), len(variables))
    return arr


def _rows_of(matrix, what):
    """``matrix`` as a list of rows, refusing what is not two-dimensional."""
    if isinstance(matrix, _AbstractNode):
        raise TypeError(f"{what} takes a matrix of expressions (a list of rows, or a 2-D numpy "
                        "object array), not a single expression")
    if isinstance(matrix, _np.ndarray) and matrix.ndim != 2:
        raise ValueError(f"{what} takes a 2-D matrix; this array has {matrix.ndim} dimensions")
    # an exact number becomes its exact node, and a float is refused, as everywhere an
    # expression is built (ADR-0105)
    where = f"as an entry of the matrix given to {what}"
    rows = []
    for row in matrix:
        if isinstance(row, _AbstractNode) or not hasattr(row, '__iter__') or isinstance(row, str):
            raise ValueError(f"{what} takes a 2-D matrix, a sequence of rows; one row is {row!r}")
        rows.append([_coefficients._to_symbolic(entry, where) for entry in row])
    return rows


def determinant(matrix):
    """The determinant of a square matrix of expressions, as an expression.

    Built from the expressions themselves, never by evaluating, so every entry is used exactly
    and evaluating the result at any precision computes the determinant at that precision.  The
    expansion is Laplace's, along the row or column with the most literal zeros, with every minor
    computed once, so a dense k x k determinant costs about k 2^(k-1) products rather than k!, and
    sub-minors are shared with every other determinant or minor built from the same entries
    (ADR-0131).

    Parameters
    ----------
    matrix : list of rows, or 2-D numpy object array
        A square matrix of expressions, such as :func:`bertini.jacobian` or
        :meth:`bertini.System.symbolic_jacobian` returns.  An exact number (an ``int``, a
        ``fractions.Fraction``, an exact string) is taken as its exact node; a float is refused.

    Returns
    -------
    node
        The determinant; the integer 0 when the matrix is singular by its pattern of literal
        zeros.

    Examples
    --------
    >>> import bertini
    >>> x, y = bertini.variables(['x', 'y'])
    >>> bertini.determinant([[x, y], [y, x]])
    x**2-y**2
    """
    return _pybft.determinant(_rows_of(matrix, 'determinant'))


def minors(matrix, size):
    """Every ``size`` x ``size`` minor of a matrix of expressions that is not identically zero.

    The minors share every sub-minor they have in common (see :func:`determinant`).  For many
    calls on one matrix, a :class:`bertini.symbolics.MinorExpander` keeps what it has built
    between them.

    Parameters
    ----------
    matrix : list of rows, or 2-D numpy object array
        A matrix of expressions, such as :func:`bertini.jacobian` returns, with exact numbers
        taken as their nodes as in :func:`determinant`.
    size : int
        The size of the minors.

    Returns
    -------
    list of (tuple, tuple, node)
        ``(rows, cols, minor)`` for each minor, row subsets in lexicographic order and column
        subsets in lexicographic order within each.  A minor that is zero by the pattern of
        literal zeros, or whose expansion cancels to the integer 0, is left out.
    """
    return _pybft.minors(_rows_of(matrix, 'minors'), int(size))
