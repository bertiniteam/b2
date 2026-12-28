# This file is part of Bertini 2.
#
# python/bertini/_system_ops.py is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# python/bertini/_system_ops.py is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with python/bertini/_system_ops.py.  If not, see <http://www.gnu.org/licenses/>.
#
#  Copyright(C) Bertini2 Development Team
#
#  See <http://www.gnu.org/licenses/> for a copy of the license,
#  as well as COPYING.  Bertini2 is provided with permitted
#  additional terms in the b2/licenses/ directory.

"""Friendly System-building methods, attached to the bound ``System`` class.

These are the everyday ways to add blocks of conditions to a :class:`~bertini.System`: pass numpy
arrays / lists of expressions or exact coefficient matrices and they do the flattening, exact-value
coercion, and homogenization-aware block construction, delegating to the low-level C++ methods
(``add_function``, ``add_linear_forms_block``, ``add_products_of_linears_block``, ``randomize``).

They replace the old free functions in ``bertini.linalg`` (now a deprecated shim).  ``install``
captures the native ``randomize`` before overriding it, so the friendly ``randomize`` (which accepts
an optional coefficient matrix) can still reach the C++ implementation without recursing.
"""

import numpy as np

from bertini import multiprec as _mp
from bertini._coefficients import _exact_to_mpfr, _coerce_mpfr_matrix
from bertini._pybertini.function_tree import AbstractNode as _AbstractNode

_native = {}


def _as_function_node(e, index=None):
    """Return ``e`` if it is a function-tree node, else raise a targeted ``TypeError``.

    Special-cases a SymPy expression -- the common mistake -- by pointing at
    :func:`bertini.sympy_bridge.from_sympy`, instead of letting the raw Boost.Python
    ``add_function`` signature error (which mentions SymPy internals such as ``Add``) surface.
    Detection is by module name, so SymPy need not be importable.
    """
    if isinstance(e, _AbstractNode):
        return e
    where = "the expression" if index is None else f"expression {index}"
    if type(e).__module__.split('.', 1)[0] == 'sympy':
        raise TypeError(
            f"{where} is a SymPy {type(e).__name__}, not a bertini function-tree node.  "
            "bertini does not accept SymPy objects directly (a SymPy float would silently cap the "
            "precision of the arbitrary-precision function tree).  Convert it first with "
            "bertini.sympy_bridge.from_sympy(expr) -- passing your bertini Variables -- and add the "
            "result."
        )
    raise TypeError(
        f"{where} is a {type(e).__name__}, not a function-tree node; "
        "did a coefficient fail to combine with a variable (or a whole expression get built)?"
    )


def _block_name(name):
    """A block's name as the native adds take it: the empty string for none."""
    if name is None:
        return ''
    if not isinstance(name, str) or not name:
        raise TypeError("a block's name is a non-empty string; leave name out for a block with no name")
    return name


def add_function(self, expression):
    """Add a single expression as a function to the system.  Returns the system.

    A thin guard over the native ``add_function`` that turns the common mistakes into a clear
    message -- most usefully, passing a SymPy expression instead of a bertini node (convert with
    :func:`bertini.sympy_bridge.from_sympy` first).
    """
    _native['add_function'](self, _as_function_node(expression))
    return self


def add_path_variable(self, path_variable):
    """Give a variable the path-variable role in this system.  Returns the system.

    Parameters
    ----------
    path_variable : Variable
        The variable the system's functions use as the path variable.
    """
    _native['add_path_variable'](self, path_variable)
    return self


def add_hom_variable_group(self, group):
    """Add a projective (homogeneous) variable group to the system.  Returns the system.

    Parameters
    ----------
    group : VariableGroup
        The variables of the projective space, its homogeneous coordinates.
    """
    _native['add_hom_variable_group'](self, group)
    return self


def add_functions(self, expressions):
    """Add a vector/array of expressions as individual functions.  Returns the system.

    ``expressions`` may be a numpy object array, a (possibly nested) list, or a single
    expression node::

        sys.add_functions(A @ x - lam * x)
    """
    if isinstance(expressions, _AbstractNode):
        expressions = [expressions]
    flat = np.array(expressions, dtype=object).reshape(-1)
    for i in range(flat.size):
        _native['add_function'](self, _as_function_node(flat[i], i))
    return self


def add_linear_forms(self, coefficients, *, name=None):
    """Add an affine-linear-forms block f(x) = M [x;1] (one LinearFormsBlock).

    ``coefficients`` is an (m x num_vars+1) array/list of EXACT values -- one row per function,
    the trailing column being each form's constant term.  Python floats are refused.  ``name``
    names the block; a block has a name only when given one.  Returns self.
    """
    rows = [list(r) for r in coefficients]
    if not rows:
        raise ValueError("coefficients must have at least one row")
    ncol = len(rows[0])
    M = np.empty((len(rows), ncol), dtype=_mp.complex_mp)
    for i, row in enumerate(rows):
        if len(row) != ncol:
            raise ValueError("coefficient matrix is ragged (rows of differing length)")
        for j, entry in enumerate(row):
            M[i, j] = _exact_to_mpfr(entry)
    self.add_linear_forms_block(ncol - 1, M, _block_name(name))
    return self


def add_linear(self, A, x, b=None, *, name=None):
    """Add the linear conditions ``A @ x + b == 0`` as one LinearFormsBlock.

    ``A`` is an exact (m x n) coefficient matrix; ``x`` a length-n vector of the system's variables
    (each already in a variable group); ``b`` an optional length-m exact constant vector (default
    zero).  Coefficients must be exact.  ``name`` names the block; a block has a name only when
    given one.  Returns self.  Homogenization-aware.
    """
    rows = [list(r) for r in A]
    if not rows:
        raise ValueError("A must have at least one row")
    m = len(rows)
    n = len(rows[0])
    xs = list(x)
    if len(xs) != n:
        raise ValueError(f"A has {n} columns but x has {len(xs)} variables")
    if b is not None:
        b = list(b)
        if len(b) != m:
            raise ValueError(f"b has length {len(b)} but A has {m} rows")

    ordering = list(self.variable_ordering())
    col_of = {v.name: i for i, v in enumerate(ordering)}
    num_vars = len(ordering)

    M = np.zeros((m, num_vars + 1), dtype=_mp.complex_mp)
    for i in range(m):
        if len(rows[i]) != n:
            raise ValueError("A is ragged (rows of differing length)")
        for j in range(n):
            variable_name = xs[j].name
            if variable_name not in col_of:
                raise ValueError(
                    f"variable {variable_name!r} is not in the system's variable ordering; "
                    "add its variable group before calling add_linear"
                )
            M[i, col_of[variable_name]] = _exact_to_mpfr(rows[i][j])
        if b is not None:
            M[i, num_vars] = _exact_to_mpfr(b[i])

    self.add_linear_forms_block(num_vars, M, _block_name(name))
    return self


def add_products_of_linears(self, factors, *, name=None):
    """Add a products-of-linear-forms block: f_i(x) = prod_r ( c_{i,r} . [x;1] ).

    ``factors`` is a list with one entry per function; entry i is an exact (k_i x num_vars+1)
    matrix (one row per linear factor, trailing column the factor's constant).  A product of k
    factors is one function of degree k.  Coefficients must be exact.  ``name`` names the block;
    a block has a name only when given one.  Returns self.
    """
    mats = []
    ncol = None
    for fi, factor_matrix in enumerate(factors):
        rows = [list(r) for r in factor_matrix]
        if not rows:
            raise ValueError(f"function {fi} has no linear factors")
        if ncol is None:
            ncol = len(rows[0])
        M = np.empty((len(rows), ncol), dtype=_mp.complex_mp)
        for i, row in enumerate(rows):
            if len(row) != ncol:
                raise ValueError("products-of-linears coefficient matrices are ragged: every factor "
                                 "row across every function must have num_vars+1 columns")
            for j, entry in enumerate(row):
                M[i, j] = _exact_to_mpfr(entry)
        mats.append(M)
    if ncol is None:
        raise ValueError("factors must contain at least one function")
    self.add_products_of_linears_block(ncol - 1, mats, _block_name(name))
    return self


def randomize(self, matrix=None, *, codimension=None):
    """Randomize a System, returning a NEW system (the original is not mutated).

    With no arguments, an overdetermined System is squared down to its affine dimension.  Pass
    ``codimension`` to instead randomize down to a chosen number of functions
    (``sys.randomize(codimension=1)`` yields a single function); it must be a positive integer
    strictly less than the number of natural functions (randomization must reduce the count).
    Alternatively pass ``matrix``, an exact coefficient matrix R (one row per randomized function,
    one column per natural function); its coefficients must be exact.  ``codimension`` and
    ``matrix`` are mutually exclusive.
    """
    if codimension is not None and matrix is not None:
        raise ValueError("randomize: pass either a codimension or a matrix, not both")
    if codimension is not None:
        if isinstance(codimension, bool) or not isinstance(codimension, int):
            raise TypeError("randomize: codimension must be an int")
        if codimension < 1:
            raise ValueError("randomize: codimension must be a positive integer")
        return _native['randomize'](self, codimension)
    if matrix is None:
        return _native['randomize'](self)
    rows = [list(r) for r in matrix]
    if not rows:
        raise ValueError("randomization matrix must have at least one row")
    ncol = len(rows[0])
    M = np.empty((len(rows), ncol), dtype=_mp.complex_mp)
    for i, row in enumerate(rows):
        if len(row) != ncol:
            raise ValueError("randomization matrix is ragged (rows of differing length)")
        for j, entry in enumerate(row):
            M[i, j] = _exact_to_mpfr(entry)
    return _native['randomize'](self, M)


def add_slices_as_products(self, slices, *, name=None):
    """Add one products-of-linears function per slice (the regeneration bridge).

    Each :class:`Slice` becomes a single function that is the product of its linear forms.  Slice
    coefficient columns must follow the system's variable ordering.  ``name`` names the block.
    Returns self.
    """
    factors = [np.asarray(s.coefficients()) for s in slices]
    return add_products_of_linears(self, factors, name=name)


def add_variable_group(self, *variables):
    """Add an affine variable group -- accepts several forms, unambiguously (issue #293).

    All of these work (a single :class:`Variable`, a :class:`VariableGroup`, and a ``list`` are
    mutually distinguishable, so there is no ambiguity)::

        sys.add_variable_group(x, y, z)                     # loose variables
        sys.add_variable_group([x, y, z])                  # a list
        sys.add_variable_group(x)                           # one variable -> a one-variable group
        sys.add_variable_group(bertini.VariableGroup([x, y, z]))   # the explicit form

    Returns ``self``.
    """
    from bertini._pybertini.container import VariableGroup as _VariableGroup
    from bertini._pybertini.function_tree.symbol import Variable as _Variable

    if len(variables) == 1:
        obj = variables[0]
        if isinstance(obj, _VariableGroup):
            vg = obj
        elif isinstance(obj, _Variable):
            vg = _VariableGroup([obj])
        elif isinstance(obj, (list, tuple, np.ndarray)):
            elts = list(obj)
            if not elts or not all(isinstance(v, _Variable) for v in elts):
                raise TypeError("add_variable_group([...]): the list must be non-empty and hold only Variables")
            vg = _VariableGroup(elts)
        else:
            raise TypeError(
                f"add_variable_group does not know how to make a variable group from a "
                f"{type(obj).__name__}; pass a VariableGroup, a list of Variables, or loose Variables")
    else:
        if not variables:
            raise TypeError("add_variable_group() needs at least one variable")
        if not all(isinstance(v, _Variable) for v in variables):
            raise TypeError(
                "add_variable_group(x, y, z): every positional argument must be a Variable; to add a "
                "VariableGroup or a list, pass it as the single argument")
        vg = _VariableGroup(list(variables))

    _native['add_variable_group'](self, vg)
    return self


def clone(self):
    """A copy of this System, ready to extend (issue #296).

    Shares the immutable node DAG (variables, functions, subexpressions) with the original but gets its
    own evaluation memory, so its variables line up with the original's (clone a set-up system, give the
    clone different functions, concatenate the two).  The copy is unsealed and independently mutable;
    adding/removing functions on one does not affect the other.  ``copy.deepcopy`` and ``pickle`` give
    a copy that combines with the original just as well; they go through an archive, which a clone
    does not need to.
    """
    from bertini.system import clone as _clone
    return _clone(self)


def install(System):
    """Attach the friendly methods to the bound ``System`` class (idempotent).

    Captures the native ``randomize`` / ``add_variable_group`` first so the friendly overrides can
    still reach them.
    """
    if getattr(System, "_b2_system_ops_installed", False):
        return
    _native['randomize'] = System.randomize
    _native['add_variable_group'] = System.add_variable_group
    _native['add_function'] = System.add_function
    _native['add_path_variable'] = System.add_path_variable
    _native['add_hom_variable_group'] = System.add_hom_variable_group
    System.add_function = add_function
    System.add_path_variable = add_path_variable
    System.add_hom_variable_group = add_hom_variable_group
    System.add_functions = add_functions
    System.add_variable_group = add_variable_group
    System.clone = clone
    System.add_linear_forms = add_linear_forms
    System.add_linear = add_linear
    System.add_products_of_linears = add_products_of_linears
    System.randomize = randomize
    System.add_slices_as_products = add_slices_as_products
    System._b2_system_ops_installed = True
