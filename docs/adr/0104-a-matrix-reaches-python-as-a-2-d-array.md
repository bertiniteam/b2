# ADR-0104: A matrix reaches Python as a 2-D array, whatever its size

**Status:** Accepted
**Date:** 2026-12-24

## Context

eigenpy's Eigen-to-numpy converter (`eigen_to_py_impl_matrix::convert` in
`eigenpy/eigen-to-python.hpp`, the same in 3.13 and 4.0) hands numpy a **1-D array whenever a
matrix has exactly one row or exactly one column**; a 1 x 1 matrix stays 2-D.  ADR-0033 measured
the rule and found no switch for it.  So the shape of a returned matrix depended on the size of
the problem: `eval_jacobian` of one function in three variables and of three functions in one
variable both had shape `(3,)`, indistinguishable, and code that indexed `J[i, j]` worked for
every system but the smallest (#566).  `np.atleast_2d`, the usual workaround, gets the column
case wrong (it returns the transpose).  ADR-0033 made the slice's coefficient matrix 2-D in its
Python accessor and left `eval_jacobian` and the randomization matrix as future retrofits; Python
wrappers in `random`, `tracking` and tests reshaped results one at a time.

The rule cannot be fixed at each call site without missing some, and it cannot be switched off.
But the converter is small: one function that chooses a shape and calls eigenpy's
`NumpyAllocator<MatType>::allocate` and `NumpyType::make`, which do the dtype, the copy into the
array and the memory.

## Decision

- **b2 converts matrices to numpy itself**: `MatrixToNumpy<MatType>`
  (`python_bindings/include/matrix_to_numpy.hpp`) is eigenpy's function with the collapsing
  branch removed.  A type that is a matrix at compile time becomes an array of shape
  `(rows, cols)`; a vector (`Vec<T>`) one of shape `(size,)`.  Allocation and copying stay
  eigenpy's.
- **Multiprecision and interval scalars** (`complex_mp`, `real_mp`, `complex_iv_mp`,
  `real_iv_mp`): b2 registers their converters itself, so it registers `MatrixToNumpy` for
  `Mat<T>` (`RegisterMatrixToNumpy<T>()`) where it registered eigenpy's.  It must come before
  `eigenpy::exposeType<T>()`, which skips a type already registered.  Every such matrix, from any
  binding, reaches Python 2-D.
- **`complex128` and `float64`**: eigenpy registers these converters when it starts, and
  Boost.Python keeps the first registration.  Each binding that returns such a matrix says so:
  `return_value_policy<MatrixAsArray>()`.  Today these are the three double `eval_jacobian`
  overloads and `PathDataCollector`'s `points`, `tangents` and `diagnostics`.
- **We do not overwrite eigenpy's registry entry** for the double types.  It is one line, but the
  registry belongs to Boost.Python, which a source build (conda, Homebrew) shares with every other
  eigenpy module in the process: importing bertini would change what they return.
- A decomposition's `solve` keeps numpy's convention.  eigenpy binds it for a matrix right-hand
  side, and a 1-D `b` arrives as one column, so the solution would now come back `(n, 1)`;
  `bertini.linalg` wraps `solve` on the eight multiprecision decomposition classes to return
  `(n,)` for a 1-D `b`.

## Consequences

- **A new binding that returns a `complex128` or `float64` matrix takes
  `return_value_policy<MatrixAsArray>()`**, or it returns a 1-D array for one row or one column.
  A new scalar type whose converters b2 registers uses `RegisterMatrixToNumpy<T>()`, not
  `eigenpy::EigenToPyConverter<Mat<T>>`.
- Do not go back to eigenpy's converter for b2's own types, do not replace the policy by a global
  overwrite of eigenpy's registration, and do not reshape returned matrices in Python wrappers to
  undo a collapse that no longer happens.  ADR-0033's slice accessor still reshapes: that is its
  own contract, kept whatever the binding library does.
- The input side is unchanged: eigenpy takes a one-column array (and a 1 x 1 array) for a vector
  argument, so where a binding has both a vector and a matrix overload, such a matrix may come
  back as a vector.  `bertini.interval.precision` reshapes to the input's shape for that reason.
- This changed what existing calls return (a `(3,)` Jacobian became `(1, 3)` or `(3, 1)`).  Code
  that used `np.atleast_2d` keeps working, and its one-variable case becomes right.
- The converter copies a few lines of eigenpy's.  If eigenpy changes `NumpyAllocator` or
  `NumpyType::make`, b2's build breaks there, visibly, rather than silently changing shape.
