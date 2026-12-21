# ADR-0082: The straight-line program and the System evaluate over intervals

**Status:** Accepted
**Date:** 2026-12-21

## Context

Certifying a solution with the Krawczyk operator (#412) needs the values and the Jacobian of a system over a box: sets that contain the value and the Jacobian at every point of the box.  ADR-0075 chose FLINT's Arb for the multiprecision interval types (`real_iv_mp`, `complex_iv_mp`).  This ADR records how the evaluator, built for two point types, took a third number family, and the choices in that a later cleanup could undo without seeing what breaks.

The straight-line program (SLP, ADR-0027) is the sole evaluator of the polynomial path.  Its memory holds one register bank per number type, and it skips the constants-only prologue of the tape when the constants already in memory are valid.  Before this change "valid" was one boolean for double and one precision for "everything else", and many branches asked `!is_same<NumT, complex_dbl>` to mean "multiprecision".  With a third family both become wrong: "not double" is two families.

## Decision

**The SLP gains two register banks, `real_iv_mp` and `complex_iv_mp`, and `SLPProgram::Eval<complex_iv_mp>`.**  The tape, the real and complex tiers (ADR-0034) and the freeze partition are shared with the point types; nothing about the compiled program changes, so no content hash or digest moves.

- **Each number family has its own constants-valid flag** (`frozen_valid_dbl_`, `frozen_valid_mp_precision_`, `frozen_valid_iv_mp_precision_`).  With one flag for both multiprecision families, a `complex_mp` evaluation would mark the interval constants valid at that precision and the next interval evaluation would skip the prologue that computes them, reading constants nobody wrote; the reverse order fails the same way.  `Eval` names its family (`is_dbl`, `is_mp`, `is_interval`) and a `static_assert` refuses a number type that has no flag.
- **The interval constants are filled by the first interval evaluation at each precision**, inside `Eval`, from the exact recipes.  `SetupMemory` and `precision()` do not touch them.  A program that is only ever evaluated at points (every tracked path) pays for empty slots and nothing else, and an adaptive-precision change does no interval work.
- **The interval banks are not archived.**  A loaded memory sizes them and the next interval evaluation fills them.  The Boost archive of an SLP (inside a pickled System) is byte for byte what it was, so archives written before the banks existed still load.
- **A constant encloses, it is not rounded.**  An integer is a point.  A float literal is the point it is stored as, at its authored precision; it is not rounded to the working precision the way the `complex_mp` constant is.  A rational, pi and e are enclosed at the working precision.  The statement an interval evaluation makes is about the system as it is stored.
- **The arithmetic goes through the in-place forms** (`AddInPlace(out, a, b)`, ...), one FLINT call into the result slot.
- **The memory records which number family it was last evaluated in** (`SLPMemory::evaluated_as_`, `IsEvaluatedAs<NumT>()`), and an evaluation or a read of outputs is skipped only when that family is the one asked for.  "Evaluated" alone was enough before, so values asked for in one type after an evaluation in another were the outputs of some earlier evaluation; for an interval type that is an enclosure of the wrong box.  The flag is transient: a loaded memory evaluates again.
- `SLPProgram::HasTranscendentalOperation()` reads the tape for an operation beyond the field operations.  Nothing stores it.  A polynomial-only interval type (the planned double one) will refuse such a program.

**The System evaluates over `complex_iv_mp`** (`Eval`, `Jacobian`, `TimeDerivative` and their in-place forms, the staged point and path value), instantiated explicitly beside the point types (ADR-0014, amended).

- **The forms that take no point check that one is staged in their number type** (`RequireStagedPoint<T>`).  Each number type has its own staged point; with none staged the evaluation read past the end of an empty vector, for every type.  It throws.
- **A block opts in.**  `blocks::EvaluatesOverIntervals<B>` is false unless specialized; it is true for the polynomial block (through its SLP) and the randomization block.  For a block that has not opted in, the System throws "interval evaluation is not yet supported for a ... block" and does not instantiate the block's evaluation for an interval type, so a block needs no interval code until it supports intervals.  A patched system throws the same way.  A homogenized system without a patch evaluates: its functions are polynomials.
- **The randomization block multiplies by an exact interval copy of its master matrix R**, each entry the point the master holds.  The `complex_mp` working copy is R rounded to the working precision; the interval copy is never rounded (setting an interval's precision changes how later operations round, not the value).  The copy is derived, so it is rebuilt after a load and not archived.

**In `interval_mp.hpp`:**

- The in-place forms are `AddInPlace`, `SubtractInPlace`, `MultiplyInPlace`, `DivideInPlace`, `NegateInPlace`.  They were `Add`, `Sub`, `Mul`, `Div`, `Neg`; `Add` is an enumerator of the SLP's unscoped `Operation` enum in the same namespace, and the two cannot coexist once the SLP includes the interval header.
- Namespace-scope `using std::sqrt;` and its kin (`exp`, `log`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `abs`) stand beside the interval overloads.  A function named `cos` declared in namespace `bertini` hides the C library's `::cos(double)` from an unqualified call inside the namespace; `cauchy.hpp` made such a call and stopped compiling when the SLP header began to include the interval header.
- `bertini::IsInterval<T>` (in `num_traits.hpp`, specialized by an interval type's header) is how evaluation code asks whether a number type is an interval.
- The header reaches Eigen through `eigen_extensions.hpp`, never `<Eigen/Core>` directly.  `eigen_extensions.hpp` defines the plugin that makes every Eigen matrix archivable before it includes Eigen; a translation unit that met Eigen first through a bare include could not archive a `System`.
- `ReleaseThreadIntervalCaches()` frees the calling thread's FLINT caches (`flint_cleanup`).  A thread that used the interval types calls it last; nothing calls it from `WorkerThreadPool` yet, because nothing evaluates intervals on a worker.

**In Python** (`python_bindings/src/interval_export.cpp`, `python/bertini/interval/`): the two types are classes and numpy dtypes, and `System.eval` / `eval_jacobian` / `eval_time_derivative` take arrays of `complex_iv_mp`.

- **A refused assignment restores the slot.**  `zeroinit_setitem` (ADR-0006) zeroes a slot before delegating to eigenpy's setitem; when that refused the value (a float, a string, an integer too big) the slot stayed zero behind the exception.  It keeps the slot's bytes and puts them back on failure.  This is in the shared guard, so it holds for `real_mp` and `complex_mp` as well.
- **The numpy registration reuses the mpfr dtypes' hardening** (`eigenpy_interaction.hpp`, ADR-0006): an owned copy from `getitem`, a zeroed slot before `setitem`, the guarded dot product and copyswap, and every ufunc loop writing its output through `slot_write`.  An all-zero slot is a valid interval (an exact zero), so nothing heals on read; what the hardening protects is ownership, because a ball above 128 bits holds its midpoint on the heap and numpy copies slots byte for byte.
- **What an interval refuses is defined, in order to refuse.**  Once its dtype is registered a class inherits from `numpy.generic`, whose `float()`, `complex()`, `int()`, `byteswap`, ordering operators and reflected power reach for casts and loops this dtype does not have; left alone, `a < b` and `2 ** a` recursed until the stack overflowed.  Each is bound to raise `TypeError`.  So is the truth value (numpy's is "not the exact zero", which calls an interval around zero true), and the hash is removed (numpy's goes by identity, so two intervals that compare equal were two members of a set).
- **`==` is bound for every exact type it could meet**: an int, a `real_mp` or `complex_mp`, and the other interval type.  Left to numpy's default, `x == 3` was False for an exact 3 and a real interval was never equal to a complex one.  Against a float or a Python complex it raises.
- **No in-place operators.**  `a += b` rebinds `a`, as for a Python number; bound in place, it changed an object other names shared.
- **Last-resort overloads refuse in a sentence.**  Each constructor arity, `contains`, `contains_interior`, `overlaps`, `identical` and the elementary functions have an overload taking any object, registered first so it is tried last, that raises a `TypeError` naming what is accepted and what was given, in place of Boost.Python's list of C++ signatures.
- **Casts follow exactness and intent.**  Integers, `real_mp` and `complex_mp` cast to an interval safely (a point, exactly), and a real interval to a complex one.  No cast from a float is registered, safe or unsafe: numpy uses any registered cast for an assignment, so with one `a[0] = np.float64(0.1)` stored the binary 0.1 without a word.  A float becomes an interval through the constructor or `box`.  No cast leaves the interval types.  `cast<complex_mp, complex_iv_mp>` is a full specialization because the partial one for `complex_mp` keeps only the real part.
- **The ufuncs are the ones that mean something for a set**: the field operations, `matmul`, `square`, `conjugate`, `absolute`, `isfinite`, and `equal` / `not_equal` with the scalar meaning (certainly equal).  No ordering loop.
- **The interval overloads of `System.eval` are registered before the point overloads**, so Boost.Python tries them last and an array of numbers reaches the overload it always did.

## Consequences

- Do not merge the constants-valid flags, and do not write `!is_same<NumT, complex_dbl>` to mean multiprecision in the SLP.  The tests `a_multiprecision_evaluation_does_not_mark_the_interval_constants_valid` and its reverse hold this.
- Do not fill the interval constants in `SetupMemory` or `precision()`: that puts interval work on every adaptive-precision change of every tracked path.
- Do not add the interval banks to the SLP's archive, and do not archive the randomization block's interval copy.  Both change the archive format for state that is rebuilt on demand.
- Do not round a float literal or an entry of R to the working precision for an interval evaluation.  The tests `a_float_literal_is_the_point_it_is_stored_as_not_rounded_to_the_working_precision` and `the_interval_randomization_matrix_is_the_stored_one_not_a_rounded_copy` hold this.
- Do not remove the `using std::...` declarations from `interval_mp.hpp` as unused: the break shows up in other headers, not in that one.
- A block that gains interval evaluation specializes `EvaluatesOverIntervals` and must then compile and enclose for an interval type in all three entry points; its working coefficients need an exact interval copy, as the randomization block has.
- A second interval type (the double one) needs its own register banks, its own constants-valid flag and its own branch where `Eval` names families; the `static_assert` in `Eval` is where the compiler says so.
- Evaluating over intervals at a precision other than the one the memory holds goes through `precision()`, which re-rounds every multiprecision slot.  That is the existing cost of a precision change, paid by an evaluation that did not need it; it is not on any hot path.
- The patch, and the linear-forms, products-of-linears and blend blocks, do not evaluate over intervals yet.
- Do not remove the refusing `__float__`, `__complex__`, `__int__`, `byteswap`, `__lt__`, `__le__`, `__gt__`, `__ge__`, `__rpow__`, `__bool__`, the `None` hash or the last-resort overloads from the Python classes as dead code, and give a further interval type the same set.  `python/test/interval/interval_edge_test.py` holds each.
- Do not register a cast from an interval dtype to a point dtype, and do not register a cast from a float to an interval dtype, even an unsafe one.
- Do not reduce `IsEvaluatedAs<NumT>()` to `is_evaluated_`, and do not drop `RequireStagedPoint`.  The tests `a_multiprecision_evaluation_does_not_pass_for_an_interval_one`, its mirror, and `evaluating_with_no_point_staged_throws_for_every_number_type` hold these; each failed (the last with a segmentation fault) before the change.
- Do not include `<Eigen/Core>` in a core header; include `eigen_extensions.hpp`.
- Do not move the interval `eval` overloads after the point ones.
