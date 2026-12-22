# ADR-0083: The Krawczyk test checks the two conditions of the cited theorem, and reports three verdicts

**Status:** Accepted
**Date:** 2026-12-22

## Context

#412 asks for certificates: a proof that a box holds exactly one root of a system.  ADR-0075 and ADR-0082 gave b2 interval arithmetic and interval evaluation of a system; this ADR records the test built on them, `algorithm::Krawczyk` in `core/include/bertini2/nag_algorithms/krawczyk.hpp`, and the choices in it that look like they could be simplified and cannot.

The reference is P. Breiding, K. Rose and S. Timme, "Certifying zeros of polynomial systems using interval arithmetic", arXiv:2011.05000.  A certificate is only worth what its theorem says, so the test is that paper's statements and nothing derived by us.

The trap: the Krawczyk test everyone remembers is the real one, "if K(X) lies in the interior of X, then X holds exactly one root".  That is a statement about real interval vectors.  b2's boxes are complex rectangles, and the paper's theorem for them is different.

## Decision

- **A unique root is certified by Theorem 3.6, both conditions:** `K(X) ⊆ X`, and `sqrt(2) * ||1 - Y JF(X)||_inf < 1`, the norm being the largest row sum of the largest moduli of the entries (Definition 3.2).  Containment is plain containment, edges allowed; it is not containment in the interior, and it is not sufficient without the norm condition.
- **The norm condition is also what makes Y invertible**, which the theorem requires and nothing else checks: `||1 - YB|| < 1` for every point matrix `B` in the Jacobian's enclosure makes `YB` invertible.  The same argument at the root makes the root regular.
- **"No root" is certified by Lemma 6.1, part 2:** every root of the system in `X` is in `K(X)`, so if the two share no point `X` has none.  This is a third verdict, beside UniqueRoot and Undecided.  It needs the center in the box and nothing of `Y`.
- **A center outside the box throws.**  Both statements are proved for a center in the box; with one outside, the returned box would mean nothing.
- **`Y` and the center are not rigorous and need not be.**  The convenience overload takes the exact midpoint and inverts the Jacobian there with the point LU (`linalg::PartialPivLU`), at the precision of the box.  Only the enclosures of `F(c)` and of the Jacobian over `X`, and the arithmetic after them, carry the proof.
- **The arithmetic of the operator is written as loops**, one interval operation after another, and not as Eigen matrix products.  What is computed is then the expression of Definition 3.3 and no library's rearrangement of it.  (Any order of interval operations encloses; this is about being able to read the proof off the code.)
- **Anything not finite is Undecided**: a box, a center, an entry of `Y`, a value.  A box that is not finite is refused before any containment question is asked of it.
- **A system that applies a function with a branch cut to its variables is refused.**  The theorem is about a differentiable `F`.  A logarithm, a square root, a power with a non-integer exponent and the inverse trigonometric functions jump across their cuts, and Arb encloses them over a box that crosses a cut with a finite box holding both sides, with a finite derivative enclosure too (`1/x` for the logarithm).  Nothing in the enclosures reports the jump, and the two conditions can hold: for `log x = i(pi + 0.001)`, which has no solution on the principal branch, a box around `-1` satisfies them.  `SLPProgram::HasBranchCutOperation` reads the live segment of the tape for `Power`, `Log`, `Sqrt`, `Asin`, `Acos`, `Atan`; each block and `System::HasBranchCutOperation` pass it up; `Krawczyk` throws.  Such an operation on constants alone (the frozen prologue: `sqrt(2) * x`) does not count.  Poles need no such guard: over a box holding a pole a quotient or a tangent has an enclosure that is not finite, and the verdict is Undecided.
- **Core tests one box.**  Choosing, inflating and shrinking boxes is the caller's work.
- **Refused:** a system that is not square, one with a path variable, one with no variables, and (by the evaluation) one that does not evaluate over intervals.
- **Python:** `bertini.interval.krawczyk` returns a `KrawczykResult`; `KrawczykVerdict` is the enumeration.

## Consequences

- Do not replace the two conditions by "the image is in the interior of the box".  That is the real theorem; for complex rectangles the reference proves uniqueness from the norm condition (the factor `sqrt(2)` comes from bounding a complex number by its real and imaginary parts, Lemma 6.1).  The tests `containment_alone_does_not_certify`, `the_norm_is_the_largest_row_sum`, `a_row_sum_adds_the_moduli_of_all_its_entries` and `the_norm_counts_imaginary_parts` each have the image inside the box and a norm that refuses.
- Do not drop the factor `sqrt(2)`, take the norm of the first row, of the largest entry, or of real parts.  Each was tried as a deliberate break and each fails a named test.
- Do not conclude that two certified boxes hold the same root because they overlap.  What is proved: boxes that share no point hold different roots; if the image of one lies in the other, the same root; if the image of one and the other share no point, different roots.
- Do not report "at least one root" from containment alone: Theorem 3.6, part 1, needs an invertible `Y`, which is established only by the norm condition.
- Do not accept a center outside the box "because the formula still evaluates".
- Do not lift the branch-cut refusal because the enclosures are finite and the tests pass: `the_false_certificate_the_refusal_prevents` is a box that certifies a root that does not exist once the refusal is removed.  The way to admit these functions is to detect, during the interval evaluation, that an operand box of such an operation meets its cut, and to refuse the certificate then; until that exists the refusal is by the system's operations.  A new SLP operation with a branch cut, or one that is not holomorphic at all (a modulus, a conjugate), must join `HasBranchCutOperation`'s mask, and a new block type must answer `HasBranchCutOperation`.
- Do not compute `Y` in interval arithmetic or pivot on intervals (ADR-0075); a poor `Y` costs a certificate, never a wrong one.
- A certificate for a system squared by randomization is about `R F`, whose roots need not be roots of `F`.  That is the caller's to handle.
- A singular root is never certified, by the theorem; certify it as a regular root of a deflated system.
- The test restores the default multiprecision precision and the thread's on exit, on every way out, because an evaluation at the precision of the box moves both.  Do not drop the guard: from Python, a test of a 70-digit box would leave `bertini.default_precision()` at 70.
- When the double interval type arrives (the plan's next phase), `Krawczyk` is already a template over the interval type: it needs `mid`, `abs`, `upper`, `contains`, `overlaps`, `is_finite`, `sqrt` of a real interval, and `Precision` for the new type, and the point LU for its point type.
