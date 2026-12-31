# ADR-0127: A block that depends on the path variable holds that dependence as nodes

**Status:** Accepted
**Date:** 2026-12-31

## Context

The Cauchy endgame goes around its circles on the homotopy with its path variable substituted, H(x, c + e^w) (ADR-0098), made by `System::SubstitutePathVariable`.  Each kind of block substitutes its own part: a polynomial block replaces t in its functions, and a blend block in its coefficients, which it holds as nodes and compiles into a small program of t alone.

The moving slice of a parameter homotopy (`blocks::MovingLinearFormsBlock`, ADR-0114) did not.  It computed `gamma*t*(row at the start) + (1-t)*(row at the target)` as arithmetic on the number it was given for t, and its time derivative as the constant `gamma*(start) - (target)`.  No substitution could reach that, so `SubstitutePathVariable` threw for it, and the Cauchy endgame could not finish a single path of a parameter homotopy whose slice moves (#694).  The power series endgame and the endgame off never substitute, and finished the same paths.

Three ways out were weighed.  The block could learn the log-polar form, keeping the centre c and computing t = c + e^w itself: that teaches a block about one endgame, and `SubstitutePathVariable`, which takes any expression, would have to recognise one shape of expression or grow a second entry point.  The System could compose time, holding t = phi(w) and multiplying every block's time derivative by phi'(w): that covers every block at once, but adds a concept every operation on a System would have to respect (concatenation, homotopy construction, re-interning, digests, expansion to nodes, printing) to fix one block.  Or the block could hold its dependence on t as expressions, as the blend block already does.

## Decision

**A moving slice holds its weights as expressions in the path variable.**  A moving row is `gamma * p(t) * (row at the start) + q(t) * (row at the target)`, with p(t) = t and q(t) = 1 - t as built by a parameter homotopy.  The block keeps p and q as nodes, with the path variable, in a `PolynomialBlock` whose one variable is t: its values are p and q, and its Jacobian's one column is p' and q'.  The time derivative is `gamma * p' * (start) + q' * (target)`.  `WithPathVariableSubstituted` replaces t in p and q, as the blend block's does in its coefficients, and the new program's Jacobian is the derivative in w, the chain rule included.  The rows' coefficients and gamma stay numbers: a factor on a linear form changes nothing symbolic.

**The rule, for every block:** a block whose functions depend on the path variable holds that dependence as nodes, never as arithmetic on the path variable's value.  Then `SubstitutePathVariable` reaches it, whatever the expression.

The weights are part of the block's identity: its canonical encoding writes the path variable and both weights (`pathvar <name> weights <p> <q>`, in both forms), its decoding reads them back, its archive keeps them, it re-interns them after a load, `ExpandToFunctionTree` uses them, and `Describe` prints them.  A substituted homotopy is a system with a digest of its own.

**Measured** (2026-12-31, one thread, adaptive precision, M3 Max).  A sweep of a family of four dense cubics in five variables with a slice of one linear form, 81 paths from one witness set to 15 random lines, against the parent commit: with the power series endgame the endpoints are bit-identical (their internal coordinates, printed to 40 digits, hash the same), and the median time of a solve is 0.2% to 1.0% higher over three alternating pairs of runs (0.1005 s against 0.1004 s), the cost of running the weights' program at each evaluation.  With the Cauchy endgame the sweep, which threw before, finishes every path (567 of 567, over seven solves).  No numerical result that could be computed before changed, so `BehaviorNumber` did not move; the encoding of a moving slice did change, and `b2sysenc/3`, unreleased, was edited in place.

## Consequences

- Do not compute a moving row's weights, or their derivatives, from the path variable's value inside the block, however much simpler it looks: that is the arithmetic no substitution can reach, and it is what #694 was.
- A new block whose functions depend on the path variable holds that dependence as nodes and substitutes it in `WithPathVariableSubstituted` (or in its functions, as a polynomial block does), and `SubstitutePathVariable` calls it.  Do not make `SubstitutePathVariable` throw for a block that depends on the path variable.
- Do not give a moving slice, or `SubstitutePathVariable`, knowledge of the log-polar form or of any one endgame.
- The encoding of a moving slice includes its weights; a change to how they are written is an encoding change (registry and golden fixture in the same commit, ADR-0061).
- The weights' program runs once for each evaluation of the block, as a blend block's coefficients do.  Do not cache its outputs across evaluations by keeping state outside the program: what a path computes must not depend on what was evaluated before (ADR-0071).
- Gamma stays a number outside the weights.  Moving it into them (as a parameter) is a separate decision, needed only if a substitution ever has to reach gamma.
