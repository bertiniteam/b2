# ADR-0131: A determinant of nodes is Laplace expansion with a memo, and a submatrix is expanded by its own entries alone

**Status:** Accepted
**Date:** 2027-01-01

## Context

Critical-point systems take the determinant of a Jacobian stacked with projection rows, and isosingular deflation appends the (r+1)-minors of a symbolic Jacobian (#496).  Both were built in Python, in b2-addons' `b2tools/determinant.py`, from b2's nodes; the core had no determinant.  A determinant has to be an expression, not a number: the entries are used exactly, the result evaluates at any precision and over intervals, and differentiating it gives the Jacobian Newton needs.

The expanded polynomial of a k x k determinant has k! terms.  The ways to build something smaller:

- **Laplace expansion with every minor computed once.**  Expanding along the first remaining row, a dense k x k determinant uses the 2^k - 1 minors on the last j rows and any j columns, and k 2^(k-1) - k products: 127 minors and 441 products at k = 7, against 5040 terms.  All the k x k minors of one matrix share their sub-minors too, which is what deflation asks for.
- **Division-free methods of polynomial size** (Berkowitz, Mahajan-Vinay, about k^4 operations).  They overtake Laplace with a memo near k = 12, and they share nothing between the minors of one matrix.
- **Elimination (Gauss, Bareiss).**  Bareiss's divisions are exact only in polynomial arithmetic, which the node algebra does not do, so as nodes they are division nodes, by leading principal minors.  Those vanish at exactly the singular points where deflation evaluates: 0/0.

Measured on b2-real's decompositions of Boy's surface and buggle (seed 1042), the largest expansion was all 6 x 6 minors of a 13 x 6 Jacobian: 5240 minors, 0.28 s.  All 559 deflation stages of Boy's surface spent 3.6 s building minors.  The limits the decompositions hit were on how many minors a stage appends (100,233 candidate 2 x 2 minors of a 259 x 3 Jacobian in buggle), not on building one.

## Decision

- **The core builds determinants and minors by Laplace expansion, each minor once** (`node::MinorExpander`, `node::Determinant`, `node::Minors` in `function_tree/determinant.hpp`; `bertini.determinant`, `bertini.minors` and `bertini.symbolics.MinorExpander`).  A minor is expanded along the row or column of its submatrix with the most literal zeros (rows first on a tie, the first such), and zero entries and zero sub-minors are skipped.  The result is made of ordinary sums and products, built by `SimplifiedSum` and `SimplifiedMult`: a cofactor's sign is the sum's flag, not a negation node, and exact constants fold.
- **How a submatrix is expanded depends on its own entries alone**: which of them are literal zeros, and their order; never its indices in a larger matrix, nor which minor reached it.  So hash consing makes one node of a sub-minor that two computations share: the minors of one matrix, the minors on a Jacobian's old rows after a deflation stage appends rows, or what two expanders build.  The expander's memo (keyed by the row and column indices) saves building it again; sharing does not depend on the memo.
- A minor that is zero by the pattern of zeros is the literal zero, built from nothing, and `MinorsOfSize` leaves out every minor that is a literal zero, including one whose expansion cancels (`x*y - y*x`).
- No new node type.  A `Determinant` node (operands the k^2 entries, derivative by Jacobi's formula from the cofactors, a canonical encoding and printed form of k^2 entries instead of an expansion) is wanted for a later version; it would change the system encoding.
- Which minors deflation appends, their degree normalization, and the test for minors that are identically zero stay with deflation (b2-addons), outside this decision.

## Consequences

- Do not choose the line to expand along by a submatrix's indices in the whole matrix, or by which minor asked for it: the same submatrix would then be expanded two ways, as two different nodes, and sub-minors would stop being shared across matrices and deflation stages.  `a_submatrix_is_the_same_node_wherever_it_sits` and `appending_rows_keeps_every_minor_of_the_old_ones` guard it.
- Do not build a determinant by elimination with division nodes (Gauss, Bareiss): they divide by minors that vanish at the singular points deflation evaluates at.  If large dense determinants (k above about 12) are ever needed, the polynomial-size method is a division-free one (Berkowitz), beside this one.
- Do not build a cofactor's sign as a negation node, or a sum of terms by nesting binary sums: one sum with its flags has fewer nodes.
- The memo holds every minor an expander built until the expander is dropped; the nodes themselves are kept alive by the expressions that use them, and the intern table holds them weakly.
- Differentiating a determinant differentiates the expansion, one derivative node per sub-minor per variable.  When that is the cost, the `Determinant` node type with Jacobi's formula is the remedy, not a different expansion.
