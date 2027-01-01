# ADR-0131: A determinant of nodes is Laplace expansion with a memo, and a submatrix is expanded by its own entries alone

**Status:** Accepted
**Date:** 2027-01-01

## Context

Critical-point systems take the determinant of a Jacobian stacked with projection rows, and isosingular deflation appends the (r+1)-minors of a symbolic Jacobian [HW13] (#496).  Both were built in Python, in b2-addons' `b2tools/determinant.py`, from b2's nodes; the core had no determinant.  A determinant has to be an expression, not a number: the entries are used exactly, the result evaluates at any precision and over intervals, and differentiating it gives the Jacobian Newton needs.

The expanded polynomial of a k x k determinant has k! terms, one for each permutation.  The ways to build something smaller:

- **Laplace expansion** [Shi77, §1.8], **with every minor computed once.**  Expanding along the first remaining row, a dense k x k determinant uses the 2^k - 1 minors on the last j rows and any j columns, and k 2^(k-1) - k products: 127 minors and 441 products at k = 7, against 5040 terms.  (These counts are ours, from the recursion; the test `a_dense_determinant_shares_its_minors` pins them.)  All the k x k minors of one matrix share their sub-minors too, which is what deflation asks for.
- **Division-free methods with a polynomial number of operations**: Berkowitz's [Ber84], from the characteristic polynomials of nested submatrices, and Mahajan and Vinay's combinatorial one [MV97], both over any commutative ring.  Their cost grows polynomially in k where a memoized Laplace expansion grows like k 2^k, so for large enough dense matrices they win; we have not measured where the two cross, and at the sizes deflation reaches (k <= 7 in the runs below) the memoized expansion is small.  They also share nothing between the different minors of one matrix.
- **Elimination** (Gauss, Bareiss [Bar68]).  The entries produced by eliminating with an invertible leading k x k block E are bordered minors divided by det E [BS83, eq. (5)], and Bareiss's fraction-free elimination divides exactly by the previous pivot, a leading principal minor, by Sylvester's identity [Bar68; BS83, eq. (8)].  Those divisions are exact only in polynomial arithmetic, which the node algebra does not do, so as nodes they are division nodes, and their divisors are minors that vanish at exactly the singular points where deflation evaluates: 0/0.

Measured on b2-real's decompositions of Boy's surface and buggle (seed 1042, 8 threads, with b2-tools' Python expander), the largest expansion was all 6 x 6 minors of a 13 x 6 Jacobian: 5240 minors, 0.28 s.  All 559 deflation stages of Boy's surface spent 3.6 s building minors, of a 70 s decomposition.  The limits the decompositions hit were on how many minors a stage appends (100,233 candidate 2 x 2 minors of a 259 x 3 Jacobian in buggle), not on building one.

## Decision

- **The core builds determinants and minors by Laplace expansion, each minor once** (`node::MinorExpander`, `node::Determinant`, `node::Minors` in `function_tree/determinant.hpp`; `bertini.determinant`, `bertini.minors` and `bertini.symbolics.MinorExpander`).  A minor is expanded along the row or column of its submatrix with the most literal zeros (rows first on a tie, the first such), and zero entries and zero sub-minors are skipped.  The result is made of ordinary sums and products, built by `SimplifiedSum` and `SimplifiedMult`: a cofactor's sign is the sum's flag, not a negation node, and exact constants fold.
- **How a submatrix is expanded depends on its own entries alone**: which of them are literal zeros, and their order; never its indices in a larger matrix, nor which minor reached it.  So hash consing makes one node of a sub-minor that two computations share: the minors of one matrix, the minors on a Jacobian's old rows after a deflation stage appends rows, or what two expanders build.  The expander's memo (keyed by the row and column indices) saves building it again; sharing does not depend on the memo.
- A minor that is zero by the pattern of zeros is the literal zero, built from nothing, and `MinorsOfSize` leaves out every minor that is a literal zero, including one whose expansion cancels (`x*y - y*x`).
- No new node type.  A `Determinant` node (operands the k^2 entries, derivative by Jacobi's formula, d det A = sum of C_ij da_ij over the cofactors C_ij [MN19, ch. 8], which is also the Laplace expansion along row i differentiated in a_ij; a canonical encoding and printed form of k^2 entries instead of an expansion) is wanted for a later version (#703); it would change the system encoding.
- Which minors deflation appends, their degree normalization, and the test for minors that are identically zero stay with deflation (b2-addons), outside this decision.

## Consequences

- Do not choose the line to expand along by a submatrix's indices in the whole matrix, or by which minor asked for it: the same submatrix would then be expanded two ways, as two different nodes, and sub-minors would stop being shared across matrices and deflation stages.  `a_submatrix_is_the_same_node_wherever_it_sits` and `appending_rows_keeps_every_minor_of_the_old_ones` guard it.
- Do not build a determinant by elimination with division nodes (Gauss, Bareiss): they divide by minors that vanish at the singular points deflation evaluates at [BS83, eq. (5)].  If large dense determinants are ever needed, the method to add beside this one is a division-free one [Ber84; MV97], chosen by measuring where it overtakes this one.
- Do not build a cofactor's sign as a negation node, or a sum of terms by nesting binary sums: one sum with its flags has fewer nodes.
- The memo holds every minor an expander built until the expander is dropped; the nodes themselves are kept alive by the expressions that use them, and the intern table holds them weakly.
- Differentiating a determinant differentiates the expansion, one derivative node per sub-minor per variable.  When that is the cost, the `Determinant` node type with Jacobi's formula (#703) is the remedy, not a different expansion.

## Sources

- [Bar68] E. H. Bareiss, "Sylvester's identity and multistep integer-preserving Gaussian elimination", *Mathematics of Computation* 22(103):565-578, 1968.  doi:10.1090/S0025-5718-1968-0226829-0.  Fraction-free elimination, whose exact divisions rest on Sylvester's identity.
- [Ber84] S. J. Berkowitz, "On computing the determinant in small parallel time using a small number of processors", *Information Processing Letters* 18(3):147-150, 1984.  doi:10.1016/0020-0190(84)90018-8.  A division-free determinant through characteristic polynomials of nested submatrices.
- [BS83] R. A. Brualdi and H. Schneider, "Determinantal identities: Gauss, Schur, Cauchy, Sylvester, Kronecker, Jacobi, Binet, Laplace, Muir, and Cayley", *Linear Algebra and its Applications* 52/53:769-791, 1983.  Eq. (5): the entries of the Schur complement A/E are bordered minors divided by det E; eq. (8): Sylvester's identity on bordered determinants.
- [HW13] J. D. Hauenstein and C. W. Wampler, "Isosingular sets and deflation", *Foundations of Computational Mathematics* 13(3):371-403, 2013.  doi:10.1007/s10208-013-9147-y.  The determinantal deflation that appends the Jacobian's minors.
- [MN19] J. R. Magnus and H. Neudecker, *Matrix Differential Calculus with Applications in Statistics and Econometrics*, 3rd ed., Wiley, 2019, chapter 8 (differentials of the determinant, the inverse and the adjoint matrix).  Cited for Jacobi's formula at chapter level; the section was not checked.
- [MV97] M. Mahajan and V. Vinay, "Determinant: combinatorics, algorithms, and complexity", *Chicago Journal of Theoretical Computer Science* 1997, Article 5.  A combinatorial, division-free determinant over any commutative ring.
- [Shi77] G. E. Shilov, *Linear Algebra*, translated and edited by R. A. Silverman, Dover, 1977, §1.8, "Minors of arbitrary order.  Laplace's theorem".
