# Checking a product against a sum of compressed words

Take separate concatenation grammars for equal-length integer
words \(A,B,T_1,\ldots,T_r\), with r positive and fixed. We
want to check the pointwise equation

\[
                         AB=\sum_i T_i .
\]

The [scanner](rank_product_sum.py) can charge **only the
two product operands** for difficult substrings. The
summands can have arbitrary patterns. They need no joint
grammar, arithmetic description or common labels with
either operand.

## The bound

In a residue modulo \(1\le q\le L\), call an operand
arithmetic if, except for at most one default letter, each
letter's occurrences there have at most L constant runs of
consecutive differences. Call an interval easy at scale L
if it has length at most 64 or passes either test below.

1. Both A and B are arithmetic in all residues, allowing
   each operand to choose its own modulus.
2. With a common modulus, in each residue either both
   operands are arithmetic or one operand has at most L
   departures from a constant value. The other operand in
   the latter case is arbitrary.

Both tests pass to subintervals by rotating residues.
The second includes the [binary gap criterion](rank-disjoint.md#a-check-on-one-interval)
with one as the exceptional letter.

**Theorem.** Suppose for each dyadic k there are at most
\(Lk\) different length-k factors of \((A,B)\) on intervals
that are not easy. Then the equation can be decided in
deterministic polynomial bit work in L, the grammar sizes,
letter bit lengths and log of the common length plus two.
On arbitrary proposals the same time bound holds, allowing
an inconclusive answer.

There is no fixed alphabet assumption. A grammar with g
rules uses at most g distinct letters. In particular helping
the test by allowing more letters also increases the input
size that pays for listing them.

## A sum with a prescribed arithmetic target

First allow an arbitrary list of weighted finite arithmetic
progressions specifying a target P by adding their indicators
with integer coefficients. We can decide
\(\sum_i T_i=P\) deterministically in polynomial work,
including the list size and its integer bit lengths.
Progressions can overlap, with either sign.

Use the [linear scan](carry-return-linear.md#a-scan-with-margins)
on the r grammar streams alone. A dyadic interval of length k
starting at u is considered only with margins k on each side.
Otherwise descend, testing single letters directly. The
linear scan groups intervals by grammar rules, bins of width
\(\lceil k/r\rceil\) and parity of \(u/k\). Write
\(S=\sum_i T_i\). When the row at u depends on rows from
positions \(u_j\) in its group, the same determinant identity
holds for S without imposing any value on it.
With E denoting translation forward one step,
\(h=\deg D\), and \(0\le t<k\), it gives

\[
    D(E)S(u+t-h)=\sum_j D_j(E) S(u_j+t-h).
\]

Here D is the nonsingular minor of the earlier rows and
\(D_j\) replaces row j by the current one. The identity
comes from applying the polynomial row dependence to the
common grammar templates. Every exponent lies in \([0,k)\).
Parity ensures \(u_j\le u-2k\), so all positions on the
right have passed. On the left the leading term has
nonzero coefficient and refers to \(u+t\). The others
refer to earlier positions.

Thus given the already verified prefix, this block passes
**if and only if** the displayed identity holds with P
substituted everywhere for S. Sufficiency follows by induction
on t. A failure proves a discrepancy in the block. Each
monomial gives one shifted copy of the progression list,
clipped to \([0,k)\). The resulting residual is a signed sum
of progression indicators. Test its squared norm by pairwise
intersections, counting each intersection by congruences and
clipping. The exact integer norm vanishes only for the zero
residual.

Each determinant has at most \(r!\) terms. The number of
descents is unchanged from the linear scan since every
dependent row either succeeds or ends the check immediately.
This proves the claimed bit bound for a list of any size.

## Verification on the product pair

For the first test get separate progression lists for
A and B by [gap summaries](rank-product-progressions.md#exact-arithmetic-for-an-interval).
Each explicit occurrence list is a singleton followed by
at most L finite progressions. A default is the residue
minus its explicit letter indicators. Hence a grammar with
g rules needs \(O(gL^2+L)\) terms. Intersect the two lists
pairwise and multiply coefficients to obtain P for the
product, then apply the preceding test. Short intervals
can also be checked literally.

For the second test, whenever A is a constant c up to
L exceptions in a residue, move \(-cB\) into the grammar
sum there. Keep the corrections \((A-c)B\) at the
exceptional positions as singleton progressions on the
target side. Handle almost constant B the same way.
The remaining residues use the progression product.
This adds at most two grammar streams, each an original
operand times a periodic list of coefficients, with at
most q starting phases per rule. The gap summaries
let us find all exceptional positions since a letter
whose gaps overflow the run budget already occurs more
than L times and must be the constant background if
this option applies.

On other intervals run the [difficult factor scan](rank-disjoint.md#a-bound-for-the-whole-word).
Search only A and B for the earlier occurrence of the pair
factor. When it exists compare the sum of the r streams on
the new interval with the sum on this earlier interval by
the [linear test](carry-return-linear.md) on \(2r\) signed
grammar slices. The summands individually may change.

The products agree on these intervals, so equal sums
prove the new positions by induction, even when the
occurrences overlap. A discrepancy in the sums rules out
the equation on the prefix through this block. Only a
difficult pair with no earlier occurrence needs a split.
Thus the original proof of at most \(1+2L\) charged splits
per length applies to the pair alone. Enforcing the budget
also bounds work on false proposals.

## Application to visible episodes

In the [even-width counter](rank-visible.md#amounts),
let I indicate multiple discharges and s count discharges.
Use the visible list and let
\(d=\sum_{i<s}(1+\gamma_i)\) from the right reading.
The [implementation](rank_visible.py) tries both equations

\[
            aI=d+q_s I,\qquad
            (b-1)I=\gamma_s I-q_s I .
\]

They are equivalent after the other amount checks. Each
right side has two separate grammars. The final amounts
and right collision lengths use zero for a sole discharge,
and d is then zero too. Thus the [visible theorem](rank-visible.md#the-bound)
can use the least scale in the theorem above for either
\((a,I)\) or \((b,I)\) at each site. Subtracting one from b
preserves arithmetic eligibility and all factor counts.
This subsumes using either full pair factor ratio.

Even when a is large, every distinct a occurs as the
projection of a terminal in the proposed Ends grammar.
The exact d sums introduce at most one newly completed
interior sum per grammar join. All sums use polynomially
many bits. The prefix argument needs only completed
episodes, and restricting to a prefix cannot increase the
number of different difficult factors. The parameter's
growth on packed laps remains open.

The [tests](test_rank_product_sum.py) include signed
targets, coprime pulses, a length-\(2^{60}\) sum, mixed
residues, arbitrary cancelling summands, and a repeated pair
with changing summands. The [counter tests](test_rank_visible.py)
force both applications separately.

    python3 -m unittest test_rank_product_sum test_rank_visible
