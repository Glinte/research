# How to compare the marked and plain collision scores at odd widths

Write E for the largest factor ratio of an **unmarked**
collision mask. Use inverse time on the packed lap. Let M
be the [marked score](rank-wait-positive.md), adding the
positive-wait bit P and the visible long-episode bit Q at
the first hit of each run. Each ratio counts different
nonwrapping k-words divided by k, maximized over sites and
positive k with minimum one.

At even widths [parity](rank-single-even.md#what-c-alone-gives)
bounds M by a polynomial in n and E. Here is a sufficient
condition at all widths using just plain masks. The two
local quantities in it measure **where repeated stretches
can hide differences in the marks**.

## Two comparisons

At one receiving site j take the plain incoming mask A.
Use [two short scans](rank-mask-marks.md) of plain masks
for Y and Z.

* Y marks the ends carrying Q. It is the outgoing mask's
  last hit before at least two zeros, moved one tick later.
* Z marks the starts carrying P. At a start t, if the
  previous two ticks are collision-free on A, mark t
  unless there is a drop at \(j-2\) on tick \(t-2\).
  Leave all other positions unmarked, including at site one.

Use cyclic letter lookups for these definitions. Apply
the following comparison twice, first to \((A,Y)\)
and then to \(((A,Y),Z)\). Call its inputs U and V.
At a dyadic k take every position t such that
\([t-k,t+k)\) fits without wrapping and **neither** U
nor V on this window has period two. Count t as ambiguous
if a second such position has the identical U window and
a different V letter at its center.

Inside any k successive ticks take the number r and
the span s of the ambiguous positions, including both
endpoints in s and using zero for an empty set. Define

* \(B_Q\) to be the maximum r for the first comparison,
* \(B_P\) to be the maximum \(\min(2^r,s)\) for the second.

Take maxima over sites, dyadic scales and placements.
These counts are allowed to vanish.

**Theorem.** At every width
\[
             M \le \operatorname{poly}(n,E)
                       (1+B_Q)(1+B_P).                       \tag{1}
\]
In particular a large number of nearby ambiguous P bits
within a short span costs only the span. Ambiguity across
huge separations can instead be charged one bit at a time.
The tests can also omit every window having a period at
most f on either reading at polynomial cost in f.

Thus the [powers test](rank-wait-powers.md) at J and
the [window counter](rank-product-windows.md) give
deterministic counting from n alone in time polynomial in
\[
                   n,E,1+B_P,1+B_Q,J,L,R_L.
\]
No growth estimate on the plain score itself follows.
All these parameters concern the true lap.

## Why the two charges differ

Call the ratio of \((A,Y)\) at this site G. Since Y is
a bounded-context projection of one plain mask, its
individual ratio is \(O(E)\). Both A and Y separately
have grammars of size polynomial in n and E by the
[factor bound](local-history.md#4-bounding-the-number-of-phrases).
The [ambiguity lemma](rank-ambiguity.md#a-counting-lemma-for-two-words)
gives \(G\le\operatorname{poly}(n,E)(1+B_Q)\).
That lemma works directly on all Y letters, including
the ones known to be zero outside the drops of A.

In the second comparison the left drop is sampled only
at certain positions of A. The other drops can vary freely
without creating any Z ambiguity. We use a different
argument that needs no grammar bound on Z in advance.

Take a dyadic k. The cases \(k\le2\) cost a constant.
If Z in the target k-word has period two, at most four
Z words are possible besides the \(Gk\) choices for
\(U=(A,Y)\). If U has period two, we have constantly
many choices for U. Give two earlier A bits and a length
\(k+1\) stretch of the mask entering \(j-2\), using
exterior zeros. This determines all the Z letters at
cost \(O(Ek)\) choices even with cyclic lookups. For the
variant omitting periods through f, there are \(O(f^2 G)\)
possible periodic U words by counting their initial periods.
For Z of period at most f, fix U and a candidate period.
Supply the first f letters of the mask entering \(j-2\)
with one letter of margin and the two earlier A bits.
This gives the initial period and therefore all of Z at
cost \(O(E f^2)\) choices per U, including the choice of
period. For short targets \(k<f\) just supply k letters
with the same margin.

Set aside the \(O(k)\) boundary starts. Group the remaining
nonperiodic targets by their U words on \([-k,2k)\)
relative to the start, using at most \(3Gk\) groups. At
every relative position of the target the radius-k window
contains the whole target in each reading. Thus every
coordinate with varying Z is ambiguous at **every**
occurrence in the group. For r ambiguous coordinates of
span s we have at most \(2^r\) choices for Z. We also
have \(O(E(s+1))\) choices by supplying the left drop
reading on that span only. The common U context supplies
the other bits in the rule. This costs \(O(E(1+B_P))\)
per group.

Round up to a dyadic length for other k, paying directly
for the leftover suffix. Finally moving Q to the first
hit needs a lookahead of at most n, since each hit
increases the mass strictly before the receiving site
by one. This costs at most a polynomial in n in the
factor ratio, proving (1).

## Many widely separated decisions on one pattern

Suppose E is subexponential and M exponential on a
subsequence, allowing further subsequences. If G is
exponential somewhere then \(B_Q\) is exponential.
Otherwise one single U word in the second comparison
has at least \(2^{cn}\) different Z words for some fixed
\(c>0\). This follows from the same grouping argument
before charging any ambiguities.

In that group consider **any** \(h\) intervals of the
target, each of length at most \(2^d\), where
\[
        1+\log_2 E=o(d),\qquad d=o(n),\qquad
        h\le cn/(4d).
\]
On each interval specifying its left mask fragment costs
at most \(d+\log_2 E+O(1)\) bits. Hence even after
requiring agreement on all these intervals together,
some subfamily still has at least \(2^{cn/2}\) different
Z words. In particular at least \(cn/2\) other positions
vary. This conclusion holds with the same central mask
and the same Q pattern throughout.

At each varying position the start of the hit run follows
at least six zeros, by the
[short-gap rule](rank-flux-sole.md#a-short-gap-rule).
Where the left drop occurs its pile at that drop is
at least three. Indeed it gave the sender at least two
particles for the ordinary birth one step farther right.
At a varying single-hit run Q is zero, since an ordinary
single hit requires this. Therefore every positive wait
there is silent. The result requires no bound on silent
wait lengths.

## Checks

The [scanner](rank-mask-ambiguity.cpp) uses the exact
doubling names and two-step mismatch counts of the
[ambiguity scanner](rank-ambiguity.cpp). It compares the
decisions with direct window equality through width 25.
Here are some larger odd widths, with no phase annotation
or extra period filter.

| Width | Period | \(B_Q\) | Max P count | Max P span | \(B_P\) |
|---:|---:|---:|---:|---:|---:|
| 27 | 5,634 | 1 | 0 | 0 | 0 |
| 29 | 11,279 | 3 | 1 | 1 | 1 |
| 31 | 115,318 | 5 | 2 | 8 | 4 |
| 33 | 36,536 | 3 | 2 | 8 | 4 |
| 35 | 201,661 | 5 | 4 | 31 | 16 |
| 37 | 386,156 | 32 | 3 | 15 | 8 |
| 39 | 705,972 | 50 | 3 | 16 | 8 |
| 41 | 382,552 | 12 | 5 | 29 | 29 |
| 43 | 2,232,314 | 482 | 37 | 253 | 253 |

    g++ -std=c++17 -O3 rank-mask-ambiguity.cpp -o /tmp/mask-ambiguity
    /tmp/mask-ambiguity --check $(seq 2 25)
    /tmp/mask-ambiguity 27 29 31 33 35 37 39 41 43
