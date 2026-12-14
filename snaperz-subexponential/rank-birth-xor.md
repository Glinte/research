# XOR comparisons of the last collisions in a run

Use the [tail bit](rank-birth-tail.md) on inverse time from the
packed root. Site i marks a collision with \(W_i(t)=1\) when
at least H earlier collisions occurred in the same positive run,
where H was the entering pile. Set \(\bar W_i(t)=W_i(-1-t)\).

For two distinct receiving sites \(1\le i<j<n\) define binary words
\[
 A_d(i,j)(t)=W_i(t+d)\oplus W_j(t),\qquad
 B_0(i,j)(t)=W_i(t)\oplus\bar W_j(t).
\]
Use cyclic factor score E, the supremum of the number of distinct
length-k factors divided by k over positive k. This changes the
nonwrapping score by at most one. For each pair let \(D_{ij}\)
be the maximum of the **separate** scores of the selected words.

**Theorem.** Select \(A_0,B_0\) at every width.

* At even widths these two words suffice.
* At odd widths also select **one** of \(A_1,A_{-1}\).
  The choice can depend on n.

A sufficient condition for deterministic subexponential counting
from n alone is
\[
                  \mathbb E_{i<j}\log D_{ij}=o(n)               \tag{1}
\]
under a uniform pair. No joint scores, adjacent sites or comparisons
of a site with its own reflection need separate bounds. The growth
condition remains open.

More generally the third word can be \(A_d\) for any nonzero
integer \(d=o(n)\). Write \(d=0\) at even widths. For
\(16\le m\le n/20\) put \(L=\sum_{j-i\ge m/2}\log D_{ij}\). Then
\[
       \log\max_h E(x_h)=O\big(m\log(2n/m)+|d|+L/m^2\big).        \tag{2}
\]
Thus even all nearby pairs may be omitted at a chosen scale.
Take \(m=\lfloor\delta n\rfloor\) at arbitrarily small fixed
\(\delta>0\) under (1). The upper limit of the left side divided
by n is \(O(\delta\log(2/\delta))\), giving the assertion by the
[site counter](local-history.md).

## Two score rules

If periodic binary words U, V and \(U\oplus V\) have scores
at most Q then \(E(U,V)\le\operatorname{poly}(Q)\) by the
[first disagreement bound](rank-block-breaks.md#counting-first-disagreements).
Any two of the three letters give the third, and a first
disagreement in the joint word changes at least two of them.
Shifting just one coordinate of a pair of words by d costs
a factor of at most \(1+|d|\) in the joint score, using factors
longer by \(|d|\).

We also use the [neighborhood lemma](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph).
On a fixed graph give a word at each vertex and bound the joint
score on every edge by F. Suppose each vertex and its neighbors
together determine a length-k target factor up to C choices
using a margin of b ticks on either side. Then the target
score is at most \(C(1+2b)\operatorname{poly}(F)\). On a triangle
this bounds the joint score of the whole triple using the
three **pair** scores.

## One directed lag recovers an individual score

This step works at either parity for \(d\ne0\). Take
\(s<j<k\), and suppose \(A_0,A_d\) on all three pairs
have scores at most Q. Put
\[
 X=A_0(s,j),\qquad Y=A_d(s,k),\qquad Z=A_0(j,k).
\]
Every pair has joint score polynomial in \(Q+|d|\). Indeed
\[
 X\oplus Z=A_0(s,k),\qquad
 Y\oplus Z=A_d(s,j),\qquad
 X(t+d)\oplus Y(t)=A_d(j,k)(t).
\]
Use the first rule and undo the shift in the last pair.
The triangle now gives a joint bound on X,Y,Z. Their XOR
is \(W_s(t)\oplus W_s(t+d)\). Its k-factor and the first
\(\min(k,|d|)\) bits of the target factor determine that factor
by propagation in each residue class, using edges wholly
inside the interval in either orientation. Thus
\[
             E(W_s)\le 2^{|d|}\operatorname{poly}(Q+|d|).
\]
No comparison with both sites shifted in opposite directions
is needed.

## Two lists for strip replay

Use two lists of distinct sites, each for a strip \([l,r)\)
containing the target h. Include \(l-6,\ldots,l\) if \(l>0\)
and r if \(r<n\). Omit at most one exterior group. If \(l=0\)
add \(r-1\) so that each list contains two consecutive sites.
At each site use the two words \(W_i,\bar W_i\).

For odd widths use these words as vertices. Choose j and k
above both lists for the triangle argument at every site s
of either list. Reflection preserves the individual score.
Between lists the XOR of any two readings is \(A_0\) or
\(B_0\), up to reversal and translation. Hence the first rule
gives every cross-list joint score at cost polynomial in
\(2^{|d|}\) and Q, where Q bounds all comparisons used.

At even widths choose a separate reference z and XOR each
vertex with \(W_z\) instead. Individual masked scores are bounded
by Q using comparisons with z. On any cross-list pair the
reference cancels, so the first rule again gives joint
scores polynomial in Q.

To remove the reference in either list, observe that
\(W_i(t)=W_i(t+1)\) whenever \(i+t\) is odd. Indeed a positive
run starts and ends at even site-plus-time. Its entering pile
is odd exactly when the left neighbor is present at birth, by
the [alternating sectors](rank-column-even.md). The initial
wait is zero in this case and odd otherwise by the
[episode parity rule](rank-single-even.md#what-c-alone-gives).
Thus H at birth and the total collision count have equal parity.
Every marked tail has even length and ends on the last tick of
the run. The same pairing holds after reflection, since the
reversed pair begins at \(-2-t\). For any t choose the appropriate
member of the consecutive pair. XOR of its two successive
masked direct readings gives \(W_z(t)\oplus W_z(t+1)\).
One initial bit and the starting parity recover the reference
throughout the factor.

At either parity a fixed simultaneous \((k+2n+2)\)-factor on
one list permits at most
\[
              \operatorname{poly}(n)\binom{n+r-l}{r-l}
\]
k-factors of the target pile by [strip replay](rank-birth-tail.md).
Apply the neighborhood lemma with margin \(2n+2\) on the
complete bipartite graph of the two lists. Each neighborhood
contains a full list. Its bounded size gives the replay
ambiguity times a polynomial in n, Q and \(2^{|d|}\).

## Positions and averaging

Clamp h to \([6m+6,n-8m-1]\) to obtain c. Choose all the
following variables independently and uniformly on the indicated
half-open integer intervals.

| Choice | Interval |
|---|---|
| Outer strip left, right | \([c-4m,c-3m),[c+3m,c+4m)\) |
| Inner strip left, right | \([c-2m,c-m),[c+m,c+2m)\) |
| Even reference z | \([c-\lceil m/2\rceil,c-\lceil m/2\rceil+m)\) |
| Odd witnesses j, k | \([n-3m,n-2m),[n-m,n)\) |

If \(h<c\) use zero instead of both left endpoints. If \(h>c\)
use n instead of both right endpoints. Both strips contain h
and have width at most \(12m+8\).

Every tested gap is at least \(m/2\). The six extra positions
left of a left endpoint cost at most six in a spacing of at
least m. The site just before a right endpoint still has
distance at least \(m/2\) from z. All replay sites are below
\(n-4m\). Each tested pair uses two independent choices, so
a specified unordered pair has probability at most \(2/m^2\).
There are boundedly many tests. Their expected sum of log-scores
is \(O(L/m^2)\), bounding the log of the largest used score
for at least one choice. The replay cost now gives (2).

The [tests](test_rank_birth_xor.py) recover both words and
their clocks across the seam, check parity and all three
triangle identities, and exercise the placements including
exterior strips.

    python3 -m pytest -q test_rank_birth_xor.py test_rank_birth_tail.py
