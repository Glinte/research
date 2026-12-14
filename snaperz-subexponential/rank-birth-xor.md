# XOR comparisons of the last collisions in a run

Use the [tail bit](rank-birth-tail.md) on inverse time from the
packed root. Site i marks a collision with \(W_i(t)=1\) when
at least H earlier collisions occurred in the same positive run,
where H was the entering pile. Set \(\bar W_i(t)=W_i(-1-t)\).

For two distinct receiving sites \(1\le i<j<n\) define binary words
\[
 A_d(i,j)(t)=W_i(t+d)\oplus W_j(t),\qquad
 B_d(i,j)(t)=W_i(t+d)\oplus\bar W_j(t).
\]
Use cyclic factor score E, the supremum of the number of distinct
length-k factors divided by k over positive k. This changes the
nonwrapping score by at most one. For each pair let \(D_{ij}\)
be the maximum of the **separate** scores of the selected words.

**Theorem.** Select \(A_0,B_0\) at every width.

* At even widths these two words suffice.
* At odd widths also select **any three** of
  \(A_1,A_{-1},B_1,B_{-1}\). The omitted word can depend on n.

A sufficient condition for deterministic subexponential counting
from n alone is
\[
                  \mathbb E_{i<j}\log D_{ij}=o(n)               \tag{1}
\]
under a uniform pair. No joint scores, adjacent sites or comparisons
of a site with its own reflection need separate bounds. The growth
condition remains open.

More generally replace 1 in the lag choices by any positive integer
\(u=o(n)\), writing \(u=0\) at even widths. For \(16\le m\le n/16\)
put \(L=\sum_{j-i\ge m/2}\log D_{ij}\). Then
\[
       \log\max_h E(x_h)=O\big(m\log(2n/m)+u+L/m^2\big).        \tag{2}
\]
Thus even all nearby pairs may be omitted at a chosen scale.
Take \(m=\lfloor\delta n\rfloor\) at arbitrarily small fixed
\(\delta>0\) under (1). The upper limit of the left side divided
by n is \(O(\delta\log(2/\delta))\), giving the assertion by the
[site counter](local-history.md).

## One hidden reference bit

Use two lists of distinct sites and a separate reference site z.
At each site i on a list take the two readings
\[
             W_i(t)\oplus W_z(t),\qquad
             \bar W_i(t)\oplus W_z(t).
\]
Each list includes the sites for replay of a strip \([l,r)\)
containing the target h. These are \(l-6,\ldots,l\) if \(l>0\)
and r if \(r<n\). Omit at most one exterior group. If \(l=0\)
add \(r-1\) so that each list contains two consecutive sites.

At even widths \(W_i(t)=W_i(t+1)\) whenever \(i+t\) is odd.
Indeed a positive run starts and ends at even site-plus-time.
Its entering pile is odd exactly when the left neighbor is present
at birth, by the [alternating sectors](rank-column-even.md).
The initial wait is zero in this case and odd otherwise by the
[episode parity rule](rank-single-even.md#what-c-alone-gives).
Thus H at birth and the total collision count have equal parity.
Every marked tail has even length and ends on the last tick of
the run. The same pairing holds after reflection, since the
reversed pair begins at \(-2-t\).

For any t choose the appropriate member of the consecutive pair.
XOR of its two successive direct readings gives
\(W_z(t)\oplus W_z(t+1)\). One initial bit and the starting
parity therefore recover the reference throughout the factor.

At odd widths give each list its own extra site s. Choose
\(V_s=W_s\) or \(\bar W_s\) and add both
\[
                V_s(t)\oplus W_z(t),\qquad
                V_s(t+d)\oplus W_z(t)
\]
with a common \(d=\pm u\). Comparing the shifted reading at t
with the ordinary one at \(t+d\) gives
\(W_z(t)\oplus W_z(t+d)\). Over any finite interval use all
such pairs inside it. The first u reference bits suffice by
propagation in each residue class, for either sign of d.

Thus either list individually recovers both original readings
on its replay sites up to at most \(4\cdot2^u\) choices.
By [strip replay](rank-birth-tail.md), a fixed simultaneous
\((k+2n+2)\)-factor on that list permits at most
\[
              2^u\operatorname{poly}(n)\binom{n+r-l}{r-l}
\]
k-factors of the target pile.

## Which lags are needed

For readings U and V from opposite lists we need bounds on U,
V and \(U\oplus V\). This last XOR cancels the reference.
Thus all three are comparisons between distinct sites, either
across lists or with z. Zero relative shift uses just \(A_0,B_0\).
For a mixed comparison with the shifted site direct, interchanging
the two site indices preserves the score **without negating the
lag** by reversing time via \(t\mapsto-1-t-d\). Shifting the
reflected site instead negates the lag by translation. Reflecting
both arguments of an ordinary comparison negates the lag too.

At odd widths put one extra site below all replay sites and z
and one above them, on different lists. There are two cases.

* To omit \(B_{-d}\), shift both extras by d in direct time.
  The only mixed lag used is d. Either ordinary lag is allowed.
* To omit \(A_{-d}\), use a direct lower extra and a reflected
  upper extra, each shifted by d. Comparing the shifted lower
  extra to an unshifted direct site uses \(A_d\). Comparing
  the shifted upper extra to an unshifted reflected site also
  uses \(A_d\), since reversing and swapping negate the lag
  twice. Either mixed lag is allowed.

Two shifted extras have zero relative shift. The unshifted
partners on the same list need no edge to their shifted copies.

If all used scores are at most Q, the
[first disagreement bound](rank-block-breaks.md#counting-first-disagreements)
gives \(E(U,V)\le\operatorname{poly}(Q)\). Any two letters
among U, V and their XOR give the third, and a first disagreement
in the joint word changes at least two of these three letters.
This is the step that supplies **joint** scores. Apply the
[neighborhood lemma](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph)
to the complete bipartite graph on the two lists of readings,
with margin \(2n+2\). Every neighborhood contains a full list.
The graph has bounded size, so the resulting target bound is
the replay ambiguity times a polynomial in n and Q.

## Positions and averaging

Clamp h to \([6m+6,n-6m-1]\) to obtain c. Choose all the
following variables independently and uniformly on the indicated
half-open integer intervals.

| Choice | Interval |
|---|---|
| Outer strip left, right | \([c-4m,c-3m),[c+3m,c+4m)\) |
| Inner strip left, right | \([c-2m,c-m),[c+m,c+2m)\) |
| Reference z | \([c-\lceil m/2\rceil,c-\lceil m/2\rceil+m)\) |
| Lower, upper extras if used | \([1,m+1),[n-m,n)\) |

If \(h<c\) use zero instead of both left endpoints. If \(h>c\)
use n instead of both right endpoints. Both strips contain h
and have width at most \(10m+8\). Assign the lower extra to the
outer list and the upper extra to the inner one.

Across lists, and between either list and z, every tested gap
is at least \(m/2\). The six extra positions left of a left
endpoint cost at most six in a spacing of at least m, and the
possible site just before a right endpoint still has distance
at least \(m/2\) from z. Each tested pair uses two independent
choices, so a specified unordered pair has probability at most
\(2/m^2\). There are boundedly many tests. Their expected sum
of log-scores is \(O(L/m^2)\), bounding the log of the largest
used score for at least one choice. The replay cost now gives (2).

The [tests](test_rank_birth_xor.py) recover both words and
their clocks across the seam, check parity and the lag
identities, and exercise the placements including exterior
strips and every omitted lag.

    python3 -m pytest -q test_rank_birth_xor.py test_rank_birth_tail.py
