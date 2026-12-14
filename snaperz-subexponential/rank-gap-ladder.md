# Repeated prefixes of almost the full exponential size

Suppose the [productive graph](rank-gap-root.md) has subexponentially
many vertices M but the packed period p is exponential in n. Then
there are two copies of a prefix history of length
\(p^{1-o(1)}\) within **one history just \(o(n)\) particles
wider**. In fact there are such almost full-size copies within
every stretch of exponential length, relative to the length of
the stretch. The same estimate applies to the
[merge count](rank-merge.md) J by looking for a changing
exterior beyond the two copies.

This improves the exponent in the
[earlier pair test](rank-gap-products.md#the-cost-of-the-merge-counter-from-just-a-pair).
The proof uses only a single cut of every path and the first
and last vertices in each band above it. Growth of M and
the lengths of the copies remains open.

## A pair without an exterior requirement

Use ordinary outputs numbered 1 through p. Every productive
vertex x has a particle width \(w(x)\) and a leaf span \(l_x\).
Every path from x up to z in the graph gives a copy of the
same first \(w(x)\) particle histories on \(l_x\) consecutive
outputs inside one occurrence of z. All these intervals are
disjoint for a fixed x and z. See the
[chronological construction](rank-gap-leaves.md) and
[path offsets](rank-gap-products.md#copies-at-offsets).
On each copy both cuts at \(w(x)\) and \(w(z)\) are free,
ignoring a missing exterior. The two histories through
\(w(z)\) differ at every aligned output, since the prefix rows
on a single occurrence of z are all distinct.

For \(1\le d\le n\), let \(B(d)\) be the largest \(l_x\)
for which **two distinct paths** go from x to the same z
with \(w(z)-w(x)\le d\), taking one if necessary. No period
test is needed. The \(w(z)-w(x)\) intervening ranks are
isolated on the copy, with period at most \(4^d\) by the
[strip bound](rank-gap-products.md#copies-at-offsets).

Group widths in bins \(1,\ldots,d\), then \(d+1,\ldots,2d\),
and so on. Let \(m_i\) count vertices in bin i and put
\[
 b=\lceil n/d\rceil,\qquad
 R_d=\prod_{i=1}^b \left(1+\frac{m_i(m_i+1)}2\right)
           \le (1+M/b)^{2b}.
\]
The bound uses the arithmetic-geometric mean inequality on
\(1+m_i\) after bounding each factor by \((1+m_i)^2\).

**Theorem.** For \(n\ge2\),
\[
                       B(d)\le p\le M R_d B(d).                  \tag{1}
\]
In particular a price of order \((n/d)\log(1+dM/n)\) bits
suffices beyond the span and one vertex name.

**Proof.** Each of the p paths begins at a cut-one vertex
with one leaf. Record its last vertex y with
\(l_y\le B(d)\). There are at most \(l_y\) paths from
the leaves to y. For the remaining vertices record the
first and last in each occupied bin and one empty option
per unoccupied bin. Width increases strictly, so there
are at most \(R_d\) records. Between two specified endpoints
of a bin there is at most one path. Otherwise its lower
endpoint has at most \(B(d)\) leaves, contrary to its
position above y. Single vertices and edges between bins,
including the edge from y to the rest of the path, cost
nothing further. There are no parallel edges. This proves
the bound.

The identical proof for all paths to one vertex u gives
\[
            l_u \le M R_d B_u(d),                              \tag{2}
\]
where the top z of the repeated pair must be u or a
descendant of u. In a window of L leaves one can insist
that the top occurrence lie **wholly inside** that window,
at a cost of another factor \((2n+1)M\). Indeed the
maximal vertex occurrences contained in the window partition
it. At most two parent intervals at each depth straddle
its ends, each with at most M children. There are also
at most M whole sinks. Apply (2) to a largest part.
This works in a single occurrence of u as well.

Suppose \(\log M=o(n)\). Choose **any** \(d=o(n)\)
with \(\log(2+M/n)=o(d)\). Then
\(\log(M R_d)=o(n)\), so (1) and the window version give
the assertion for exponential p and L. The periods of the
extra ranks are subexponential, even when taken jointly
over the two copies. Conversely \(B(d)\le p\), and
\(M\le(n-1)p\) by charging each vertex to an occurrence.
Thus bounding M and these spans subexponentially would
suffice for subexponential ordinary simulation and would
be necessary for a subexponential period.

## The merge counter needs only copies with a changing exterior

A path from z strictly up to v places the whole z interval
inside v. At v take one of its
[autonomous right pieces](rank-gap-tapes.md#partition-the-rank-and-time-rectangle)
C. Write \(J(C)\) for its number of distinct merge endpoints
with witnesses entirely in that piece and interval. Put
\(A=\max_C J(C)\), with minimum one. Then
\[
                  A\le J\le 2n^2M+nMA .                        \tag{3}
\]
The left inequality holds because the piece has free exteriors
throughout and \(J\ge1\). The right is the
[piece estimate](rank-gap-tapes.md#two-bounds-for-the-same-partition).

Fix an integer \(r\ge1\). In the definition of B retain only
pairs having an occurrence and such a v and C with

* the rows of C all distinct on the entire z interval, and
* \(J(C)\ge l_z^r\).

Call the resulting maximum \(B_{J,r}(d)\), with minimum one.
For comparison define \(B_r(d)\) by just requiring a strict
ancestor v of z with at least \(l_z^r\) distinct rows of
its **whole** right strip during its own leaf interval.
This is the exterior test using \(H_v\), with no requirement
on phases in z.

**Theorem.** For fixed r,
\[
  B_{J,r}(d)^r\le J,\qquad
  \log J \le r\log B_{J,r}(d)
                    + O_r(\log(nM)+\log R_d).                  \tag{4}
\]
The upper bound holds separately with \(B_r(d)\) in place
of \(B_{J,r}(d)\). Thus under the same d and M hypotheses,
the exponent for J is recovered up to \(o(n)\) from the
first test. When \(r=1\) even the span itself can reach
\(J^{1-o(1)}\) if J is exponential. For \(r=2\) the
coefficient on the exterior pair in the earlier upper
bound drops from four to two. The proof finds spans of
exponential size when the estimate is needed to rule out
exponential growth. At those spans and \(d=o(n)\), any
requirement that each intervening strip make a full
revolution within the copy holds automatically.

**Proof.** The lower bound follows from \(l_x\le l_z\)
and (3). For the upper take v and C attaining A. Let h
be the number of different rows of this piece during v.
Then \(A\le n^2 h\), since a row and rank range specify
an endpoint. The first h rows are distinct by autonomy,
and the whole right strip therefore has \(H_v\ge h\).
Take the first
\[
               L=\left\lfloor (A/n^2)^{1/r}/2\right\rfloor
\]
leaves of v. When \(L<2\) use (3) directly. Otherwise this
is a proper subinterval of v and lies within its first h
leaves. Every z inside has \(l_z^r\le A/n^2\le h\).
All eligible pairs there meet both tests, using this same
exterior. Applying the window bound gives
\[
      L\le (2n+1)M^2 R_d \min(B_{J,r}(d),B_r(d)).
\]
Substitution in (3) proves (4).

## Checks on packed laps

The [scanner](rank_gap_ladder.py) takes one occurrence of
each possible top z. Traverse its descendants, expanding
each type only on its first encounter. On a second encounter
record a pair but skip its descendants. Any such descendant
has smaller or equal span and larger rank difference with
the same top, so its contribution would be dominated.
The last two columns below use the whole-strip test and
allow any rank difference. All columns take at least one.
These measurements include pairs with no full intervening
revolution.

| n | p | M | B(4) | B(8) | B(12) | B(n) | \(B_1(n)\) | \(B_2(n)\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 936 | 179 | 1 | 5 | 7 | 7 | 1 | 1 |
| 25 | 3753 | 239 | 1 | 1 | 5 | 7 | 1 | 1 |
| 31 | 115318 | 1785 | 1 | 5 | 17 | 17 | 1 | 1 |
| 35 | 201661 | 2538 | 1 | 5 | 17 | 24 | 7 | 1 |
| 50 | 439822 | 4862 | 1 | 1 | 5 | 428 | 7 | 1 |
| 69 | 1125011 | 8821 | 1 | 1 | 5 | 3806 | 24 | 1 |

At width 35, the first eight ranks agree for seven outputs
starting at 184347 and 184743. These copies occur in a
20-rank vertex of span 428 starting at 184342. A strict
ancestor of width 35 and cut 20 has 470 distinct right
rows. This meets the linear exterior threshold. The two
intervening strips need 64 and 12 ticks respectively to
complete a revolution, illustrating why the finite test
allows periods exceeding the bottom span.

    python3 rank_gap_ladder.py 19 25 31 35 50 69
    python3 -m unittest rank_gap_ladder_tests

The [tests](rank_gap_ladder_tests.py) expand every path
through width 21 to check the three profiles independently,
including the exterior phases, and replay the width-35
copies and distinct surrounding right rows by direct sweeps.

## Charging only pairs far apart in phase

The bounds also work if one **ignores** two copies differing
by a modest rotation of the intervening strip. Fix \(k\ge0\).
At the first output of each copy read the positions of ranks
\(w(x)+1,\ldots,w(z)\) in absolute coordinates. Keep the
pair only if the two rows are more than k isolated sweeps
apart in either direction, including the case of different
isolated orbits. This restriction applies to B, \(B_{J,r}\)
or \(B_r\). In the bounds above replace \(R_d\) by
\[
                        R_d(2k+1)^b .
\]
Indeed, each path segment within a bin with lower endpoint
above the new span threshold gives a different strip row,
as seen from that endpoint in its fixed top. Any two such
rows are at distance at most k in one direction. There are
at most \(2k+1\) choices by fixing one row. Give the
index of this path for each visited bin. This proves the
modification throughout, including in the window bound.

Thus if \(\log(2k+1)=o(d)\), the phase condition leaves
the asymptotic assertions unchanged. Even for
\(k=2^{\lfloor c d\rfloor}\) the additional cost in (1)
is at most \(c n+O(c d+n/d)\) bits. A long repeated pair
on one and the same short isolated cycle would not suffice
for this version.
