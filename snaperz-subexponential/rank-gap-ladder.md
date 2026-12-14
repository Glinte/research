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

## Simultaneous choices on many narrow strips

Suppose \(\log M=o(n)\) and take a stretch of
\(T\ge2^{\epsilon n}\) consecutive outputs of the packed
lap. Fix \(0<\theta<1\). There exist constants
\(c,\gamma,\rho>0\) and integers K and D depending only
on \(\epsilon,\theta\) with the following property.
For all sufficiently large n use **any** integer d with
\[
             D\log_2(2+M/n)\le d\le c n .                     \tag{5}
\]
One repeated vertex x inside the stretch has span
\(L=l_x\ge T^{1-\theta}\). On copies of x in the stretch
there are at least \(c n/d\) disjoint intervals of ranks
strictly beyond \(w(x)\), called strips, such that

* Each strip has between \(\rho d\) and d particles. Both
  exterior cuts stay free on the entire copy. The first
  position and the position just beyond the strip on the
  right, when present, are constant across all chosen
  copies and all L times.
* Each strip has two prescribed histories of L outputs in
  the **original site coordinates**. Every combination
  occurs on at least \(2^{cn}\) disjoint copies of x.
  The prefix through \(w(x)\) is identical on all copies,
  with L distinct prefix rows. Other ranks may vary.
* Each of the prescribed histories has period at most
  \(4^d\). There is **one period** \(Q\le L^\theta\)
  for all of them. At each strip the two alternatives
  differ at every aligned output. They cannot even be
  shifts of one another by at most \(2^{\gamma d}\)
  outputs along the isolated orbit.
* On these L outputs one can substitute any combination
  into any chosen copy, giving a legal finite trajectory.
  This last statement concerns the local rules. The
  occurrence statement above uses actual packed histories.

For comparison the [earlier products](rank-gap-products.md)
use consecutive groups and additive offsets. Here there
can be intervening ranks and the offsets need not be
additive across the selected choices. This lets the number
of simultaneous choices grow as \(n/d\), including at
scales comparable with \(\log(2+M/n)\).

Any additional coloring of the starts by \(2^{o(n)}\)
colors can be held fixed on all chosen copies. For
instance if \(M=n^{1+o(1)}\), we may take
\(d=o(\log n)\) tending to infinity satisfying (5).
Then all starts can agree modulo **every** integer
through \(4^d\) at once, by using their residues modulo
the product. The logarithm of this product is
\(O(d4^d)=o(n)\).

In particular, under the M assumption,
\(J\ge2^{\epsilon n}\) implies that these choices occur
with \(L\ge J^{1-\theta}\) and with an additional
autonomous piece farther to the right whose rows are
distinct on the entire enclosing stretch. Indeed in the
proof of (4) use \(r=1\), the first
\(\lfloor A/(2n^2)\rfloor\) leaves of v, and apply the
present assertion to that stretch with parameters
\(\epsilon/2,\theta/2\). Its length is at least
\(J^{1-o(1)}\) by (3). All selected paths are inside v.
Their variable strips lie to the left of the cut of v
because the stretch is a proper part of v.

### One independent path choice per occupied bin

From here logarithms are binary. As in (2), take one
vertex u wholly inside the stretch with
\(l_u\ge T/((2n+1)M)\). On each path from a leaf to u
mark the first x with \(l_x\ge T^{1-\theta}\).
The preceding vertex y has fewer than \(T^{1-\theta}\)
leaves. Fixing x and y, there are at most that many
initial paths through the marked edge. Hence some x
has at least
\[
                T^\theta / ((2n+1)M^3)
\]
paths to u. These give disjoint copies in this one
occurrence of u. Fix the additional color if needed.

The cost of specifying the first and last vertex in each
bin above and including x is \(\log R_d\). For any
\(\delta>0\), increasing D makes this at most
\(\delta n\) throughout (5). Indeed
\[
 \log R_d\le (4n/d)(\log d+\log(2+M/n)).
\]
Fix a largest class of records. Exponentially many
paths remain, say \(2^{\sigma n}\) or more for a fixed
\(\sigma>0\). Within each visited bin with different
endpoints \(x_i,z_i\) take the rank strip
\[
                         (w(x_i), w(z_i)] .
\]
There are at most \(b\le2n/d\) strips. Their exteriors
are free over the whole x copy by nesting. The positions
in each strip are those of an isolated orbit of period
at most \(4^d\) by the strip bound. We choose c small
enough that \(4^d\le L\).

The tuple of strip rows on the first output of the
copy distinguishes all the paths. Take the first bin
in increasing width where two paths differ. The x
offset relative to the bottom \(x_i\) of this bin
is the same, since the paths have agreed so far.
Inside \(z_i\) the two paths give different copies of
\(x_i\). Their rows through \(w(z_i)\) at that offset
are different, while those through \(w(x_i)\) coincide.
Thus they differ on this strip itself. This argument
does not require exclusive dependence on the path
through that bin. An earlier choice can shift the
phase observed on a later strip.

### Freezing the ends

Fix the first position and the position just beyond each
strip, using n as a right boundary at the end of the row.
On each path these positions are constant throughout
the copy by the free cuts. There are at most \(2b\)
positions in one ordered list. Their cost
\(\log\binom{n+2b}{2b}\) is at most \(\sigma n/8\)
for D sufficiently large.

Discard strips whose fixed boundary span exceeds \(C d\),
and those with fewer than \(\lambda d\) particles. Here
C is a large constant and \(\lambda>0\) is small.
The total of these boundary spans before discarding is
at most n, so the discarded ranks number at most
\(n/C+2\lambda n\). Freeze their ordered list of positions
at the first output for another cost at most
\(\sigma n/8\), by the same binomial estimate.

We have obtained at least \(2^{\sigma n/2}\) different
tuples on the surviving coordinates. An alphabet at one
coordinate is a set of isolated histories with a fixed
first position in an interval of span at most \(C d\).
They are determined by their first rows, so there are
at most \(2^{(C+1)d}\) letters. Every history extends
periodically over all integer times in that same site
interval. The first and right boundary positions also
justify the substitution rule. The left neighbor sees
the same first position, the isolated last particle
is never blocked by the right boundary, and that
boundary sees a predecessor at least two positions
below it on every output. Thus none of the updates
outside a replaced strip changes.

### Distinguishing the two alternatives despite small timing errors

We can require a stronger separation. For a history of m
ranks at one coordinate use offsets \(t_1,\ldots,t_m\)
for sampling the positions. Allow
\[
     0\le t_j\le H=\lceil2^{\gamma d}\rceil,\qquad
     t_j-t_{j+1}\in\{0,1\},\qquad t_1-t_m\le\eta d
\]
for a sufficiently small fixed \(\eta>0\). Compare the
resulting internal rank gaps clipped at K. At each
selected strip the two alternatives have distance at
least \(\rho d\) in these gaps for **every** choice of
the two schedules independently. This includes taking
constant but different offsets, proving the phase claim.
In addition the same separation holds after shifting
both origins by t, except for at most a \(2^{-\gamma d}\)
fraction of t modulo the common period. The exceptional
times are allowed to depend on the strip.

To prove this, use the graph on letters of a coordinate
joining two that satisfy both separation conditions.
For the frequency test use any common multiple of the
two periods. We show that for any \(\delta>0\) the
independence number is at most \(2^{\delta d}\) by
choosing the constants. Fix one letter. At a given
shift t count possible letters failing the distance test.
There are at most
\[
             (H+1)\sum_{j\le\eta d}\binom{d}{j}
\]
schedules for each letter. A section has ordered positions
by the [rank sweep inequalities](rank-gap-peaks.md#undoing-a-staggered-section),
of span at most \(C d\). Before clipping, the two ordered
gap lists can differ at no more than
\((\rho+2C/K)d=\mu d\) places. This gives at most
\[
              \sum_{j\le\mu d}\binom{d}{j}\binom{Cd+j}{j}
\]
possible new gap words per pair of schedules. The fixed
first position and the new gap word give all the sampled
positions. Undo isolated gates in decreasing time then
decreasing rank, as in the section proof. The first
rank is fixed and there is no blocker beyond the last
rank. Thus this recovers the row at t, determining the
whole history by invertibility.

Let F be the product of the gap estimate and the two
schedule estimates. There are at most F failures on the
initial comparison. Average the same bound over t
modulo a common multiple of **all** the finite alphabet's
periods. At most \(2^{\gamma d}F\) letters fail the
frequency test against the fixed one. An independent
set containing the fixed letter has size at most
\((1+2^{\gamma d})F\). By the binomial bounds its log
divided by d is at most
\[
  3\gamma+O\big(\eta\log(2/\eta)
    +\mu\log((C+2)/\mu)+\log(d+1)/d\big).
\]
Choose \(\gamma,\eta,\rho\) small, \(\rho\le\lambda\),
then K and D large, to obtain the asserted estimate.

### Keeping all combinations

Use \(a=\lceil c n/d\rceil\), decreasing c so that
\(a\le2cn/d\). Delete tuples having a projection on
some a coordinates with fewer than \(2^{cn}\) preimages
in this family. One may also delete for any smaller
coordinate count. At most
\[
                         2^{b+(C+1)da+cn}
\]
tuples are lost. By increasing D and decreasing c,
at least \(2^{\sigma n/3}\) remain.

Now use the [graph shattering bound](rank-gap-density.md#extracting-independent-choices).
If j is the largest number of coordinates admitting
one edge each with all choices realized, then
\[
             \sigma n/3\le b+\delta db+2(C+1)dj.
\]
Choose \(\delta<\sigma/32\) and D sufficiently large.
This gives \(j\ge a\) for c sufficiently small. Take
a of these coordinates. Every pattern has a surviving
representative, hence at least \(2^{cn}\) occurrences
before deletion.

Finally the product of periods of all \(2a\) projected
histories is at most \(4^{2ad}\le2^{8cn}\le L^\theta\)
by one last restriction on c. It is a common period Q,
so the exceptional fractions proved for pairs also hold
on this same clock. This proves the simultaneous statement.

## Almost every phase must participate

Under the hypotheses of (5), the preceding simultaneous
test can be anchored at **all but an exponentially small
fraction of the outputs of the stretch**, after adjusting
the constants. In particular even a restriction applying
on only a polynomial fraction of the lap could be enough
to disprove exponential p under the assumption on M.

For a fixed d one can partition all but fewer than
\(T^{1-\theta/9}\) output times into families. Within
a family each time lies at the **same offset** i in a
different copy of one x as above. Every time has at least
\(\lfloor T^{1-\theta}\rfloor\) other outputs of its
own copy in each direction. All alternatives occur with
equal multiplicity at least \(2^{cn}\) within the family.
The separation test on staggered sections holds at offset
i as well as at the origins. Thus the guaranteed differences
in the projected strips are present at the chosen times
themselves. The negligible exceptional sets may be combined
over all d in (5), since there are at most n such d.

**Proof.** Take any subset of at least \(T^{1-\theta/9}\)
outputs. Set \(L_0=\lceil T^{1-\theta/3}\rceil\).
Partition the stretch into at most \((2n+1)M\) whole
vertices as for (2). Discard those shorter than \(L_0\),
losing at most \((2n+1)M L_0\) outputs. For each remaining
time take the first vertex x on its ascending path with
\(l_x\ge L_0\). The copy fits in the stretch. For one x
all copies are disjoint, so there are at most \(T/L_0\)
copies. Discard times too close to either end of the
selected copy. This costs at most
\[
                        2 M T^{1-\theta} T/L_0
\]
times altogether. Both losses are \(o(T^{1-\theta/9})\).

Fix a whole enclosing vertex u. Fix also x, the preceding
vertex y and **the entire path from the leaf to y**.
The total price is at most \((2n+1)M^3 L_0\) choices.
Consequently one class has at least
\(T^{2\theta/9-o(1)}\) times. Each corresponds to a
different path from x to u. Since the leaf-to-x path
is fixed, the offset i in the repeated prefix is fixed.

Use exactly these paths in the bin and shattering argument.
For the separation graph require the distance test also
at i. This costs at most F more failed choices in the
independence estimate, since that estimate applies at
any one fixed shift. Choose \(\gamma,c\) small enough
that \(H\le T^{1-\theta}/2\). All schedules tested at i
are therefore inside the corresponding copy. Take an
equal number of representatives of each pattern to obtain
one family inside the chosen subset. Remove its times
and apply the argument again until fewer than
\(T^{1-\theta/9}\) times are left. Copy intervals from
different families need not be disjoint.
