# Clipped counting from short spatial intervals of low height

This consequence of the [twenty-cut theorem](rank-native-columns.md)
works on arbitrarily long intervals of a **single** packed gap.
It supplies a geometric condition for both collision scores of the
[clipped counter](rank-clip-clock.md). Only ordinary rows are tested.

Use even packed width n. Take the gap intervals in the
[packed criterion](rank-clip-clock.md#a-packed-criterion).
Thus each interval I is on ordinary outputs, starting when all
lower cuts have met within the free gap at rank c. Rank \(c+1\)
stays at site q, with sites numbered from zero. At spatial cut j
just before site j write
\[
 P_j(t)=\sum_{v<j}Y_v(t),\qquad H_j(t)=P_j(t)-j
\]
for the ordinary occupancy row Y. In particular \(P_q=c\)
and \(P_n=n\) throughout I.

## A sufficient test

For a time interval within I allow cuts q and n for free.
Also allow a cut j between them if the cuts \(j-16,\ldots,j+3\)
exist and all their H values over the interval fit in a common
interval of five integers. The twenty cuts may extend to the left
of q. Each allowed cut may have a different height origin.

Fix \(1\le b\le n\). For each \(q\le i<n\), partition I
into consecutive time intervals. On each choose allowed cuts
\[
             q\le l\le i<i+1\le r\le n,\qquad r-l\le b .
\]
A singleton time is always accepted without supplying cuts.
Minimize the number of pieces and let Q be the maximum of
these minima and one over the gaps and sites. Different
sites can use different partitions, and neither spatial
cut needs to stay fixed across pieces.

**Bound.** On each I the factor ratio of the **joint**
four records
\[
                C_i,\bar C_i,C_{i+1},\bar C_{i+1}
\]
is at most
\[
                 O\left(Q\left(n+\binom{n+b}b\right)\right).   \tag{1}
\]
Consequently the packed period, midpoint indicator and pulse
count cost
\[
               \operatorname{poly}\left(n,M,Q,\binom{n+b}b\right)
\]
bit work from n alone. Here M is the
[productive type count](rank-gap-leaves.md). It suffices that
\(\log(MQ)=o(n)\) for some \(b=o(n)\). Indeed the binomial
cost has logarithm \(O(b\log(2+n/b))\). Both Q and b are
analysis parameters. Apply the clipped bound with its repetition
depth and width fixed, bounding both its E and R by (1).

A simpler sufficient condition uses a fixed grid of allowed
cuts for each gap including the free endpoints, with spacing
at most b. Each internal grid cut may use its own partition
into at most F intervals with the height property or singleton
exceptions. For one site only the two adjacent grid partitions
need refining together, so \(Q\le 2F\).

## An alternative without a productive graph bound

Use the entire ordinary lap as one interval starting at the
root, with free boundaries at 0 and n. Recompute the same
score Q on this interval. The bound (1) still holds, since
the two exterior masses are constant everywhere. Now the
[two-mask counter](rank-local-pairs.md) gives
\[
                  \operatorname{poly}\left(n,Q,\binom{n+b}b\right)
\]
bit work **without M**. Indeed the pair of reflected fields
is exactly the target pair on the inverse lap.

Here cuts no longer come free in the interior and all
time intervals are charged, including those before the
lower contacts in the clipped test.

## From allowed cuts to the two clocks

On a nonsingleton piece split again into at most 427 pieces
so that **both** boundary masses have period 60. This uses
the [twenty-cut theorem](rank-native-columns.md) on the rows
in reverse and \(60=\operatorname{lcm}(10,12)\). The free
boundaries are constant.

Within one such piece take the internal heights
\(H_{l+1},\ldots,H_{r-1}\), reading backwards in ordinary
time. These update deterministically by J from their present
values and the two boundary heights. Include the phase modulo
60. There are at most
\[
                     B=60\binom{n+b}{b}
\]
possible states. Given the left boundary mass, the internal
heights are determined by at most b occupancies of total
mass at most n. The boundary words agree with periodic
extensions even on short pieces. A repeated state therefore
forces repetition up to the end of the piece, with both
preperiod and period bounded by B. If there is no repeat,
the whole piece has at most B ticks. In ordinary time this
gives a periodic word followed by at most B exceptional ticks
for all the masses \(P_l,\ldots,P_r\) simultaneously.

On the periodic part read the ordinary collision at either
\(j=i\) or \(j=i+1\) by testing \(P_j(t-1)>P_j(t)\).
For the reflected bit use the [retiming identity](rank-clip-clock.md#placing-the-two-readings-on-a-packed-gap).
In the global inverse trajectory the position of rank a at t
is its ordinary position at \(t+n-a\). Hence the mass of that inverse row before
site j is
\[
                \bar P_j(t)=
                  \sum_{a=1}^n [a\le P_j(t+n-a)].
\]
The reflected collision is \([\bar P_j(t+1)>\bar P_j(t)]\).
Thus the same period works for the four records on trimming
one tick at the beginning and n at the end of the periodic
part. This accounts for a possible change in the free
exterior when the gap ends.

For length k, each piece of the refinement therefore costs
at most B starts modulo the period, \(B+n+1\) exceptional
positions and \(O(k)\) starts near seams. Summing and
dividing by k gives (1).

## What a bad gap would require

Suppose a joint ratio is at least \(2^{\epsilon n}\) for
fixed \(\epsilon>0\). For a small enough fixed
\(\delta>0\), use \(b=2\lfloor\delta n\rfloor\) in (1).
The minimizing partition for that gap and site then has
exponentially many pieces. The union of any adjacent two
pieces must fail the test, since otherwise one could merge
them. Taking disjoint pairs, on each such time interval
one of the following holds, with \(d=\lfloor\delta n\rfloor\).

* None of the cuts from \(i-d+1\) through i is allowed.
* None of the cuts from \(i+1\) through \(i+d\) is allowed.

Indeed one allowed cut on each side would suffice.
Clip the two lists at q and n. A failing list cannot
contain either free boundary and so has the full length.
Select the same side for at least half the pairs and
discard at most 19 spatial positions without all required
neighboring cuts. This gives **exponentially many disjoint
time intervals in one gap** and a common linear interval
of cuts. On each of those time intervals, at every chosen
cut, its twenty-cut rectangle reaches height range at
least five. The heights need not peak at the same tick.
No bound on how often this happens on packed gaps is
established here.

The [checks](test_rank_clip_columns.py) test both mass
formulas on every spatial cut of packed laps at even
widths through 24 and replay intervals of up to five sites
from the two exterior height words at widths 16 and 22.

    python3 -m unittest test_rank_clip_columns test_rank_native_columns
