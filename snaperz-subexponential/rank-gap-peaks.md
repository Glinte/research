# Bounding the short charge from sparse rank observations

The [band bound](rank-gap-bands.md) uses Q only once, for full
coverage inside one isolated rectangle. There are two ways to
control this term from the packed history. One uses low visits
of the last particle in the rectangle. The other uses a single
length of words at a few ranks. Different parts of a row may
use their most compressed configurations at **different times**.
All the sampled ranks can be restricted to proper prefixes.

These are sufficient conditions. In particular there is no
estimate yet for how often a large isolated rectangle admits
the required narrow sections.

## Parameters

Let \(P_j(t)\) be the position of particle j on ordinary output
t of the packed lap. Choose an integer horizon \(T\ge0\), and
choose any allowed set of anchor ranks in \(1,\ldots,n-1\).
Let W bound the number of different length-\((T+1)\) position
words **separately** at each allowed rank on the packed history.
Use nonwrapping windows. One can instead take the maximum of
these counts separately inside each rectangle below.

Consider one interval I of outputs with free exterior cuts c
and h, where \(0<c<h\le n\). As in the band bound take \(h=n\)
as a free cut. Look only at full-range completion ticks t with
the witness inside I, and with \([t,t+T]\subseteq I\).

Use the following two tests with parameters H, k, B, D.
Each tick may use either test.

1. **Low visit.** At some time u in \([t,t+T]\),
   \(P_h(u)-P_{c+1}(u)\le H\).
2. **Sparse sections.** Select at most k disjoint intervals of
   ranks \([a,b]\subseteq[c+1,h]\), each with \(a<b\) and
   both endpoints allowed as anchors. At most B particles of
   the rectangle may be left uncovered. Require
   \[
        \sum_{[a,b]} m_{ab}(t)\le D,\qquad
        m_{ab}(t)=\min_{\substack{0\le j\le i\le T\\i-j\le b-a}}
               (P_b(t+j)-P_a(t+i)).
   \]
   The intervals can be chosen independently at each tick.

Allow E further **distinct normalized endpoint rows** in this
one rectangle. One successful occurrence of a row suffices.
Take all the parameters uniform over the rectangles.

**Bound.** Put
\[
 A=\left(\sum_{j=0}^{k}\binom n{2j} W^{2j}\right)
               \binom{n+B}{B}\binom{n+D}{D}.
\]
Then with \(Q_0\) the [packed-prefix maximum](rank-gap-bands.md#a-period-bound-using-only-the-times-at-the-root),
\[
         Q\le\max\left\{ Q_0,\quad
         T+E+(T+1)\binom{n+H}{H}+A\right\}.                 \tag{1}
\]
Disable either test by deleting its term and allowing only
the other test. For a fixed collection of intervals per
rectangle replace the sum in A by \(W^{2k}\).

For example, the Q term is subexponential if
\[
 \log(1+Q_0)+\log(1+E)+\log(T+1)+k\log(2W)=o(n),
 \qquad B+D+H=o(n).
\]
Indeed \(\sum_{j\le k}\binom n{2j}\) is subexponential for
\(k=o(n)\), as are the three remaining binomial coefficients.
The low-visit test needs no estimate for W. For sparse sections,
it suffices to observe ranks only through \(n-b\) for any
\(b=o(n)\) if those last b particles are charged to B.
Alternatively the universal \(W\le n3^T\) follows from unit
speed, so sufficiently short horizons need no word estimate.

## Undoing a staggered section

The [rank sweep](rank-history.md#result) has the inequalities
\[
 P_r(u)\le P_{r+1}(u),\qquad P_r(u+1)\le P_{r+1}(u).
\]
Choose minimizing i and j by a fixed tie rule from the two
anchor words. From a through b take the positions at times
\[
             t+s_r,\qquad s_r=\max(i-(r-a),j).
\]
They are nondecreasing. Their extremes are prescribed, whence
the \(b-a-1\) internal positions have at most
\[
                 \binom{b-a-1+m_{ab}}{m_{ab}}
\]
choices. A zero span determines the entire interior, even if
the two anchors are never at the same position simultaneously.

To recover the positions at t undo the internal gates in order
of decreasing time and then decreasing rank. At step u for
rank r, use the predecessor at u and the successor at \(u-1\).
These are available since \(s_{r-1}\ge s_r\) and
\(s_{r+1}\ge s_r-1\), with the anchor histories supplying the
two ends. With these neighbors fixed, the rank gate is an
involution on the ordered interval between them. It exchanges
the two smallest values if distinct and fixes the others.
This is the section rule of [rank repetition](rank-repeat.md)
applied independently to the different blocks.

To count the codes, select the \(2j\) endpoints in order and
give the two packed position words per interval. They supply
all the section times, spans and external values. Multiplying
the binomial bounds costs at most \(\binom{n+D}{D}\), since
the sum of the numbers of internal positions is at most n.
The B or fewer discarded particles have an ordered position
list in \([0,n-1]\) on the original tick, costing at most
\(\binom{n+B}{B}\) possibilities. Hence A bounds the number
of different full rows using this test, before normalization.

## Low visits and the two ends of I

The whole rectangle evolves as an isolated ordinary sweep
between any two observations. Every full witness connects
the rectangle, so the normalized rows are Catalan by the
[maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
For a low visit give the normalized row at u and the offset
\(u-t\). This row has \(h-c\le n\) sorted positions from 0
through H, giving at most \(\binom{n+H}{H}\) choices. Undo
the offset by the isolated inverse. T possible ticks near the
right edge of I remain, which gives (1). For rectangles rooted
at cut zero use \(Q_0\) directly.

One can also take either orientation in (1). At a tick with
room on the left use the same test on \([t-T,t]\) in ordinary
order. For a staggered section advance from the decoded first
row to the last row of each interval with its supplied anchor
histories. Use the actual positions at t for discarded ranks.
The low-visit rule uses the isolated forward sweep instead.
This costs a factor two on the two code counts. Every tick has
one of the two margins on an interval longer than \(2T\).

## Dispensing with the anchor histories

There is a third test that works even if the anchors themselves
have complicated motion. Number the rectangle's w particles
locally. Choose once per rectangle a list
\(e_1,\ldots,e_{w-1}\in\{0,1\}\), for example all zeros or all
ones. At each tested tick t choose **arbitrary** sample times
\(0\le s_i\le T\), one for each rank. Put
\[
 x_i=P_{c+i}(t+s_i)-P_{c+1}(t),\qquad
 v_i=|s_i-s_{i+1}-e_i|.
\]
Use the test if
\[
      \sum_{i<w}v_i\le V,\qquad
      \#\{i<w:x_i\ne x_{i+1}\}\le F.
\]
For example with zero baseline, different consecutive blocks
of particles may be sampled at their own times. The first cost
is then the sum of absolute jumps in time between blocks. The
second cost counts the changes of site within the resulting
list, including changes between blocks. The test allows widely
separated piles and does not require the last particle to come
close to the first.

To include this option add to the second argument of the maximum
in (1) the term
\[
   (T+1)\binom{n+V}{V}6^V
     \sum_{f=0}^F 2^f\binom nf \binom{n+2V}{f}.             \tag{2}
\]
It is subexponential if \(\log(T+1)+V+F=o(n)\), with no W
requirement for this option. There is only one factor \(T+1\)
regardless of the number of particle blocks.

To prove this encode \(s_1\) and the signed differences from
the chosen list e, costing at most
\((T+1)\binom{n+V}{V}2^V\). For each i one has
\[
                       x_i\le x_{i+1}+v_i .
\]
Indeed at time \(t+s_{i+1}+e_i\) the section inequalities
give the comparison exactly, and rank i has unit speed.
The total of the negative increments in absolute value
is at most V. As \(x_1=0\) and \(x_w<n\), all the increments
together have absolute sum at most \(n+2V\). Give the f
positions where they are nonzero and the signs and positive
magnitudes there. This gives the sum in (2).

Undo the gates in the same order as before, using isolation
at the two exteriors. At a neighboring pair with offsets
\(s=s_i,\ u=s_{i+1}\), only the following values could be
unavailable, specifying times relative to t.

* If \(s<u\), the later sample on the right may require the
  left position at times \(s+1,\ldots,u\).
* If \(s>u+1\), the later sample on the left may require the
  right position at times \(u+1,\ldots,s-1\).

Supply those positions as unit-speed moves from the known
sample. There are at most \(v_i\) moves at the pair, which
gives the remaining \(3^V\) in (2). Now every gate is determined,
so the initial row is unique. The [checks](rank_gap_peaks_tests.py)
include all assignments of four possible sample times on each
Catalan start through width five.

The [implementation](rank_gap_peaks.py) also minimizes the
sum of these two costs for a constant baseline e in
\(O(w(T+1))\) table operations. Given costs C at the current
rank, the next rank at offset u minimizes
\[
 C(s)+|s-(u+e)|+[P_{c+i}(t+s)\ne P_{c+i+1}(t+u)]
\]
over the preceding offset s. On \(s\le u+e\) keep the running
minimum of \(C(s)-s\), both overall and per occupied site.
Use the overall minimum plus one or the matching site's
minimum, whichever is smaller. On \(s\ge u+e\) sweep backwards
with \(C(s)+s\). Store the minimizing offsets for backtracking.
The tests compare these minima to exhaustive search.

For example, on particles 37 through 66 and outputs 675236
through 681108 of the width-69 [maximizing rectangle](rank-gap-bands.md#reproducing-the-maxima),
the least simultaneous span is 13. The minimum sum of the
two costs over that whole interval is five for both constant
baselines. This example does not estimate the cost on every
shorter window.

## Applying this only to the last short witness

For the [merge bound](rank-gap-bands.md#accounting-for-all-short-witnesses-together)
one can restrict every test to full endpoints with some
witness shorter than S inside I. Denote the resulting bound
in (1) by \(Q'\), using also the short restriction on \(Q_0\).
It replaces Q in the third inequality of that theorem. The
test horizon T is independent of the band threshold S.

Indeed take the last short endpoint at t on a chain promoted
to its first long row z at u. If \(u-t\le T\), the rank range
within z and the offset determine it by isolated reversal.
Otherwise the two exteriors of the last short range stay free
for at least T further ticks, so the tests apply. Across all
occurrences of z with the same indicated range the longest
realization contains all the shorter witnesses in its history,
as in the band bound. A chain ending at full width without
promotion is already charged to the short \(Q_0\).

The [decoder](rank_gap_peaks.py) obtains the narrowest section
in a single pass through the two anchor histories. The
[tests](rank_gap_peaks_tests.py) check every interval of ranks
on seven consecutive rows from every Catalan start through
width seven. They include strict improvements over simultaneous
sections. They also verify both offset cases at the first
long promotion and the low-visit and section reconstructions
on packed laps through width 16.

    python3 -m unittest rank_gap_peaks_tests
