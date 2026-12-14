# Binary walks and changing the direction of prediction

At even width \(n=2m\), follow the m marks on the
[paired tape](paired-layers.md). Each mark gives a walk taking
steps of \(+1\) or \(-1\), even on a row in which the mark
stays put. Let D bound the ratio of distinct length-k factors
to k on **each individual binary step word** over the first
phased packed lap, for all \(k\ge1\). Take ordinary factors
without wrapping and \(D\ge1\).

Fix a radius \(R\ge0\). For each pair or triple of consecutive
walks, partition the times of the packed lap into intervals.
On one interval choose one of the walks in this group as source.
Its positions from \(t-R\) through \(t+R\) must determine the
positions of **all members of the group** at time t, for every
t in the interval. Use cyclic contexts, even across a partition
boundary. The source and function may vary between intervals.
Let \(S_b\) sum the minimum interval counts over groups of size b,
with \(b\in\{2,3\}\).

**Theorem.** On the packed lap the largest substring ratio W of
individual even particle positions satisfies
\[
             W=O\big(n(1+R)D(1+S_2)\big).
\]
Thus one may replace W by this expression in the
[short peak counter](rank-peak-bits.md). There is also a counting
bound in \(\operatorname{poly}(n,1+R,D,1+S_3)\) bit work from n
alone using the [rank history counter](rank-history.md). This
second bound needs no additional peak data. Both growth questions
remain open. The counter need not find a partition or be told R.

The use of future positions has a specific advantage. Let C count
pair intervals with the same rule except that the source context
is \(t-2R,\ldots,t\). Then even the **period itself** satisfies
\[
               p\le\operatorname{poly}(n,1+R,D,1+C).
\]
This limits an approach based purely on causal predictions.

## The binary walks

Start time at zero, with the packed marks in sites \(0,\ldots,m-1\).
Number marks from zero. At time t, write \(s_j(t)\) for mark j's
site before the row with bond starts of parity \(m-1+t\). Round
\(s_j(t)\) **up** to that parity to get \(H_j(t)\). This is the
right endpoint of its bond in the preceding tiling, including a
possible exterior site on the left. Then
\[
 H_j(t+1)-H_j(t)\in\{-1,1\},\qquad
 s_j(t)=\min(H_j(t),H_j(t+1)).
\]
Indeed the mark stays in its scheduled bond, with left endpoint
\(s_j(t)\) or \(s_j(t)-1\). The right endpoint of that bond
is its next H.

The incoming direction at H continues straight if and only if
\[
 j>0,\quad H_j(t)-H_{j-1}(t)=2,\quad
      (j=m-1\ \text{or}\ H_{j+1}(t)>H_j(t)).                \tag{1}
\]
In all other cases the walk reverses. A bond with a single mark sends it
straight through if the preceding bond was occupied, and reflects
it otherwise. In a bond containing two marks each returns along
its incoming direction, by keeping marks in sorted order. Thus
the position triple and the previous velocity suffice to evolve
each walk.

Let \(P_i(t)\) be the ordinary position of the i-th particle
numbered from one. The paired retiming gives
\[
\begin{aligned}
 P_{2j+1}(t+m-j)&=\min(H_j(t),H_j(t+1))-j,\\
 P_{2j+2}(t+m-1-j)&=H_j(t)-j-[H_j(t)=H_{j+1}(t)] .
\end{aligned}
\]
Omit the final test for the last mark. Indeed the even partner
uses the rounded site unless a following mark occupies that same
bond, in which case it must keep the original site. Conversely
add j to the even position and round up to parity \(m-1+t\) to
recover H. In particular D itself is bounded by \(O(W)\), since
a binary factor needs only one extra position and the starting
parity, with at most k new factors across a cyclic seam.

## Charging intervals

A single H has at most \((3m+1)(D+1)k\) cyclic length-k
factors. Choose the initial position and a factor of the binary
steps. Wrapping adds at most k factors, and lengths above p have
at most p possible phases. For a group partitioned into s
intervals, any length-k factor contained in one interval follows
from the chosen source's length-\((k+2R)\) context. At most sk
more starts cross the cuts, counting the lap seam. Hence all
group ratios cost \(O(sn(1+R)D)\).

The second position formula proves the W estimate, using the
single path at the last rank. For adjacent particle motions,
the [four-letter rank rule](rank-history.md#result) reads each
move from consecutive positions and distinguishes the two kinds
of stay by comparing to the new position of the preceding rank.
Thus three consecutive ordinary positions as functions of time
suffice for two adjacent motions. The formulas use at most three
consecutive H paths and a constant number of extra ticks for
these tests. For example, the positions of ranks \(2j,2j+1,2j+2\)
use paths \(j-1,j,j+1\). This proves the claimed bound on the
ratios of all adjacent motion pairs, which
[suffice for counting](rank-history.md) by converting the joint
motions to separate grammars at each visited site.
Widths two and four can be handled directly.

## Why the causal version forces a small period

Assume \(m\ge2\) and take \(r=\max(2,2R+1)\), allowing one
extra past position when \(R=0\). Refine all the causal pair
partitions together, into at most \(1+C\) intervals. On each
refined interval direct every path edge from its predicting
endpoint to the other. Every vertex is reachable from a source
with no incoming edges, since this is an orientation of a line.

Set \(K=(3m+1)(D+1)r\), rounded up. At each source the r
positions ending at t determine its next step by (1). Both
neighbors, when present, are given by the causal predictions.
There are at most K different such histories. On an interval
longer than K, some history repeats within its first \(K+1\)
times. Determinism makes the rest of that source's path periodic
with period at most K after discarding K initial times. Each
directed edge then transmits the period of its source endpoint
to the other endpoint after losing at most \(r-1\) additional
times. In particular after discarding \(K+(m-1)(r-1)\) times,
every adjacent pair has a common period at most K. Different
pairs may have different periods.

If at least \(K^2+2\) consecutive times remain, extend each
periodic pair forever. Neighboring extensions agree on the
shared walk, since the least common multiple of the two periods
is at most \(K^2\). The turn rule (1) holds forever too. Each
triple repeats with period at most \(K^2\) and there is a full
period of checked turns with both incident steps in the interval.
The extensions are therefore the actual continuation of the
trajectory by determinism.

Only the packed phased root has \(H_{m-1}=m-1\). All m sites
through \(m-1\) must then be occupied, and the parity of that
endpoint forces the starting phase. This event recurs on the
continuation, so its spacing p is at most K. In the remaining
case all intervals have length less than
\(K+(m-1)(r-1)+K^2+2\). Summing those lengths proves the bound.

## Exact measurements

The [scanner](paired_history.cpp) takes even width, radius and
lap cap. It refuses to measure a partial lap. It prints the
period and one line per zero-based mark j giving the numerator
and denominator maximizing the individual binary ratio, then
the ordinary even position ratio for rank \(2j+2\). Each group
line gives its size, first mark, two-sided interval count and
causal interval count. Use the existing
[suffix-array procedure](local_history_measure.h) for ratios.
Context labels are exact via cyclic prefix doubling with a final
overlap if needed. Extend each interval greedily, retaining for
each possible source the first output seen at each context.
Discard a source upon a conflict. Split immediately before all
sources would be lost. This is optimal because any subinterval
of a valid interval is valid. Extending a first piece to the
greedy endpoint can only shorten or remove later pieces.

| n | p | D | W | \(S_2\) | \(S_3\) | C | \(S_2\) at \(4n\) | \(S_3\) at \(4n\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 466 | 284/13 | 76/3 | 7 | 6 | 7 | 7 | 6 |
| 26 | 4,692 | 306/13 | 215/8 | 12 | 22 | 51 | 12 | 20 |
| 34 | 8,920 | 36 | 491/11 | 18 | 85 | 66 | 17 | 62 |
| 36 | 37,586 | 993/5 | 258 | 33 | 399 | 382 | 25 | 205 |
| 42 | 185,444 | 34533/13 | 69641/20 | 257 | 1,423 | 1,626 | 91 | 522 |
| 50 | 439,822 | 141298/29 | 6,542 | 526 | 8,620 | 3,921 | 227 | 4,088 |

R equals n unless stated otherwise. The
[tests](test_paired_history.py) compare the turn rule, unique
root hit and particle formulas against full packed laps through
width 26. Literal factor sets and dynamic programming check the
scanner through width 18.

    g++ -O3 -std=c++17 paired_history.cpp -o /tmp/paired-history
    /tmp/paired-history 50 50 500000
    /tmp/paired-history 50 200 500000
    python3 -m unittest test_paired_history
