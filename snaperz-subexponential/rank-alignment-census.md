# Measuring the least separation scale on a literal lap

The [census](rank_alignment_census.cpp) computes the least integer
\(L\ge1\) [separating the marks](rank-alignment.md) in the
[position pair counter](rank_separation.py). The time to obtain one
measurement still includes the whole packed lap.

Let \(P_j(t)\) be the position of particle j starting with rank one.
Write \(X=P_{j-1},Y=P_j,Z=P_{j+1}\) and take times \(1\le t<p\),
omitting the final return of period p. Use
\[
  S(t)=(Y(t-1),Y(t)),\qquad
  A(t)=[X(t)=Y(t-1)=Y(t)],\qquad
  B(t)=[Y(t)=Y(t-1)<Z(t-1)] .
\]
On each rank j, join t to \(t+d\) for \(d>0\) when the two S
neighborhoods of inclusive radius \(Ld\) are present in full and
identical. Require that no connected component contains both marks.
The second rank and, for even widths, all even ranks, have no B
on a stay by the [rank gate](rank-peak-bits.md#the-three-outcomes).
The remaining ranks are the only ones requiring a check.

## Results

Widths **1 through 46, 48, 50, 52, 56, 69** all have least scale
one, except for the following four with least scale **two**. The
table gives one pair of marks joined at scale one. Here h is the
shared position. For width 56 the first merger found uses B at
508419, A at 508429 and A at 508439 in a chain with shift ten.
The table shows its first edge.

| n | p | Rank j | h | A time | B time | Shift |
|---:|---:|---:|---:|---:|---:|---:|
| 42 | 185444 | 37 | 27 | 119523 | 119529 | 6 |
| 52 | 1527300 | 33 | 23 | 1085711 | 1085717 | 6 |
| 56 | 926640 | 27 | 21 | 508429 | 508419 | 10 |
| 69 | 1125011 | 29 | 24 | 670405 | 670413 | 8 |

In the first two rows Y locally repeats four visits to h and two
to \(h-1\). These differ from the
[period-three and period-four chains](rank-peak-context.md#the-split-indicator-on-two-short-oscillations)
that created ambiguous peak keys. On those chains the split mark
at the sole stay at h is constant, preventing two different marks
on that phase of the chain. For example width 50 had 1,723 peaks
on a single ambiguous key at radius 200, but scale one suffices
on its entire lap. The census gives no general bound on L.

## All shifts in near-linear time per rank

Let \(N=p-1\) and number the S letters \(0,\ldots,N-1\) temporarily.
For shift d consider each maximal interval \([a,b)\) on which
\(S(i)=S(i+d)\). Only \(b-a\ge2d+1\) matters. The candidate lower
endpoints are \(a+d\le i<b-d\), and the last scale containing the
edge from i to \(i+d\) is
\[
                        \left\lfloor
       \min(i-a,b-1-i)/d\right\rfloor .
\]
Test starts that are multiples of d for d consecutive agreements.
Every relevant interval contains such a block. On a hit extend
to the maximal interval, then skip the remaining starts through
its first disagreement. A table of exact substring names at
power-of-two lengths answers each block test by two comparisons
of overlapping blocks. The two extensions take \(O(\log N)\)
comparisons by testing these lengths in decreasing order. Build
names by radix sorting pairs of previous names, with no hashing.

**Dropping edges.** In each range \(2^k\le d<2^{k+1}\) keep
only the *first* eligible shift from each lower endpoint i. This
preserves the components at every scale. To prove it, suppose
\(d<e<2d\) at the same endpoint, with the d-edge present at
scale one and the e-edge present at scale L. Then
\[
 [i-d,i+2d]\subseteq[i-Le,i+(L+1)e].
\]
The inner word has period d, the outer word period e. The inner
word has at least \(e+d\) letters. Thus all its residue classes
modulo e agree with their translates by d, since a whole set of
e consecutive letters has its d-translates in the inner word.
The entire outer word is therefore periodic with period
\(g=\gcd(d,e)\). The path from i to \(i+e\) by g-steps lies
inside it even after adding radius \(Lg\) at every vertex.
These shorter edges exist at scale L. Inducting on the discarded
shift proves the claim. It is also safe to skip every endpoint
whose central letter never carries one of the two marks, since
a component has just one central letter.

Scan d in increasing order and remove each used lower endpoint
from a successor list for its range, using path compression.
There are \(O(N\log N)\) block tests, interval queries and
retained edges altogether. The simple successor structure costs
at most logarithmic amortized work per operation. Finally bucket
the retained edges by last scale and join components in decreasing
order of scale, starting with singletons. Store one representative
of each present mark. The first mixed component determines the
greatest failing scale, or there is none and the answer is one.
This takes \(O(N\log^2 N)\) word operations per rank and
\(O(N\log N)\) extra words. The code also stores all positions
using one byte per particle and time.

## Reproduction

From the project directory run

    g++ -O3 -std=c++17 rank_alignment_census.cpp -o /tmp/align-census
    /tmp/align-census $(seq 1 46) 48 50 52 56 69
    python3 -m unittest test_rank_alignment_census

The columns are width, period, first rank attaining the maximum
when it exceeds one, least scale, representative A and B times,
and the shift of the edge completing the first mixed component.
The two representatives need not be adjacent. Zeroes denote
absent witnesses. The measurement program caps the lap at three
million sweeps and the width at 255. The [tests](test_rank_alignment_census.py)
compare with explicit component construction on binary words,
perturbed repetitions and small packed laps. They also check
the width-42 conflict against a separate scalar trajectory.
