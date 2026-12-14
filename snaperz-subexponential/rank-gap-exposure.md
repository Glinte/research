# Ordered rank samples for the hidden pieces

The [leaf interval bound](rank-gap-tapes.md) charges a hidden
piece by the smaller of its own period and the number of paths
from the leaves to its vertex. Here is a bound on that second
number using the productive [root graph](rank-gap-root.md) alone.
It works on the whole lap too.

Ascend a path from a leaf. At each step the new parent exposes
a string of particle positions. **All the strings fit together
into a single nondecreasing list of length at most n**, even
though they are sampled at different times. Predict each new
letter and pay only for wrong predictions. In particular many
choices on a step can cost one sample.

## Which positions to expose

Use one-based ranks and zero-based sites. Fix one vertex v as
target and keep only paths to v. Alternatively keep every path
to any full-width sink. Write L for their total number starting
at cut one and A for the number of possible starting types.
These are respectively the leaf count \(l_v\) and a number at
most M for one target. For all sinks L is the packed period p.

Suppose a child x of width c leads to a parent of type \((c,y)\)
of width b. Write the positions
\[
                      y_{c+1},\ldots,y_b
\]
with a bit marking the last position. Among the possible parents
of x these marked strings are distinct. Indeed at the occurrence
of x, rank \(c+1\) stays at a fixed q until the close. There
rank c first reaches \(q-1\) and rank \(c+1\) drops to it.
Thus \(y_{c+1}=q-1\) determines the first c entries too, by
running the isolated prefix from x to the first hit of that
height. This is the [closing rule](rank-gap-extract.md#share-whole-child-lists).
It proves uniqueness regardless of the computational cost of
the isolated sweep.

The first new position is **strictly greater** than the last
position in x, which was at most \(q-2\). The others are sorted.
Consequently concatenating the strings on the path preserves
the order of positions, and each rank after the starting width
is used exactly once up to the final width. With a single target
of cut a, the last edge costs nothing. At width a that target
is forced since each of its children has width a. Omit this edge
and use a in place of n in the code below. For a leaf target
there is just one path.

## What the sample count bounds

At each x predict the next marked position from the part of
its string read so far. The predictions can be arbitrary but
must be known to the decoder. On a mistake give the rank, the
true position and the true end bit. The starting type and this
list recover the whole path. Read in increasing rank, using
the default at every unlisted rank. At an end bit the parent
is identified and its own predictions start afresh.

For exactly j mistakes the number of paths is at most
\[
           A\,F(n,j),\qquad
           F(n,j)=2^j\binom nj\binom{n+j-1}{j}.               \tag{1}
\]
Indeed the ranks are strictly increasing and the positions are
weakly increasing. If a fraction \(\rho>0\) of paths has at most
k mistakes, then
\[
           L\le (A/\rho)\sum_{j=0}^k F(n,j).                 \tag{2}
\]
There is no factor per edge or power of M depending on k.
An average \(\mu\) over all paths allows \(k=\lfloor 2\mu\rfloor\)
and \(\rho=1/2\), by Markov's inequality.

For each [piece](rank-gap-tapes.md) one may instead select one
leaf per distinct row, giving \(\min(l_v,\text{period})\) paths.
Use (2) on this subset with its own fraction. A different vertex
or piece may use different predictions. If \(M=\exp(o(n))\)
and \(k+\log(1/\rho)=o(n)\) uniformly, then \(H=\exp(o(n))\)
since \(\log\sum_{j\le k} F(n,j)=O(k\log(1+n/k))\) for positive
sublinear k. This suffices for subexponential counting from n
alone by the merge bound. One may ignore pieces of sublinear
width using their Catalan bound. Applying this same condition to
all full-width paths would bound p itself. Neither growth estimate
is known.

Conversely, an exponentially large hidden piece with subexponential
M would force **linearly many mistakes on all but an exponentially
small fraction** of the selected leaves along the witnessing
subsequence, for any common predictor. This follows by choosing
a sufficiently small positive constant for \(k/n\) in (1).

## Predicting without expanding paths

The [implementation](rank_gap_exposure.py) forms a prefix tree
of marked strings at x. Give a parent y weight \(W(y)\), the
number of ways to continue from it to the target, computed by
addition in descending width. At each string prefix predict the
symbol with largest remaining weight. Under uniform paths the
conditional probabilities are proportional to these weights,
including after any fixed preceding path. This minimizes the
mean mistakes. A miss at least halves the surviving weight.
Hence even the worst path starting at x has at most
\(\log_2 W(x)\) misses, by telescoping over edges. An alternative
is to weight each candidate equally at the start of its local
tree. Then an edge increasing the width by d from a child with
B possible parents costs at most \(\min(d,\log_2 B)\) samples.

The total mistakes on all paths are the sum over edges of their
local costs times \(l_x W(y)\). The maximum follows by a longest
path computation with these local costs. Both calculations are
polynomial in the supplied graph size.

| n | p | M | A | Mean misses | Worst |
|---:|---:|---:|---:|---:|---:|
| 19 | 936 | 179 | 113 | 1.9829 | 6 |
| 25 | 3753 | 239 | 147 | 2.6115 | 7 |
| 31 | 115318 | 1785 | 528 | 4.0567 | 10 |
| 35 | 201661 | 2538 | 665 | 4.2565 | 10 |
| 50 | 439822 | 4862 | 973 | 4.8210 | 11 |
| 69 | 1125011 | 8821 | 1621 | 5.3385 | 12 |

These measurements use all sinks with the reference scanner.
Here are the same costs restricted to all paths into one vertex
attaining H, breaking ties by the largest event in tuple order.

| n | H | Cut | Width | Paths | A | Mean misses | Worst |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 14 | 8 | 16 | 14 | 13 | 0.0714 | 1 |
| 25 | 120 | 16 | 25 | 428 | 73 | 1.4860 | 5 |
| 31 | 428 | 16 | 31 | 428 | 73 | 1.4860 | 5 |
| 35 | 470 | 20 | 35 | 470 | 95 | 1.4979 | 5 |
| 50 | 1418 | 24 | 50 | 1418 | 97 | 2.1671 | 6 |
| 69 | 5686 | 36 | 66 | 5686 | 173 | 2.7088 | 7 |

The [tests](rank_gap_exposure_tests.py) check every packed path
through width 22, each single target through width 17 and the
common left prefix at equal height through width 26.

    python3 rank_gap_exposure.py 19 25 31 35 50 69
    python3 rank_gap_exposure.py --peak 19 25 31 35 50 69
    python3 -m unittest rank_gap_exposure_tests
