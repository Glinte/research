# Grouping ambiguous plateaus by one nearby particle

The [plateau predictors](rank-fringes.md) can miss the same way
hundreds of times in a region where a nearby rank repeats a short
word. In that case charge one interval. Its length and the number
of conflicting plateaus in it drop out of the counting bound.

The extra information used in the proof is a bound on substring
counts for **individual positions at a sparse set of ranks**.
The same bound handles all long excursions and the entire motion
of the last particle. Growth of these substring counts and of the
number of required intervals is open.

## A strip of ranks

Use the packed paths \(P_1,\ldots,P_n\) at times \(0,\ldots,p\),
with both endpoints included. Let \(J_j(t)\) indicate a blocked
stay of rank j on the tick ending at t, with \(J_j(0)=0\).
For \(a<j\), a window of the following three inputs determines the
positions of all particles from \(a+1\) through j on that window.

1. The trace of \(P_a\), called the anchor.
2. The positions of ranks \(a+1,\ldots,j\) at the initial time.
3. Either the word \(J_j\) or, when \(j<n\), the trace of \(P_{j+1}\).
   Call the chosen word the control.

Indeed [the rank gate](rank-history.md#result) proceeds from left
to right. At rank j the only query to a higher rank decides between
D and J. This is answered either by the supplied bit at the new
time or by the supplied position at the old time. In particular
\(J_n\) is identically zero.

Fix an integer \(1\le b\le n\). Choose any set of anchors such
that each \(2\le i\le n\) has an anchor \(i-b\le a<i\).
For instance take ranks \(1,1+b,1+2b,\ldots\) below n.
Write \(d_V(k)\) for the number of distinct length-k factors
of a word V without wrapping. Put
\[
  W=\max\left(1,\max_{a\text{ anchor},\,k\ge1}
                 d_{P_a}(k)/k\right),\qquad
  B=\binom{n+2b}{2b}.
\]
Take W to be one for an empty set. With a fixed anchor and
\(j-a\le 2b\), the initial row has at most B choices since its
entries are weakly increasing in \([0,n-1]\). On any one interval
where the control has period at most Q, a length-k window has at
most Q control phases. Its entire strip therefore has at most
\(QBWk\) different factors. In particular \(d_{P_n}(k)\le BWk\)
for \(n\ge2\) by choosing i and j both equal to n.

## Which intervals may be charged

Take the two radius-R predictions of [rank fringes](rank-fringes.md#the-parameters)
at each \(2\le i<n\), with \(X=P_i\), \(Y=P_{i+1}\) and
\(Z=P_{\min(i+2,n)}\). At this cut allow any intervals of times
on which one control for one fixed rank
\[
             i+1\le j\le \min(n,i+b)
\]
has period at most \(Q\ge1\). This means equality of letters d
steps apart throughout the interval for some \(1\le d\le Q\).
Intervals may overlap. The choice of control and j may vary
between intervals.

Exempt any plateau of Y whose **entire interior** lies in one
allowed interval on the list for this cut. On every other plateau
both predictions must be correct at every interior time. Write K
for the smallest total number of intervals on such lists across
the cuts. Two consequences hold unconditionally.

* K is at most the earlier number E of individually exempted
  plateaus. On the interior of a plateau the stays of Y are
  either all J or all F, so \(J_{i+1}\) has period one there.
* All cuts with \(n-i\le b\) together need at most b intervals,
  regardless of local ambiguity. Use \(j=n\) over the whole lap.

**Theorem.** From n alone the packed period, midpoint bit and
pulse count can be computed in deterministic bit work polynomial
in \(n,B,W,R,Q,K\). In particular it suffices to find
\(b=o(n)\) and anchors, radii and interval covers with
\(W,R,Q,K=\exp(o(n))\), since
\(\log B=O(b\log(1+n/b))\). The counter needs none of these
choices as input.

### Position factors

At cut i take a fixed anchor \(i-b\le a<i\). Let \(K_i\) count
the listed intervals there. For each k we have
\[
 d_{X,Y}(k)\le d_{Y,Z}(k+2R)
       +2R+2kK_i+(2+QK_i)BWk .
\]

* A window contained in a listed interval costs at most \(QBWk\)
  per interval by the strip argument, since \(j-a\le 2b\).
  At most \(2k\) windows per interval meet it and cross a boundary.
* Windows wholly in one plateau interior cost at most \(2BWk\)
  **over all plateaus together**. Use \(j=i+1\) with the two
  possible constant controls \(J_{i+1}\). This includes arbitrarily
  long hidden excursions.
* Every remaining window misses all intervals. Each plateau whose
  interior it meets has either its start s or its exclusive end e
  inside the window, and is unexempted. The pair \((Y,Z)\)
  extended by R places to either side identifies a visible endpoint
  by the change in Y and supplies the prediction word from that
  endpoint. At noninterior times use
  \(X(t)=\min(Y(t-1),Y(t))\), with \(X(0)=0\).
  Thus the extended word gives just one output on these windows.
  At most \(2R\) windows run into the lap edges when extended.

The coefficient of the longer factor count is one. Iteration down
from \(P_n\) increases k by at most \(2nR\), so every adjacent
position pair has factor ratio bounded by a polynomial in the
stated parameters. The pair starting at rank one is immediate
since \(P_1\) is constant.

### Motion factors

For the k ticks of a motion factor use \(k+1\) consecutive
positions of \(X,Y\). All moves are visible, and any stay of Y is
J exactly when its output position equals X. To tag the stays
of X, rank one always uses F and rank two has the constant left
neighbor \(P_1\). For \(i\ge3\) consider the **lower** cut
\(i-1\), where the predictor input is \(X,Y\).

Away from its listed intervals the same endpoint argument
identifies \(P_{i-1}\) on the stays of X, except when the whole
window lies in one plateau interior of X. There a single bit tags
all stays. Boundary crossings cost at most \(2(k+1)\) per interval.

Inside a listed interval at the lower cut the strip supplies the
positions through j, with \(j\ge i\). If \(j>i\), this includes
\(P_{i-1},X,Y\). If \(j=i\) and the control is a position, it
supplies Y as well. Both cases cost at most \(QBW(k+1)\) per
interval. In the remaining case the control is \(J_i\) itself.
Combine at most Q phases with the already bounded position
factors of \(X,Y\). This last multiplication occurs only once,
after the iteration for positions.

Thus adjacent four-letter motion pairs have polynomial factor
ratio. The [factor to grammar bound](local-history.md) and
[rank history counter](rank-history.md#compressed-evaluation-and-discovery)
give the theorem. Conversely, when the original fringe parameters
are small, the position bound there already implies small W for
any anchors. The new criterion permits grouping the conflicts
without requiring a separate bound for excursion words.

## Finite checks

The [diagnostic](rank_anchors.py) takes the endpoints of the
maximal matching from [rank fringes](rank_fringes.py) as a fixed
set of plateaus to cover. For the first uncovered interior it
takes a longest allowed interval starting there. This is optimal
for that fixed set. Any interval covering that interior can be
trimmed on the left to its start without losing periodicity or
any later interior. Extending as far as possible among all controls
then covers at least the same initial segment of the remaining
interiors. The resulting number is an upper bound on K. Choosing
the matching endpoints first has no claimed approximation ratio
for K.

Here \(R=n,\ b=1,\ Q=3\). The rows concern interval counts only.
At this small b almost every rank is an anchor.

| n | Matching endpoints | Cover intervals |
|---:|---:|---:|
| 26 | 4 | 4 |
| 27 | 4 | 4 |
| 31 | 240 | 20 |
| 34 | 12 | 8 |
| 35 | 96 | 62 |
| 42 | 528 | 337 |
| 50 | 1,436 | 1,008 |

At width 31, rank 25 alone contributes 170 matching endpoints.
Their interiors fit in \([36132,36545)\) and \([78811,79228)\),
both with period three on \(P_{27}\). These are the position
controls for \(j=26\).

The [tests](test_rank_anchors.py) reconstruct strips from both
kinds of control, verify the remaining prediction keys, and
compare greedy grouping with exhaustive segmentation on small laps.

    python3 -m unittest test_rank_anchors
    python3 rank_anchors.py 26 27 31 34 35 42 50
