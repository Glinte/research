# Bounding histories from a cut in either direction

Let \(P_i(t)\) be the site of rank i on the packed lap with both
endpoints, \(0\le t\le p\). Write
\[
  S_i(t)=[P_i(t)<P_{i+1}(t)],\qquad S_n(t)=1,\qquad
  G_i=(P_i,S_i),\qquad H_i=(P_i,J_i).
\]
Here \(J_i(t)\) indicates a blocked stay on the tick ending at t,
with zero at time zero and throughout rank one. Thus \(G_i\)
observes a split at every row and \(H_i\) distinguishes the two
kinds of stays. Let \(d_V(k)\) count length-k factors without
wrapping, and call the maximum of one and \(d_V(k)/k\) over
positive k the ratio of V.

**Forward transfer.** For any \(i<n\),
\[
         d_{H_{i+1}}(k) \le d_{G_i}(k+n+1)+2n+1.
\]
There is no multiplier for the initial position of the follower.
The only additional bits needed to pass from \(H_{i+1}\) to
\(G_{i+1}\) are splits on the inputs to **free stays**.
In particular when \(i+1\) is even at even width no additional
bits are needed.

This gives a counting bound starting with a single cut of one's
choice, or several cuts. The [earlier endpoint method](rank-fringes.md)
passes from higher to lower ranks. Using \(G_i\) permits iteration
in either direction with coefficient one, and has a sparse anchor
variant below. Bounds on the growth of the parameters remain open.

## A long wait costs just a constant word

Write \(Y=P_i,Z=P_{i+1}\). At a tie \(S_i=0\) the position of Z
is known. From then on both Z and its J bit follow from \(G_i\)
by the [rank gate](rank-history.md#result). When the old Z is
equal to the new Y, the new split bit decides between J and a
right move. Otherwise the gate needs no bit.

Consider a run of untied rows. Z cannot move left or use J there,
since either would give a tie. Every right move strictly inside
the run requires old gap one. Indeed the old Z must be the new Y
and Y can advance only one site. Gap one on an output row is
possible only after a right move of Z. Thus inside the run all
right moves precede all free stays. After n successive untied
transitions Z is constant with gap at least two until the next
tie. That next tie must be a left move, since a gap of at least
two cannot fall to zero by the motion of Y alone.

To read k output rows look at \(G_i\) with \(n+1\) extra rows
on the left. If a tie occurs in the padding, walk forward from
there. If the first tie occurs at time u inside the target,
all earlier target letters are \((Y(u)+1,0)\), and the letter at
the tie is \((Y(u),0)\). If no tie occurs the target consists of
a single repeated letter \((z,0)\) with at most n choices across
**all** such factors. At most \(n+1\) starts lack padding. This
proves the inequality. The [decoder](rank_follower.py) reports
the last case separately.

To restore \(S_i(t)\) from \(H_i\) inspect the first non-left
move starting on row t or later. A left move preserves tie status,
a right move requires a split, and a J stay requires a tie. This
is the [tie test](rank-peak-bits.md#recovering-the-next-particle-from-a-tie-test).
The first non-left move is within n ticks if these ticks are
available. Only the free case needs the extra input bit.

## Parameters for choosing a direction

Orient every edge between consecutive cuts. Call every cut with no
incoming edge an anchor. A single chosen cut suffices by orienting
both sides away from it. Let W bound the ratios of the anchors'
\(G_i\). For even anchors at even
width the ratio of \(P_i\) suffices up to a polynomial in n, by the
tie test and absence of free stays. More generally a bound on
individual adjacent position pairs at the chosen cuts suffices.
Each edge points from a parent to a child. A child can have two
parents. Following either parent always leads back to an anchor.

Use radius \(R\ge1\). On each parent edge consider the plateaus
of one path Y, with maximal constant positions on \([s,e)\).
The interior times are \(s<t<e\), indexing the stays. Choose
the input word V and the interior symbols to predict as follows.

| Parent to child | Y | V | Symbol at interior t |
|---|---|---|---|
| \(i+1\) to i | \(P_{i+1}\) | \(G_{i+1}\) | \(P_i(t)\) |
| i to \(i+1\) | \(P_{i+1}\) | \(H_{i+1}\) | \(S_{i+1}(t-1)\) if free, zero if blocked |

The first direction is called left and the second right. No
predictions are needed to the left into cut 1, whose position is
fixed, or to the right into cut n, whose split bit is fixed.
To the right, omit plateaus with all stays blocked. Consecutive
stays have one kind by [unit speed](rank-peak-bits.md#the-three-outcomes).

Allow E exceptional plateaus in total. For every other plateau
require two correct predictions at each interior t, one from
\(V[s-R,t+R]\), the other from \(V[t-R,e+R]\), with closed
intervals and end padding. The functions may differ by edge and
direction of reading, and do not get the time. For each edge pool
the interior symbol strings of all required kinds of plateaus with
more than R stays, **including** the exceptional ones. Let D bound
one and the count of distinct length-k factors divided by k in
each pool, without joining strings. Thus the right pools contain
only binary strings of input splits within long free runs.

**Theorem.** From n alone the period, midpoint bit and physical pulse
count take deterministic bit work \(\operatorname{poly}(n,W,R,E,D)\).
The anchors, directions and predictors are used only for the bound.

## Counting factors

For an edge from a to c we have
\[
 d_{G_c}(k)\ \le\ d_{G_a}(k+4n+4R+4)
      +O\big((k+n+R)(1+E+nD)\big).
\]
When enlarging a factor length, charge the extra starts that run
past an end separately. This convention covers even a requested
length larger than the lap.

On a left edge take the k target times. Outside plateau interiors
\(P_i(t)=\min(Y(t-1),Y(t))\) for \(t>0\), by the rank gate.
Its split is read by comparing it to Y. On a right edge include
another n times on the right, enough to use the tie test. Apart
from free stays, the positions and J tags of Y then suffice.
Include a margin \(2R+1\) on both sides of this working window
in V. There are \(O(n+R)\) boundary starts.

* If the working window is wholly within an interior of more than
  R stays, choose its target symbols from the pool and a constant
  site of Y. On a right edge only the k free bits on the following
  ticks are needed, or the output split is always zero in a blocked
  run. This gives \(O(nDk)\) factors in all.
* At most \(O(k+n+R)\) other starts per exceptional plateau meet
  its interior. Either they cross an endpoint or the interior
  itself has length at most R.
* Otherwise any interior meeting the window has an endpoint visible
  in it, or has length at most R. In the latter case an endpoint
  is within R places of the window. The enlarged V identifies the
  endpoint by the change of Y and supplies its prediction context.
  Thus each enlarged V gives just one target on these starts.

To the left V is the parent itself. To the right apply the forward
transfer once to bound the enlarged V from the parent. This proves
the inequality. Along any parent chain k grows by \(O(n(n+R))\),
with coefficient one on the next count throughout. Thus all cut
ratios are polynomial in the stated parameters.

## Keeping both marks together

We also obtain polynomial ratios for \(T_i=(P_i,S_i,J_i)\). Rank
one has \(J_1=0\). For each \(i<n\) use the chosen direction of
the edge between i and \(i+1\) to bound \(T_{i+1}\).

* To the right the working word already includes the J tag.
  Inside a long plateau interior the tag is constant, giving at
  most two possibilities per output. The terminal split is fixed.
* To the left the input \(G_{i+1}\) contains Y and its split bit.
  On each stay of Y the tag is the test \(P_i(t)=Y(t)\), which
  the endpoint argument determines, including the fixed case
  \(P_1=0\). Inside a long plateau interior take a factor of
  \(G_{i+1}\) and either constant J tag. The same exceptional
  and boundary charges apply.

This last estimate is made once after bounding the cuts, so the
factor two does not compound. A length-\((k+1)\) factor of
\(T_i\) and one initial follower position determine k adjacent
motions with both stay tags. The first rank in this pair has its
tag already and the second uses the rank gate. The factor and
[grammar bounds](local-history.md#4-bounding-the-number-of-phrases)
now give the stated work for the [rank history counter](rank-history.md#compressed-evaluation-and-discovery)
including discovery.

## Sparse supports and grouping errors

There is an alternative to bounding the long pools. Name support
positions \(P_j\) with ratio at most W, adding \(P_1=0\) and the
fixed exterior \(P_{n+1}=n\). Only positions are needed on these
supports, in addition to the earlier cut bounds at the anchors.
Suppose successive supports are at most b ranks apart and put
\[
                  B=\binom{n+2b+2}{2b+2}.
\]
Then B can replace D. As in the
[strip argument](rank-anchors.md#a-strip-of-ranks), knowing two
boundary positions on an interval and the initial positions
strictly between them suffices to walk every interior rank.
For boundaries at distance at most \(2b+2\) there are at most B
weakly ordered initial lists. Inside a plateau use its constant Y
as one boundary, with at most n site choices. To the left choose
the nearest support at or below i to read \(P_i\). To the right
choose the nearest support at or above \(i+2\) to read the next
position \(P_{i+2}\), hence Y's split. This gives \(O(nBWk)\)
possibilities pooled over all such length-k windows on the edge.
The joint tag argument is unchanged.

In this version we may also replace E by \(Q,K\) as follows.
List K intervals in total across all edges. For an interval on
edge i choose two boundaries \(a\le i,\ c\ge i+2\) at distance
at most \(2b+2\). Require one position word to be a support and
the other to have period at most Q on this interval. Exempt every
plateau whose interior is contained in one listed interval for
its edge. Each working window contained in the interval costs
at most \(O(QBWk)\) factors of the target length k, by fixing
the supported factor, the phase and the initial list. This
also gives both tags since all three positions are present,
allowing two choices for a J tag at the first time.
Windows meeting an exempt interior without being contained
cross an interval endpoint and cost \(O(k+n)\) per interval.
The resulting work bound is
\(\operatorname{poly}(n,B,W,R,Q,K)\). In particular
\(\log B=o(n)\) for \(b=o(n)\).

## Measurements with one anchor

The [census](rank_follower_census.py) uses the
[maximal matching](rank-fringes.md#measuring-conflicts) on each
directed edge. The endpoints of matched pairs suffice for E.
Take \(R=n\). The first two columns of endpoint counts use the
last and first cuts respectively as anchors. Choose the single
anchor minimizing the total count, breaking ties by the maximum
pooled size and then by rank. Size sums the lengths of distinct
pooled strings on one edge and takes the maximum across the chosen
edges. This is a literal upper bound on D when positive.

| n | All left | All right | Selected | Size | Anchor |
|---:|---:|---:|---:|---:|---:|
| 16 | 0 | 14 | 0 | 17 | 13 |
| 21 | 0 | 58 | 0 | 435 | 17 |
| 26 | 4 | 238 | 4 | 435 | 23 |
| 27 | 4 | 130 | 0 | 1,135 | 17 |
| 31 | 240 | 4,636 | 108 | 13,493 | 25 |
| 34 | 12 | 482 | 12 | 4,730 | 25 |
| 35 | 96 | 6,274 | 88 | 45,547 | 34 |
| 36 | 0 | 2,760 | 0 | 7,885 | 33 |
| 42 | 528 | 13,564 | 494 | 55,974 | 39 |
| 50 | 1,436 | 28,340 | 1,428 | 222,887 | 47 |

These are full-lap measurements. They leave the anchor ratios
unmeasured, so the selected cut need not minimize the counting
bound. The [tests](rank_follower_tests.py) check restoration of
split words, padded follower decoding, both predictors after the
omissions and the width-27 census.

    python3 rank_follower_census.py 16 21 26 27 31 34 35 36 42 50
    python3 -m unittest rank_follower_tests
