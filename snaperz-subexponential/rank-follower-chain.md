# One split bit on a chain of peaks at different heights

Consider a particle Y with consecutive **duration-two peaks**.
Each peak consists of two visits to its site, entered by a right
move and left by a left move. Between peaks, descend one site at
a time, spend b visits at the bottom, and ascend one site at a
time. The two legs must be nonempty and can have different lengths.
The bottom duration b can change from valley to valley.

**Theorem.** Suppose no two consecutive valleys have durations
2 and at least 3 in either order. Then the positions of Y determine
all input splits on its stays up to **one bit for the entire chain**.
Every peak below the highest site splits, and all peaks at the highest
site have the same split bit. No bottom stay splits. The theorem
holds at either parity and does not require the heights or the
valley shapes to be periodic.

In particular it applies when the bottom durations are all one,
all two or all at least three. In a general chain one may cut at
each of the specified changes of duration. We give the exact local
restriction at such a change below.

## Two incident valleys

For one valley from height g down to a bottom of duration b and
back up to h, use the [frozen height](rank-periodic-valleys.md#the-stronger-statement)
r of the b-th follower. We have \(r>\max(g,h)\), with infinity
allowed. At either endpoint of height x the peak's input split
is \([r>x+1]\). If \(b=1\) and this bit is one the gap exceeds
one. If \(b\ge2\) and this bit is one the gap is one.

Consider a peak at h with visits at times 0 and 1. Denote the
incoming and outgoing valley parameters by \((b,r)\) and \((c,s)\).
These must satisfy the following rules.

* If the peak does not split, \(r=s=h+1\).
* On a split with either \(b=1\) or \(c=1\), both are one and
  \(r=s\). Indeed the same first follower at time 0 must have
  a gap exceeding one for both valleys and is at both r and s.
* On a split with \(b,c\ge2\),
  \[
       c\ge3\ \Longleftrightarrow\ r=h+2,\qquad
       b\ge3\ \Longleftrightarrow\ s=h+2.
  \]
  Moreover if both durations are two then \(r=s\ge h+3\).

This last rule implies equality when both durations are at least
three as well. Hence on the chains in the theorem the same r applies
throughout. For maximum height H it is at least \(H+1\), proving
the split claim. Bottom stays are J by the valley argument. A
single peak with no intervening valley trivially costs one bit.

Two further restrictions follow. At a peak with both adjacent
durations at least three, h is either \(r-1\) or \(r-2\). At one
with both durations two the value \(r-2\) is forbidden.

## Proof of the rule on a split of gap one

Write \(Z_j\) for the j-th follower of Y and set \(z=h+1\).
The incident valleys give two staggerings of the same ranks.
\[
 \begin{aligned}
   Z_j(1-j)&=z &&(1\le j<b),& Z_b(1-b)&=r>z,\\
   Z_j(0)&=z &&(1\le j<c),& Z_c(0)&=s>z.
 \end{aligned}
\]
Update \(Z_b\) at time \(2-b\) from the incoming staggering.
Its updated predecessor is z, so it reaches z exactly if \(r=z+1\).
Otherwise it stays at r. This includes the absent case.

Now take \(j=b-1,b-2,\ldots,2\). At the step ending at \(2-j\)
both the old site and the updated predecessor of \(Z_j\) are z.
It stays at z precisely when \(Z_{j+1}(1-j)=z\), otherwise it
moves to \(z+1\). These comparisons propagate the previous test
all the way to \(Z_2(0)\). Thus \(Z_2(0)=z\) exactly when
\(r=z+1\). The outgoing staggering says this is equivalent to
\(c\ge3\). If \(b=c=2\), the first update alone gives
\(s=Z_2(0)=r\).

For the other implication use the same test backwards. The
[rank gate](facilitated-sweep.md#particle-gates-and-reordering)
is involutive with its neighbors fixed. At each j put
\(\widetilde Z_j(t)=Z_j(1-j-t)\) and
\(\widetilde Y(t)=Y(1-t)\). The updated predecessor in this
reversal is the original updated predecessor, and the old
right neighbor is the original old right neighbor. Thus the
same gate applies and the two staggerings exchange roles.

## Use in the factor bound

On a rightward edge of the [cut transfer](rank-follower.md)
one can exempt all free stays of these peaks from the endpoint
predictors. Suppose K such chain intervals suffice across all
rightward edges, in addition to the earlier E individual omissions.
Let L be the largest number of rightward edges using chain
exemptions on a directed path. With the earlier parameters the
deterministic bit cost becomes
\[
             \operatorname{poly}(n,W,R,E,D,K,3^L).
\]
Thus this option costs subexponential overhead if \(L=o(n)\)
and \(K=\exp(o(n))\). For example, consecutive sources at gaps
\(o(n)\) suffice for this bound on L if the final source is
within \(o(n)\) of rank n.

Indeed take the working window including the n extra ticks on
the right. Windows that cross an interval endpoint cost
\(O(k+n)\) starts per interval. In a window wholly inside a
chain the tagged path H gives all the needed split bits except
on the free peak stays. Among those, all below their observed
maximum height split, and the ones at their observed maximum
agree. This remains true if there is a higher peak outside the
window. Hence each H factor gives at most two outputs across
all contained windows together. The original prediction applies
to the other windows with its coefficient one. This changes
the parent coefficient to at most three on the specified edges,
which gives the stated bound after iteration. The same argument
for both tags applies since H already records J.

The [tests](rank_follower_chain_tests.py) check the rules on all
staggered lists of six positions in \([h,h+5]\), allowing a fresh
outside tie at each update. They also check every applicable peak
on packed laps through width 23, finding changes of frozen height
in both allowed directions.

    python3 -m unittest rank_follower_chain_tests
