# A binary tree of equal covers with common ranges at each level

The [repeated pairs](rank-spread-pairs.md) can be required to nest
through **linearly many binary splits** when factor growth is
exponential. The two branches at every split lie in the two
exclusive parts of that very pair. There is no separate bound on
the number of children of an interaction. The tree is built by
optimization on intervals, independently of the interaction graph.

Write a and b for the left and right collision bits at one site.
They indicate positive occupancies on both sides of the respective
bond. Use ordinary outputs 1 through p, and let B be the largest
number of distinct nonconstant length-k factors of \((a,b)\)
divided by k, over all sites and positive k, taking at least one.
The [two-edge counter](rank-local-pairs.md) takes polynomial work
in n and B. Reversing the lap and including the root affects only
end factors, and there are at most four constant words per length.
All results below also hold with the three support bits in place
of the collision pair.

Use **one** observation throughout. Take the earliest occurrence
of each nonconstant k-word, breaking ties by site. Write C(X)
for the number wholly inside X at the chosen site j. All arguments
of [the pairs proof](rank-spread-pairs.md) apply to the collision
pair directly. If j stays empty, the observation is constant.
Otherwise the two bits are readable in the component visiting j
with empty exterior sites. These are the only observation properties
used there.

## A test with one size parameter

Fix an integer \(1\le d\le n\). Choose a site, a dyadic
\(k\ge2\), an interval I of T outputs, and an overlap h with
\(0\le h\le\sqrt{k}\). Require
\[
                       T\ge 8^d,\qquad C(I)\ge4^d k.
\]
A node consists of an interval X inside I partitioned in order into
a left part, h shared outputs and a right part. Require both the
left part with the shared outputs and the right part with the shared
outputs to have the rank and site ranges of X. These are the two
**covers**. Call the left and right parts alone the **exclusive
parts**.

Use a full binary tree of R levels of such nodes. The top may be
anywhere inside I. Every node above the last level has two children,
one inside each exclusive part. Impose these restrictions.

* Each node interval and each exclusive part retains the left rank
  and left site of the observed component of I. Its right rank and
  right site decrease by at most d. Its length is at least
  \(T/2^d\) and its count is at least \(C(I)/2^d\).
* At a given level all nodes have the same rank and site ranges,
  the same rounded length and the same rounded count. Round down
  to powers of two. Impose this agreement also on the left
  exclusive parts and separately on the right exclusive parts.
* Within each of these three lists on each level, project onto
  its common range of ranks. All projected rows must be different
  throughout that list, including within a single interval.

Take \(R_d\) to be the maximum R, using one if absent.
Disjointness at the last level gives \(R_d\le d\).
With absolute constants,
\[
 \boxed{\displaystyle
 \log_2 B=O\!\left(d+n\frac{R_d}{d}
                 \log_2^2\!\frac{2d}{R_d}\right).}             \tag{1}
\]
In particular a subexponential count would follow from
\(R_d=o(d)\) for **one** choice of \(d\to\infty,\ d=o(n)\).
This condition is equivalent to subexponential B, since in the
other direction d can grow faster than \(\log_2(2B)\), making
the count threshold on I impossible.

More locally, if \(B\ge2^{\epsilon n}\) on a subsequence,
then on every sufficiently large such width one can use the
same j, k, I and h for every d from a sufficiently large
constant through \(\lfloor\epsilon n/16\rfloor\). One gets
\(R\ge c_\epsilon d\) levels at every such d. The overlap h
is a constant depending only on \(\epsilon\). Within each
node the decreases to its exclusive parts in both widths and
both rounded logarithms are also bounded by a constant depending
only on \(\epsilon\). This last assertion concerns the exclusive
parts before choosing the children.

## Reusing the same optimization on both branches

Use the notation of the [split lemma](rank-spread-pairs.md#a-split-covering-all-the-same-sites).
For an integer \(q\ge1\) put
\[
 \beta=1-2^{-1/(2q)},\quad
 e=\lceil 2q\log_2(4/\beta)\rceil,\quad
 h=4^e+2,\quad K=2^{\lceil\log_2(h^2)\rceil}.
\]
All logarithms below have base two. Assume
\[
       d\ge 8e,\qquad B>K(1+n2^{4n/q+4d}).                 \tag{2}
\]
At one site and a dyadic \(k\ge K\), take I maximizing
\(C/S^{1/q}\) over intervals of positive count, where
\[
         S(X)= |X|2^{w(X)+l(X)}
\]
uses the rank width w and site width l. As in the
[first maximization](rank-spread-pairs.md#two-maximizations-in-one-enclosing-interval),
we can arrange \(C(I)\ge 2^{4d}k\). Indeed extend the distinct
maximizing words to the next dyadic length at least K, losing
fewer than k starts. The length grows by a factor at most K.
Pigeonhole the earliest occurrences by site, then use
\(S\le2^{4n}\).

Start a tree at I. Each node X satisfies
\[
         G(Y)\le G(X)\quad(Y\subseteq X),\qquad
         G=C/S^{1/(2q)},                                    \tag{3}
\]
on positive counts. This holds for I by its stronger exponent
and monotonicity of S. Use the split lemma to give X two covers
of overlap h. Each exclusive part A satisfies
\(C(A)\ge(\beta/2) C(X)\), provided
\(C(X)\ge8k/\beta\). Thus
\[
         G(A)\ge(\beta/2)G(X).
\]
In each A independently take a child maximizing **the same G**
over subintervals of positive count. This preserves (3) and
costs no further factor in G.

After m splits, let Y be either a child just chosen or the
exclusive part used to choose it. Write \(z=S(Y)/S(I)\).
The accumulated lower bound and optimality at I give
\[
 (\beta/2)^m z^{1/(2q)}
       \le C(Y)/C(I) \le z^{1/q}.
\]
Consequently
\[
 z\ge(\beta/2)^{2qm}\ge2^{-em},\qquad
 C(Y)\ge C(I)(\beta/2)^{2m}\ge C(I)2^{-em}.                \tag{4}
\]
So **every branch** can be split \(L=\lfloor d/e\rfloor\)
times. Even at the last split the count hypothesis follows
from \(2^{3d}\ge8/\beta\). The two right losses, length and
count satisfy the test. The left rank cannot change, by the
[closing bound](rank-gap-descent.md#how-far-back-in-rank-the-parent-must-start)
since the length is at least \(T/2^d\ge4^d\). The leftmost
particle stays fixed. Also (3) and the count guarantee on A
give \(S(A)/S(X)\ge(\beta/2)^{2q}\ge 2^{-e}\), so the changes
to each exclusive part within a node are bounded by e in both
widths and both rounded logarithms.

## Synchronizing the levels

Begin with the subtree in the first left exclusive part, of
\(L-1\) levels. This puts every interval within the first
period of the isolated component of I. Indeed if this period
is P, no fresh start occurs after output P relative to I.
The first right exclusive part still contains a fresh start.

Label each node by its original depth, its two right endpoints
and its two rounded logarithms. Add the latter four data for
each exclusive part, recorded as decreases from the node.
For each of the node and the two exclusive parts include one
additional bit as follows. If its right site y is smaller than
the right site of I, extend it inside I to the maximal interval
with site \(y+1\) empty. Record whether this stretch contains
the start of I. Use zero when the right sites agree.

For disjoint intervals with identical labels, these bits give
the projected row requirement by the
[excursion argument](rank-spread-pairs.md#distinct-projected-rows-throughout-the-pairs).
For clarity, the first stretch has distinct projected rows since
it ends just before a threshold hit. For two later stretches
with a common projected row, the isolated prefix can be inverted
to the preceding hit of \(y+1\). Both stretches start in the
same projected state. The earlier stretch is complete, so it
already supplies every observed word of the later one. This
contradicts freshness there. When the right sites agree we use
the first period restriction instead.

A profile is a sequence of labels of a tree with all nodes on
each level identically labelled. Allow passing to any descendant
at the top or inside either exclusive part. End only at the
original last level. As in the
[forest count](rank-gap-forest.md#counting-the-profiles), there
are exactly \(2^{L-2}\) such profiles. A last level node alone
gives one. At any earlier node, take the union of the two child
profile sets, and also prefix the intersection by this node's
label. These results are disjoint by original depth. Their
total size is the sum of the two child sizes.

For profiles of length r, the first five data are monotone
on a branch and each lies in a fixed range of at most
\(d+1\) values. The remaining fields cost at most
\(8(e+1)^8\) choices per label. Hence
\[
              2^{L-2}\le
              \sum_{r=1}^{R_d} \binom{d+r}{r}^5
                                  \big(8(e+1)^8\big)^r .
\]
If \(R_d<L\), then \(e\le d/L<d/R_d\). The binomial bound
gives \(L=O(R_d\log(2d/R_d))\). The same holds trivially for
\(R_d\ge L\). In fact this argument uses only the longest
profile just constructed, so the additional within-node
bounds hold as claimed. A fixed \(q>8/\epsilon\) now proves
the local assertion.

To conclude (1), write \(x=d/R_d\). For bounded x the
Catalan bound suffices. For sufficiently large x take
\(q=\lfloor c x/\log^2(2x)\rfloor\) with a sufficiently
small absolute c. Then \(e=O(q\log(2q))\) gives
\(8e\le d\) and \(L\) too large for the profile bound.
The second inequality in (2) therefore fails. This gives
(1) using \(\log K=O(d)\) and \(\log n=O(d+n/d)\).
