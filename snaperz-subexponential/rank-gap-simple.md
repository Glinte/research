# Discarding sampled blocks with simple site words

In the [orbit arc test](rank-window-arcs.md) one can ignore
**every sample whose individual site words on the block itself
have small factor ratio**. Long individual periods are allowed.
Moreover, for the remaining samples one can use only a few
representative words at **one site at a time**. The resulting
condition is equivalent to subexponential growth of the
[support counter's statistic](support-mirror.md#counting-from-support-words).

Use ordinary outputs, and at a single site write \(W=(S,U,LS)\)
as in [the period filter](rank-gap-escape.md). Here S is the
site's support bit, L and U the supports of its left and right
neighbors, with zero exterior. Let D be the largest individual
factor ratio on the packed outputs 1 through p, taking at least
one. The inverse word used by the counter reverses the order
and drops the packed output. This changes D by at most one.

## The sampling condition

Use each genuine gap separately, on the ranks to the right of
its free cut. Include the whole packed lap. For each block size
K partition absolute output times into **disjoint pairs** of
K-output blocks, starting at output 1. Keep only whole pairs
in the interval I. On each pair join adjacent particles that
meet somewhere on its outputs. Take the first component if
its width b is at least two, normalizing its first position
to zero. This supplies \(2K\) consecutive rows on its isolated
orbit.

For each choice of I, b, site \(0\le j<b\) and factor length k,
look at the length-\(2K\) word at site j of these sampled
b-particle rows. Use a threshold \(H\ge1\).

* As before one may first discard an orbit if every individual
  W period on it is less than \(2K\).
* Discard each word containing at most \(kH\) distinct length-k
  factors, without wrapping.
* From the survivors select actual samples as representatives.
  For every survivor require at most \(kH\) of its distinct
  length-k factors to be absent from the **union** of the
  representatives' factor sets.

Write \(B(K,H)\) for the maximum over these separate choices
of the minimum number of representatives needed. No selection
is required for \(k>2K\). The choice may be different at each
site, width, length and interval.

**Theorem.** \(D=\exp(o(n))\) if and only if for every fixed
positive rational \(\alpha\le2\) and \(\delta>0\),
\[
         1+B(2^{\lceil\alpha n\rceil},2^{\lceil\delta n\rceil})
                                   =\exp(o(n)).
\]
This suffices for exact counting from n alone. The tests and
the thresholds are used only for the growth bound. Proving
either condition on the packed family is open.

For necessity every sampled W word is either a true substring
at some absolute site or constant. Indeed at a free boundary
the first right particle stays at q and the last left one stays
at most at \(q-2\). The separator at \(q-1\) has S zero, so
the product LS ignores its left neighbor, and the right support
is one. In the isolated left word its right neighbor is absent
instead, still giving a constant. Further zero padding gives
constant words too. Thus if D is subexponential, eventually
the second discard alone leaves no samples.

## Orbit arcs suffice

Alternatively, count centers as in [the arc test](rank-window-arcs.md),
requiring coverage only for those sample rows for which **some**
individual site on the \(2K\) outputs has ratio above H. Twice
this count bounds the required number of representatives.

For a fixed choice of b, j and k take just the survivors assigned
to one center. Align the last outputs of their length-\(2K\)
histories within K steps of that center, unwrapping the cycle.
The earliest and latest ends give two actual representatives.
The intervals between them are covered by these two histories
since the separation is at most \(2K\). A length-k factor missed
by both must cross the end of the earlier history. There are at
most \(k-1\) such factors, allowed by the threshold. This also
works with arcs replaced by arbitrary length-\(4K\) words
containing the survivors as factors.

## Two kinds of recursive step

Fix k throughout the proof. Study the number of different
length-k factors divided by k in the word of **one site** on
one connected, isolated interval C of the packed trajectory.
All coordinates are normalized, and every internal cut has met
somewhere on C. Consider a width-one input or a constant word
as a terminal of cost at most one.

First [clip by finite site periods](rank-gap-escape.md#clip-by-finite-periods-before-splitting).
This adds at most one to the ratio and preserves connectedness.
Every whole pair sampled from this clipped interval passes the
orbit period filter. Indeed for a full component the length
of the clipped interval is at most the maximum W period of
its orbit. For a proper component its highest ever occupied
site stays empty on the pair, giving even a binary support
period greater than \(2K\).

Partition the clipped interval into whole grid pairs and two
possibly empty margins. Suppose there are at most R pairs.
Every time seam contributes at most one to the ratio. Within
any segment split at cuts that never meet there. The free
boundary argument above gives a constant word or the same
site observation on just one connected component. For each
margin keep that one component as a child problem, if needed.

On the whole pairs there are two cases.

1. **The requested site is in the first component.** This is
   an actual sample from the enclosing genuine gap at the left
   cut of C, or from the packed lap when that cut is absent.
   Its width b is at most the width of C. For each b use the
   chosen representatives from that gap. Even if elsewhere in
   the gap they are genuine connected intervals with free
   exteriors. Use their words as child problems, at most
   \(n B(K,H)\) in total. Outside these words charge at most H
   per pair, covering discarded words as well. Constant words
   can be charged directly.
2. **The requested site is farther right.** Keep its component
   alone as a child. There may be R such calls, but **each
   loses at least \(\log_4(2K)\) particles**. Indeed the first
   component of width b is now proper. Its last position misses
   the orbit maximum on the entire pair. A repeated row would
   put a complete period inside the pair, contradicting that
   missing position. Thus \(2K<\operatorname{Cat}(b)\le4^b\)
   and the child omits at least those b particles.

The child from a margin or from a representative has width no
larger than the input. All children have length at most \(2K\).

## Taking the growth limit

Choose integers \(1\le m\le l\), with
\(K_q=2^{\lceil qn/l\rceil}\) for \(m\le q\le 2l\).
Use the scales in decreasing order, stopping with intervals of
length at most \(2K_m\). Since \(p<4^n\), each step at scale
\(K_q\) starts with length at most \(2K_{q+1}\), and one can
take \(R=2^{\lceil n/l\rceil}\). Put
\[
 B=\max_q B(K_q,H),\quad A=8(n B+1),\quad
 Q=R+2,\quad E=\max(2K_m,H+1).
\]
Write X for the current ratio and Y and Z for the largest
child ratios among, respectively, representatives and margins
together, and farther-right components. Use one for an empty
maximum. The preceding charges give
\[
 X\le 1+(R+1)+RH+(nB+2)Y+RZ
     \le A\max(QE,Y,QZ).
\]
Along a maximizing branch only a farther-right move costs Q
before termination. Each such move loses at least
\(\log_4(2K_m)\ge mn/(2l)\) ranks, so there are at most
\(2l/m\) of them. Uniformly in k this proves
\[
                  D\le A^{2l}Q^{1+2l/m} E .
\]
Under the hypothesis, for fixed l, m and \(\delta\) the upper
limit of \((\log_2 D)/n\) is at most
\[
                 1/l+2/m+\max(m/l,\delta).
\]
Let \(m\) grow with \(m/l\to0\), then let \(\delta\) decrease
to zero. This proves sufficiency. The same proof works with
ordinary occupancy observations and the [site counter](local-history.md).

## Measurements

The [scanner](rank_gap_simple.py) selects a representative in
time order whenever more than \(kH\) new factors appear. This
gives an upper bound on the minimum. Here \(K=128,\ j=19,\ k=14\)
and \(H=4\), on the packed lap alone. Distinct words are counted
separately by width. The high column keeps those with over 56
factors. Selected sums over widths and the final column takes
the largest single width count.

| n | Pairs reaching j | Distinct | High | Selected | Maximum |
|---:|---:|---:|---:|---:|---:|
| 25 | 9 | 9 | 3 | 1 | 1 |
| 31 | 283 | 282 | 232 | 59 | 30 |
| 35 | 477 | 469 | 402 | 114 | 28 |
| 50 | 1063 | 1059 | 667 | 77 | 13 |
| 69 | 2707 | 2693 | 1812 | 182 | 13 |

The [tests](rank_gap_simple_tests.py) check the selection rule,
the two-representative bound, free boundary observations and the
width loss on every aligned pair of connected Catalan laps
through width six.

    python3 rank_gap_simple.py 128 19 14 4 25 31 35 50 69
    python3 -m unittest rank_gap_simple_tests rank_gap_escape_tests
