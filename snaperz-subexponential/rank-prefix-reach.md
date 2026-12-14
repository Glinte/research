# Reaching other contact endpoints from the first component

Let J count the [distinct contact endpoints](rank-merge.md) on the
first packed lap, and let \(J_0\) use only ranges starting at the
first particle. A bound on \(J_0\) can be combined with a timing test.
The test uses just the last contact times, with no prediction of
occupancies inside isolated intervals.

At each qualifying endpoint at ordinary output t on particles
\(l+1,\ldots,h\), let

* D be the **longest** witnessing duration ending at t on this range.
  Both exterior cuts were free and some internal cut first made
  contact at t.
* K be the **shortest** number of outputs ending at t in which all
  cuts \(1,\ldots,h-1\) made contact. Include output zero if
  necessary, since it is the packed root.

For \(1\le b<n\), write \(T_b\) for the maximum of one and all
ratios \(K/D\) at widths \(h-l>b\).

**Theorem.** For \(n\ge2\),
\[
                J\le 4^{b+1}+\operatorname{poly}(n)T_b J_0 .
\]
Thus \(J_0,T_b=\exp(o(n))\) for some \(b=o(n)\) suffice for
subexponential counting. The timing test only compares costs on
the actual trajectory. No such growth bounds are known.

One may use the [first component ratio](rank-window.md) in place
of \(J_0\). Restricting that proof to ranges starting at the first
particle gives, with \(C_0(k)\) the distinct first component rows,
\[
       C_0(k)\le kJ_0,\qquad
       J_0\le (n-1)^2\sum_{k=1,2,4,\ldots\le p} C_0(4k)/k.
\]
Every extended window used in the shift argument still has the
chosen range inside the first component. In particular with the
[root predictions](rank-window-transfer.md#starting-at-the-head)
one gets a bound polynomial in \(n,R,Q,D_0,1+E\) on \(J_0\)
using only the original head. A bound on \(T_b\) can then take
the place of all isolated profile bounds.

## Replay from one earlier row

The normalized rows of width at most b are Catalan by the
[maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
This gives the first term. For a larger row take the first
component on the K outputs. It includes all ranks through h.
Let s be its first coverage time within those outputs. Its row
at s is counted by \(J_0\). If the window includes time zero
use the whole root there. This component evolves autonomously
from s through t.

Record l and h. If \(s=t\) just read the chosen factor. Otherwise
record an internal cut c first making contact at t in the D
outputs. Take the power of two \(k\le D<2k\). From the row at s
enumerate contacts at c strictly after s. Keep the first such
contact and every subsequent one at distance at least k from
the immediately preceding **contact**, including those omitted
from the list in this comparison.

Time t is kept, since the preceding \(D-1\) outputs had no
contact at c. Kept times are at least k apart, so the index
needed to identify t is at most
\[
                        1+K/k\le 1+2T_b .
\]
The recorded factor at that time gives the desired endpoint.
This costs one prefix row, the range, c, the exponent of k and
the indicated index. Each exponent is \(O(n)\). Replay is just
a way to count possible outcomes. The actual
[merge algorithm](rank_merge.py) needs none of these records.

The same proof permits taking **one favorable occurrence per
distinct row** before maximizing the ratios. Even the number of
kept contacts through t suffices in place of its upper estimate.
The scanner below uses the simpler maximum over all occurrences.

## Relation to the closed segment at a source

Use the [grafting parameter](rank-source-grafting.md)
\[
                 g_n=\max_J\min(r_J,\log_2(1+|J|))
\]
over all 01 sources. Here \(r_J\) is the width of the closed
Catalan segment at that source. If \(b\ge g_n\), then
\(T_b\le 2^{g_n}\).

Indeed only \(K>D\) needs proof. Some cut strictly before the
range had no contact on the last \(K-1\) outputs, since the
internal cuts are covered within D. Its right head stays fixed.
Starting there, split the suffix into closed Catalan segments
separated by zeros. At a positive head stop just before the
first site making the prefix surplus negative. Take the entire
remaining suffix if there is no negative surplus. Each
remaining suffix has nonpositive total surplus by the global
Catalan inequalities. Skip any further zeros before taking the
next segment.

Each segment evolves in isolation on these outputs, keeping
its first pile positive and preserving the separating zeros.
This follows successively from the inert gate on a terminal
pile of at most one followed by zero. Every segment head thus
belongs to a 01 source containing all \(K-1\) outputs. Its
closed width is constant on the maximal source, since the
initial Catalan segment stays Catalan and its first excluded
zero stays empty. The chosen range is connected over D, so
it cannot cross any separator. Its containing segment has
width at least \(h-l>b\). The definition of \(g_n\) now forces
\(\log_2 K\le g_n\), proving the claim.

This gives a direct bound from \(g_n\) and \(J_0\). The timing
test can also allow long isolation of a large segment when the
corresponding endpoints themselves require long witnesses.

## Measurement

The [optional prefix scan](rank_merge_measure.cpp) uses the
same stack as the [literal J scan](rank-merge.md#measuring-j-independently).
Let \(z_i\) be last contact times through t, with zero at the
exteriors and initially. Let \(d_i\) denote the times through
\(t-1\). For each qualifying range,
\[
  D=t-\max(z_l,z_h,\min_{l<i<h}d_i),\qquad
  K=t+1-\min_{1\le i<h} z_i .
\]
The stack supplies the first minimum. Maintain the second as
a running prefix minimum before processing cut h. Each output
line gives width, number of events, distinct prefix rows and
a maximizing pair K,D. A width with no events gives 0,1 for
the last two entries. Only prefix rows enter the hash table.

    g++ -O3 -std=c++17 rank_merge_measure.cpp -o /tmp/snaperz-reach
    /tmp/snaperz-reach 69 --prefix
    python3 -m unittest rank_prefix_reach_tests test_rank_merge

| n | J | \(J_0\) | \(T_8\) | \(T_{16}\) | \(T_{24}\) | \(T_{32}\) |
|---:|---:|---:|---:|---:|---:|---:|
| 35 | 39192 | 3057 | 1431 | 436 | 16 | 2 |
| 47 | 5749345 | 361271 | 64373 | 27191/2 | 712 | 16 |
| 50 | 77037 | 6362 | 56716 | 1405 | 436 | 436 |
| 66 | 10792051 | 877842 | 1047383 | 296620 | 79463 | 5632 |
| 69 | 204806 | 12205 | 366348 | 71091 | 23473/2 | 436 |

The [tests](rank_prefix_reach_tests.py) check every possible
starting time for the measurement through width 18 and replay
from the earlier prefix row through width 16.
