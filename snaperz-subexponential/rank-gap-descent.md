# One gap at a time suffices for rank counting

The [merge counter](rank-merge.md) pays for distinct normalized
contact endpoints J over the whole packed lap. In fact to prove
subexponential counting by this route it suffices to bound the
number of **prefix** endpoints in **one** free interval at a time.
Different intervals can have different sets. There is no charge
for the number of intervals or the multiplicity of a repeated
closing prefix.

Use ordinary output times \(1,\ldots,p\). A gap I at cut c is
a maximal run of outputs with distance at least two from particle
c to particle \(c+1\). At cut zero use the whole lap as a formal
gap. Within I take the set \(\mathcal E(I)\) of distinct J rows
whose first particle is \(c+1\) and whose witnesses lie in I.
This includes all right endpoints of the particle range. Denote
the size for cut zero by \(J_0\), as in the
[first component test](rank-prefix-reach.md). Let A be the
maximum of one and all the individual sizes, including \(J_0\).

**Theorem.** For \(n\ge2\),
\[
         A\le J\le
         \exp\big(O(\sqrt{n\log(n A)})\big).                    \tag{1}
\]
In particular \(A=\exp(o(n))\) is equivalent to \(J=\exp(o(n))\).
The merge algorithm still runs from n alone. The unknown part
is the growth of the largest of the individual sets. An upper
bound on \(J_0\) alone would leave the other gaps to handle.

## A closing row recovers the preceding gap

Write a genuine gap at c as \(I=[s,t)\), so cut c makes contact
at both \(s-1\) and t. Time zero is the packed root. On the outputs
\(s,\ldots,t\) find the connected component under the union of
contacts that contains cut c. Write its ranks as \(a+1,\ldots,b\).
Thus \(a<c<b\), with missing exterior cuts interpreted as 0 and n.
The cut c first makes contact at the final tick, so the normalized
row y of this component at t is a J endpoint. Let the **parent**
of I be the gap at a containing all these outputs. The parent
exists by the free left exterior. In particular y belongs to its
prefix set.

**Recovery.** The two data
\[
                            y,\qquad c-a
\]
determine the duration of I and the entire set \(\mathcal E(I)\).

To see this, iterate the isolated inverse sweep on y back to
the first preceding contact at the specified internal cut.
Discard the two contacts. On the intervening outputs retain the
particles strictly to the right of that cut, translating their
first position to zero. This gives the actual history of ranks
\(c+1,\ldots,b\) on I. Cut b, if present, was free on all of I,
so no prefix endpoint there can extend past b. At b the absent
exterior in the reconstruction gives exactly the same free
boundary condition. Thus this history supplies the entire set.

The inverse step from s to \(s-1\) needs justification because
the external cuts might have contact at \(s-1\). At an exterior
cut free on the output, the first particle to its right has
stayed fixed and the last particle on its left could not have
been blocked by it. Indeed blocking would leave a tie. Hence
that very sweep agrees with the isolated sweep on the component,
including at s. The first particle stayed fixed so the translation
agrees too. The normalized output is Catalan by the
[maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
Its isolated predecessor is unique even among arbitrary normalized
lists. Pad to sufficiently many sites, where the ordinary sweep
is a product of bijective gates. The inverse on the Catalan width
with extra trailing zeros gives that same predecessor. This proves
recovery all the way to the preceding contact.

The reconstruction here counts possible sets. The algorithm
does not run a long inverse simulation for each y.

## How far back in rank the parent must start

For \(w=c-a\) the [closing cut bound](rank-prefix-duration.md#a-short-block-at-a-closing-cut)
gives
\[
                       |I|+1\le\operatorname{Cat}(w).          \tag{2}
\]
Indeed ranks \(a+1,\ldots,c\) have a fixed first position and
all their internal contacts on \(s,\ldots,t\). Particle c
finishes strictly higher than on all preceding outputs in this
interval, as it reaches the stationary right head minus one.
Its advance is unblocked. A repeated row of this isolated
w-particle system would force a repetition of the final row.

The same estimate holds in the opposite direction. If a smaller
cut a is free throughout the output just before a c-gap and its
first k free outputs, take the rightmost such smaller cut. The
first particle on the right of c stays at q starting with the
preceding output. Particle c was at least \(q-1\) on that output
and is at most \(q-2\) afterwards. Use invertibility to exclude
repetitions of the remaining k rows. In particular if a gap at
a smaller cut a overlaps a gap at c for at least
\(\operatorname{Cat}(c-a)\) outputs, the gap at a is entirely
contained in the gap at c. Otherwise one flank just considered
is present with too many free outputs.

## A quantitative bound with two different costs

Fix \(d\ge1\) and a length \(S\ge1\) with
\(S\ge\operatorname{Cat}(d-1)\). Call a genuine gap long if
its length is at least S. Also retain cut zero regardless of
duration. Write \(W\) for the largest prefix count in a long
genuine gap. Among prefix rows having some witness of duration
**strictly greater** than S, use the following counts.

* \(H_0\) counts such rows at the root.
* H is the maximum count in one long genuine gap.

Use zero for empty maxima and \(0^0=1\). Then
\[
 J\le \big(1+n^2 S\big)
 \left[
 J_0+H_0 W
   \sum_{\ell=1}^{\lfloor(n-1)/d\rfloor}
       \binom{n-1-(d-1)\ell}{\ell} H^{\ell-1}
 \right].                                                       \tag{3}
\]

First count the union of all retained prefix sets. For a long
gap follow parents to the root. All the intermediate gaps are
long since each contains its child and the closing output.
Each rank increase going back down the path is at least d by
(2). A sequence of \(\ell\) increasing cuts in \(1,\ldots,n-1\)
with first cut and increments at least d has the indicated
binomial count, by subtracting \(d-1\) per step from the
increments. The choices of rank differences in recovery are
now fixed.

Each parent has to supply one row with a witness longer than
S to specify its child's history. At the root this costs
\(H_0\) choices. Every recovered history then costs at most H
choices for its next child. More precisely, recovery supplies
the durations of the available witnesses inside that history
too, so duplicate occurrences elsewhere cause no ambiguity.
There are at most W choices for the final row. This gives the
bracket in (3).

For a target row in a short gap follow parents only until the
first retained gap. Its indicated closing row contains the
target range. Indeed each step includes all the ranks from
the previous step and covers its time interval. The target
output lies in the **last short gap** on this path and hence
fewer than S outputs before the indicated closing row. Undo
that many sweeps and take the requested factor. This costs
at most \(n^2 S\) choices per retained row in total, even for
many successive short gaps.

Since the binomial sum with \(\max(1,H)\) in place of H is
at most \(\exp(O((n/d)\log((d+1)(H+1))))\) for \(d\le n\),
it suffices that \(d\to\infty\), \(S,J_0,W=\exp(o(n))\)
and \(H=\exp(o(d))\). In particular choose \(S=4^d\) and
\(d=\min(n,\lceil\sqrt{n\log(n A)}\rceil)\), bounding all
counts by A, to get (1).

## Direct measurement

The [contact scanner](rank_merge_measure.cpp) accepts a minimum
gap length S. At each cut retain the distinct prefix rows only
until the next contact there. A second set counts those whose
longest witness at their occurrence exceeds S. The stack already
knows this length from the [two previous minima](rank-prefix-reach.md#measurement).
Every row in the output table gives the cut, number of qualifying
gaps, maximum of the first count, maximum of the second count,
and the start and duration of the first gap attaining a positive
first maximum. The two maxima may use different gaps.

    g++ -O3 -std=c++17 rank_merge_measure.cpp -o /tmp/snaperz-gaps
    /tmp/snaperz-gaps 69 --gaps 128
    python3 -m unittest rank_gap_descent_tests test_rank_merge rank_prefix_reach_tests

Here \(S=128\), which permits \(d=6\). The gap column omits
the root. The full J counts are from the
[merge census](rank-merge.md#measuring-j-independently).

| n | J | \(J_0\) | Gaps | W | \(H_0\) | H |
|---:|---:|---:|---:|---:|---:|---:|
| 35 | 39192 | 3057 | 607 | 548 | 478 | 2 |
| 47 | 5749345 | 361271 | 91135 | 3828 | 79782 | 16 |
| 50 | 77037 | 6362 | 1483 | 598 | 1159 | 3 |
| 66 | 10792051 | 877842 | 314779 | 7844 | 207220 | 37 |
| 69 | 204806 | 12205 | 4644 | 2333 | 2287 | 12 |

At width 69, cut 16 alone has 2394 long gaps, yet the largest
second count on any one of them is four. These data do not
establish an asymptotic estimate. The [checks](rank_gap_descent_tests.py)
compare the scanner to enumerated witnesses through width 18
and recover the actual histories through width 19, including
cases with a contact at an exterior on the preceding input.
