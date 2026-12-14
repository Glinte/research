# Counting with one mass history per cut

On the inverse packed lap, include the root at time zero and
stop just before its return. Write
\[
 P_i=\sum_{v<i} x_v,\qquad S_i=[x_i>0],\qquad S_n=0.
\]
Let G be the largest factor ratio of the **separate** mass
histories \(P_i\). A factor ratio counts distinct length-k
substrings divided by k, maximized over positive k without
wrapping, with minimum one.

**Theorem.** From n alone the [counter](rank_mass_cuts.py)
finds the period, midpoint indicator and pulse count in
deterministic \(\operatorname{poly}(n,G,L)\) bit work. The
scale L below counts only the different substrings that
resist a direct arithmetic check. Neither parameter is an
input. Subexponential bounds on both would suffice and both
are open.

## What to check

At each site i put \(P=P_i,\ R=P_{i+1},\ S=S_i,\ U=S_{i+1}\).
Primes denote the next tick. Predict the letter \((P,S,P',S')\)
at each tick, with exterior letter \((n,0,n,0)\). This costs
only \(O(G)\) in factor ratio per tape. Indeed the
[incoming flux](rank-support-offset.md#reading-the-cut-masses)
\(P-P'\) sets the next S to one if positive, preserves S if
zero and sets it to the indicator of another negative flux
following it if negative. A k-letter factor thus needs an
initial S and \(k+2\) masses, with at most two exceptional
starts at the end.

For each cut check consecutive letters agree, the initial
mass and support match the certified row, the supports are
bits and \(i\le P\le n-S\) at both endpoints of each step.
The head letter is \((0,1,0,1)\). Also check

* if S is zero then \(P'\le P\) and \(S'=[P'<P]\),
* if S is one then \(P'\in\{P,P+1\}\), with \(S'=1\) if
  \(P'=P\).

For each pair of neighboring tapes forbid simultaneous ones
in every row of this table. Use both \(b=0,1\) and every
binary digit r from zero through \(\lfloor\log_2 n\rfloor\).

| Left predicate | Right predicate |
|---|---|
| \(S=b\) | \(U=1\) and \(R'-R\ne b\) |
| \(P'>P\) and \(S'=b\) | \(U\ne b\) |
| \(\operatorname{bit}_r(P+S)=b\) | \(U=0\) and \(\operatorname{bit}_r(R')\ne b\) |

Indeed the first and third rows say precisely
\[
                  R'=P+S+(R-P)U.
\]
Starting from the certified row, \(R-P=x_i\), so this is
the [inverse update](local-history.md#1-enough-local-information)
of every prefix mass through i. This fixes the whole next
row. When S is zero, \(x_i'=P-P'\). When S is one,
\(x_i'=1+x_i U-(P'-P)\), which is positive if \(P'=P\)
and has support U otherwise. The second row enforces this
last case. Thus all support checks are necessary and the
combined tests suffice by induction.

For \(n>1\) the input ticks with \(P_1=n\) must consist
exactly of time zero if present. The endpoint can be the
return. Both this count and the parity of the last site's
support compose at grammar joins. Adjacent endpoint mass
differences restore the final piles. Terminal parity gives
the [midpoint bit and pulse count](counting-results.md).
At \(n=1\) the period is one and the midpoint bit zero.

## Scale and discovery

Take the least integer \(L\ge1\) such that **for each binary
pair in the table separately**, at every site and dyadic
length k, there are at most \(Lk\) distinct joint k-words
on [difficult intervals](rank-disjoint.md). At scale L an
interval is difficult if no modulus up to L works. A modulus
works when in each residue either one input has at most L
hits or both lists of hits have at most L constant runs of
successive gaps. The bound passes to every segment of the
lap and every larger scale.

The [synchronous loop](idle_history.py) starts at scale one.
At each cut the [online predictor](local-history.md#3-finding-the-sources-without-the-words-in-advance)
offers a copy from its own past. Use binary search up to the
shortest offer, verifying only the proposed continuation
after the certified endpoint. Up to n new ticks can be
checked directly. Longer checks apply the table by letter
maps and the [disjointness scanner](rank_disjoint.py).
Exhausting a scanner budget rejects the trial conservatively.

Keep the accepted extension. Unless a tape is exhausted or
the root reached, calculate the next tick literally. If all
its predicted letters agree, the search rejected a genuine
extension one tick longer. Double the scale in that case.
This can happen at most \(\lceil\log_2 L\rceil\) times since
the scanner always decides genuine segments at scale at
least L. This argument needs no monotonicity of budget
failures. Every other round ends the search, starts a phrase,
exhausts a predictor stage or source, or exposes a mistaken
prediction. The [phrase bound](local-history.md#4-bounding-the-number-of-phrases)
therefore gives polynomially many rounds and grammar nodes
in n, G and \(\log(2L)\), using \(\log p=O(n)\) for period p.
Each probe costs polynomial work even on wrong offers.

## Comparison and checks

Let B bound the joint ratios of adjacent masses and Q be
the largest individual pile ratio. For the least such B,
\[
                 G\le B,\qquad Q\le B\le 4(n+1)Q .
\]
Subtraction gives the lower bound. A k-word of \(x_i\) has
at most [four U readings](local-history.md#1-enough-local-information).
Given the initial R, use \(R'=R+S-x_i(1-U)\) and recover
P by subtraction. Also \(L\le\lceil8B\rceil\) since any
query pair needs only \(k+2\) adjacent masses and one initial
U bit, with at most two exceptional starts. The arithmetic
test can avoid paying for large joint ratios. A separation
on packed laps is unknown.

| Width | Period | Copied ticks | Final trial scale |
|---:|---:|---:|---:|
| 19 | 936 | 496 | 2 |
| 21 | 1,874 | 1,344 | 2 |
| 22 | 940 | 489 | 2 |

The longest copy at width 21 spans 172 ticks. The trial
scale measures what discovery used and does not establish L.
The [tests](test_rank_mass_cuts.py) compare all prefixes
through width 14 with sweeps, perturb letters and substitute
whole shifted tapes. At the center of the [open strip](rank-column-left.md)
the queries pass on \(94(2^{64}+1)(2^{64}+3)\) ticks at
scale 94 with no splits. This checks only the local relation.

    python3 -m unittest test_rank_mass_cuts test_rank_disjoint
    python3 -c 'from rank_mass_cuts import MassCuts; c = MassCuts(); print(c.packed(21), c.work, c.verify.scan.scale)'
