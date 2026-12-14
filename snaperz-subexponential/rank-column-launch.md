# Predicting an empty gap from the row at its first drop

Use the [alternating sectors](support-alphabet.md#two-ticks-at-even-width)
and inverse time. At site i put tick zero on a drop, with
\(x_i(0)>0,\ x_i(1)=0\), and write \(2r+1\) for the number
of empty ticks until the next positive pile h. Its arrival
height is \(\delta=D_i(2r+2)\), where
\(D_i=\sum_{v<i} x_v-i\). In contrast to the
[contact case](rank-column-gaps.md), allow any height.

Starting with \(a=i-1\), move a left while \(x_a(0)=1\) and
its left neighbor is positive. Take exterior sites empty.
Put
\[
        b=i-a-1,\qquad P=x_a(0),\qquad
        T=\min\big(\{b+1\}\cup\{t\ge0:x_{a-1}(t)>0\}\big),
        \qquad H=P+T .
\]
There are b singleton piles between a and i. The only
evolution used in this test, for T, can be computed on just
the first a sites until the first hit or cutoff. The empty
terminal of this prefix insulates it through the first hit.
In particular the test costs polynomial work from a row.

**First arrival rule.**

* If \(H\ge b+2\), then \(r=b\) and \(h=H-b-1\) exactly.
  The [gap descent](rank-column-gaps.md#what-the-preceding-site-can-do)
  reaches a unit gap, with no interior singleton visit.
* Otherwise \(H\ge3\) is odd. With \(d=b+2-H\), the first
  pile coming back to site \(i-d\) is a singleton at tick
  \(b+H\). There is an interior singleton visit after at most
  \(d-1\) descents. Furthermore
  \[
                          r\ge b+2+[\delta=0].
  \]

Thus a single early test either gives the exact next birth,
or excludes all gaps within two ticks of that prediction and
also within four ticks for arrivals at height zero. Both
cases use the row at the drop. When only the arrival height
is known to be positive, **every** \(r,h\) is possible in the
alternating sectors as shown below. This does not classify
the subset occurring on packed laps.

Both lower bounds are attained. For example these drops
both have \(b=2,\ T=2,\ H=3\).

| Initial row | i | r | h | \(\delta\) |
|---|---:|---:|---:|---:|
| \(4,0,0,1,1,1,1,0\) | 6 | 4 | 1 | 1 |
| \(1,1,1,3,0,0,1,1,1,1\) | 9 | 5 | 1 | 0 |

## Proof

The site a is positive initially. The b ones drop one per
tick starting with the rightmost at tick 1. In detail the
site at \(i-s\) stays one through tick s and drops then,
for \(1\le s\le b\). Each has both neighbors present before
its drop, and just its left neighbor present at its drop.
The pile at a cannot decrease until its right neighbor drops.
Once its left neighbor is positive it persists while a is
positive. Consequently the pile at a gains one per tick for
T ticks, reaching H at tick \(b+1\).

If \(P=1\), its left neighbor starts absent, so \(H\ge2\)
in every case. When \(T=b+1\) we have \(H\ge b+2\).
Otherwise a has a positive left neighbor on its right tick
\(b+1\), giving odd H.

For \(1\le s\le\min(H-1,b+1)\), the first positive pile
at \(a+s\) after its drop occurs at \(b+1+s\) and equals
\(H-s\). Indeed before that transfer the preceding site has
been empty or a singleton on every input since the drop
at \(a+s\). The update into zero now takes the preceding
pile minus one. This proves the formula by induction. When
\(H\ge b+2\) the arrival at i proves the first assertion,
and the intermediate first arrivals are exactly the ones
in the descent.

Suppose \(H\le b+1\). Take
\[
                   j=i-d=a+H-1,\qquad u=b+H.
\]
At j the returning one at u is a right member. The site
\(j+1\) is still empty, so j drops immediately. Its left
neighbor supplied the one from a pile of two at \(u-1\).
It is therefore one at u and at most two at \(u+1\), so
the pile at j is at most one at \(u+2\). At \(u+3\) it
must be zero since it is a left member facing an empty site.
Hence \(j+1\) stays empty through \(u+4\). The first possible
return at i is \(u+4+d=2b+6\), giving \(r\ge b+2\).
The one at u is an interior visit for the empty gap at
\(j+1\) following its drop at \(d-1\). If the descent from
i reaches this gap it must stop there. A later transfer can
reach farther right, in which case descent can stop sooner.

For equality \(2r+2=u+4+d\), every site strictly to the right
of j up to i must return at its earliest possible time, by
the one-site propagation bound. Those first returns run from
\(u+5\) at \(j+1\) through \(u+4+d\) at i. In particular
the descent reaches \(j+1\) and preserves the arrival height
throughout, since on an arrival of \(h'\) one tick earlier to
the left the pile is \(h'+1\), with the original site still
empty. At \(j+1\) the last empty tick is \(u+4\), so the
[paired visit rule](rank-column-gaps.md#what-the-preceding-site-can-do)
when \(\delta=0\) requires a previous visit at \(u-2\).
This is impossible because the one at u was the first
return at j. Hence equality requires \(\delta>0\).

## All heights for a full descent

The first arrival rule shows that full descent is equivalent
to \(r=b\). In this case put \(e=b+1-T\). Then
\[
       P=h+e,\qquad D_a(0)=\delta-e,\qquad 0\le e\le r+1 .
\]
Indeed \(D_i(0)=h+\delta-1\) by the prefix increments. The
intervening b ones leave that height unchanged and subtracting
the excess of P gives the formula at a. Thus \(e\le\delta\).

For given \(r,h,\delta\), all the following choices and only
these choices of e occur on even alternating trajectories.

* If \(h+r\) is odd then \(e=0\).
* If \(h+r\) is even then \(1\le e\le\min(\delta,r+1)\), with
  e odd or \(e=r+1\).

To see necessity, with \(e=0\) the pile at a gains on tick r,
a left tick, so H is even. For \(e>0\) it is odd. Use
\(H=h+r+1\). A positive first hit at time \(T>0\) with
\(e>0\) must be on a right tick at \(a-1\), hence
\(T\equiv r\bmod 2\) and e is odd. A hit already present
at zero gives \(e=r+1\).

For sufficiency let \(q=(h+\delta)\bmod 2\) be the phase,
so indices congruent to q are right members. Append to a
prefix of length a and mass \(M=a+\delta-e\) the word
\[
                       (h+e)\,1^{r+1}\,0^{h+\delta-1}.
\]
The last one is site \(i=a+r+1\). It drops at zero. The
following choices have \(a+r+1\equiv q\bmod 2\), so the
whole width is even. The excess \(\delta-e\) in the prefix
is nonnegative and all the prefix inequalities hold.

For \(e=0\) take \(a=r+3+q\). For odd e take
\(a=r+2-e+q\). In these cases M is even. Use prefix
\((M,0^{a-1})\) for \(q=0\), or \((1,M-1,0^{a-2})\)
for \(q=1\). These give the required pairs of a zero with
an even pile or two odd piles. In particular, if the last
prefix pile starts positive it is a right member. The
rightmost occupied site advances one step per tick until
it hits \(a-1\), at time \(a-1-q\). This is \(r+2\) for
zero e, or exactly \(r+1-e\) for positive e.

It remains to realize even \(e=r+1\), with r odd and h odd.
Take \(a=1\) and the prefix \((M)\) if \(q=1\), or \(a=2\)
and \((2,M-2)\) if \(q=0\). Here M is odd, at least three
in the latter case, and the final prefix pile is an odd
left member paired with the odd \(h+e\). This realizes
\(T=0\).

In all cases the scan stops at a, since a singleton there
requires \(e=0\) and an empty left neighbor. The first
arrival rule gives \(r=b\) with exactly the specified h
and \(\delta\). In particular all \(r,h\) are available
when \(\delta>0\), by taking e equal to zero or one.

## What a preceding singleton forces

Suppose the dropping pile at i was **born on tick zero with
one unit**.
If b is even then \(P=1\). To see this, the newborn one
came from a pile of two on its left, which reset to one at
the birth. Thus the site one step left has pile one. If the
site two steps left is also one, this too is a newborn one,
since the two at the previous tick was a right member with
left neighbor absent. Apply the same argument repeatedly
across the b intervening ones. At odd distance \(b+1\)
one necessarily sees a reset to one.

Consequently, a full descent after a singleton that ends
with \(h>1\) requires **odd** b, since \(P=h+e\). At height
zero it also requires even h. In particular a newborn one
followed by a gap ending with odd \(h>1\) at height zero
forces at least eleven empty ticks. Full descent is impossible,
and gaps shorter than eleven always descend fully by the
[spacing and pairing rules](rank-column-gaps.md#what-the-preceding-site-can-do).

Now return to any gap at height zero, and let u be the
**last** interior visit by the site on its left, if there
is one. Put \(k=2r+1\). Then
\[
        k-u\ \ge 12
           \quad\text{or}\quad
        h\text{ is odd and }k-u\in\{4,8\}.
\]
Indeed that singleton is followed by \(k-u-1\) empty ticks
and then a birth of \(h+1\) at height zero. If the empty
length is below eleven, it equals \(2b'+1\) for an odd
\(b'\) by the preceding argument, and \(h+1\) is even.
The same restriction holds at every depth along the chain
of gaps obtained by keeping the last visit, incrementing h
each time. Thus the last gap in that chain with any interior
visits must have **odd** arrival, and its last visit is
followed by an odd number of descents to a unit gap.

As a consequence the first arrival rule has a stronger
failure bound when \(\delta=0\) and \(h+d\) is odd. It gives
\[
                     r\ge b+5+[d=1].
\]
Let q be the number of descents before the first interior
visit, \(0\le q\le d-1\). At that depth the last empty
tick is \(2r+1-q\) in the original coordinates and the
arrival is \(h+q\). If \(q=d-1\), the first interior visit
is at \(b+H\), just \(2(r-b)\) ticks before that last
empty tick. Since \(h+q\) is even, the last visit must
be at least twelve ticks earlier, so \(r\ge b+6\).
This covers \(d=1\).

If \(q<d-1\), the first interior visit is at site \(i-q-1\)
strictly to the right of \(j=i-d\). As seen in the failure
proof, site \(j+1\) stays empty through \(b+H+4\) after
its drop. The earliest visit at \(i-q-1\) is therefore at
\(b+H+5+(d-q-2)=2b+5-q\). This leaves at most \(2(r-b)-4\)
ticks until the last empty tick. Four ticks do not suffice,
since a visit four ticks before the end forces another one
two ticks earlier. Thus \(r\ge b+5\).

## Checks

The [checker](rank-column-launch.py) uses the ordinary
sweep in reverse order to test the rule at every drop over
all alternating cycles through width 14. It finds 30,566 full
descents and 1,795 failures. The failed cases attain their
lower bound 674 times at positive height and eight times at
height zero. Direct inverse sweeps also verify the 3,224
constructions with \(0\le r\le20,\ 1\le h\le8,\ 0\le\delta\le10\).
The small cycles contain no failures at height zero with
\(h+d\) odd. The checker also tests all 99,801 drops on the
packed lap of width 40, including four such cases.

    python3 rank-column-launch.py
