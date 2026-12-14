# Exact lengths of empty runs ending at height zero

Use the inverse sweep on any even-width Catalan trajectory in
the [alternating sectors](support-alphabet.md#two-ticks-at-even-width).
Sites are numbered from zero. Suppose site i is positive at
tick zero, empty at ticks \(1,\ldots,2r+1\), and receives a
positive pile h at tick \(2r+2\). Assume at this last tick
\[
                  D_i=\sum_{v<i} x_v-i=0 .
\]
Call this a gap with parameters \((r,h)\). We use relative
ticks throughout, so tick zero at site i is a right tick.

**Classification.** Over all even widths and all such
trajectories, the possible parameters are exactly
\[
                     h+r\text{ odd}\quad\text{or}\quad r\ge5 .
\]
Thus an odd pile excludes empty lengths 3 and 7, and an even
pile excludes 1, 5 and 9. There are no further exclusions
using just the gap length and the arriving pile in this class.
The [earlier tests](rank-column-even.md) used a few specific
pile sizes. The constructions here use width \(O(r+h)\).
They allow arbitrary starting rows in the alternating sectors.
We do not know which of these rows occur on packed laps.

There is a spatial restriction at **every length**. In the
absence of interior singleton visits in a succession of
shrinking gaps, an entire suffix of the prefix is determined
and a smaller balanced prefix must stay isolated for at least
\(r+1\) ticks. For the other parity, interior visits must
intervene while the remaining gap is still at least eleven
ticks long.

## What the preceding site can do

Let \(k=2r+1\) and denote the pile at i by X. Name successive
piles to the left \(Y,Z,W,V\), with absent sites empty. A
positive pile x updates to \(1-L+xU\), with L and U the
neighboring support bits. An empty site with left pile y
updates to \(\max(0,y-1)\). A positive left member is odd
and has a positive right neighbor. A positive right member
has a positive left neighbor exactly when its pile is odd.
An empty right member stays empty on the next step.

By the [prefix increments](rank-column-even.md#notation-and-results),
\(D_i(0)=h-1\) and \(D_i(t)=h\) on ticks 1 through k.
At each site j one has \(x_{j-1}\le D_j+1\).
In particular \(Y(k)=h+1\). If \(k=1\), then \(Y(0)\le h\),
so the increase of at most one forces \(Y(0)=h\). This is
a left member and therefore h is odd.

For \(k>1\), we have \(Y(0)=Y(1)=1\). Indeed X drops at
zero, so \(Y(0)>0\) and it cannot decrease on this step.
It would refill X early if \(Y(1)>1\). On ticks \(1,\ldots,k-1\)
each Y pile is zero or one and can be positive only on odd
ticks, since X is empty. Call a positive Y tick strictly
between 1 and k an interior visit. These are isolated ones.

**Descent.** With no interior visit, Y drops at tick 1 and
receives \(h+1\) at tick k after \(k-2\) empty ticks. At the
arrival \(D_{i-1}=h+1-Y(k)=0\), so this is a gap with
parameters \((r-1,h+1)\). In particular the sum \(r+h\)
is unchanged.

**Spacing.** Any interior visit u satisfies
\[
                         5\le u\le k-4 .
\]
Indeed \(Z(u-1)=2\) since Y was empty, and \(Z(u)=1\)
since Y was empty on the update and the even right member
at Z had its left neighbor absent. Hence \(Z(u+1)\le2\),
excluding \(u=k-2\) since then \(Z(k-1)=h+2\).
If \(u=3\), we would have \(Z(2)=2\). But \(Z(0)>0\)
since Y stayed at one facing positive X. Z stays positive
with Y present, so \(Z(1)\) is odd and must equal one to
produce two at tick 2. Thus \(Z(0)=1\), forcing W positive
at zero and still positive at one. This would give
\(Z(2)=1\), a contradiction.

**Paired visits.** If \(u=k-4\) is a visit, then h is odd and
\(u-2\) is also a visit. In fact \(Y(u+2)=0\) by spacing,
so \(Z(u+1)=1\), \(Z(u+2)=0\) and \(Z(u+3)=h+2\).
Here the first value is positive by persistence during the
Y visit and the middle value is a left member facing zero.
This is a one-tick gap at Z with arrival \(h+2\) at height
zero, since \(D_i=h,\ X=Y=0\) at \(u+3\). Thus h is odd
and \(W(u+2)=h+3\).

Suppose \(Y(u-2)=0\). Then \(Z(u-2)=0\) to produce the two
at \(u-1\), so \(W(u-2)=3\) and \(W(u-1)=0\). The three
at \(u-2\) is a right member. Thus \(V(u-2)>0\) is odd
and bounded by
\[
               D_{i-3}(u-2)+1=h+1 .
\]
It is therefore at most h. Hence \(V(u-1)\le h+1\), giving
\(W(u)\le h\). W must be positive at u to keep Z at one on
the next tick, and stays positive with Z present on both
steps. It cannot reach \(h+3\) by \(u+2\). This proves the
paired visit assertion.

For \(k\le9\), spacing and pairing exclude all interior visits.
Repeated descent to a unit gap proves the necessary condition
in the classification. For \(k=11\) with h odd, descent without
a visit would give the forbidden length nine with even arrival.
The only candidate visits are 5 and 7. A visit at 7 forces 5.
If only 5 occurs, \(Z(6)=1\) and \(Z(7)=Z(9)=0\). Also
\(Z(8)=0\), since a singleton there would have \(W(7)=2\),
\(W(8)=1\) and \(W(9)\le2\), too small for \(Z(10)=h+2\).
So Z would have the forbidden empty length three with odd
arrival \(h+2\) at height zero. Thus both visits are compulsory.
This extends the [eleven-tick test](rank-column-even.md#forced-singleton-hits-in-an-eleven-tick-gap)
from h equal to three to every odd h.

## A descent all the way to a unit gap

Suppose r consecutive descents are possible, including the
case \(r=0\). Put \(a=i-r-1\). Then at tick zero
\[
       D_a=0,\qquad x_a=h,\qquad x_{a+1}=\cdots=x_{i-1}=1 .
\]
The neighbor at \(a-1\) is absent at least on ticks 0 through
r, with exterior absence at \(a=0\). Thus when \(a>0\) the
first a sites form an autonomous Catalan row on these steps
and its terminal site stays silent. The width is at least
\(r+h+1\) since \(i\ge r+1\) and \(D_i=h\) on the empty ticks.

Indeed site \(i-s\) drops on tick s with pile one for
\(1\le s\le r\). This pile was one from tick zero through s.
For \(s=1\) we already saw this. For larger s, the site to
its right has pile one through tick \(s-1\) by induction.
Its persistence at one forces its left neighbor positive on
ticks 0 through \(s-2\), and its drop forces that neighbor
positive on \(s-1\). Thus the pile at \(i-s\) cannot decrease
before its own drop, proving the assertion.

The site a is likewise positive from tick zero through r.
For \(r=0\) use the original drop. Since \(D_{a+1}(0)=h-1\)
it starts at most h, and the final one-tick gap requires
pile \(h+r+1\) there at tick \(r+1\). So it starts at h,
has height zero and gains on every step, giving the absence
on its left.
