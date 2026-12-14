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

## Constructions

Take the observed site \(i=n-h\), followed by \(h-1\) zeros.
Its arriving pile h then forces \(D_i=0\) by the total mass.
Use phase \(i\bmod 2\) at tick zero so i is a right member.
All displayed rows have even length and satisfy the Catalan
prefix inequalities. To check the sector, the pairs of a left
member and its right neighbor are either zero and an even
pile, or two odd piles. Any unpaired head is even and any
unpaired terminal is zero.

**Odd \(h+r\).** Use
\[
                         (h,1^{r+1},0^{h-1}).
\]
The ones drop one per step from the right, at ticks 0 through
r. Each remains one until its drop because its left neighbor
is present. At the head h increases by one each step through
tick \(r+1\), when it faces an empty site. It now sends
\(h+r\) right, which reaches site i as h after r more steps,
at tick \(2r+2\). Indeed at each empty site the incoming pile
loses one, and prior to that arrival the site stays empty
because its left neighbor was empty or a singleton. This
attains the full-descent width bound.

**Even \(h+r\) with \(r\ge5\).** Put \(a=i-r\). We first
arrange for the triple at \(a,a+1,a+2\) to have values
\[
                      (h+t-2,1,3)
\]
from tick 2 through tick \(r-2\). The sites \(a+3,\ldots,i\)
start as ones and drop from right to left at ticks 0 through
\(r-3\). The left neighbor of a must be empty at ticks 2
through r and positive on tick \(r+1\).

For \(h\ge2\) let \(a=r+2+(h\bmod2)\), an even number. Take
the first a sites to be
\[
       (a,0^{a-1})\quad(h\text{ even}),\qquad
       (1,a-1,0^{a-2})\quad(h\text{ odd}).
\]
The second row is one inverse step after the first. In the
first the rightmost occupied site advances one step per tick
until reaching \(a-1\) at time \(a-1\), losing one unit at
each new site. Thus in either case the first hit at \(a-1\)
is at \(r+1\), since a zero pile does not read its right
neighbor. Append the triple
\[
               (h-2,1,3)\quad(h\ge3),\qquad (2,0,2)\quad(h=2)
\]
and \(1^{r-2}0^{h-1}\). The second triple updates to
\((1,1,3)\) in one tick. With the rightward ones still
present the first pile of the triple then gains one per tick.
This gives all stated conditions.

For \(h=1\), r is odd. At \(r=7\) take the separate witness
\((1,3,0,0,1,1,1,1)\). Direct updates give terminal support
\(1\,0^{15}\,1\) through tick 16. In every other case take a
smaller witness with \(h=1\), \(r'=(r-1)/2\). It exists by
induction since \(r'=2,4\) or \(r'\ge5\). Let its width be a.
Replace its last one by three and append \(0,0,1^{r-1}\).
The added two units account for the two new zeros, so this
preserves the Catalan conditions. Parities are unchanged on
the old prefix, including its last pair, and the added cells
are pairs of zeros followed by pairs of ones.

The old terminal at \(a-1\) still drops at zero. Its own
support and its left neighbor's update are unaffected since
both the old and new piles are positive. Thus the original
first a sites agree again on tick one and remain identical
through the next birth there, since \(a-1\) stays empty on
ticks 1 through \(2r'+1=r\). This gives the prescribed
absence and arrival. The triple at a evolves as
\[
                 (0,0,1)\ \longrightarrow\ (2,0,2)\
                            \longrightarrow\ (1,1,3)
\]
and continues as required. The recursive construction increases
width by \(r+1\), so all these witnesses have \(n\le2r+h+4\).

Here is the remaining evolution for both constructions with
even \(h+r\), apart from the separate witness. Put \(H=h+r\).
In the six sites starting at a, the last three initial ones
have dropped by tick \(r-2\). The table shows the relevant
entries, leaving blanks after a site ceases to matter.

| Tick | a | \(a+1\) | \(a+2\) | \(a+3\) | \(a+4\) | \(a+5\) |
|---|---:|---:|---:|---:|---:|---:|
| \(r-2\) | \(H-4\) | 1 | 3 | 0 | 0 | 0 |
| \(r-1\) | \(H-3\) | 1 | 0 | 2 | 0 | 0 |
| \(r\) | \(H-2\) | 0 | 0 | 1 | 1 | 0 |
| \(r+1\) | 1 | \(H-3\) | 0 | 2 | 0 | 0 |
| \(r+2\) | 1 | 0 | \(H-4\) | 1 | 1 | 0 |
| \(r+3\) | 0 | 0 | \(H-3\) | 1 | 0 | 0 |
| \(r+4\) | | 0 | \(H-2\) | 0 | 0 | 0 |
| \(r+5\) | | | | \(H-3\) | 0 | 0 |
| \(r+6\) | | | | | \(H-4\) | 0 |
| \(r+7\) | | | | | | \(H-5\) |

These are direct inverse updates. In particular a sees a
positive left neighbor again at \(r+2\) by persistence on
the preceding tick. Throughout, sites farther right stay
empty after their initial drops until the incoming pile
reaches them. It travels another \(r-5\) steps from \(a+5\)
to i, losing one per step. This gives h at \(2r+2\) exactly.
The two singleton visits at \(a+4\) occur at r and \(r+2\),
inside a gap of length eleven at \(a+5\).

## Checks

The [checker](rank-column-gaps.py) verifies the 1,000 allowed
witnesses for \(0\le r\le64,\ 1\le h\le16\) with the inverse
update. It independently uses reversed ordinary sweep cycles
to test descent, spacing, pairing, the two forced visits and
the balanced prefix. Over the 161 alternating cycles through
width 12 it checks 2,338 gaps ending at height zero. Of them
2,305 descend to a unit gap and 33 encounter an interior visit.

    python3 rank-column-gaps.py
