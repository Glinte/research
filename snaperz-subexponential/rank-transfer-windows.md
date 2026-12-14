# Descend only on observed intervals of the packed orbit

The [target union bound](rank-transfer-union.md) works even if
the children are **finite intervals** of the packed orbit. This
changes three parts of the bound.

* No predictor or factor bound is needed on unobserved phases of
  a smaller orbit.
* A selected interval may end at any site empty throughout the
  interval. Its prefix need not be Catalan or have a permanently
  empty terminal.
* Repeated exceptions at identical local endpoint rows cost only
  once, including across overlapping intervals.

We give a precise sufficient condition for counting. It still
leaves two growth questions, one for head words on the packed
lap and one for exceptions to prediction.

## Rectangles of the packed history

Use inverse time, the [site observations](rank-factor-transfer.md)
\(W_i=(x_i,s_{i+1})\) and a radius \(R\ge1\). Begin with the
whole width n in cyclic time. Every child uses m consecutive
sites of its parent on a finite interval D of consecutive input
times. Number sites locally from 0 through \(m-1\). Its exterior
neighbors are empty throughout D. Write \(s_i=[x_i>0]\) and take
exterior supports zero. The head at site zero is always positive.

At each local site \(1\le i<m\), take maximal intervals J of
\(s_{i-1}s_i=01\) **within the time domain**, allowing either or
both ends to be clipped. The top-level intervals never cross the
root, which has no 01. Call J long when \(|J|>R\). On each long
J one may choose no child, or any e with

\[
           i<e\le m,\qquad s_e(t)=0\quad(t\in J).
\]

In the latter case take sites \([i,e)\) on J as the child and
repeat the rules there. In particular e can always be m. The
depth is finite since widths strictly decrease. All sites and
times used are real ones on the packed orbit.

**Isolation on D.** Between any two consecutive observations
within a child, its row evolves by exactly the internal inverse
sweep. The right exterior zero stays zero, so the last pile at
the earlier time is at most one. The gate against that zero
does nothing. The left exterior zero leaves the head unchanged
at the external gate. The same holds for any nested child.
Consequently any one row specifies every row of that rectangle
at a given time offset lying in D, in either direction. The last
observed row may have final pile greater than one. Use the actual
internal gates to go backwards from it.

## Observations and exceptions

Use the [transmitted tuple](rank-transfer-descent.md#predictions-and-heads)
separately inside each rectangle. Initially \(M_0\) is empty. On
a long J at i with a selected child use
\(M_i(t)=x_{[i,e)}(t)\). On an unselected long J use the empty
tuple. Otherwise drop the first entry of \(M_{i-1}(t)\), keeping
an empty tuple empty. Clear \(M_i(t)\) when the centered
\(2R+1\) observations of site i are present and all zero.
Write \(V_i=(W_i,M_i)\). Thus a child starts afresh, with its own
empty \(M_0\), even if its parent is transmitting the entire row.

At each fixed m and i pool the following requirements over all
rectangles of that width. The profile on J is \(1-s_{i+1}\).
Use as keys the R letters of \(V_{i-1}\) just before and just
after J whenever present.

1. For a short J with both keys, the keys and length determine
   the profile. Omit this requirement if the incoming tuple has
   at least two entries at every tick of J.
2. On a long J each available key separately determines whether
   a child was selected. If so it determines the child's row
   including its length at that end of J, using the first or
   last tick respectively. Otherwise it determines the profile
   from that end, with equal keys giving agreement through the
   shorter length.

At a short interval one may exempt the entire requirement, and
at a long interval one may exempt the two ends independently.
Let E bound, for each m and i, the number of different **rows of
the current m sites** at exempted short starts and exempted long
ends, taking the tick just inside J in each case. Missing keys
need no exemptions. All tuple and child rules still apply at
exemptions. This cost can alternatively count the number of
actual exceptions, which always suffices.

Let A bound one and the number of distinct length-k factors
divided by k for the following single pool over all k.

* Use \(W_0\) cyclically at the root width.
* Include \(W_i\) restricted to each long J of the **original**
  packed lap, using factors wholly inside J.

Every local head after descent is a restriction of one of
these words. The same holds on every long local interval,
because it is contained in an actual 01 interval at least
as long. Thus A can also be bounded by the packed head ratio
and n times the pooled long profile ratio from the
[one-site method](rank-factor-transfer.md). The initial pile
and those profile bits determine the remaining piles on 01.

## Bound

From n alone the period, midpoint bit and pulse count take

\[
                    \operatorname{poly}(n,R,A,1+E)
\]

deterministic bit work. As in the cyclic result the algorithm
does not construct the rectangles.

To prove this fix k, let \(h=n+2R+2,\ L=k+2nh\), and at
target site j define

\[
             I_i=[t-(j-i)h,\ t+k+(j-i)h)
                    \quad(0\le i\le j).
\]

Pool the length-k target words for m and j **only at starts with
\(I_0\) entirely available**. At the top this allows every start
by cyclic extension. Follow the [usual transfer](rank-transfer-descent.md#following-a-target-through-space)
from \(V_0\) on \(I_0\) to \(W_j\) on \(I_j\), with the
following checks for finite domains.

* When \(I_i\) lies in a selected J and \(j<e\), the entire
  target is in the child pool with pair \((e-i,j-i)\). Indeed
  its required initial interval there is **exactly** \(I_i\),
  which lies in J. Thus there is no charge for a clipped edge
  and no need to observe any further time in the child.
* If instead \(e\le j\), resume at e on \(I_e\). The extra
  h letters inside \(I_i\) on each side clear its tuple and the
  right support of an empty site stays constant within the
  interval. All such resumptions give at most two words at e.
  On an unselected long J containing \(I_i\) use the head
  pool directly.
* Otherwise write \(I_i=[u,v)\). A short J meeting
  \([u-n,v)\) has both keys available inside \(I_{i-1}\).
  A long J meeting that range has at least one endpoint at
  distance at most n from \(I_i\) or inside it. More precisely,
  either its start is in \([u,v)\) or its last tick is in
  \([u-n,v)\). The surrounding h letters in the incoming word
  exhibit that endpoint, its key and at least \(R+1\) interior
  ticks. These tests are valid at clipped intervals as well,
  since all the padding exists in the rectangle.
* Charge any start hitting an exempted short interval or using
  an exempted visible long end. The offset of the charged
  endpoint from t lies between \(-L-n-R\) and L. Its local
  row and the offset determine the whole target by isolation.
  Hence at most \((2L+n+R+1)E\) **distinct target words** are
  charged per step, regardless of the number of rectangles.

On other starts the visible keys determine every needed profile
and selected tuple by isolation or prediction, including the
clear tests on \(I_i\). The covered short intervals read their
profiles directly. In the [reset argument](rank-transfer-components.md#proof)
the n preceding ticks suffice since every positive string has
length at most n and the right exterior is zero. At an all-zero
target site the right bit is constant and is determined by any
nonempty transmitted tuple there. With only empty tuples this
adds at most two constant words. Consequently the remaining
transfer has coefficient one.

For each pair \((m,j)\) the target words avoiding descent
therefore number at most

\[
          (j+1)A L+4j+j(2L+n+R+1)E.
\]

Sum once over the at most \(n^2\) pairs by the
[union argument](rank-transfer-union.md). Dividing by k and
applying the [site counter](local-history.md) gives the result.

## A temporary hole at width 31

At site 16 the inverse packed orbit has a 01 interval
\([74089,74524)\). At the start the 15-site suffix is

    1 4 0 1 0 2 2 1 1 1 1 1 0 0 0

Its first site remaining empty throughout the interval is
physical site 28. The selected row has width 12 and mass 15.
Both endpoints replay all 435 observations. If the suffix
continued alone, its first visit to site 28 would occur at
offset 1038. Permanent emptiness would exclude this choice.

The [tests](rank_transfer_windows_tests.py) replay this example,
compare isolated transitions on every Catalan row through
width eight, and check inversion with large terminal piles.

    python3 -m unittest rank_transfer_windows_tests
