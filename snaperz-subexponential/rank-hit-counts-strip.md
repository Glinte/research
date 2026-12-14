# A silent wait can hide the single-hit mark on ten open sites

The [two-length bound](rank-wait-two-lengths.md) still
uses a mark at selected single hits. The local equations,
even with a common rank reflection and a zero on every
cut, cannot remove all of these marks. This section uses
the inverse equations without the even-width alternating
sector assumption.

For every \(k\ge 1\) there is a cyclic strip with ten
sites from \(-6\) to 3. Each of the following individual
words has bounded factor ratio, with a bound independent
of k, and a binary concatenation grammar of size \(O(k)\).

* Each plain collision mask, site support and cut surplus.
* At each site, the **joint** episode list of preceding
  empty length e, initial wait a, hit count b and birth
  pile h. In particular this gives the support and
  incoming collision mask jointly.
* Separately, the list of the bits \(P,Q,W,u,T\)
  on the same episodes, and the numerical list of positive
  visible waits. Here P tests positive a, Q tests a
  visible episode of duration greater than one, W is the
  reflected Q, and u and T are the initial and final
  right support as in the
  [prediction bound](rank-flux-erasure.md).
* Also separately, the tick mask just of the single-hit
  marks used in the two-length bound, and the numerical
  y list of the [two counts](rank-hit-counts.md).

Yet the incoming collision mask with **only the single-hit
marks** at site zero has factor ratio \(\Omega(2^k)\).
So does the x list of the two counts there. Thus access
to a bare list of the missing bits, or to their tick
locations separately from the other hits, would still
leave a synchronization problem.

This is a local obstruction. The left boundary prevents
the construction from extending to a packed lap, as
shown below. It does not settle the bounds for actual
odd-width packed laps.

## One change to the gap strip

Start with the center of the
[gap strip](rank-gap-strip.md#three-legal-pieces).
Use the same 256 ticks and two long episodes, on
\([33,92)\) and \([197,256)\). Each has
\(a=57,b=h=2\). Use bits \(\alpha,\beta\) with
\(\alpha\beta=0\). The right supports on the long
episodes are those of its piece \((0,\beta)\).
In particular the first long drop sends four if
\(\beta=1\) and zero otherwise. The right support
at the second long birth is \(\beta\).

Inside the 105-tick middle gap insert a single
episode preceded and followed by equal empty stretches,
with parameters
\[
  e=46-2\alpha,\qquad a=12+4\alpha,\qquad b=h=1 .
\]
This maintains \(2e+a+1=105\). The right support
is \(\beta\) on both empty stretches and during the
initial wait, and zero on the last tick of this
episode. On each empty stretch the left support is
one exactly at its two ends. On the episode it is
one only on the last tick.

In the middle episode the pile at offset i starting
at zero is \(1+i\beta\), so the drop sends \(a\beta\)
and the right support is restored. The incoming cut
surplus is one throughout the episode and two elsewhere
in the gap. If \(\beta=0\) the episode is silent, and
its outgoing surplus remains one just as on the
empty stretches. If \(\beta=1\), its single hit
has Q one and occurs at tick 150. It is followed
by a positive wait of total episode length 59, so
the sparse single-hit test retains this mark.

At the center the three positive waits make all
P bits one. The ordered Q and W bits are both
\((1,\beta,1)\). The positive visible wait list is
\((57,57)\) for \(\beta=0\) and \((57,12,57)\)
otherwise. The complementary counts in order are
\[
     x=(90,59+2\alpha-\beta,103-2\alpha),
       \qquad y=(2,\beta,2).
\]
Thus the middle x alone distinguishes all three
legal pieces. The single-hit position \(150+2\alpha\)
and its mark do the same on the tick tape.

## Checking the surrounding sites

Take six predecessors by the
[original predecessor rule](rank-positive-strip.md#the-surrounding-columns).
Take three successors by its successor rule, using
the required amount at the preceding discharge as
each new birth pile. For waits of length 0, 1, 35
or 107 take the corresponding prefix of
\((011101)^\infty\) for the initial right support.
There are two other waits, both of length 46, at
site one of the piece with \(\beta=1\). Use the
prefix of \((010111)^\infty\) at tick 92 and its
reversal at tick 151. After each wait put the right
support one up to the drop and zero on the drop.
Across empty stretches copy the following birth bit
backwards.

The [finite checker](rank-hit-counts-strip.py)
checks all nine ordered joins. It verifies the inverse
updates, matching neighboring supports and cut increments.
Every cut attains zero and stays between zero and 13.
For all cuts \(-6\le r\le4\), \(1\le d\le13\)
and \(0\le t<256\) it checks
\[
 D_r(t)\ge d
   \quad\Longleftrightarrow\quad
 D_r^{\rm mirror}(256+30-t+r+d)\ge d
\]
using every possible piece after the mirror piece.
This gives the [common rank reflection](rank-positive-strip.md#reflection-on-palindromes-of-pieces)
on palindromes, using an odd center index J,
\(n-J=32\) and time zero 31 ticks into the first
piece. The reflected support emissions are checked
as well. The discharge lists concatenate at every
join and reverse to a rotation after swapping the
empty lengths and swapping the preceding right
collision length with the amount sent. In site order
the common prefix lengths rotated to the end of each
piece are \(2,2,2,2,2,2,0,0,11,12\).

Strictly left of zero the columns depend only on
\(\alpha\). Strictly right of zero the supports, piles
and incoming collision bits depend only on \(\beta\).
At site one the left support can vary with \(\alpha\)
while that site stays empty, with no change to these
observations. The checks include these projections.
Together with the explicit center formulas they show
that every proposed small word uses only one of
the two controls. Every column has both empty and
occupied ticks within each piece, so an episode or
gap crossing the seam needs at most one neighboring
piece on either side. An episode list may be cut
cyclically to give each entry to the piece of its birth.

## Distinct factors

As in the [gap separation](rank-flux-erasure.md#separating-f-from-e-on-eleven-open-sites),
put \(p=2^k+1,\ q=p+2\), and on piece indices
\(-pq\le i\le pq\) use
\[
            \alpha_i=[2p\mid i],\qquad
            \beta_i=[i=q\bmod 2q].
\]
The two ones cannot coincide, and the sequence is
palindromic. Each individual control is periodic with
one exceptional piece per period. A fixed-length
neighborhood substitution may change a bounded number
of consecutive pieces there. A nonwrapping length-l
factor of the resulting word has a bounded background
phase or one of \(O(l)\) offsets to the nearest
exceptional region it meets. Boundary cuts cost
another \(O(l)\) factors. The grammar bound follows
by binary doubling of the background and of the period.

In contrast, any \(2q\) consecutive pieces of the
marked central mask, read from a piece boundary,
reveal the two starting residues modulo \(2p,2q\).
Since p and q are coprime this determines the start
modulo \(2pq\). Thus the ratio is at least
\[
                    \frac{2pq-2q+2}{512q}.
\]
The same argument for x uses length \(6q\). The
checker counts the distinct marked factors explicitly
for \(1\le k\le7\).

## The open boundary at odd width

The leftmost site has piles \(8,1,1,0,2\) at ticks
27 through 31 and requires left supports \(0,1,1,1,0\).
Its incoming surplus at tick 28 is zero. Any further
predecessor must therefore have pile one at 28 by
nonnegativity of its own incoming surplus. At 30
it needs pile three to send two for the birth at 31.
On ticks 28 and 29 its right neighbor is occupied,
so growth from one to three forces its own left
neighbor absent at both ticks. That neighbor must
be present at 27 to cause the birth at 28, and at
30 for the drop. This would give an empty stretch
of exactly two ticks, excluded at every width by the
[empty-length rule](gap-transfer.md#restrictions-from-the-preceding-cell).
No parity assumption enters this obstruction.

    python3 rank-hit-counts-strip.py
