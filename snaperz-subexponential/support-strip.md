# A hard local check with both reflected edges

The last [transfer product](support-product.md#turning-the-discharge-check-into-a-product)
can encode disjointness of two arbitrary binary concatenation
grammars, even with bounded run lengths, contacts, and an exact
reversal on both center edges. The [construction](support_strip.py)
also satisfies the full neighboring site laws on either side.

**Theorem.** Give four separate concatenation grammars for cyclic
cut surpluses \(D_0,D_1,D_2,D_3\) of equal length. Set
\[
  w_j(t)=D_j(t+1)-D_j(t),\qquad X_j=1+D_{j+1}-D_j,\qquad
  s_j=[X_j>0]\quad(0\le j<3).
\]
Testing the center equation
\[
                   w_2=s_1-X_1(1-s_2)
\]
everywhere is coNP-complete. A failing tick certifies failure by
random access. Hardness holds on instances with all these promises.

* Every profile has minimum zero and bounded nonnegative values.
  Every increment word has the [internal cut form](gap-transfer.md#a-single-cyclic-word-per-cut).
  The three piles are nonnegative and their supports agree with
  the supports read from the incoming cuts. The site equations
  also hold at sites 0 and 2, using the support read from cut 3
  for the exterior site on the right.
* On even ticks the center and right piles form an allowed pair
  \((0,2a)\) or \((2a+1,2b+1)\). On odd ticks the left and
  center piles do so. The center has positive lengths 9 and 23,
  with gaps 1 and 3.
* On both center edges, applying the [emission table](support-mirror.md#what-one-edge-sees)
  with the **proposed** amounts gives a rotated reversal of
  that edge's own support pairs. The ordinary and reflected
  center lengths agree record for record. Matching the events,
  the transfer labels and the interior discharge amounts leaves
  precisely the product test.

The same reduction applies to the last product equation supplied
with separate grammars for the ordinary and reflected edges.
Thus a polynomial-time local replacement for the scale test on
these inputs would imply P = NP. The construction leaves both
outer boundary conditions open. In particular it gives no
hardness result for genuine packed prefixes or for computing
the packed period from n.

## Two binary inputs

Take equal-length binary words A and B. On each independently
form the record list
\[
                      *\,A\,A^{\rm rev}\,*
\]
and similarly for B. A star is a fixed extra record. Call the
current pair of symbols x and y. The record has a preceding gap
of length three if it or its predecessor is a star, one otherwise.
Its active length m is 23 at a star and 9 otherwise.

On the left use the following data.

| x | h | a | b |
|---|---:|---:|---:|
| 0 | 2 | 7 | 2 |
| 1 | 8 | 1 | 8 |
| star | 16 | 7 | 16 |

Start \(D_1\) at 16 in every gap. Its increments are zero until
the last gap tick, then \(-h\), then \(0^a1^b\) during activity.
Specify the left pile \(X_0\) on the gap as \((h+1)\) or
\((1,0,h+1)\). On the active ticks use \(0^a c^b\), where
\(c=1\) if the next gap is long and \(c=1+h_{\rm next}\)
otherwise. Put \(D_0=1+D_1-X_0\).

On the right use \(D_2=15\) throughout the gap, with zero
increment there. The table gives its active increments and
the right pile \(X_2\) on those same ticks. For y equal to
one or star put \(f=m-7\). Parentheses around a number
denote one entry.

| y | \(w_2\) on activity | \(X_2\) on activity | Final amount d |
|---|---|---|---:|
| 0 | \(1^8\,(-8)\) | \(1^8\,0\) | 8 |
| 1 or star | \(1^2\,(-f-1)\,1\,(-1)\,1^{f+1}\,(-2)\) | \(1^2\,0\,(f+1)\,0\,1^{f+1}\,0\) | 2 |

On the gap the right pile reads \((d_{\rm prev})\) or
\((d_{\rm prev},1,2)\). Put \(D_3=D_2-1+X_2\).
Both increment lists return to their starting levels after
every record. Each of the four profiles is built from just
one input with one neighboring symbol on each side. Reversing
a grammar, keeping a two-symbol margin at each join, and
substituting bounded strings all take polynomial work.

## Checking the strip

For the center, the gap pile is zero. On activity number ticks
from zero. With y zero the pile equals \(h+\min(j,a)\) at
tick j. With y one or star and \(a=7\), it starts at f, rises
to \(f+2\), resets to one, rises to two, resets to one and
then rises to three where it stays. These are exactly the
required discharges. In the remaining case \(x=y=1\) the
pile reads
\[
                       8,9,9,5,5,3,3,3,3 .
\]
Tick two asks for amount three from a pile of nine. This
proves the disjointness claim, including agreement on support
even at a collision. The displayed piles also give the alternating
pair rule. In particular the first active tick is odd, and
through the initial absence the pile is even on odd ticks.
Thereafter the center and its positive left neighbor are odd.

Every \(D_1,D_2\) reaches zero in a star and stays nonnegative.
The left pile is always at most \(1+D_1\). On active ticks
with positive left pile, either \(c=1\) or \(h,h_{\rm next}\)
are both at most eight, so \(c\le17-h\). Equality holds at
a star. For \(D_3\) it suffices to check that \(X_2>0\)
when \(D_2=0\), which follows from the table. The second
early discharge at a star has \(D_2=1,X_2=0\).

For the left site, the increments \(w_0=w_1+X_0-X_0'\)
are one throughout its positive runs and zero during zeros
except for the negative birth tick. The site discharges on
the positive ticks in the center gaps, sending zero at the
first tick of a long gap and h at each last gap tick. This
gives its site equation.

For the right site, \(w_3=w_2+X_2'-X_2\) is one on positive
ticks of \(X_2\) except when the pile discharges, and zero at
zeros. Discharges occur at the first and last gap ticks
(counting a single tick only once) and at the ends of the
positive stretches within activity. Each contributes one
minus the pile. To check the support recovered at cut 3,
each positive amount starts a run at the next tick.
The first tick of a long gap sends \(d_{\rm prev}-1\),
giving one positive tick before the last gap tick. That
last tick, or the sole gap tick, sends a positive amount
whose run continues up to but excludes the first discharge
of \(X_2\) in activity. That discharge sends zero. In the
three-discharge center case the isolated pile \(f+1\)
then sends f, followed by one active tick of the exterior
site with \(X_2=0\), then \(f\) ticks with \(X_2=1\).
The final right discharge sends zero. This partitions
\(w_3\) into the required cut blocks and proves the right
site equation.

## Why the reflected test has the same obstruction

A discharge facing a zero has proposed amount \(-w_{j+1}\).
On the left edge the gap gives the same gap pairs and then
\(h=b\) copies of 11. The remaining activity emits a copies
of 01. This reverses the active pairs. On the right edge
the gap is unchanged. For y zero the activity emits 10
then eight copies of 11. In the other cases it emits 10
followed by \(f+1\) copies of 11, then 10, 11, 10 and two
copies of 11. Again this reverses the active pairs.
The record order is palindromic, with gap lengths symmetric
at the corresponding boundaries. Hence each emitted word
is its own edge's reversal rotated right by three ticks.
Positive amounts exactly predict the next right support at
the discharge events, even at a collision.

In the three-discharge case the middle amount and its preceding
11 length are both one. The final amount is two and its
preceding 11 length is \(f+1\). The signed residual of the
[product equation](support-product.md#turning-the-discharge-check-into-a-product)
is therefore
\[
                   b-1+2-(f+1)=b-f .
\]
It vanishes at stars and at x zero, and equals six at
collisions. With y zero the equation vanishes by definition.
Thus both orientations and the common pair of lengths leave
the same disjointness check on an arbitrarily long stretch
of the single key \((z,m,m')=(1,9,9)\).

## Large scale even when every site check passes

For any integer H at least two take
\[
   A=0^{2H^2}\,1\,0^{2H^2},\qquad
   B=0^{2H^2+1}\,1^H\,0^{2H^2-H}.
\]
These are disjoint and all four profiles have grammars of
size \(O(\log H)\) by doubling constant stretches. Choose
any phase modulus \(q\le H\). The one of A and the position
q later differ in both b and the discharge bit. Their
neighborhoods of radius \(Hq\) lie wholly inside the
constant-key stretch and agree, including phase. Thus the
[scale and phase budget](support-product.md) exceeds H in
either orientation and even with both lengths in the key.
The [short-run reduction](support-boundary.md) has the same
witness. This is a lower bound on those sufficient criteria,
independent of the decision hardness above.

## Producing the input grammars

Here is a direct reduction from SUBSET SUM with nonnegative
binary weights and target T. Choose W one larger than the
maximum of T and the sum of all weights. Put a single one
in each length-W block of A at the offset given by the
corresponding subset sum. B repeats the pulse at offset T.
These words intersect exactly on solutions.

Start a grammar for A at the single letter one, omitting
trailing zeros. At a new weight v, with previous total S,
replace the current root P by
\[
                     P\,0^{W+v-1-S}\,P .
\]
The old word for k weights had length \((2^k-1)W+S+1\).
The second copy thus shifts every old pulse by \(2^kW+v\).
Finish with \(W-1-S_{\rm final}\) zeros. Powers and repeated
blocks use binary doubling. This proves polynomial size.

The [tests](test_support_strip.py) check all pairs of three-bit
inputs, directly recover the cut supports, compare the emitted
edge words to the two reversals, and verify the residuals. They
also construct the compressed profiles for 50 equal weights
without expanding them.

    python3 -m unittest test_support_strip
