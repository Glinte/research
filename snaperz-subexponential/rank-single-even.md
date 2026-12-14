# Episode lengths from single collision masks at even width

Read the inverse packed trajectory of even width n from the root
through the tick before the first return. Write L, S and U for
support on the left, at and right of a site j, with exterior
zeros. Put \(B=LS,\ C=SU\). At each receiving site \(j>0\) call
a maximal positive run of S an episode. A discharge is a tick
with S positive and U zero. Call the first discharge fresh and
the last a drop. In each episode take

* z the preceding empty length, cyclic at the first episode,
* a the number of initial ticks with \(L=0\),
* e the number of discharges before the drop, \(I=[e>0]\),
* u the right support U at the first tick of the episode.

Consider the following three **separate** words at each site.

| Clock | Letter |
| --- | --- |
| Every tick | C alone |
| Each episode | \((z,e,u)\) |
| Each episode | \((a,I)\) |

Only the first is needed at the head. Take D to be the maximum
of one and the number of distinct length-k factors divided by k
over these words and positive k, without wrap. The lengths are
letters even if they are large.

**Result.** The seven tapes described below for a split version
of the [edge counter](idle-history.md#hiding-every-11-pair) have
binary concatenation grammars of size polynomial in n and D.
The [split counter](rank-single-reflect-even.md) thus finds the
period, midpoint bit and physical pulse count from n alone in
\(\operatorname{poly}(n,D)\) bit work.
A long episode may contain many C runs whose lengths never
enter either episode word.

There is also a [single marked mask](#one-bit-on-the-collision-mask)
criterion using the original edge counter. Neither result proves
a subexponential bound on the auxiliary words or the growth of
unmarked single masks on packed laps.

## What C alone gives

The left support, once present in an episode, persists until
the drop. In fact the inverse update at positive S is
\(x'_j=1-L+x_j U\), so S empties exactly when \(L=1,U=0\).
The remaining \(b\ge1\) ticks after the initial a make one whole
B run. Write \(m=a+b\).

Call \(j+t\) even a right tick and odd a left tick as in the
[alternating sectors](support-alphabet.md#two-ticks-at-even-width).
A positive left member has a positive right neighbor. Thus
discharges are always on right ticks. An empty right member stays
empty on the next step. Hence an episode starts and ends on
right ticks. If a is positive, the first positive left neighbor
appears on a left tick of j. Indeed an absent left neighbor on a
left tick of j is an empty right member at its own site, so cannot
become positive on the following tick. Thus a is zero or odd.

A run of r ones in the **left-tick subsequence of C** is exactly
the list of left ticks of a nonsingleton episode. Include one more
tick at both ends in physical time to locate the entire episode
of length \(2r+1\). The root is empty here, so no such episode
crosses the seam. If \(\gamma\) counts the consecutive C ones
immediately before the drop, then
\[
             Q=[m>1]=[b>1]=[I=1\ \text{or}\ u=1]=[\gamma>0].
\]
Indeed positive a forces even b since m is odd. The first tick
of a nonsingleton is a nonfinal discharge or has U positive and
the tick before the drop is a positive left member. A singleton
has \(U=0\) and follows an empty tick.

In particular C supplies \((m,e,u,\gamma)\) jointly on \(Q=1\).
It also gives the list of lengths of preceding C runs at all
nonfinal discharges, including zero lengths. Every such discharge
has \(L=0\), so all those lengths count only gains, ticks of
type 011. At the drop let c count gains in its preceding C run.
The run finishes with all \(b-1\) triple hits, giving
\[
             \gamma=c+b-1,\qquad p=m-1-\gamma=a-c.
\]
If \(I=0\) we have \(p=0\), \(c=a\) and all ticks before the drop
have C one. This includes the singleton where \(a=c=0\).

## The reflected gains

Let f count gains at the first discharge. For \(I=0\) this is c
again. For \(I=1\) let Y be the list of gain counts strictly
between the first discharge and the drop. Use the empty list also
for \(I=0\). On r episodes indexed from zero set
\(\bar i=r-1-i\). [Packed reflection](idle-history.md#reflection-supplies-the-transfer-amounts)
preserves each discharge gain count, interchanges fresh and drop
flags and reverses the discharge list at receiving sites. Thus
\[
 e_{\bar i}=e_i,\quad Y_{\bar i}=\operatorname{rev}(Y_i),\quad
 f_{\bar i}=c_i,\quad a_{\bar i}=a_i.
\]
The last identity follows by counting one per nonfinal discharge
and one per gain. Also the amount h received at the start of
episode i equals \(b_{\bar i}\) by that same reflection. In
particular on just the episodes with \(I=1\) the separate words f
and c already come from C and reversal.

## Putting a and b together

Call a grammar small if it has polynomial size in n and D.
Use the [factor bound](local-history.md#4-bounding-the-number-of-phrases).
Parity and one-tick context need only bounded-state scans. To
cut into episodes detected in C, retain unfinished fragments at
the ends of each rule, with their lengths and the needed counts
and slices. A join completes at most one episode crossing the
seam. Give each distinct complete list a name and keep its small
grammar expansion. This costs polynomially many rules even if
some lengths are large. All lengths have \(O(n)\) bits since
the period is below \(4^n\).

The preceding gaps \(R_i=z_i+a_i\) of the B runs and their
lengths b are likewise jointly small, including the cyclic first
gap. B is just the unmarked mask one site to the left. Apply
the [addition theorem](additive-history.md) to \(R=z+a\), with
Q shared between the R and z readings and I shared between the
z and a readings. For example, with \(N=4^n+2\), use
\[
       R+NQ=(z+NQ+N^2 I)+(a-N^2 I).
\]
Q is available from b on the left and from e and u on the
right. This gives \((a,Q,I)\). Filter to \(Q=1\). There C gives
\((m,I)\), and a second addition \(m=a+b\) retaining I as a
shared digit gives \((a,b,I)\) on that sublist.

To restore the singletons, let w count how many precede each
kept episode since the previous kept one, with a separate final
tail. The two full lists \((a,I,Q)\) and \((b,Q)\) give
\((a,I,w)\) and \((b,w)\) on kept episodes by cutting at marks.
Together with \((a,I,b)\) these are all three pairs of
\((a,I),b,w\). The [three-pair consequence of addition](rank-gap-odd.md#synchronizing-the-lengths)
gives their joint word. Insert w copies of the fixed
\((a,b,I)=(0,1,0)\), using binary doubling, then the final tail.
The all-singleton case is immediate. Thus \((a,b,I)\) is small
on all episodes.

## Seven tapes for a split verifier

Use q for the pile size minus one at a discharge and use
\(\gamma\) on arbitrary discharges for the length of the
immediately preceding C run. In this table Y names a tape
instead of the interior list above.

| Tape | Clock | Letter |
| --- | --- | --- |
| E | C zeros | S, U, next S, \([\gamma>0]\), \([q>0]\) |
| X | Nonfinal discharges | Fresh flag, gain count |
| Y | Drops with \(I=1\) | c |
| D | Drops | \((a,b,I)\) |
| H | Fresh discharges | \((a(1-I),h,I)\) |
| Time K | Discharges with \(\gamma>0\) | Drop and fresh flags, \(\gamma\) |
| Mass K | Discharges with \(q>0\) | Drop and fresh flags, q |

Use zero for discharge fields on other events. The D tape here
shares its letter with the factor bound only in name.

* At empty S the right support persists, including to the first
  tick of the next episode. Thus on E write z empty letters with
  \(U=u\), then e nonfinal discharges and one drop. Rotate the
  cyclic empty stretch at the root back to its physical position.
  At a nonfinal discharge the right neighbor is positive on the
  following left tick since S stays positive, giving a positive
  transfer. At a drop the transfer bit is the next episode's u.
  The gap bit at a fresh discharge is u. At every later discharge
  it is one, since the preceding tick was a positive left member.
  A one-letter lookahead on E gives next S, as any intervening
  hidden C ones lead to a discharge. At the returning root all
  receiving sites are empty. These rules use only \((z,e,u)\).
* X comes directly from C and Y from the reversed list of fresh
  gain counts on episodes with \(I=1\), also from C. The D bound
  was proved above, and H follows by reversing D.
* For time K each C run ends just before a discharge in a visible
  episode. Hence C gives the length and both flags. Reverse this
  list and exchange the flags for mass K by packed reflection.

At the head S is constant, U is C and there are no fresh or drop
flags. All preceding C lengths are gain counts, using zero at
the initial discharge and ignoring a trailing unfinished run.
Use the known initial transfer \(n-1\) and on later discharges
use the gain count. Thus all seven tapes there also come from C
and n.

## One bit on the collision mask

Here is a different sufficient condition. At each site record C
jointly with **one mark bit**, zero at the head. Mark precisely

* the tick of every singleton episode, and
* the start of B in an episode with \(I=0,\ a>0\).

Let the new D use just these marked words. From n alone the
[original edge counter](idle-history.md#hiding-every-11-pair)
computes the period, midpoint indicator and physical pulse count
in \(\operatorname{poly}(n,D)\) bit work.

A singleton mark occurs on a C zero. The other mark occurs on a
C one since \(a>0\) forces \(b\ge2\). Its offset in the episode
gives a. At \(I=0\) with no such mark we have \(a=0\). Thus the
marked mask gives \((z,m,e,u,\gamma,p,f,Y)\) on **all** episodes,
using Y again for the interior list. Reversing the word and
reversing each Y gives \((p_{\bar i},c_i,Y_i)\).

The independent word of a is small for this new D. In fact
B gives R as before and the [reflected gap identity](rank-gap-odd.md#an-erased-clock)
gives \(R_{\bar i}-R_i=z_{i+1}-z_i\). The left side uses two
separate small grammars, the right side one by neighboring z
letters. Addition gives a joint grammar. Recover z by accumulating
its differences from \(z_0\), using only as many states as there
are distinct z letters in its small grammar. Subtracting gives a.

Apply addition to
\[
                 p_i+c_i=a_i,\qquad p_{\bar i}+f_i=a_i.
\]
This supplies \((p,c)\) and \((f,a)\). Keep I throughout, adding
it as a high digit in one summand and subtracting the same digit
in the other since I is fixed by reversal. Apply the
[three-reading lemma](rank-local-pairs.md#a-lemma-on-three-compressed-readings)
to
\[
                  (p,I,f),\qquad (p,I,c),\qquad (f,I,a),
\]
with shared fields \((p,I),(f,I)\). The second reading gives c
directly, and the first and third give \(c=a-p\). This yields
\((f,I,c)\). Together with \((f,I,Y)\) and \((c,I,Y)\) we have
all three pairs of \((f,I),c,Y\), so addition gives their joint
word. In the first addition keeping I does not require the sum
a to contain I.

The four original edge words now follow.

* On discharges emit the gain counts f, Y and c, with the last
  discharge flagged. Use just c if \(I=0\). This gives F.
* On drops emit \(\gamma\), giving the edge counter's B list.
  On each positive preceding C length emit the drop bit and that
  length, giving K. The marks locate every episode.
* On C zeros emit S, U and the positive-transfer bit, giving E
  as above.

The head uses the same direct observations as before. These
arguments bound true histories only. The counter discovers its
own predictions and checks them without the marks or the length
of the lap in advance.

## Moving positive marks to alternating edges

The [split verifier](rank-single-reflect-even.md) gives extra
freedom in the last criterion. Keep the singleton marks on C.
Independently at each receiving site choose whether to place
**all** its marks for \(I=0,\ a>0\) on C or on B, still at
the start of B. The same polynomial bound holds for the new
individual words. For example, one can put every positive mark
on even-indexed edges, leaving only singleton marks on odd ones.

One bit still suffices even where adjacent sites choose the same
edge. A marked zero is a singleton. A marked one at the start
of a run comes from a site using this edge as B. Any other marked
one comes from a site using the edge as C, since \(a>0,\ I=0\)
gives at least one earlier C hit in the same run. Thus each kind
can be read by a one-tick lookback.

At every receiving site, singleton marks and C give \((z,e,u)\).
For a site choosing C, the preceding additions already gave
\((a,I)\) by retaining I in \(p+c=a\). For a site choosing B,
that marked word gives \((R,I)\). Indeed \(a>0\) exactly when b
is even. Among those runs an unmarked start is equivalent to
\(I=1\), and odd b forces \(I=0\). In the difference identity
\[
             R_i-R_{\bar i}=z_i-z_{i+1}
\]
retain I as a high digit on the first R and on the right-hand
side, using \((z,e,u)\). Accumulating the differences as before
gives \((R,z,I)\) and thus \((a,I)\). These are precisely the
two episode words of the split criterion. In the B choice the
singleton marks can also be dropped if the separate word
\((z,e,u)\) is bounded directly.

## Checks

The [checker](rank-single-even-check.py) decodes the event and
timing lists from each marked C, checks the reflected episode
statistics, separates marks from both neighboring sites on one
edge and independently reconstructs the events from
\((z,e,u)\). All comparisons pass on even packed laps through
width 36. At 36 the second kind of mark occurs 7,108 times.
There are 30,671 episodes with one nonfinal discharge and 14,792
with two or more, summed over receiving sites.

    python3 rank-single-even-check.py $(seq 2 2 36)
